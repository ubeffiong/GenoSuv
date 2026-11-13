"""Run a pathogen profile on REAL public sequencing reads and report what came out, next to what the submitter recorded.

    python tools/validate_real.py PATHOGEN [--runs 2] [--max-pairs 300000] [--workdir DIR] [--variant ID] [--skip-run]

The steps: find Illumina paired runs of the organism in NCBI SRA (E-utilities, with the user's NCBI key when one is set), keep a few of
a sensible size, read what the submitter wrote about each sample from NCBI BioSample (subtype, genotype, serotype, clade ...), take the
first N read pairs of each run from the ENA mirror of the SRA files (ENA serves FASTQ over HTTP; the SRA toolkit is not needed),
download the profile's own reference panel with `genosuv fetch-panel`, and run the whole pipeline in Docker through WSL. The result
table pairs each sample's QC status, completeness, nearest-reference label and Nextclade call with the submitter's statement.

What it can and cannot show: it shows the profile's references, QC and typing working on real data of the organism. A mismatch with
the submitter's label is a lead to look at, not a verdict: labels use several naming schemes and some are wrong. Nothing is judged
automatically beyond completeness. Run it from the repository root; needs Docker Desktop and WSL as for any run.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from genosuv import ncbi, pathogens, profile_verify as pv, wizard   # noqa: E402

# organism names under which reads of a pathogen are filed in SRA, where the profile's own taxon is too narrow or has been renamed
SEARCH_NAMES = {"influenza-a": ["Influenza A virus"], "influenza-b": ["Influenza B virus"], "hcv": ["Hepatitis C virus", "Hepacivirus hominis"],
                "dengue": ["Dengue virus", "Orthoflavivirus denguei"], "poliovirus": ["Poliovirus", "Enterovirus C", "Human poliovirus 1"],
                "norovirus": ["Norovirus", "Norovirus GII"], "rsv": ["Human respiratory syncytial virus", "Human orthopneumovirus"],
                "cchfv": ["Crimean-Congo hemorrhagic fever virus", "Orthonairovirus haemorrhagiae"], "lassa": ["Lassa virus", "Mammarenavirus lassaense"],
                "hbv": ["Hepatitis B virus"], "hev": ["Hepatitis E virus", "Paslahepevirus balayani"], "mers-cov": ["Middle East respiratory syndrome-related coronavirus"],
                "rabies": ["Rabies virus", "Rabies lyssavirus"], "mpox": ["Monkeypox virus"], "ebola": ["Zaire ebolavirus"]}

ATTRS = ("serotype", "genotype", "subtype", "clade", "lineage", "sub_species", "strain", "isolate", "host", "geo_loc_name", "collection_date", "sample_type")


def _fetch(url: str, timeout: int = 120) -> bytes:
    return pv._get(url, timeout=timeout)


def find_runs(prof, n: int) -> list:
    """Illumina paired SRA runs of the organism, smallest sensible first: [{'run','bases','spots','biosample','sample','strategy'}]."""
    names = SEARCH_NAMES.get(prof.id) or [(prof.taxonomy.get("organism") or prof.name).split("(")[0].strip()]
    tax = prof.taxonomy.get("taxid")
    org = " OR ".join([f'"{n}"[Organism]' for n in names] + ([f"txid{tax}[Organism:exp]"] if tax and prof.id not in SEARCH_NAMES else []))
    L = max(s.get("expected_length") or 1 for s in prof.segments) * len(prof.segments)
    q = {"db": "sra", "term": f'({org}) AND illumina[Platform] AND paired[Layout] AND (wgs[Strategy] OR amplicon[Strategy] OR "rna-seq"[Strategy] OR other[Strategy])',
         "retmax": "300", "retmode": "json"}
    ids = json.loads(_fetch(pv.EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(ncbi_params(q))))["esearchresult"]["idlist"]
    if not ids:
        return []
    out = []
    for i in range(0, len(ids), 100):
        ncbi.pause()
        q2 = {"db": "sra", "id": ",".join(ids[i:i + 100]), "rettype": "runinfo", "retmode": "text"}
        text = _fetch(pv.EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(ncbi_params(q2))).decode("utf-8", "replace")
        for r in csv.DictReader(io.StringIO(text)):
            try:
                bases, spots = int(r["bases"]), int(r["spots"])
            except (KeyError, ValueError):
                continue
            if r.get("LibraryLayout") != "PAIRED" or r.get("Platform") != "ILLUMINA":
                continue
            if not (20 * L <= bases <= 1500 * L):
                continue
            out.append({"run": r["Run"], "bases": bases, "spots": spots, "biosample": r.get("BioSample", ""), "sample": r.get("SampleName", ""),
                        "strategy": r.get("LibraryStrategy", ""), "organism": r.get("ScientificName", ""), "study": r.get("SRAStudy", "")})
    # prefer one run per study (different submitters), smallest first
    seen, picked = set(), []
    for r in sorted(out, key=lambda r: r["bases"]):
        if r["study"] in seen:
            continue
        seen.add(r["study"])
        picked.append(r)
    return picked[: n * 4]


def ncbi_params(q: dict) -> dict:
    return q                                   # the key and tool name are added by ncbi.sign() inside the request


def biosample_attrs(accession: str) -> dict:
    """What the submitter recorded about the sample (subtype, genotype, serotype, clade ...), from NCBI BioSample."""
    if not accession:
        return {}
    ncbi.pause()
    q = {"db": "biosample", "id": accession, "retmode": "xml"}
    try:
        root = ET.fromstring(_fetch(pv.EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(q)))
    except Exception:  # noqa: BLE001
        return {}
    got = {}
    for a in root.iter("Attribute"):
        key = (a.get("harmonized_name") or a.get("attribute_name") or "").lower()
        if key in ATTRS and (a.text or "").strip():
            got[key] = a.text.strip()
    return got


def ena_fastq_urls(run: str) -> list:
    q = {"result": "read_run", "query": f'run_accession="{run}"', "fields": "fastq_ftp", "format": "json"}
    d = json.loads(_fetch("https://www.ebi.ac.uk/ena/portal/api/search?" + urllib.parse.urlencode(q)))
    return [u for u in (d[0].get("fastq_ftp", "").split(";") if d else []) if u]


def head_fastq(url: str, dest: Path, pairs: int) -> int:
    """The first `pairs` reads of a FASTQ at `url`, written gzipped: both files of a pair take the same count, so they stay paired."""
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen("http://" + url, timeout=240) as r, gzip.GzipFile(fileobj=r) as g, gzip.open(dest, "wt") as out:
                n = 0
                while n < pairs:
                    rec = [g.readline() for _ in range(4)]
                    if not rec[3]:
                        break
                    out.write("".join(x.decode("ascii", "replace") for x in rec))
                    n += 1
                return n
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(3 * (attempt + 1))
    raise OSError(f"could not read {url}: {last}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pathogen")
    ap.add_argument("--runs", type=int, default=2)
    ap.add_argument("--max-pairs", type=int, default=300000)
    ap.add_argument("--workdir", default=str(ROOT.parent / "genosuv_validation"))
    ap.add_argument("--variant", default="")
    ap.add_argument("--skip-run", action="store_true", help="only find and download the data")
    a = ap.parse_args()
    prof = pathogens.load(a.pathogen)
    work = Path(a.workdir) / prof.id
    (work / "reads").mkdir(parents=True, exist_ok=True)
    print(f"[{prof.id}] looking for public Illumina runs ...", flush=True)
    cands = find_runs(prof, a.runs)
    if not cands:
        print(f"[{prof.id}] NO SUITABLE PUBLIC RUN FOUND")
        (work / "result.json").write_text(json.dumps({"pathogen": prof.id, "status": "no suitable public run found"}), encoding="utf-8")
        return 2
    samples = []
    for c in cands:
        if len(samples) >= a.runs:
            break
        urls = ena_fastq_urls(c["run"])
        r1 = next((u for u in urls if u.endswith("_1.fastq.gz")), None)
        r2 = next((u for u in urls if u.endswith("_2.fastq.gz")), None)
        if not (r1 and r2):
            continue
        n1 = head_fastq(r1, work / "reads" / f"{c['run']}_R1.fastq.gz", a.max_pairs)
        n2 = head_fastq(r2, work / "reads" / f"{c['run']}_R2.fastq.gz", a.max_pairs)
        if n1 != n2 or n1 < 2000:
            for f in (work / "reads").glob(f"{c['run']}_*"):
                f.unlink()
            continue
        c.update(pairs=n1, attrs=biosample_attrs(c["biosample"]))
        samples.append(c)
        print(f"[{prof.id}] {c['run']} ({c['strategy']}, {c['bases'] / 1e6:.0f} Mbases in the run, {n1:,} pairs kept) {c['attrs']}", flush=True)
    if not samples:
        print(f"[{prof.id}] no run could be downloaded as a clean pair")
        return 2
    if a.skip_run:
        return 0
    env_variant = ["--variant", a.variant or ("all" if (prof.variants and (prof.strategy != "single")) else "")]
    py = [sys.executable, "-m", "genosuv", "--pathogen", prof.id]
    subprocess.run(py + ["fetch-panel", "--outdir", str(work / "panel")] + ([env_variant[0], env_variant[1]] if env_variant[1] else []), check=True, cwd=str(ROOT))
    subprocess.run(py + ["ingest", "--input", str(work / "reads"), "--outdir", str(work / "run"), "--refs", str(work / "panel" / "lasv_refs.fasta")], check=True, cwd=str(ROOT))
    w = wizard.win_to_wsl
    ds = bool(prof.nextclade_datasets(a.variant or None) or prof.region_datasets())
    cmd = (f'export JAVA_HOME="$HOME/tools/jdk"; export PATH="$JAVA_HOME/bin:$HOME/tools:$PATH"; cd "$HOME" && mkdir -p gs_val_{prof.id} && cd gs_val_{prof.id} && '
           f'nextflow run {w(ROOT / "workflows" / "main.nf")} -profile docker -ansi-log false -resume --skip_image_check true --pathogen {prof.id} '
           f'{"--variant " + a.variant if a.variant else ""} {"--nextclade_auto true" if ds else ""} --iqtree_model GTR+G --iqtree_bootstrap 0 --iqtree_alrt 0 --tree_min_samples 3 '
           f'--fastq_dir {w(work / "run" / "reads")} --prepared_dir {w(work / "run" / "prepare")} --refs {w(work / "panel" / "lasv_refs.fasta")} '
           f'-w $HOME/gs_val_{prof.id}/work --outdir {w(work / "results")} 2>&1 | tail -4')
    print(f"[{prof.id}] running the pipeline ...", flush=True)
    r = subprocess.run(["wsl", "-e", "bash", "-c", cmd], capture_output=True, text=True, encoding="utf-8", errors="replace")
    print(r.stdout[-600:], flush=True)
    res = work / "results"
    rows = []
    try:
        qc = {}
        for x in csv.DictReader(open(res / "05_genome_qc" / "consensus_qc.tsv", encoding="utf-8"), delimiter="\t"):
            qc.setdefault(x["genome"].split("|")[0], []).append(x)
        lin = {}
        for x in csv.DictReader(open(res / "05_genome_qc" / "lineage_screen.tsv", encoding="utf-8"), delimiter="\t"):
            lin.setdefault(x["genome"].split("|")[0], []).append(x)
        nc = {}
        p = res / "06_nextclade" / "nextclade_calls.tsv"
        if p.exists():
            for x in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
                nc[x["seqName"].split("|")[0]] = (x["clade"], x["qc.overallStatus"])
        for s in samples:
            q = qc.get(s["run"], [])
            rows.append({"run": s["run"], "pairs": s["pairs"], "submitter_says": s["attrs"],
                         "qc": [f"{x['segment']}:{x['status']}:{float(x['completeness']):.3f}" for x in q],
                         "screen": sorted({x["ref_group"] for x in lin.get(s["run"], []) if x["ref_group"]}), "nextclade": nc.get(s["run"])})
    except FileNotFoundError as e:
        rows.append({"error": f"the pipeline did not finish: {e}"})
    (work / "result.json").write_text(json.dumps({"pathogen": prof.id, "samples": rows}, indent=1), encoding="utf-8")
    print(json.dumps({"pathogen": prof.id, "samples": rows}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
