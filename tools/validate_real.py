"""Run a pathogen profile on REAL public sequencing reads and report what came out, next to what the submitter recorded.

    python tools/validate_real.py PATHOGEN [--runs 2] [--max-pairs 300000] [--workdir DIR] [--variant ID] [--skip-run] [--record]
                                    [--negative-control RUN_ACCESSION|FASTQ_DIR] [--control-id SAMPLE ...]

The steps: find Illumina paired runs of the organism in NCBI SRA (E-utilities, with the user's NCBI key when one is set), keep a few of
a sensible size, read what the submitter wrote about each sample from NCBI BioSample (subtype, genotype, serotype, clade ...), take the
first N read pairs of each run from the ENA mirror of the SRA files (ENA serves FASTQ over HTTP; the SRA toolkit is not needed),
download the profile's own reference panel with `genosuv fetch-panel`, and run the whole pipeline in Docker through WSL. The result
table pairs each sample's QC status, completeness, nearest-reference label and Nextclade call with the submitter's statement.

What it can and cannot show: it shows the profile's references, QC and typing working on real data of the organism. A mismatch with
the submitter's label is a lead to look at, not a verdict: labels use several naming schemes and some are wrong. Beyond completeness, two
fixed criteria are measured from the run's own outputs (see genosuv/validation.py): lineage agreement (our screen label against the
Nextclade clade, only for samples with both labels; the unpaired count goes into the record note) and a negative control (--negative-control
is processed like a sample; --control-id names a no-template control already among the reads). The control is clean when it yields no genome
at or above the profile's partial fraction. Nothing is marked validated by hand. Run it from the repository root; needs Docker Desktop and WSL as for any run.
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

CANDIDATES = 24
ATTRS = ("serotype", "genotype", "subtype", "clade", "lineage", "sub_species", "strain", "isolate", "host", "geo_loc_name", "collection_date", "sample_type")


def _fetch(url: str, timeout: int = 120) -> bytes:
    return pv._get(url, timeout=timeout)


def find_runs(prof, n: int) -> list:
    """Illumina paired SRA runs of the organism, smallest sensible first: [{'run','bases','spots','biosample','sample','strategy'}]."""
    names = SEARCH_NAMES.get(prof.id) or [(prof.taxonomy.get("organism") or prof.name).split("(")[0].strip()]
    tax = prof.taxonomy.get("taxid")
    org = " OR ".join([f'"{n}"[Organism]' for n in names] + ([f"txid{tax}[Organism:exp]"] if tax and prof.id not in SEARCH_NAMES else []))
    L = max(s.get("expected_length") or 1 for s in prof.segments) * len(prof.segments)
    q = {"db": "sra", "term": f'({org}) AND illumina[Platform] AND paired[Layout]',
         "retmax": "600", "retmode": "json"}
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
            if not (5 * L <= bases <= 3000 * L):
                continue
            out.append({"run": r["Run"], "bases": bases, "spots": spots, "biosample": r.get("BioSample", ""), "sample": r.get("SampleName", ""),
                        "strategy": r.get("LibraryStrategy", ""), "organism": r.get("ScientificName", ""), "study": r.get("SRAStudy", "")})
    # prefer one run per study (different submitters), smallest first
    per_study, picked = {}, []
    for r in sorted(out, key=lambda r: r["bases"]):
        if per_study.get(r["study"], 0) >= 3:                   # a few per study, so one submitter's data cannot fill the list
            continue
        per_study[r["study"]] = per_study.get(r["study"], 0) + 1
        picked.append(r)
    return picked[:CANDIDATES]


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


def read_length(path: Path, n: int = 200) -> int:
    """Median length of the first reads of a gzipped FASTQ (an index read mislabelled as R1 shows up as a length of 8)."""
    L = []
    with gzip.open(path, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                L.append(len(line.strip()))
                if len(L) >= n:
                    break
    return sorted(L)[len(L) // 2] if L else 0


def mapped_pairs(r1: Path, r2: Path, panel: Path) -> int:
    """Read pairs in these files that map to the panel (minimap2 in the pipeline image): how much of the run is the organism."""
    d = str(r1.parent)
    cmd = ["docker", "run", "--rm", "--entrypoint", "", "-v", f"{d}:/r", "-v", f"{panel.parent}:/p", "genosuv:0.1.0", "bash", "-c",
           f"minimap2 -ax sr -t 4 /p/{panel.name} /r/{r1.name} /r/{r2.name} 2>/dev/null | samtools view -c -F 0x904 -f 64 -"]
    out = subprocess.run(cmd, capture_output=True, text=True).stdout.strip()
    return int(out) if out.isdigit() else 0


def add_negative_control(spec: str, reads: Path, pairs: int) -> str:
    """Put a negative control's reads into `reads` and return the sample id it will carry through the pipeline.
    `spec` is a directory of paired FASTQ files (copied; the id is the first file's name before _R1/_1) or an ENA run accession."""
    import shutil
    d = Path(spec)
    if d.is_dir():
        fq = sorted(f for f in d.iterdir() if re.search(r"\.f(ast)?q(\.gz)?$", f.name))
        if not fq:
            raise SystemExit(f"--negative-control: no FASTQ files in {d}")
        for f in fq:
            shutil.copy2(f, reads / f.name)
        return re.split(r"[_.](?:R?[12])(?:[_.]|$)", fq[0].name)[0]
    if not re.fullmatch(r"[SED]RR\d+", spec):
        raise SystemExit(f"--negative-control: {spec!r} is neither a directory nor a run accession (SRR/ERR/DRR...)")
    urls = ena_fastq_urls(spec)
    r1 = next((u for u in urls if u.endswith("_1.fastq.gz")), None)
    r2 = next((u for u in urls if u.endswith("_2.fastq.gz")), None)
    if not (r1 and r2):
        raise SystemExit(f"--negative-control: ENA lists no paired FASTQ for {spec}")
    head_fastq(r1, reads / f"{spec}_R1.fastq.gz", pairs)
    head_fastq(r2, reads / f"{spec}_R2.fastq.gz", pairs)
    return spec


def _tool_labels(res: Path, pid: str) -> tuple:
    """(tool name, {sample: lineage}) from the pathogen's lineage tool output (06_pangolin, 06_clasv), or ('', {}) when no tool ran."""
    out = {}
    p = res / "06_pangolin" / "pangolin_calls.tsv"
    if p.exists():
        for x in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
            lab = (x.get("clade") or x.get("lineage") or "").strip()
            if lab and lab.lower() not in ("none", "unassigned"):
                out[(x.get("genome") or x.get("taxon") or x.get("seqName") or "").split("|")[0]] = lab
        if out:
            return "pangolin", out
    for p in (res / "06_clasv").glob("**/all_LASV_lin_pred.csv"):
        for x in csv.DictReader(open(p, encoding="utf-8")):
            ident = (x.get("id") or x.get("sequence") or next(iter(x.values()), "")).split("|")
            lab = (x.get("verdict") or "").strip()
            if lab and lab.lower() not in ("none", "unassigned", "unknown"):
                out[ident[0]] = lab
        if out:
            return "clasv", out
    return "", {}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pathogen")
    ap.add_argument("--runs", type=int, default=2)
    ap.add_argument("--candidates", type=int, default=24, help="how many runs to probe before giving up")
    ap.add_argument("--max-pairs", type=int, default=300000)
    ap.add_argument("--workdir", default=str(ROOT.parent / "genosuv_validation"))
    ap.add_argument("--variant", default="")
    ap.add_argument("--skip-run", action="store_true", help="only find and download the data")
    ap.add_argument("--negative-control", default="", help="a run accession (fetched from ENA) or a directory of FASTQ files, processed like a sample")
    ap.add_argument("--control-id", action="append", default=[], help="sample id of a no-template control already among the reads (repeatable)")
    ap.add_argument("--control-external", default="", metavar="ORIGIN", help="the control comes from another lab/project (name it, e.g. 'PRJNA636446'); recorded as external")
    ap.add_argument("--record", action="store_true", help="write the result into genosuv/data/validation_records.json (replaces that pathogen's record)")
    a = ap.parse_args()
    global CANDIDATES
    CANDIDATES = a.candidates
    prof = pathogens.load(a.pathogen)
    work = Path(a.workdir) / prof.id
    (work / "reads").mkdir(parents=True, exist_ok=True)
    print(f"[{prof.id}] looking for public Illumina runs ...", flush=True)
    env_variant = ["--variant", a.variant or ("all" if (prof.variants and (prof.strategy != "single")) else "")]
    py = [sys.executable, "-m", "genosuv", "--pathogen", prof.id]
    if not prof["reference"].get("accessions") and not prof.variants:
        print(f"[{prof.id}] the profile has no reference of its own: nothing to validate against")
        return 2
    subprocess.run(py + ["fetch-panel", "--outdir", str(work / "panel")] + ([env_variant[0], env_variant[1]] if env_variant[1] else []), check=True, cwd=str(ROOT))
    panel = work / "panel" / "lasv_refs.fasta"
    cands = find_runs(prof, a.runs)
    if not cands:
        print(f"[{prof.id}] NO SUITABLE PUBLIC RUN FOUND")
        (work / "result.json").write_text(json.dumps({"pathogen": prof.id, "status": "no suitable public run found"}), encoding="utf-8")
        return 2
    glen = sum(x.get("expected_length") or 0 for x in prof.segments) or 10000
    samples, rejected = [], []
    probe = work / "probe"
    probe.mkdir(exist_ok=True)
    for c in cands:
        if len(samples) >= a.runs:
            break
        urls = ena_fastq_urls(c["run"])
        r1 = next((u for u in urls if u.endswith("_1.fastq.gz")), None)
        r2 = next((u for u in urls if u.endswith("_2.fastq.gz")), None)
        if not (r1 and r2):
            continue
        p1, p2 = probe / f"{c['run']}_R1.fastq.gz", probe / f"{c['run']}_R2.fastq.gz"
        try:
            n1, n2 = head_fastq(r1, p1, 20000), head_fastq(r2, p2, 20000)
        except OSError:
            continue
        rl = read_length(p1)
        if n1 != n2 or n1 < 2000 or rl < 50:
            rejected.append(f"{c['run']}: {'reads of ' + str(rl) + ' bases (an index read?)' if rl < 50 else 'too few pairs'}")
            continue
        m = mapped_pairs(p1, p2, panel)
        depth = m * (a.max_pairs / n1) * 2 * rl / glen                      # expected mean depth once max_pairs pairs are used
        if depth < 20:
            rejected.append(f"{c['run']}: only {m} of {n1} pairs map to the panel (about {depth:.0f}x expected)")
            continue
        n1 = head_fastq(r1, work / "reads" / f"{c['run']}_R1.fastq.gz", a.max_pairs)
        n2 = head_fastq(r2, work / "reads" / f"{c['run']}_R2.fastq.gz", a.max_pairs)
        c.update(pairs=n1, attrs=biosample_attrs(c["biosample"]), probe_mapped_fraction=round(m / n1, 4), read_length=rl)
        samples.append(c)
        print(f"[{prof.id}] {c['run']} ({c['strategy']}, {n1:,} pairs of {rl} bases, {100 * m / 20000:.1f}% map to the panel) {c['attrs']}", flush=True)
    for r in rejected[:6]:
        print(f"[{prof.id}] skipped {r}", flush=True)
    if not samples:
        print(f"[{prof.id}] NO CANDIDATE HAD ENOUGH OF THE ORGANISM ({len(rejected)} tried)")
        (work / "result.json").write_text(json.dumps({"pathogen": prof.id, "status": f"no public run with enough of the organism among {len(rejected)} tried", "rejected": rejected[:10]}), encoding="utf-8")
        return 2
    control_ids = list(a.control_id)
    if a.negative_control:
        control_ids.append(add_negative_control(a.negative_control, work / "reads", a.max_pairs))
        print(f"[{prof.id}] negative control {control_ids[-1]} added to the reads", flush=True)
    if a.skip_run:
        return 0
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
        tool_name, tool_labels = _tool_labels(res, prof.id)
        ncp = {}
        for f in (res / "06_nextclade").glob("nextclade_*.tsv"):
            if f.name != "nextclade_calls.tsv":
                for x in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
                    if x.get("Nextclade_pango"):
                        ncp[x["seqName"].split("|")[0]] = x["Nextclade_pango"]
        for s in samples + [{"run": c, "pairs": 0, "read_length": 0, "probe_mapped_fraction": None, "attrs": {}} for c in control_ids]:
            q = qc.get(s["run"], [])
            rows.append({"run": s["run"], "pairs": s["pairs"], "read_length": s["read_length"], "probe_mapped": s["probe_mapped_fraction"], "submitter_says": s["attrs"],
                         "qc": [f"{x['segment']}:{x['status']}:{float(x['completeness']):.3f}" for x in q],
                         "screen": sorted({x["ref_group"] for x in lin.get(s["run"], []) if x["ref_group"]}), "nextclade": nc.get(s["run"]),
                         **({"nextclade_pango": ncp[s["run"]]} if s["run"] in ncp else {}),
                         **({"tool": tool_name, "tool_label": tool_labels[s["run"]]} if tool_labels.get(s["run"]) else {})})
    except FileNotFoundError as e:
        rows.append({"error": f"the pipeline did not finish: {e}"})
    ctl_rows = [r for r in rows if r.get("run") in control_ids]
    rows = [r for r in rows if r.get("run") not in control_ids]
    (work / "result.json").write_text(json.dumps({"pathogen": prof.id, "samples": rows, "controls": ctl_rows}, indent=1), encoding="utf-8")
    print(json.dumps({"pathogen": prof.id, "samples": rows, "controls": ctl_rows}, indent=1))
    if a.record:
        from genosuv import validation
        lp = validation.lineage_pairs(rows, bool(prof.get("lineage", {}).get("pattern")))
        ncr = validation.negative_control_result(ctl_rows, prof.partial_frac, ", ".join(control_ids), external=a.control_external,
                                                 origin=a.control_external) if control_ids else None
        note = lp["note"] + ("" if ncr else "; no negative control was run")
        rec = validation.record_from_run(prof.id, rows, f"tools/validate_real.py, {time.strftime('%Y-%m-%d')}, runs {', '.join(r_['run'] for r_ in rows if 'run' in r_)}",
                                         negative_control=ncr, pass_frac=prof.pass_frac, lineage_pairs=lp["pairs"], note=note, lineage_info=lp)
        print(f"[{prof.id}] recorded in {validation.merge_record(prof.id, rec)}: tier {validation.status_for(prof.id)['tier']} ({note})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
