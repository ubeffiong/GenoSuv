"""Fetch a chosen isolate by accession: a GenBank genome (MZ123456) or sequencing reads (SRR/ERR/DRR run, or a study/experiment that lists runs).

    genosuv fetch MZ123456.1 OK123456.1            -> <outdir>/genomes/<id>.fasta + <outdir>/metadata.tsv   (use as --fasta_dir / --metadata)
    genosuv fetch SRR1234567 --max-pairs 200000    -> <outdir>/reads/<id>_R1/_R2.fastq.gz + metadata.tsv    (use as --fastq_dir)

Genomes come from NCBI Nucleotide, reads from ENA's mirror of the same runs (plain HTTP, no tool to install). What the submitter recorded
(date, place, host, strain, organism) is written to metadata.tsv; `fetch.json` records where everything came from and when.
The NCBI key (genosuv.ncbi) is used when one is set. Nothing patient-level is fetched: these are public records.
"""
from __future__ import annotations

import csv
import gzip
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from . import inputs, ncbi

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENA = "https://www.ebi.ac.uk/ena/portal/api/"

RX_RUN = re.compile(r"^[SED]RR\d{5,}$", re.I)
RX_READ_GROUP = re.compile(r"^([SED]RX|[SED]RP|PRJ[NED][A-Z]\d+|[SED]RS|SAM[NED]A?\d+)\d*$", re.I)
RX_NUC = re.compile(r"^(?:[A-Z]{1,2}_?\d{5,8}|[A-Z]{4,6}\d{8,12}|N[CGSTWZM]_\d{6,9})(?:\.\d+)?$", re.I)
META_COLS = ["sample_id", "collection_date", "country", "state", "host", "strain", "organism", "accession", "source"]


class FetchError(ValueError):
    pass


def classify(acc: str) -> str:
    """'run' (sequencing run), 'group' (study/experiment/biosample listing runs), or 'genome' (GenBank nucleotide record)."""
    a = (acc or "").strip()
    if RX_RUN.match(a):
        return "run"
    if RX_READ_GROUP.match(a):
        return "group"
    if RX_NUC.match(a):
        return "genome"
    raise FetchError(f"'{acc}' is not an accession GenoSuv can fetch: use a GenBank nucleotide accession (MZ123456.1) or a sequencing run (SRR1234567, ERR..., DRR...)")


def _get(url: str, timeout: int = 120, retries: int = 3) -> str:
    last = None
    for i in range(retries):
        try:
            with urllib.request.urlopen(urllib.request.Request(ncbi.sign(url), headers={"User-Agent": "genosuv"}), timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                raise FetchError(f"not found at the archive ({e.code}): {url.split('?')[0].rsplit('/', 1)[-1]}") from e
            last = e
        except (urllib.error.URLError, OSError) as e:
            last = e
        time.sleep(2 * (i + 1))
    raise FetchError(f"the archive could not be reached ({type(last).__name__}); try again, or download the file yourself")


def _slug(s: str) -> str:
    return inputs.sanitise_id(s.replace(".", "_"))


# ---------------------------------------------------------------- genomes
def _subname(rec: dict) -> dict:
    return dict(zip(str(rec.get("subtype", "")).split("|"), str(rec.get("subname", "")).split("|")))


def genome_record(acc: str, get=_get) -> dict:
    """{'fasta', 'meta'} for one GenBank nucleotide accession. Raises FetchError for an unknown accession or an empty sequence."""
    j = json.loads(get(EUTILS + "esummary.fcgi?db=nuccore&retmode=json&id=" + urllib.parse.quote(acc)))
    res = j.get("result", {})
    uids = res.get("uids") or []
    if not uids:
        raise FetchError(f"{acc}: no such record at NCBI Nucleotide")
    r = res[uids[0]]
    sub = _subname(r)
    fa = get(EUTILS + "efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=" + urllib.parse.quote(r.get("accessionversion") or acc))
    seq = "".join(x.strip() for x in fa.splitlines() if x and not x.startswith(">")).upper()
    if not seq:
        raise FetchError(f"{acc}: NCBI returned no sequence")
    country, _, place = (sub.get("country") or sub.get("geo_loc_name") or "").partition(":")
    ver = r.get("accessionversion") or acc
    return {"seq": seq, "meta": {"sample_id": _slug(ver), "collection_date": sub.get("collection_date", ""), "country": country.strip(),
                                 "state": place.split(",")[0].strip(), "host": sub.get("host", ""), "strain": sub.get("strain") or sub.get("isolate") or "",
                                 "organism": r.get("organism", ""), "accession": ver, "source": "NCBI Nucleotide", "taxid": str(r.get("taxid", "")), "length": len(seq)}}


# ---------------------------------------------------------------- reads
def run_files(run: str, get=_get) -> dict:
    """{'run', 'layout', 'urls': [...], 'sample', 'biosample', 'read_count'} for one sequencing run, from ENA."""
    q = {"result": "read_run", "query": f'run_accession="{run}"', "fields": "run_accession,fastq_ftp,library_layout,sample_accession,read_count,instrument_platform", "format": "json"}
    d = json.loads(get(ENA + "search?" + urllib.parse.urlencode(q)) or "[]")
    if not d:
        raise FetchError(f"{run}: no such run at ENA (a run that is not public yet cannot be fetched)")
    r = d[0]
    urls = [u for u in str(r.get("fastq_ftp", "")).split(";") if u]
    if not urls:
        raise FetchError(f"{run}: the archive has no FASTQ files for this run (it may be long-read, restricted, or still processing)")
    if str(r.get("instrument_platform", "")).upper() in ("OXFORD_NANOPORE", "PACBIO_SMRT"):
        raise FetchError(f"{run}: this is a long-read run; GenoSuv's read pipeline is built for Illumina short reads")
    return {"run": run, "layout": r.get("library_layout", ""), "urls": urls, "biosample": r.get("sample_accession", ""), "read_count": int(r.get("read_count") or 0)}


def runs_in(group: str, get=_get) -> list:
    q = {"accession": group, "result": "read_run", "fields": "run_accession,instrument_platform,library_strategy", "format": "json"}
    d = json.loads(get(ENA + "filereport?" + urllib.parse.urlencode(q)) or "[]")
    runs = [x["run_accession"] for x in d if x.get("run_accession")]
    if not runs:
        raise FetchError(f"{group}: no public sequencing runs were found under this accession")
    return runs


def download_fastq(url: str, dest: Path, max_reads: int = 0, opener=urllib.request.urlopen) -> int:
    """Write a FASTQ from `url` as gzip; max_reads limits it to the first reads (both files of a pair take the same count, so they stay paired).
    Returns the number of reads written. Retries a dropped connection."""
    last = None
    for i in range(4):
        try:
            n = 0
            with opener("http://" + url if not url.startswith("http") else url, timeout=240) as r, gzip.GzipFile(fileobj=r) as g, gzip.open(dest, "wt") as out:
                while not max_reads or n < max_reads:
                    rec = [g.readline() for _ in range(4)]
                    if not rec[3]:
                        break
                    out.write("".join(x.decode("ascii", "replace") for x in rec))
                    n += 1
            return n
        except (OSError, EOFError) as e:
            last = e
            time.sleep(3 * (i + 1))
    raise FetchError(f"could not download {url.rsplit('/', 1)[-1]}: {last}")


def biosample(acc: str, get=_get) -> dict:
    """What the submitter recorded about the sample (host, place, date, strain), from NCBI BioSample; {} when unavailable."""
    if not acc:
        return {}
    try:
        root = ET.fromstring(get(EUTILS + "efetch.fcgi?db=biosample&retmode=xml&id=" + urllib.parse.quote(acc)))
    except (FetchError, ET.ParseError):
        return {}
    got = {}
    for a in root.iter("Attribute"):
        key = (a.get("harmonized_name") or a.get("attribute_name") or "").lower()
        if (a.text or "").strip():
            got[key] = a.text.strip()
    return got


# ---------------------------------------------------------------- the command
def fetch(accessions, outdir, max_pairs: int = 0, pathogen=None, get=_get, opener=urllib.request.urlopen) -> dict:
    """Fetch the accessions into outdir. All must be genomes or all reads (they feed different inputs). Returns the provenance dict."""
    accs = [a.strip() for a in accessions if a and a.strip()]
    if not accs:
        raise FetchError("give at least one accession")
    out = Path(outdir)
    kinds = {classify(a) for a in accs}
    reads = kinds & {"run", "group"}
    if reads and "genome" in kinds:
        raise FetchError("genomes and sequencing runs cannot be fetched together (they feed different inputs): run the command once for each")
    rows, items, warns = [], [], []
    seen = set()
    for sub, pat in (("genomes", "*.fasta"), ("reads", "*.fastq.gz")):     # fetching again into a folder replaces what was there: leftovers would be analysed too
        for old in (out / sub).glob(pat) if (out / sub).is_dir() else []:
            old.unlink()
    if not reads:
        (out / "genomes").mkdir(parents=True, exist_ok=True)
        for a in accs:
            rec = genome_record(a, get)
            m = rec["meta"]
            if m["sample_id"] in seen:
                continue
            seen.add(m["sample_id"])
            (out / "genomes" / f"{m['sample_id']}.fasta").write_text(f">{m['sample_id']}\n{rec['seq']}\n", encoding="utf-8", newline="\n")
            rows.append(m)
            items.append({"accession": m["accession"], "kind": "genome", "length": m["length"], "organism": m["organism"]})
            ncbi.pause()
        kind = "fasta"
    else:
        (out / "reads").mkdir(parents=True, exist_ok=True)
        runs = []
        for a in accs:
            runs += runs_in(a, get) if classify(a) == "group" else [a.upper()]
        for run in dict.fromkeys(runs):
            info = run_files(run, get)
            paired = [u for u in info["urls"] if re.search(r"_[12]\.fastq\.gz$", u)]
            if len(paired) >= 2:
                u1 = next(u for u in paired if u.endswith("_1.fastq.gz"))
                u2 = next(u for u in paired if u.endswith("_2.fastq.gz"))
                n1 = download_fastq(u1, out / "reads" / f"{run}_R1.fastq.gz", max_pairs, opener)
                n2 = download_fastq(u2, out / "reads" / f"{run}_R2.fastq.gz", max_pairs, opener)
                if n1 != n2:
                    raise FetchError(f"{run}: the two read files have different numbers of reads ({n1} and {n2}); the download was cut short, try again")
                layout = "paired"
            else:
                u = next((x for x in info["urls"] if x.endswith(".fastq.gz")), info["urls"][0])
                n1 = download_fastq(u, out / "reads" / f"{run}_R1.fastq.gz", max_pairs, opener)
                layout = "single-end"
            if n1 < 1:
                raise FetchError(f"{run}: no reads were downloaded")
            bs = biosample(info["biosample"], get)
            country, _, place = (bs.get("geo_loc_name") or "").partition(":")
            m = {"sample_id": _slug(run), "collection_date": bs.get("collection_date", ""), "country": country.strip(), "state": place.split(",")[0].strip(),
                 "host": bs.get("host", ""), "strain": bs.get("strain") or bs.get("isolate") or "", "organism": bs.get("organism", ""),
                 "accession": run, "source": "ENA / NCBI BioSample"}
            rows.append(m)
            items.append({"accession": run, "kind": "reads", "layout": layout, "reads_downloaded": n1, "reads_in_run": info["read_count"], "biosample": info["biosample"]})
            if max_pairs and info["read_count"] and n1 < info["read_count"]:
                warns.append(f"{run}: only the first {n1:,} of {info['read_count']:,} reads were downloaded (--max-pairs); coverage may be lower than the full run would give")
        kind = "fastq"
    with open(out / "metadata.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=META_COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    if pathogen is not None:
        want = str(pathogen.taxonomy.get("organism") or "").lower()
        for m in rows:
            org = (m.get("organism") or "").lower()
            if want and org and want.split()[0] not in org and org.split()[0] not in want:
                warns.append(f"{m['accession']}: the record says '{m['organism']}', which does not look like {pathogen.name}; check the pathogen you chose")
    prov = {"fetched": time.strftime("%Y-%m-%d"), "kind": kind, "items": items, "warnings": warns,
            "source": "NCBI Nucleotide / ENA / BioSample (public records)"}
    (out / "fetch.json").write_text(json.dumps(prov, indent=1), encoding="utf-8")
    return {"kind": kind, "n": len(rows), "dir": str(out), "input": str(out / ("genomes" if kind == "fasta" else "reads")), "metadata": str(out / "metadata.tsv"),
            "warnings": warns, "items": items}


# ---------------------------------------------------------------- look before fetching
def _pair_choices(read_count: int, bases_per_pair: float, genome_len: int) -> list:
    """Options for how many read pairs to keep: whole run, plus the counts that give about 100x, 500x and 2000x of the genome (those smaller than the run)."""
    out = []
    if bases_per_pair and genome_len:
        for depth in (100, 500, 2000):
            n = int(depth * genome_len / bases_per_pair / 1000 + 0.5) * 1000
            n = max(n, 5000)
            if not read_count or n < read_count * 0.9:
                out.append({"pairs": n, "depth": depth, "label": f"{n:,} pairs (about {depth}x of the genome)"})
    out.append({"pairs": 0, "depth": round(read_count * bases_per_pair / genome_len) if (read_count and bases_per_pair and genome_len) else None,
                "label": "the whole run" + (f" ({read_count:,} pairs" + (f", about {round(read_count * bases_per_pair / genome_len):,}x of the genome)" if bases_per_pair and genome_len else ")") if read_count else "")})
    return out


def preview(accession: str, pathogen=None, get=_get) -> dict:
    """What an accession is, before anything big is downloaded: kind, organism / layout / size, what the submitter recorded, and sensible choices
    for the fetch (read pairs to keep, and the place and time to look for context genomes). Raises FetchError for what cannot be fetched."""
    kind = classify(accession)
    gl = sum(int(x or 0) for x in (pathogen.expected_lengths().values() if pathogen is not None else [])) or 0
    if kind == "genome":
        j = json.loads(get(EUTILS + "esummary.fcgi?db=nuccore&retmode=json&id=" + urllib.parse.quote(accession)))
        res = j.get("result", {})
        if not res.get("uids"):
            raise FetchError(f"{accession}: no such record at NCBI Nucleotide")
        r = res[res["uids"][0]]
        sub = _subname(r)
        country, _, place = (sub.get("country") or sub.get("geo_loc_name") or "").partition(":")
        d = sub.get("collection_date", "")
        yr = d[:4] if re.match(r"^\d{4}", d) else ""
        out = {"kind": "genome", "accession": r.get("accessionversion") or accession, "organism": r.get("organism", ""), "length": int(r.get("slen", 0)),
               "date": d, "country": country.strip(), "place": place.strip(), "strain": sub.get("strain") or sub.get("isolate") or "", "host": sub.get("host", "")}
        out["suggest"] = {"countries": [country.strip()] if country.strip() else [], "since": str(int(yr) - 1) if yr else "", "until": str(int(yr) + 1) if yr else "",
                          "n": [20, 50, 100, 200], "note": "context genomes from the same country and the year before to the year after"}
        out["pathogen_ok"] = None
        if pathogen is not None:
            want = str(pathogen.taxonomy.get("organism") or "").lower()
            org = out["organism"].lower()
            out["pathogen_ok"] = (not want) or (not org) or want.split()[0] in org or org.split()[0] in want
        return out
    runs = runs_in(accession) if kind == "group" else [accession.upper()]
    q = {"result": "read_run", "query": f'run_accession="{runs[0]}"', "fields": "run_accession,library_layout,read_count,base_count,instrument_platform,library_strategy,sample_accession,scientific_name,fastq_bytes", "format": "json"}
    d = json.loads(get(ENA + "search?" + urllib.parse.urlencode(q)) or "[]")
    if not d:
        raise FetchError(f"{runs[0]}: no such run at ENA")
    r = d[0]
    rc, bc = int(r.get("read_count") or 0), int(r.get("base_count") or 0)
    paired = str(r.get("library_layout", "")).upper() == "PAIRED"
    # ENA counts a pair as one read of two mates: bases per pair is the run's bases over its read count
    bpp = (bc / rc) if rc and bc else 0
    if str(r.get("instrument_platform", "")).upper() in ("OXFORD_NANOPORE", "PACBIO_SMRT"):
        raise FetchError(f"{runs[0]}: this is a long-read run; GenoSuv's read pipeline is built for Illumina short reads")
    bs = biosample(r.get("sample_accession", ""), get)
    country, _, place = (bs.get("geo_loc_name") or "").partition(":")
    d0 = bs.get("collection_date", "")
    yr = d0[:4] if re.match(r"^\d{4}", d0) else ""
    out = {"kind": "reads", "accession": runs[0], "runs": runs[:20], "n_runs": len(runs), "layout": "paired" if paired else "single-end", "platform": r.get("instrument_platform", ""),
           "strategy": r.get("library_strategy", ""), "organism": bs.get("organism") or r.get("scientific_name", ""), "read_count": rc, "bases": bc,
           "date": d0, "country": country.strip(), "place": place.strip(), "host": bs.get("host", ""), "genome_length": gl,
           "pair_choices": _pair_choices(rc, bpp, gl)}
    out["suggest"] = {"countries": [country.strip()] if country.strip() else [], "since": str(int(yr) - 1) if yr else "", "until": str(int(yr) + 1) if yr else "", "n": [20, 50, 100, 200]}
    return out


# ---------------------------------------------------------------- find an isolate when you do not know its accession
def search(pathogen, kind: str = "genome", country: str = "", since: str = "", until: str = "", limit: int = 15, get=_get) -> dict:
    """Public isolates of the chosen pathogen to pick from: {'rows': [{accession, kind, organism, date, country, place, strain, size, detail}], 'note'}.
    kind 'genome' searches GenBank nucleotide records (whole genomes of the right length); 'reads' searches ENA for paired Illumina runs with enough reads.
    Nothing is downloaded: the person picks a row and the usual fetch does the rest."""
    from . import context
    if kind not in ("genome", "reads"):
        raise FetchError("choose genomes or sequencing reads")
    limit = max(1, min(int(limit or 15), 50))
    country = re.sub(r"[^A-Za-z .'-]", "", str(country or "")).strip()
    for y in (since, until):
        if y and not re.fullmatch(r"\d{4}", str(y)):
            raise FetchError("years have four digits, for example 2021")
    tax = pathogen.taxonomy.get("taxid")
    if not tax:
        raise FetchError(f"{pathogen.name}: the profile has no NCBI taxon to search with; type an accession instead")
    rows = []
    if kind == "genome":
        seg = pathogen.primary
        term = context.build_term(pathogen, seg, [country] if country else None, since or None, until or None, complete=True)
        j = json.loads(get(EUTILS + "esearch.fcgi?db=nuccore&retmode=json&sort=pub+date&retmax=%d&term=%s" % (limit * 3, urllib.parse.quote(term))))
        ids = j["esearchresult"]["idlist"]
        total = int(j["esearchresult"].get("count", 0))
        if ids:
            res = json.loads(get(EUTILS + "esummary.fcgi?db=nuccore&retmode=json&id=" + ",".join(ids[:limit * 3])))["result"]
            for uid in res.get("uids", []):
                r = res[uid]
                sub = _subname(r)
                c, _, place = (sub.get("country") or sub.get("geo_loc_name") or "").partition(":")
                rows.append({"accession": r.get("accessionversion", ""), "kind": "genome", "organism": r.get("organism", ""), "date": sub.get("collection_date", ""),
                             "country": c.strip(), "place": place.strip(), "strain": sub.get("strain") or sub.get("isolate") or "", "size": int(r.get("slen", 0)),
                             "detail": f"{int(r.get('slen', 0)):,} bases"})
        rows.sort(key=lambda x: (not x["date"], x["date"]), reverse=False)
        rows = sorted(rows, key=lambda x: x["date"], reverse=True)[:limit]
        return {"rows": rows, "total": total, "note": f"{total:,} public genome record{'s' if total != 1 else ''} match; the newest {len(rows)} are shown" if total else "no public genome matches: widen the country or the years"}
    gl = sum(int(x or 0) for x in pathogen.expected_lengths().values()) or 10000
    q = [f"tax_tree({int(tax)})", 'instrument_platform="ILLUMINA"', 'library_layout="PAIRED"', "read_count>=20000"]
    if country:
        q.append(f'country="{country}*"')
    params = {"result": "read_run", "query": " AND ".join(q), "format": "json", "limit": str(limit * 4),
              "fields": "run_accession,sample_accession,scientific_name,collection_date,country,read_count,base_count,library_strategy"}
    data = json.loads(get(ENA + "search?" + urllib.parse.urlencode(params)) or "[]")
    for d in data:
        cd = str(d.get("collection_date", ""))
        yr = cd[:4] if re.match(r"^\d{4}", cd) else ""
        if (since and (not yr or yr < since)) or (until and (not yr or yr > until)):
            continue
        rc, bc = int(d.get("read_count") or 0), int(d.get("base_count") or 0)
        depth = round(bc / gl) if bc else 0
        c, _, place = str(d.get("country", "")).partition(":")
        rows.append({"accession": d.get("run_accession", ""), "kind": "reads", "organism": d.get("scientific_name", ""), "date": cd, "country": c.strip(), "place": place.strip(),
                     "strain": "", "size": rc, "detail": f"{rc:,} read pairs, about {depth:,}x of the genome" + (f", {d['library_strategy'].lower()}" if d.get("library_strategy") else "")})
    rows = sorted(rows, key=lambda x: (x["date"] == "", x["date"]), reverse=True)[:limit]
    return {"rows": rows, "total": len(rows), "note": (f"{len(rows)} public paired Illumina run{'s' if len(rows) != 1 else ''} found" if rows
                                                    else "no public sequencing runs match: widen the country or the years")}
