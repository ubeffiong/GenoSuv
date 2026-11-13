"""Check a pathogen profile against the sources it quotes: NCBI (accessions, lengths, gene annotation) and the Nextclade index.

A profile carries numbers and names that were typed from memory once: a reference accession, a genome length, a Nextclade
dataset name. Any of them can be wrong or go stale. This module looks each one up and reports what does not match, and the
profile builder (`tools/build_pathogen_profiles.py`) uses it to FILL IN the verified values rather than trusting memory.

Network access is needed; nothing here runs during a pipeline run. Each call has a timeout and a small retry, and a failure is
reported as "could not check", never as "checked and fine".
"""
from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request

from . import ncbi

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
NEXTCLADE_INDEX = "https://data.clades.nextstrain.org/v3/index.json"
TOOL = "genosuv"


def _get(url: str, timeout: int = 60, retries: int = 3) -> bytes:
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(ncbi.sign(url), headers={"User-Agent": "genosuv-profile-check"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.5 * (i + 1))
    raise OSError(f"could not fetch {url.split('?')[0]}: {last}")


def esummary(accessions: list) -> dict:
    """{accession (without version): {'accession': 'NC_x.1', 'length': int, 'title': str}} from NCBI nuccore."""
    out: dict = {}
    for i in range(0, len(accessions), 40):
        chunk = accessions[i:i + 40]
        q = {"db": "nuccore", "id": ",".join(chunk), "retmode": "json", "tool": TOOL}
        d = json.loads(_get(EUTILS + "esummary.fcgi?" + urllib.parse.urlencode(q)))
        for uid in d.get("result", {}).get("uids", []):
            v = d["result"][uid]
            out[v["accessionversion"].split(".")[0]] = {"accession": v["accessionversion"], "length": int(v["slen"]), "title": v["title"],
                                                        "taxid": str(v.get("taxid", "")), "organism": v.get("organism", ""),
                                                        "created": str(v.get("createdate", ""))}
        ncbi.pause()                                # NCBI asks for no more than about three requests a second
    return out


def esearch(term: str, retmax: int = 80) -> list:
    q = {"db": "nuccore", "term": term, "retmax": str(retmax), "retmode": "json", "tool": TOOL}
    d = json.loads(_get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(q)))
    ncbi.pause()
    return d.get("esearchresult", {}).get("idlist", [])


def esummary_ids(uids: list) -> list:
    """Full esummary records for NCBI uids (not accessions)."""
    out = []
    for i in range(0, len(uids), 40):
        q = {"db": "nuccore", "id": ",".join(uids[i:i + 40]), "retmode": "json", "tool": TOOL}
        d = json.loads(_get(EUTILS + "esummary.fcgi?" + urllib.parse.urlencode(q)))
        out += [d["result"][u] for u in d["result"].get("uids", [])]
        ncbi.pause()
    return out


# which gene a record of an influenza segment holds, from its title (segment NUMBERS are not used: influenza A and B number them differently)
FLU_WORDS = (("PB2", r"\bPB2\b"), ("PB1", r"\bPB1\b"), ("PA", r"polymerase PA\b|\(PA\)"), ("HA", r"hemagglutinin|\(HA\)"),
             ("NP", r"nucleoprotein|nucleocapsid protein"), ("NA", r"neuraminidase|\(NA\)"), ("M", r"matrix protein"), ("NS", r"nonstructural|nuclear export"))


def resolve_flu_strain(strain: str, expected: dict, low: float = 0.85, high: float = 1.15) -> dict:
    """{segment: {'accession','length','title','created'}} for the eight segments of ONE named strain, or raise LookupError.

    Looks for GenBank records titled with the strain name, keeps those that hold a complete coding sequence of plausible length
    (`expected` gives each segment's typical length; GenBank records without the untranslated ends are a little shorter than RefSeq),
    excludes clones and partial records, and for each segment takes the most recently created record, so a set submitted together stays together."""
    import re
    uids = esearch(f'"{strain}"[Title] AND ("complete cds"[Title] OR "complete genome"[Title])')
    rows = esummary_ids(uids) if uids else []
    best: dict = {}
    for r in rows:
        title = r.get("title", "")
        if strain not in title or "clone" in title.lower() or "partial" in title.lower():
            continue
        seg = next((sid for sid, pat in FLU_WORDS if re.search(pat, title)), None)
        if seg is None or seg not in expected:
            continue
        n = int(r["slen"])
        if not (low * expected[seg] <= n <= high * expected[seg]):
            continue
        rec = {"accession": r["accessionversion"], "length": n, "title": title, "created": str(r.get("createdate", ""))}
        if seg not in best or rec["created"] > best[seg]["created"]:
            best[seg] = rec
    missing = [s for s in expected if s not in best]
    if missing:
        raise LookupError(f"{strain}: no complete record found for {', '.join(missing)}")
    return best


def efetch_genbank(accession: str) -> str:
    q = {"db": "nuccore", "id": accession, "rettype": "gb", "retmode": "text", "tool": TOOL}
    text = _get(EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(q), timeout=120).decode("utf-8", "replace")
    ncbi.pause()
    return text


def efetch_fasta(accession: str) -> str:
    """The sequence of one nucleotide record (upper case, no line breaks)."""
    q = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text", "tool": TOOL}
    text = _get(EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(q), timeout=120).decode("utf-8", "replace")
    ncbi.pause()
    return "".join(l.strip() for l in text.splitlines() if not l.startswith(">")).upper()


# ------------------------------------------------------------------ GenBank flat file: just the features we use
def parse_genbank(text: str) -> dict:
    """{'sequence_length', 'features': [{'key','location','qualifiers'}], 'origin': str} for ONE record."""
    m = re.search(r"^LOCUS\s+\S+\s+(\d+)\s+bp", text, re.M)
    length = int(m.group(1)) if m else 0
    feats, cur = [], None
    in_feat = False
    seq = []
    in_origin = False
    for line in text.splitlines():
        if line.startswith("FEATURES"):
            in_feat, in_origin = True, False
            continue
        if line.startswith("ORIGIN"):
            in_feat, in_origin = False, True
            continue
        if line.startswith("//"):
            break
        if in_origin:
            seq.append(re.sub(r"[^a-zA-Z]", "", line))
            continue
        if not in_feat:
            continue
        if line[5:6] != " " and line[:5] == "     ":            # a new feature key starts at column 6
            cur = {"key": line[5:21].strip(), "location": line[21:].strip(), "qualifiers": {}, "_q": None}
            feats.append(cur)
        elif line.startswith(" " * 21) and cur is not None:
            body = line[21:]
            if body.startswith("/"):
                name, _, val = body[1:].partition("=")
                cur["qualifiers"][name] = val
                cur["_q"] = name
            elif cur["_q"] is not None:
                cur["qualifiers"][cur["_q"]] += body.strip() if cur["_q"] == "translation" else " " + body.strip()
            else:                                                   # a location that continues on the next line
                cur["location"] += body.strip()
    for f in feats:
        for k, v in list(f["qualifiers"].items()):
            f["qualifiers"][k] = v.strip().strip('"')
        f.pop("_q", None)
    return {"sequence_length": length, "features": feats, "origin": "".join(seq).upper()}


_RANGE = re.compile(r"(\d+)\.\.(\d+)")


def location_span(loc: str) -> tuple:
    """(start, end, strand, joined) of a GenBank location such as `join(1..10,12..40)` or `complement(5..90)` (1-based)."""
    nums = [int(x) for pair in _RANGE.findall(loc) for x in pair]
    if not nums:
        raise ValueError(f"cannot read location {loc!r}")
    return min(nums), max(nums), ("-" if loc.startswith("complement") else "+"), ("join" in loc)


def annotate(record: dict, segment: str) -> list:
    """Compact gene annotation of one record: CDS and mature peptides, with coordinates in THIS record's numbering."""
    rows = []
    for f in record["features"]:
        if f["key"] not in ("CDS", "mat_peptide"):
            continue
        q = f["qualifiers"]
        try:
            s, e, strand, joined = location_span(f["location"])
        except ValueError:
            continue
        aa = len(q.get("translation", "")) or max(0, (e - s + 1) // 3 - (1 if f["key"] == "CDS" else 0))
        rows.append({"segment": segment, "key": f["key"], "gene": q.get("gene", ""), "product": q.get("product", ""), "protein_id": q.get("protein_id", ""),
                     "start": s, "end": e, "strand": strand, "joined": joined, "aa_length": aa})
    return rows


def protein_of(record: dict, spec: dict):
    """(protein sequence, description) of the ONE feature matching spec, or raise ValueError.

    spec: {'key': 'CDS'|'mat_peptide', 'gene': regex, 'product': regex} or {'select': 'longest_cds'}.
    A mature peptide is cut out of the translation of the CDS that contains it (single-interval CDS only)."""
    cds = [f for f in record["features"] if f["key"] == "CDS" and f["qualifiers"].get("translation")]
    if spec.get("select") == "longest_cds":
        if not cds:
            raise ValueError("no CDS with a translation")
        f = max(cds, key=lambda x: len(x["qualifiers"]["translation"]))
        return f["qualifiers"]["translation"], f["qualifiers"].get("product") or f["qualifiers"].get("gene", "")
    key = spec.get("key", "CDS")
    gx, px = spec.get("gene"), spec.get("product")
    hits = []
    for f in record["features"]:
        if f["key"] != key:
            continue
        q = f["qualifiers"]
        if gx and not re.search(gx, q.get("gene", ""), re.I):
            continue
        if px and not re.search(px, q.get("product", ""), re.I):
            continue
        hits.append(f)
    if len(hits) != 1:
        names = [(h["qualifiers"].get("gene"), h["qualifiers"].get("product")) for h in hits]
        raise ValueError(f"{len(hits)} features match {spec} {names[:4]}")
    f = hits[0]
    q = f["qualifiers"]
    if key == "CDS":
        if not q.get("translation"):
            raise ValueError("the CDS has no translation")
        return q["translation"], q.get("product") or q.get("gene", "")
    s, e, strand, joined = location_span(f["location"])
    for c in cds:
        cs, ce, cstrand, cjoined = location_span(c["location"])
        if cs <= s and e <= ce and not cjoined and cstrand == "+":
            tr = c["qualifiers"]["translation"]
            a = (s - cs) // 3
            b = a + (e - s + 1) // 3
            return tr[a:b], q.get("product", "")
    raise ValueError("no CDS contains the mature peptide")


# ------------------------------------------------------------------ Nextclade
def nextclade_datasets() -> set:
    """Dataset paths that are current (not deprecated or experimental) in the Nextclade index."""
    d = json.loads(_get(NEXTCLADE_INDEX, timeout=90))
    out = set()
    for coll in d.get("collections", []):
        for x in coll.get("datasets", []):
            if not x.get("deprecated") and not x.get("experimental"):
                out.add(x["path"])
    return out


# ------------------------------------------------------------------ checking a finished profile
def check_profile(profile: dict, summaries: dict | None = None, datasets: set | None = None) -> list:
    """Problems found when a profile's quoted values are compared with the sources. [] means everything matched.

    Each problem is (severity, text): 'error' when a value is wrong, 'warning' when it could not be checked."""
    problems = []
    ref = profile.get("reference", {})
    accs = []
    for seg, a in (ref.get("accessions") or {}).items():
        accs.append((seg, a))
    for v in ref.get("variants", []) or []:
        for seg, a in (v.get("accessions") or {}).items():
            accs.append((f"{v.get('id')}:{seg}", a))
    if accs:
        try:
            summaries = summaries if summaries is not None else esummary([a.split(".")[0] for _, a in accs])
        except OSError as e:
            problems.append(("warning", f"NCBI could not be reached, so accessions were not checked ({e})"))
            summaries = {}
        for seg, a in accs:
            got = summaries.get(a.split(".")[0]) if summaries else None
            if summaries and not got:
                problems.append(("error", f"{seg}: accession {a} was not found at NCBI"))
            elif got and got["accession"] != a:
                problems.append(("warning", f"{seg}: {a} is now version {got['accession']} at NCBI"))
        segs = {s["id"]: s for s in profile.get("segments", [])}
        for seg, a in (ref.get("accessions") or {}).items():
            got = summaries.get(a.split(".")[0]) if summaries else None
            sg = segs.get(seg) or {}
            ex, lo, hi = sg.get("expected_length"), sg.get("min_length"), sg.get("max_length")
            if got and ex and lo and hi and not (lo <= got["length"] <= hi):
                problems.append(("error", f"{seg}: {a} is {got['length']} bases, outside the profile's bounds {lo}-{hi}"))
            elif got and ex and got["length"] != ex:
                problems.append(("warning", f"{seg}: the profile's expected length {ex} differs from the {got['length']} bases of {a} (kept on purpose, within bounds)"))
    nc = (profile.get("nextclade") or {})
    names = list((nc.get("datasets") or {}).values()) + list((nc.get("region_datasets") or {}).values())
    for v in profile.get("reference", {}).get("variants", []) or []:
        names += list((v.get("nextclade") or {}).values())
    if names:
        try:
            datasets = datasets if datasets is not None else nextclade_datasets()
        except OSError as e:
            problems.append(("warning", f"The Nextclade index could not be reached, so dataset names were not checked ({e})"))
            datasets = None
        if datasets is not None:
            for n in names:
                if n not in datasets:
                    problems.append(("error", f"Nextclade dataset '{n}' is not in the current index"))
    return problems
