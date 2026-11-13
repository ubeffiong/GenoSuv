"""Build a lineage-annotated LASV reference panel from sequences + an annotation table.

Lineage labels MUST come from a curated source (published lineage designations / Nextclade LASV dataset
annotations); this module formats, filters and de-duplicates, it does not assign lineages."""
from __future__ import annotations

import csv
import urllib.parse
import urllib.request

from .seqio import read_fasta

LENGTH_BOUNDS = {"S": (2500, 3700), "L": (6000, 7600)}


def _acc(h: str) -> str:
    return h.split()[0].split("|")[0].split(".")[0]


def load_annotations(path) -> dict:
    """TSV: accession, lineage, [segment], [host], [country], [year]."""
    ann = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader((l for l in fh if l.strip() and not l.startswith("#")), delimiter="\t"):
            ann[_acc(r["accession"])] = {k: (v or "").strip() for k, v in r.items()}
    return ann


def build(seqs: dict, ann: dict, min_frac_complete=0.9, max_n_frac=0.05, dedupe=True):
    """Returns (panel_dict, report_rows)."""
    panel, report, seen = {}, [], set()
    for h, s in seqs.items():
        acc = _acc(h)
        a = ann.get(acc)
        if not a or not a.get("lineage"):
            report.append({"accession": acc, "status": "dropped", "reason": "no_lineage_annotation"})
            continue
        from . import pathogens
        prof = pathogens.active()
        seg = (a.get("segment") or prof.detect_segment(acc, s)).upper()
        lo, hi = (LENGTH_BOUNDS if prof.id == "lassa" else prof.length_bounds()).get(seg, (0, 10 ** 9))
        if not (lo <= len(s) <= hi):
            report.append({"accession": acc, "status": "dropped", "reason": f"length_{len(s)}_outside_{seg}_bounds"})
            continue
        if s.count("N") / len(s) > max_n_frac or sum(c in "ACGT" for c in s) / len(s) < min_frac_complete:
            report.append({"accession": acc, "status": "dropped", "reason": "too_many_ambiguous"})
            continue
        key = (a["lineage"], seg, s)
        if dedupe and key in seen:
            report.append({"accession": acc, "status": "dropped", "reason": "duplicate_sequence"})
            continue
        seen.add(key)
        panel[f"{acc}|{a['lineage']}|{seg}"] = s
        report.append({"accession": acc, "status": "kept", "reason": "", "lineage": a["lineage"], "segment": seg,
                       "country": a.get("country", ""), "host": a.get("host", ""), "year": a.get("year", "")})
    return panel, report


def fetch_genbank(accessions: list, email: str | None = None, batch: int = 100) -> dict:
    """Download nucleotide FASTA from NCBI E-utilities. Network call; not exercised by the test-suite.

    NCBI asks for contact details: pass your own `email`; nothing identifying is sent otherwise."""
    out: dict = {}
    for i in range(0, len(accessions), batch):
        q = {"db": "nuccore", "id": ",".join(accessions[i:i + batch]), "rettype": "fasta", "retmode": "text",
             "tool": "genosuv"}
        if email:
            q["email"] = email
        from . import ncbi
        url = ncbi.sign("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(q))
        with urllib.request.urlopen(url, timeout=120) as r:
            text = r.read().decode()
        name, buf = None, []
        for line in text.splitlines():
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
        if name:
            out[name] = "".join(buf).upper()
    return out
