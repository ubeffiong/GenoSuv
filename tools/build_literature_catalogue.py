"""Build draft catalogue rows from open-access papers, each row backed by a sentence read in the paper.

    python tools/build_literature_catalogue.py hbv

Text comes from NCBI's efetch (db=pmc), so it can be re-fetched and diffed. A row is written only when (a) its quote is found
VERBATIM in the paper's text and (b) the quote contains the substitution (reference residue + position, then the new residue, with
slash lists such as 'T184A/C/F' read as separate substitutions). Anything else stops the build with the row named. Every row is `draft`.
"""
from __future__ import annotations

import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&rettype=xml&id="

PAPERS = {
    "PMC2820545": dict(cite="Walsh AW, Langley DR, Colonno RJ, et al. Mechanistic characterization and molecular modeling of hepatitis B virus polymerase "
                            "resistance to entecavir. PLoS ONE 2010. PMID 20169198, doi:10.1371/journal.pone.0009195",
                       licence="CC BY 4.0 (article text)"),
    "PMC6128232": dict(cite="Rose RE, Hernandez D, Falk P, et al. Discovery of the novel entecavir-resistant hepatitis B virus reverse transcriptase A181C "
                            "substitution from an integrated genotypic analysis. Hepatology Communications 2018. PMID 30202825, doi:10.1002/hep4.1231",
                       licence="CC BY-NC 4.0 (article text; non-commercial)"),
}

# pathogen -> list of (pmcid, quote, target, numbering, [(wt, pos, alts, drug, effect, tier)])
SPECS = {
    "hbv": [
        ("PMC2820545",
         "Several different ETVr substitutions have been observed in ETV-treated patients, including T184A/C/F/G/I/L/M/S, S202C/G/I, and M250 I/L/V.",
         "RT", "HBV reverse-transcriptase (rt) numbering as used in the paper",
         [("T", 184, "ACFGILMS", "entecavir", "observed in entecavir-treated patients as an entecavir-resistance substitution", "clinical"),
          ("S", 202, "CGI", "entecavir", "observed in entecavir-treated patients as an entecavir-resistance substitution", "clinical"),
          ("M", 250, "ILV", "entecavir", "observed in entecavir-treated patients as an entecavir-resistance substitution", "clinical")]),
        ("PMC2820545",
         "In contrast, resistance to adefovir leading to virologic breakthrough can arise from either A181 V or T substitutions [28], or N236T [29].",
         "RT", "HBV reverse-transcriptase (rt) numbering as used in the paper",
         [("A", 181, "VT", "adefovir", "named in the paper as arising with adefovir virologic breakthrough", "catalogue_listed"),
          ("N", 236, "T", "adefovir", "named in the paper as arising with adefovir virologic breakthrough", "catalogue_listed")]),
        ("PMC6128232",
         "ETVr results from substitutions in the HBV RT at positions rtT184, rtS202, or rtM250 in combination with LVD‐resistant (LVDr) substitutions rtM204I/V±rtL180M.",
         "RT", "HBV reverse-transcriptase (rt) numbering as used in the paper",
         [("M", 204, "IV", "lamivudine", "named in the paper as a lamivudine-resistance substitution (the background for entecavir resistance)", "catalogue_listed"),
          ("L", 180, "M", "lamivudine", "named in the paper as a lamivudine-resistance substitution (usually with M204V/I)", "catalogue_listed")]),
        ("PMC6128232",
         "Phenotypic analysis of a recombinant clone harboring HBV substitutions rtL180M+rtA181C+rtM204V revealed a notable reduction in susceptibility to ETV (122‐fold greater than WT; Table 4).",
         "RT", "HBV reverse-transcriptase (rt) numbering as used in the paper",
         [("A", 181, "C", "entecavir", "reduced susceptibility in a clone that also carried L180M and M204V (122-fold over wild type in the paper's assay); only with those substitutions", "in_vitro_phenotype")]),
        ("PMC6128232",
         "Cross‐resistance by HBV rtA181C was observed to LVD and LdT but not to ADV or TDF.",
         "RT", "HBV reverse-transcriptase (rt) numbering as used in the paper",
         [("A", 181, "C", "lamivudine", "cross-resistance reported in the paper", "in_vitro_phenotype"),
          ("A", 181, "C", "telbivudine", "cross-resistance reported in the paper", "in_vitro_phenotype")]),
    ],
}


def article_text(pmcid: str) -> str:
    cache = ROOT / ".cache" / f"{pmcid}.xml"
    if cache.is_file():
        raw = cache.read_bytes()
    else:
        raw = urllib.request.urlopen(EFETCH + pmcid[3:], timeout=60).read()
        cache.parent.mkdir(exist_ok=True)
        cache.write_bytes(raw)
    body = ET.fromstring(raw).find(".//body")
    return " ".join(re.sub(r"\s+", " ", "".join(p.itertext())).strip() for p in body.iter("p"))


def holds(quote: str, wt: str, pos: int, alt: str) -> bool:
    """The quote names this substitution: 'T184A' or 'rtT184S'; a slash list after the position ('T184A/C/F', 'M250 I/L/V'); or 'A181 V or T'."""
    if f"{wt}{pos}{alt}" in quote:
        return True
    for m in re.finditer(rf"{wt}{pos}\s?([A-Z](?:/[A-Z])+)", quote):
        if alt in m.group(1).split("/"):
            return True
    for m in re.finditer(rf"{wt}{pos}\s([A-Z]) or ([A-Z])", quote):
        if alt in m.groups():
            return True
    return False


def build(pathogen: str):
    rows, quotes = [], []
    today = date.today().isoformat()
    for pmcid, quote, target, numbering, subs in SPECS[pathogen]:
        text = article_text(pmcid)
        if quote not in text:
            raise SystemExit(f"quote not found verbatim in {pmcid}: {quote[:80]}")
        p = PAPERS[pmcid]
        for wt, pos, alts, drug, effect, tier in subs:
            for alt in alts:
                if not holds(quote, wt, pos, alt):
                    raise SystemExit(f"{wt}{pos}{alt} is not in its quote: {quote[:80]}")
                mid = f"{target}:{wt}{pos}{alt}@{drug}"
                rows.append(dict(marker_id=mid, target_id=target, position=pos, wildtype=wt, alt=alt, drug=drug, effect=effect, evidence=tier,
                                 source=f"{p['cite']}; numbering: {numbering}; https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/",
                                 licence=p["licence"], status="draft", fetched=today))
                quotes.append(dict(marker_id=mid, pmcid=pmcid, quote=quote))
    return rows, quotes


def write(pathogen: str):
    rows, quotes = build(pathogen)
    d = ROOT / "genosuv" / "data" / "amr" / pathogen
    d.mkdir(parents=True, exist_ok=True)
    cols = ["marker_id", "target_id", "position", "wildtype", "alt", "drug", "effect", "evidence", "source", "licence", "status", "fetched"]
    (d / "markers.tsv").write_text("\n".join(["\t".join(cols)] + ["\t".join(str(r[c]) for c in cols) for r in rows]) + "\n", encoding="utf-8")
    (d / "evidence_quotes.tsv").write_text("\n".join(["marker_id\tpmcid\tquote"] + [f"{q['marker_id']}\t{q['pmcid']}\t{q['quote']}" for q in quotes]) + "\n", encoding="utf-8")
    print(f"{pathogen}: {len(rows)} draft rows from {len({q['pmcid'] for q in quotes})} papers")


if __name__ == "__main__":
    write(sys.argv[1] if len(sys.argv) > 1 else "hbv")
