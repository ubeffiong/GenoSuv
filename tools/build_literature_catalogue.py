"""Build draft catalogue rows from open-access papers, each row backed by a sentence read in the paper.

    python tools/build_literature_catalogue.py hbv

Text comes from NCBI's efetch (db=pmc), so it can be re-fetched and diffed (a copy is cached in .cache/). Citation and licence are read
from each article's own metadata. A row is written only when (a) its quote is found VERBATIM in the paper's text and (b) the quote
contains the substitution (reference residue + position, then the new residue, with slash lists such as 'T184A/C/F' read as separate
substitutions). Anything else stops the build with the row named. Every row is `draft`.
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
NUM = "HBV reverse-transcriptase (rt) numbering as used in the paper"
LICENCES = {"by/4.0": "CC BY 4.0", "by/3.0": "CC BY 3.0", "by-nc/4.0": "CC BY-NC 4.0 (non-commercial)",
            "by-nc/3.0": "CC BY-NC 3.0 (non-commercial)", "by-nc-nd/4.0": "CC BY-NC-ND 4.0 (non-commercial)"}
TIER_ORDER = ["clinical", "in_vitro_phenotype", "in_vitro_selection", "catalogue_listed", "structural_inference", "predicted"]
E, C, V = "entecavir", "clinical", "in_vitro_phenotype"
ENT = "observed in entecavir-treated patients as an entecavir-resistance substitution"

# pathogen -> [(pmcid, quote, target, numbering, [(reference residue, position, new residues, drug, effect, evidence tier)])]
SPECS = {
    "hbv": [
        ("PMC2820545",
         "Several different ETVr substitutions have been observed in ETV-treated patients, including T184A/C/F/G/I/L/M/S, S202C/G/I, and M250 I/L/V.",
         "RT", NUM, [("T", 184, "ACFGILMS", E, ENT, C), ("S", 202, "CGI", E, ENT, C), ("M", 250, "ILV", E, ENT, C)]),
        ("PMC2820545",
         "In contrast, resistance to adefovir leading to virologic breakthrough can arise from either A181 V or T substitutions [28], or N236T [29].",
         "RT", NUM, [("A", 181, "VT", "adefovir", "named in the paper as arising with adefovir virologic breakthrough", "catalogue_listed"),
                     ("N", 236, "T", "adefovir", "named in the paper as arising with adefovir virologic breakthrough", "catalogue_listed")]),
        ("PMC6257723",
         "The lamivudine mutations, rtM204I/V with or without rtL180M, along with other mutations are frequently detected in patients who exhibit entecavir resistance [59].",
         "RT", NUM, [("L", 180, "M", "lamivudine", "named in the review as a lamivudine mutation (with or without M204I/V), frequently detected in entecavir-resistant patients", "catalogue_listed")]),
        ("PMC6128232",
         "Phenotypic analysis of a recombinant clone harboring HBV substitutions rtL180M+rtA181C+rtM204V revealed a notable reduction in susceptibility to ETV (122‐fold greater than WT; Table 4).",
         "RT", NUM, [("A", 181, "C", E, "reduced susceptibility in a clone that also carried L180M and M204V (122-fold over wild type in the paper's assay); only with those substitutions", V)]),
        ("PMC6128232",
         "Cross‐resistance by HBV rtA181C was observed to LVD and LdT but not to ADV or TDF.",
         "RT", NUM, [("A", 181, "C", "lamivudine", "cross-resistance reported in the paper", V), ("A", 181, "C", "telbivudine", "cross-resistance reported in the paper", V)]),
        ("PMC6257723",
         "The rtM204I and rtM204V mutations, resulting in YIDD and YVDD, respectively, have been identified as primary resistance elements to lamivudine treatment [46].",
         "RT", NUM, [("M", 204, "IV", "lamivudine", "identified in the review as a primary resistance element to lamivudine treatment", C)]),
        ("PMC6257723",
         "Genotypic analysis has revealed that adefovir resistance is conferred by the substitution of threonine for asparagine at codon 236 (rtN236T) in the D domain, and alanine for threonone or valine at codon 181 (rtA181T/V) in the B domain of HBV polymerase RT [54].",
         "RT", NUM, [("N", 236, "T", "adefovir", "genotypic analysis in the review: adefovir resistance conferred by this substitution", C),
                     ("A", 181, "TV", "adefovir", "genotypic analysis in the review: adefovir resistance conferred by this substitution", C)]),
        ("PMC6257723",
         "The rtM204I substitution confers the primary resistance to telbivudine treatment and was frequently found with substitutions rtL80I/V and rtL180M.",
         "RT", NUM, [("M", 204, "I", "telbivudine", "the review: the primary resistance substitution to telbivudine", C),
                     ("L", 80, "IV", "telbivudine", "the review: frequently found together with M204I in telbivudine failure (a companion, not a standalone call)", "catalogue_listed"),
                     ("L", 180, "M", "telbivudine", "the review: frequently found together with M204I in telbivudine failure (a companion, not a standalone call)", "catalogue_listed")]),
        ("PMC6257723",
         "In vitro drug susceptibility assays showed that rtM204I, rtL180M + rtM204V, rtI169T/rtM250V and rtT184G/rtS202I mutations exerted strong resistance to telbivudine treatment [61].",
         "RT", NUM, [("I", 169, "T", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with M250V", V),
                     ("M", 250, "V", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with I169T", V),
                     ("T", 184, "G", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with S202I", V),
                     ("S", 202, "I", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with T184G", V),
                     ("M", 204, "V", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with L180M", V)]),
        ("PMC6257723",
         "In vitro drug susceptibility assays showed that the rtN236T mutation does not affect sensitivity to lamivudine, telbivudine and entecavir; however, rtA181T mutation decreased susceptibility to lamivudine (<10-fold), adefovir (2- to 8-fold) and tenofovir (2- to 3-fold) [55,56].",
         "RT", NUM, [("A", 181, "T", "lamivudine", "in-vitro assays in the review: decreased susceptibility (under 10-fold)", V),
                     ("A", 181, "T", "tenofovir", "in-vitro assays in the review: decreased susceptibility (2- to 3-fold)", V)]),
        ("PMC6257723",
         "A recent in vitro drug susceptibility assay demonstrated that the rtA194T mutation is associated with partial tenofovir resistance (5- to7-fold increase), regardless of rtL180M + rtM204V mutation, and negatively impacts the replication competence of HBV constructs.",
         "RT", NUM, [("A", 194, "T", "tenofovir", "in-vitro assay in the review: partial resistance (5- to 7-fold increase)", V)]),
        ("PMC6257723",
         "In vitro phenotypic analysis showed that mutation rtM204I was predominantly associated with clevudine resistance, whereas rtL229V was a compensatory mutation for the impaired replication of the rtM204I mutant.",
         "RT", NUM, [("M", 204, "I", "clevudine", "in-vitro phenotypic analysis in the review: predominantly associated with clevudine resistance", V)]),
        ("PMC5342551",
         "It has been reported that rtA181T+ rtN236T, rtA194T, rtP177G and rtF249A may increase viral replication and reduce the susceptibility to tenofovir [7–9].",
         "RT", NUM, [("P", 177, "G", "tenofovir", "reported in the paper as possibly reducing tenofovir susceptibility (with A194T, F249A and A181T+N236T)", "catalogue_listed"),
                     ("F", 249, "A", "tenofovir", "reported in the paper as possibly reducing tenofovir susceptibility (with P177G, A194T and A181T+N236T)", "catalogue_listed"),
                     ("N", 236, "T", "tenofovir", "reported in the paper as possibly reducing tenofovir susceptibility, together with A181T", "catalogue_listed")]),
    ],
}


def raw_xml(pmcid: str) -> bytes:
    cache = ROOT / ".cache" / f"{pmcid}.xml"
    if cache.is_file():
        return cache.read_bytes()
    raw = urllib.request.urlopen(EFETCH + pmcid[3:], timeout=60).read()
    cache.parent.mkdir(exist_ok=True)
    cache.write_bytes(raw)
    return raw


def article_text(pmcid: str) -> str:
    body = ET.fromstring(raw_xml(pmcid)).find(".//body")
    return " ".join(re.sub(r"\s+", " ", "".join(p.itertext())).strip() for p in body.iter("p"))


def paper_meta(pmcid: str) -> dict:
    """Citation and licence read from the article's own metadata, never typed."""
    root = ET.fromstring(raw_xml(pmcid))
    ids = {e.get("pub-id-type"): e.text for e in root.iter("article-id")}
    names = [a.findtext("surname") or "" for a in root.iterfind('.//contrib[@contrib-type="author"]/name')]
    year = root.findtext(".//pub-date/year") or ""
    href = ""
    for lic in root.iter("license"):
        href = next((v for k, v in lic.attrib.items() if "href" in k), "") or "".join(lic.itertext())
        break
    m = re.search(r"creativecommons\.org/licenses/([a-z-]+/[0-9.]+)", href)
    licence = LICENCES.get(m.group(1), f"see {href.strip()[:60]}") if m else "licence not stated in the article metadata"
    title = re.sub(r"\s+", " ", "".join(root.find(".//article-title").itertext())).strip()
    who = (names[0] + " et al.") if len(names) > 1 else (names[0] if names else "Anonymous")
    cite = f"{who} {title}. {root.findtext('.//journal-title') or ''} {year}. PMID {ids.get('pmid', '?')}, doi:{ids.get('doi', '?')}"
    return {"cite": cite, "licence": licence + " (article text)"}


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
        if quote not in article_text(pmcid):
            raise SystemExit(f"quote not found verbatim in {pmcid}: {quote[:80]}")
        p = paper_meta(pmcid)
        for wt, pos, alts, drug, effect, tier in subs:
            for alt in alts:
                if not holds(quote, wt, pos, alt):
                    raise SystemExit(f"{wt}{pos}{alt} is not in its quote: {quote[:80]}")
                mid = f"{target}:{wt}{pos}{alt}@{drug}"
                quotes.append(dict(marker_id=mid, pmcid=pmcid, quote=quote))
                prior = next((r for r in rows if r["marker_id"] == mid), None)
                if prior:      # a second paper naming the same marker corroborates it; the stronger evidence tier (and its wording) is kept
                    if TIER_ORDER.index(tier) < TIER_ORDER.index(prior["evidence"]):
                        prior["evidence"], prior["effect"] = tier, effect
                    prior["source"] += f" | also: {p['cite']}; https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/"
                    if p["licence"] not in prior["licence"]:
                        prior["licence"] += f"; {p['licence']}"
                    continue
                rows.append(dict(marker_id=mid, target_id=target, position=pos, wildtype=wt, alt=alt, drug=drug, effect=effect, evidence=tier,
                                 source=f"{p['cite']}; numbering: {numbering}; https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/",
                                 licence=p["licence"], status="draft", fetched=today))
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
