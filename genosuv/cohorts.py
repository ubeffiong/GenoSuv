"""Optional example cohorts: real, public genomes fetched from NCBI on request, to try a study without sequencing anything.

A cohort is a saved NCBI query plus a rule for picking an even spread of dated records. `fetch` writes

    <outdir>/genomes/<accession>.fasta   one genome per file (a --fasta_dir input)
    <outdir>/metadata.tsv                sample_id, collection_date, country, strain (a --metadata input)
    <outdir>/cohort.json                 where it came from: the query, the date fetched, the accessions

Nothing is bundled or committed: the records are public GenBank entries, fetched when the user asks, with their NCBI API key if one is set
(see genosuv.ncbi). Metadata is what the submitter published (date and place of collection); there is nothing patient-level in it.
"""
from __future__ import annotations

import csv
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

from . import ncbi

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

COHORTS: dict[str, dict] = {
    "sars-cov-2-nigeria": dict(
        title="SARS-CoV-2 in Nigeria (public GenBank genomes)",
        pathogen="sars-cov-2",
        description="Complete SARS-CoV-2 genomes from Nigeria with a collection date, spread evenly over time, from public GenBank records. "
                    "For trying phylogenetics, lineage typing and the surveillance tables on real data.",
        term='"Severe acute respiratory syndrome coronavirus 2"[Organism] AND "Nigeria"[Geographic Location] AND 29000:30000[SLEN]',
        country_prefix="Nigeria", min_len=29000, default_n=30, max_n=200, search_max=2500),
}


def ids() -> list[str]:
    return list(COHORTS)


def describe() -> list[dict]:
    return [dict(id=k, **{x: v[x] for x in ("title", "pathogen", "description", "default_n", "max_n")}) for k, v in COHORTS.items()]


def _get(url: str, timeout: int = 120) -> str:
    with urllib.request.urlopen(urllib.request.Request(ncbi.sign(url), headers={"User-Agent": "genosuv"}), timeout=timeout) as r:
        return r.read().decode()


def pick_spread(rows: list[dict], n: int) -> list[dict]:
    """n rows spread evenly along the collection dates (earliest and latest kept), so one busy month does not fill the cohort."""
    rows = sorted(rows, key=lambda r: (r["date"], r["acc"]))
    if n >= len(rows):
        return rows
    if n <= 1:
        return rows[:1]
    idx = sorted({round(i * (len(rows) - 1) / (n - 1)) for i in range(n)})
    return [rows[i] for i in idx]


def candidates(c: dict, get=_get, pause=ncbi.pause) -> list[dict]:
    """Records matching the cohort's query that have a collection date to the month or day (a year alone cannot place a sample on a dated tree; a month is read as its 15th) and the right country: [{acc, date, country, strain, len}]."""
    j = json.loads(get(EUTILS + "esearch.fcgi?db=nuccore&retmode=json&retmax=%d&term=%s" % (c["search_max"], urllib.parse.quote(c["term"]))))
    found = j["esearchresult"]["idlist"]
    rows = []
    for i in range(0, len(found), 80):                                      # batches keep the request URL short
        res = json.loads(get(EUTILS + "esummary.fcgi?db=nuccore&retmode=json&id=" + ",".join(found[i:i + 80])))["result"]
        for uid in res.get("uids", []):
            r = res[uid]
            sub = dict(zip(r.get("subtype", "").split("|"), r.get("subname", "").split("|")))
            d = sub.get("collection_date", "")
            if re.fullmatch(r"\d{4}-\d{2}(-\d{2})?", d) and int(r.get("slen", 0)) >= c["min_len"] and sub.get("country", "").startswith(c["country_prefix"]):
                rows.append({"acc": r["accessionversion"], "date": d, "country": sub.get("country", ""), "len": int(r["slen"]),
                             "strain": sub.get("strain", "") or r.get("title", "")[:80]})
        pause()
    return rows


def fetch(cohort_id: str, outdir: str | Path, n: int | None = None, get=_get, pause=ncbi.pause) -> dict:
    """Download the cohort; returns {'n', 'dir', 'dates', 'accessions'}. Raises ValueError for an unknown cohort or no matching records."""
    if cohort_id not in COHORTS:
        raise ValueError(f"unknown cohort '{cohort_id}' (available: {', '.join(COHORTS)})")
    c = COHORTS[cohort_id]
    n = max(3, min(int(n or c["default_n"]), c["max_n"]))
    out = Path(outdir)
    (out / "genomes").mkdir(parents=True, exist_ok=True)
    for old in (out / "genomes").glob("*.fasta"):             # a cohort fetched again replaces the earlier one: stale genomes would be analysed as samples
        old.unlink()
    rows = candidates(c, get, pause)
    if len(rows) < 3:
        raise ValueError(f"NCBI returned only {len(rows)} usable record(s) for this cohort; try again later")
    pick = pick_spread(rows, n)
    for r in pick:
        fa = get(EUTILS + "efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=" + r["acc"])
        seq = "".join(line.strip() for line in fa.splitlines() if line and not line.startswith(">"))
        if len(seq) < c["min_len"] * 0.9:
            raise ValueError(f"{r['acc']}: NCBI returned a short or empty sequence ({len(seq)} bases)")
        sid = r["acc"].replace(".", "_")
        (out / "genomes" / f"{sid}.fasta").write_text(f">{sid}\n{seq}\n", encoding="utf-8", newline="\n")
        pause()
    with open(out / "metadata.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample_id", "collection_date", "country", "state", "strain"])
        for r in pick:
            country, _, place = r["country"].partition(":")                      # "Nigeria: Osun State" -> country Nigeria, state Osun State
            w.writerow([r["acc"].replace(".", "_"), r["date"], country.strip(), place.split(",")[0].strip(), r["strain"]])
    meta = {"cohort": cohort_id, "title": c["title"], "pathogen": c["pathogen"], "query": c["term"], "fetched": time.strftime("%Y-%m-%d"),
            "records_matching": len(rows), "accessions": [r["acc"] for r in pick], "dates": [r["date"] for r in pick],
            "source": "NCBI Nucleotide (public GenBank records); metadata as published by the submitters"}
    (out / "cohort.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return {"n": len(pick), "dir": str(out), "dates": [pick[0]["date"], pick[-1]["date"]], "accessions": meta["accessions"]}
