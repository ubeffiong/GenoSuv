"""Pathogen-screen interpretation for capture/metagenomic data (Kraken2-style reports).

Detection rules are explicit and set BEFORE looking at results:
  detected = reads >= min_reads AND RPM >= min_rpm AND RPM >= ntc_fold * max(RPM in negative controls)
             AND (genome breadth >= min_breadth if a breadth table is supplied)
"""
from __future__ import annotations

import csv

DEFAULT_RULE = {"min_reads": 10, "min_rpm": 1.0, "ntc_fold": 10.0, "min_breadth": 0.05}


def parse_kraken_report(path) -> dict:
    """Kraken2 report (6 columns): pct, clade_reads, direct_reads, rank, taxid, name -> totals."""
    taxa, total = {}, 0
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            name = p[5].strip()
            clade = int(p[1])
            if name in ("unclassified", "root") and p[3] in ("U", "R"):
                total += clade if name == "unclassified" or p[3] == "R" else 0
                continue
            taxa[name] = {"clade_reads": clade, "direct_reads": int(p[2]), "rank": p[3], "taxid": p[4]}
    return {"total": total, "taxa": taxa}


def load_targets(path) -> list:
    with open(path) as fh:
        return [l.strip() for l in fh if l.strip() and not l.startswith("#")]


OUTCOMES = {
    "detected": "passes every rule",
    "insufficient_reads": "too few reads to call either way (below min_reads): this is not evidence of absence",
    "below_rpm": "enough reads but too small a share of the library (below min_rpm)",
    "explained_by_control": "no more than ntc_fold times the negative control: may be contamination",
    "low_breadth": "reads cover too little of the genome (below min_breadth): cannot be typed",
}


def outcome_of(reads: int, rpm: float, ntc_rpm: float, breadth, rule: dict) -> str:
    """One honest state per sample and taxon. Order matters: too few reads is reported before anything that needs reads to judge."""
    if reads < rule["min_reads"]:
        return "insufficient_reads"
    if rpm < rule["min_rpm"]:
        return "below_rpm"
    if rpm < rule["ntc_fold"] * ntc_rpm:
        return "explained_by_control"
    if breadth is not None and breadth < rule["min_breadth"]:
        return "low_breadth"
    return "detected"


def call(reports: dict, targets: list, ntc_ids: list | None = None, rule: dict | None = None,
         breadth: dict | None = None) -> list:
    """reports: sample -> parse_kraken_report() output. breadth: (sample,taxon) -> fraction."""
    rule = {**DEFAULT_RULE, **(rule or {})}
    ntc_ids = ntc_ids or []

    def rpm(rep, taxon):
        t = rep["taxa"].get(taxon)
        return (t["clade_reads"] / rep["total"] * 1e6) if t and rep["total"] else 0.0

    ntc_max = {t: max([rpm(reports[n], t) for n in ntc_ids if n in reports] or [0.0]) for t in targets}
    rows = []
    for sid, rep in reports.items():
        if sid in ntc_ids:
            continue
        for t in targets:
            rd = rep["taxa"].get(t, {}).get("clade_reads", 0)
            if rd == 0:
                continue
            r = rpm(rep, t)
            ok = rd >= rule["min_reads"] and r >= rule["min_rpm"] and r >= rule["ntc_fold"] * ntc_max[t]
            b = (breadth or {}).get((sid, t))
            if b is not None and b < rule["min_breadth"]:
                ok = False
            outcome = outcome_of(rd, r, ntc_max[t], b, rule)
            rows.append({"sample": sid, "taxon": t, "reads": rd, "rpm": round(r, 3),
                         "ntc_max_rpm": round(ntc_max[t], 3), "breadth": "" if b is None else b,
                         "detected": int(ok), "outcome": outcome})
    return rows


def write_rows(rows, path):
    if not rows:
        open(path, "w", encoding="utf-8").write("")
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
