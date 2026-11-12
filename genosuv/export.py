"""Data-release and surveillance-system exports (privacy-minimising by default)."""
from __future__ import annotations

import csv
import hashlib

from . import epi


def _pseudo(lab_id: str, salt: str) -> str:
    """Salted pseudonym. 16 hex chars (64 bits): a 40-bit tag is brute-forceable against a
    guessed ID list once the salt leaks, and the alias is only a label, so length is free."""
    return "GS-" + hashlib.sha256((salt + lab_id).encode()).hexdigest()[:16].upper()


QUASI_IDENTIFIERS = ("region", "lga", "collection_month", "age_band", "sex")


def k_anonymise(rows: list, k: int = 5, quasi=QUASI_IDENTIFIERS) -> list:
    """Suppress quasi-identifier values in groups smaller than k (small-cell suppression).

    A pseudonymised line list is still re-identifiable when one row is the only 25-34 year old
    man from a given LGA in a given month. Fields are generalised away, coarsest-last, until
    every released combination is shared by at least k rows."""
    rows = [dict(r) for r in rows]
    present = [q for q in quasi if any(r.get(q) for r in rows)]
    if not present or len(rows) < k:
        # Too few rows to release any combination safely: generalise every quasi-identifier.
        for r in rows:
            for q in present:
                r[q] = "withheld"
        return rows

    def groups():
        counts: dict = {}
        for r in rows:
            key = tuple(r.get(q, "") for q in present)
            counts[key] = counts.get(key, 0) + 1
        return counts

    # Generalise the most specific field first, then the next, until every released
    # combination is shared by at least k rows.
    for field in reversed(present):
        counts = groups()
        if all(c >= k for c in counts.values()):
            return rows
        for r in rows:
            if counts[tuple(r.get(q, "") for q in present)] < k:
                r[field] = "withheld"
    counts = groups()
    if any(c < k for c in counts.values()):       # still identifying: withhold everything left
        for r in rows:
            if counts[tuple(r.get(q, "") for q in present)] < k:
                for q in present:
                    r[q] = "withheld"
    return rows


def public_release(rows: list, salt: str, geo: str = "state", k: int = 5,
                   suppress_small_cells: bool = True) -> list:
    """Repository-ready metadata. Direct identifiers never leave: lab IDs are salted-hashed,
    dates generalised to month, ages to bands, location to state (or LGA if geo='lga').
    The salt must be kept private by the data custodian."""
    out = []
    for r in rows:
        if r.get("result") != "POSITIVE" or r.get("genome_status") not in ("PASS", "PARTIAL"):
            continue
        rec = {"sample_alias": _pseudo(r["lab_id"], salt), "host": "Homo sapiens",
               "collection_month": (r.get("collection_date") or "")[:7] or "unknown",
               "country": "Nigeria", "region": r.get("state", ""),
               "age_band": epi.age_band(r.get("age")), "sex": r.get("sex", ""),
               "lineage": r.get("lineage", ""), "lineage_source": r.get("lineage_source", ""),
               "nearest_reference_group": r.get("ref_group", ""),
               "segment_S_completeness": r.get("completeness_S", ""),
               "segment_L_completeness": r.get("completeness_L", "")}
        if geo == "lga":
            rec["lga"] = r.get("lga", "")
        out.append(rec)
    return k_anonymise(out, k) if suppress_small_cells else out


def surveillance_linelist(rows: list) -> list:
    """Genomic results keyed by lab ID for joining into SORMAS/DHIS2/NCDC line list."""
    cols = ("lab_id", "result", "lineage", "lineage_source", "ref_group", "lineage_screen_flag",
            "genome_status", "completeness_S", "completeness_L", "segments_missing",
            "cluster", "assay_risk", "nextclade_clade", "nextclade_qc", "sequencing_run")
    return [{c: r.get(c, "") for c in cols} for r in rows]


def write_csv(rows: list, path, delimiter=","):
    if not rows:
        open(path, "w", encoding="utf-8").write("")
        return
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), delimiter=delimiter,
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
