"""Reconcile sequencing Sample_IDs with metadata lab IDs.

Matching rules, in order: exact tail, canonical tail (leading zeros / suffix separator),
then - only when explicitly enabled - the numeric core ("fuzzy").

Three properties matter for everything downstream:
  * a fuzzy match is a guess, so it is NOT applied automatically;
  * two sequencing libraries of the same case (1332 and 1332_A) must not become two cases;
  * a lab-ID tail such as '866' repeats across years, so the year is part of the key when
    the metadata provides one.
Every row carries how it was matched, so outputs can show it and analyses can exclude it.
"""
from __future__ import annotations

import re
from collections import defaultdict

MATCH_QUALITY = {"exact": 1.0, "canonical": 0.9, "fuzzy": 0.5, "ambiguous": 0.0, "none": 0.0}


def _canon(s: str) -> str:
    """Upper-case, strip leading zeros of the numeric core, normalise suffix separator."""
    s = s.strip().upper()
    m = re.fullmatch(r"0*(\d+)([_\-]?[A-Z]*)", s)
    return m.group(1) + m.group(2).replace("-", "_") if m else s


def _core(s: str) -> str:
    """Numeric core without any library suffix: '1332_A' and '01332' -> '1332'."""
    m = re.match(r"0*(\d+)", (s or "").strip().upper())
    return m.group(1) if m else ""


def _year(rec: dict) -> str:
    return str(rec.get("year_id") or "").strip()


def build(sheet_ids: list, meta: list, allow_fuzzy: bool = False, year: str = "") -> dict:
    """Match sequencing Sample_IDs to metadata records.

    allow_fuzzy: apply numeric-core matches. Off by default - they are reported as
                 'fuzzy_candidate' with the candidate lab IDs for a human to confirm.
    year:        the run's year ('2024'); when metadata rows carry a year, candidates from
                 other years are not matched on the tail alone (tails repeat across years)."""
    by_key, by_canon, by_core = defaultdict(list), defaultdict(list), defaultdict(list)
    for m in meta:
        by_key[m["key"]].append(m)
        by_canon[_canon(m["key"])].append(m)
        c = _core(m["key"])
        if c:
            by_core[c].append(m)

    def filter_year(cands):
        if not year:
            return cands
        same = [c for c in cands if not _year(c) or _year(c) == year]
        return same if same else cands

    rows, unmatched_sheet, ambiguous = [], [], []
    used = defaultdict(list)
    for sid in sheet_ids:
        cands, how = filter_year(by_key.get(sid, [])), "exact"
        if not cands:
            cands, how = filter_year(by_canon.get(_canon(sid), [])), "canonical"
        fuzzy_cands = []
        if not cands:
            fuzzy_cands = filter_year(by_core.get(_core(sid), []))
            if allow_fuzzy:
                cands, how = fuzzy_cands, "fuzzy"
        labs = sorted({c["lab_id"] for c in cands})
        years = sorted({_year(c) for c in cands if _year(c)})
        row = {"sample_id": sid, "lab_id": "", "match": "none", "n_candidates": 0, "candidates": "",
               "match_quality": 0.0, "year_conflict": int(len(years) > 1), "review_required": 1,
               "library_of": ""}
        if not labs:
            fl = sorted({c["lab_id"] for c in fuzzy_cands})
            if fl:
                row.update(match="fuzzy_candidate", n_candidates=len(fl), candidates="|".join(fl),
                           review_required=1)
            unmatched_sheet.append(sid)
        elif len(labs) > 1:
            ambiguous.append((sid, labs))
            row.update(match="ambiguous", n_candidates=len(labs), candidates="|".join(labs))
        else:
            row.update(lab_id=labs[0], match=how, n_candidates=1,
                       match_quality=MATCH_QUALITY[how], review_required=int(how == "fuzzy"))
            used[labs[0]].append(sid)
        rows.append(row)

    # Several libraries of one case: keep one as the primary so counts stay per case.
    multi = {k: v for k, v in used.items() if len(v) > 1}
    for lab, sids in multi.items():
        primary = sorted(sids, key=lambda s: (len(s), s))[0]
        for r in rows:
            if r["lab_id"] == lab:
                r["library_of"] = lab
                r["is_primary_library"] = int(r["sample_id"] == primary)
    for r in rows:
        r.setdefault("is_primary_library", 1 if r["lab_id"] else 0)

    unmatched_meta = sorted({m["lab_id"] for m in meta} - set(used))
    return {"rows": rows, "unmatched_sheet": unmatched_sheet, "unmatched_meta": unmatched_meta,
            "ambiguous": ambiguous, "multi_sample_per_lab": multi,
            "fuzzy_applied": bool(allow_fuzzy),
            "fuzzy_candidates": [r for r in rows if r["match"] == "fuzzy_candidate"],
            "year_conflicts": [r for r in rows if r["year_conflict"]]}
