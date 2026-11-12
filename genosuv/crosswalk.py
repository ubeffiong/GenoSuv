"""Reconcile sequencing Sample_IDs with metadata lab IDs."""
from __future__ import annotations

import re
from collections import defaultdict


def _canon(s: str) -> str:
    """Upper-case, strip leading zeros of the numeric core, normalise suffix separator."""
    s = s.strip().upper()
    m = re.fullmatch(r"0*(\d+)([_\-]?[A-Z]*)", s)
    return m.group(1) + m.group(2).replace("-", "_") if m else s


def build(sheet_ids: list, meta: list) -> dict:
    """Match order: exact tail, canonical tail (leading zeros/suffix), numeric core ('fuzzy').

    'fuzzy' matches must be reviewed by a human; ambiguous ones are never auto-resolved."""
    by_key, by_canon, by_core = defaultdict(list), defaultdict(list), defaultdict(list)
    for m in meta:
        by_key[m["key"]].append(m)
        by_canon[_canon(m["key"])].append(m)
        core = re.match(r"0*(\d+)", m["key"])
        if core:
            by_core[core.group(1)].append(m)
    rows, unmatched_sheet, ambiguous = [], [], []
    used = defaultdict(list)
    for sid in sheet_ids:
        cands, how = by_key.get(sid, []), "exact"
        if not cands:
            cands, how = by_canon.get(_canon(sid), []), "canonical"
        if not cands:
            core = re.match(r"0*(\d+)", sid)
            cands, how = (by_core.get(core.group(1), []) if core else []), "fuzzy"
        labs = sorted({c["lab_id"] for c in cands})
        if not labs:
            unmatched_sheet.append(sid)
            rows.append({"sample_id": sid, "lab_id": "", "match": "none", "n_candidates": 0, "candidates": ""})
        elif len(labs) > 1:
            ambiguous.append((sid, labs))
            rows.append({"sample_id": sid, "lab_id": "", "match": "ambiguous", "n_candidates": len(labs),
                         "candidates": "|".join(labs)})
        else:
            rows.append({"sample_id": sid, "lab_id": labs[0], "match": how, "n_candidates": 1, "candidates": ""})
            used[labs[0]].append(sid)
    unmatched_meta = sorted({m["lab_id"] for m in meta} - set(used))
    multi = {k: v for k, v in used.items() if len(v) > 1}
    return {"rows": rows, "unmatched_sheet": unmatched_sheet, "unmatched_meta": unmatched_meta,
            "ambiguous": ambiguous, "multi_sample_per_lab": multi}
