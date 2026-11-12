"""Lineage-call concordance between the built-in screen and an external caller (Nextclade, CLASV, ...),
plus export of a curated training/validation table for retraining lineage classifiers (e.g. CLASV).

Retraining itself is out of scope: it needs curated lineage labels and the CLASV training code."""
from __future__ import annotations

import re
from collections import Counter


def _norm(label: str) -> str:
    """Lineage label -> roman numeral stem ('Lineage II', 'II', 'lineage_2g', '2g' -> 'II')."""
    s = (label or "").strip()
    m = re.search(r"\b(VII|VI|IV|V|III|II|I)\b", s.upper().replace("_", " ").replace("-", " "))
    if m:
        return m.group(1)
    m = re.search(r"(?<![A-Za-z0-9])([1-7])[a-z]?(?![A-Za-z0-9])", s.replace("_", " "))
    if m:
        return ["", "I", "II", "III", "IV", "V", "VI", "VII"][int(m.group(1))]
    return s.upper()


def compare(internal: list, external: list, id_col: str, label_col: str, segment: str = "S") -> dict:
    """internal rows: genosuv lineage screen (genome, segment, lineage). external rows: any TSV."""
    mine = {r["genome"].split("|")[0]: r["lineage"] for r in internal if r["segment"] == segment}
    theirs = {r[id_col].split("|")[0]: r[label_col] for r in external if r.get(label_col) not in (None, "")}
    ids = sorted(set(mine) & set(theirs))
    rows, conf = [], Counter()
    for i in ids:
        a, b = _norm(mine[i]), _norm(theirs[i])
        conf[(a, b)] += 1
        rows.append({"sample": i, "genosuv": mine[i], "external": theirs[i], "agree": int(a == b)})
    n = len(rows)
    agree = sum(r["agree"] for r in rows)
    return {"rows": rows, "n": n, "accuracy": agree / n if n else float("nan"),
            "only_internal": sorted(set(mine) - set(theirs)), "only_external": sorted(set(theirs) - set(mine)),
            "confusion": [{"genosuv": a, "external": b, "n": c} for (a, b), c in sorted(conf.items())]}


def training_table(seqs: dict, labels: dict, min_len: int = 300) -> tuple:
    """Pair sequences with curated labels. Returns (rows, dropped) - no inference of labels."""
    rows, dropped = [], []
    for sid, s in seqs.items():
        key = sid.split()[0].split("|")[0].split(".")[0]      # accession without version, as in the label table
        lab = labels.get(key)
        if not lab:
            dropped.append({"id": sid, "reason": "no_curated_label"})
        elif len(s) < min_len:
            dropped.append({"id": sid, "reason": "too_short"})
        else:
            rows.append({"id": key, "lineage": lab, "length": len(s)})
    return rows, dropped
