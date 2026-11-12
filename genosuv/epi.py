"""Surveillance tables and association analyses over the joined sample table."""
from __future__ import annotations

import datetime as dt
from collections import Counter

from . import stats


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def counts(rows: list, key: str) -> list:
    c = Counter((r.get(key) or "Unknown") for r in rows)
    return [{key: k, "n": n} for k, n in c.most_common()]


def counts_by(rows: list, key: str, by: str) -> list:
    c = Counter(((r.get(key) or "Unknown"), (r.get(by) or "Unknown")) for r in rows)
    return [{key: a, by: b, "n": n} for (a, b), n in sorted(c.items())]


def age_band(a):
    a = _f(a)
    if a is None:
        return "Unknown"
    for lim, name in ((5, "0-4"), (15, "5-14"), (25, "15-24"), (45, "25-44"), (65, "45-64")):
        if a < lim:
            return name
    return "65+"


def epi_curve(rows: list, datecol: str = "collection_date") -> list:
    c = Counter()
    for r in rows:
        d = r.get(datecol)
        if d:
            c[(d[:7], r.get("result", ""))] += 1
    return [{"month": m, "result": res, "n": n} for (m, res), n in sorted(c.items())]


def delays(rows: list) -> list:
    out = []
    for r in rows:
        try:
            o = dt.date.fromisoformat(r["onset_date"]) if r.get("onset_date") else None
            h = dt.date.fromisoformat(r["hosp_date"]) if r.get("hosp_date") else None
            c = dt.date.fromisoformat(r["collection_date"]) if r.get("collection_date") else None
        except ValueError:
            continue
        out.append({"lab_id": r["lab_id"], "onset_to_hosp": (h - o).days if o and h else "",
                    "onset_to_collection": (c - o).days if o and c else "",
                    "hosp_to_collection": (c - h).days if h and c else ""})
    return out


def outcome_by_result(rows: list) -> list:
    """Case-fatality among those with known outcome, by PCR result (with Wilson CI)."""
    out = []
    for res in ("POSITIVE", "NEGATIVE"):
        sub = [r for r in rows if r.get("result") == res]
        known = [r for r in sub if r.get("outcome") in ("Dead", "Alive")]
        dead = sum(1 for r in known if r["outcome"] == "Dead")
        lo, hi = stats.wilson(dead, len(known))
        out.append({"result": res, "n": len(sub), "outcome_known": len(known), "dead": dead,
                    "fatality_among_known": round(dead / len(known), 3) if known else "",
                    "ci_low": round(lo, 3), "ci_high": round(hi, 3),
                    "note": "outcome-known subset is not a random sample; treat as descriptive"})
    return out


def ct_vs_outcome(rows: list) -> list:
    out = []
    for col in ("ct_gpc", "ct_l"):
        pos = [r for r in rows if r.get("result") == "POSITIVE"]
        dead = [_f(r.get(col)) for r in pos if r.get("outcome") == "Dead" and _f(r.get(col)) is not None]
        alive = [_f(r.get(col)) for r in pos if r.get("outcome") == "Alive" and _f(r.get(col)) is not None]
        mw = stats.mann_whitney(dead, alive)
        out.append({"ct": col, "n_dead": len(dead), "n_alive": len(alive),
                    "median_dead": round(stats.median(dead), 2) if dead else "",
                    "median_alive": round(stats.median(alive), 2) if alive else "",
                    "mann_whitney_p": round(mw["p"], 4) if mw["p"] == mw["p"] else ""})
    return out


def categorical_vs_outcome(rows: list, key: str) -> list:
    """Fatality by level of a categorical variable among PCR-positive, outcome-known cases."""
    sub = [r for r in rows if r.get("result") == "POSITIVE" and r.get("outcome") in ("Dead", "Alive")]
    levels = sorted({(r.get(key) or "Unknown") for r in sub})
    out = []
    for lv in levels:
        g = [r for r in sub if (r.get(key) or "Unknown") == lv]
        dead = sum(1 for r in g if r["outcome"] == "Dead")
        rest = [r for r in sub if (r.get(key) or "Unknown") != lv]
        rdead = sum(1 for r in rest if r["outcome"] == "Dead")
        fe = stats.fisher_exact(dead, len(g) - dead, rdead, len(rest) - rdead) if g and rest else {"p": "", "odds_ratio": ""}
        out.append({key: lv, "n": len(g), "dead": dead,
                    "fatality": round(dead / len(g), 3) if g else "",
                    "fisher_p_vs_rest": round(fe["p"], 4) if fe["p"] != "" else "",
                    "odds_ratio_vs_rest": round(fe["odds_ratio"], 2) if fe["odds_ratio"] != "" else ""})
    return out


def ct_vs_genome(rows: list) -> list:
    """Sequencing success vs viral load: Spearman of Ct against genome completeness."""
    out = []
    for col in ("ct_gpc", "ct_l"):
        x = [_f(r.get(col)) for r in rows if r.get("result") == "POSITIVE"]
        y = [_f(r.get("completeness_S")) for r in rows if r.get("result") == "POSITIVE"]
        sp = stats.spearman(x, y)
        out.append({"ct": col, "vs": "completeness_S", **{k: (round(v, 4) if isinstance(v, float) else v)
                                                       for k, v in sp.items()}})
    return out
