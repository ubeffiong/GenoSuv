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


def days_since_onset(r: dict):
    """Days between symptom onset and sample collection, or None."""
    try:
        o = dt.date.fromisoformat(r["onset_date"]) if r.get("onset_date") else None
        c = dt.date.fromisoformat(r["collection_date"]) if r.get("collection_date") else None
    except ValueError:
        return None
    return (c - o).days if o and c else None


def _stratified_rank(dead: list, alive: list, col: str) -> dict:
    """Mann-Whitney within strata of days since onset, combined over strata."""
    import math
    bands = [(0, 2), (3, 5), (6, 9), (10, 10 ** 6)]
    zs, ws, used = [], [], 0
    for lo, hi in bands:
        def pick(group):
            vals = []
            for r in group:
                d = days_since_onset(r)
                v = _f(r.get(col))
                if d is not None and lo <= d <= hi and v is not None:
                    vals.append(v)
            return vals
        d, a = pick(dead), pick(alive)
        if len(d) < 2 or len(a) < 2:
            continue
        mw = stats.mann_whitney(d, a)
        z = mw.get("z")
        if z is None or z != z:
            continue
        w = len(d) + len(a)
        zs.append(z * w)
        ws.append(w)
        used += 1
    if not zs:
        return {"p": "", "strata": 0}
    z = sum(zs) / math.sqrt(sum(w * w for w in ws))
    return {"p": round(math.erfc(abs(z) / math.sqrt(2)), 4), "strata": used}


def ct_vs_outcome(rows: list, sequenced_only: bool = False) -> list:
    """Ct by outcome among PCR-positives, with the comparison's limits made explicit.

    Ct depends strongly on how many days after onset the sample was taken, so an unadjusted
    difference between fatal and non-fatal cases can be a difference in sampling time. The
    table reports the timing distribution of each group, a timing-stratified rank comparison,
    and how many values were censored (">40", "Undetermined"): censored values are excluded
    from the rank test rather than treated as missing at random."""
    out = []
    pos = [r for r in rows if r.get("result") == "POSITIVE"]
    if sequenced_only:
        pos = [r for r in pos if r.get("sample_id")]
    for col in ("ct_gpc", "ct_l"):
        g_dead = [r for r in pos if r.get("outcome") == "Dead" and _f(r.get(col)) is not None]
        g_alive = [r for r in pos if r.get("outcome") == "Alive" and _f(r.get(col)) is not None]
        dead = [_f(r.get(col)) for r in g_dead]
        alive = [_f(r.get(col)) for r in g_alive]
        mw = stats.mann_whitney(dead, alive)
        censored = sum(1 for r in pos if (r.get(col + "_censoring") or "") in ("right_censored", "undetected"))
        d_days = [d for d in (days_since_onset(r) for r in g_dead) if d is not None]
        a_days = [d for d in (days_since_onset(r) for r in g_alive) if d is not None]
        strat = _stratified_rank(g_dead, g_alive, col)
        out.append({"ct": col, "n_dead": len(dead), "n_alive": len(alive),
                    "median_dead": round(stats.median(dead), 2) if dead else "",
                    "median_alive": round(stats.median(alive), 2) if alive else "",
                    "median_days_since_onset_dead": round(stats.median(d_days), 1) if d_days else "",
                    "median_days_since_onset_alive": round(stats.median(a_days), 1) if a_days else "",
                    "n_censored_excluded": censored,
                    "mann_whitney_p": round(mw["p"], 4) if mw["p"] == mw["p"] else "",
                    "timing_adjusted_p": strat["p"], "timing_strata_used": strat["strata"],
                    "note": ("unadjusted comparison; Ct depends on days since onset and on who is "
                             "sampled and sequenced at all"
                             + ("; sequenced subset only" if sequenced_only else ""))})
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


def sequencing_selection(rows: list) -> list:
    """How the sequenced subset differs from the full PCR-positive case series.

    Every table built from sequenced samples carries this selection on top of outcome
    ascertainment; quantifying it is the minimum honest treatment."""
    pos = [r for r in rows if r.get("result") == "POSITIVE"]
    seq = [r for r in pos if r.get("sample_id") and r.get("genome_status") not in ("", "NOT_SEQUENCED")]
    seq_ids = {id(r) for r in seq}
    nos = [r for r in pos if id(r) not in seq_ids]
    out = []
    for name, group in (("sequenced", seq), ("not_sequenced", nos)):
        known = [r for r in group if r.get("outcome") in ("Dead", "Alive")]
        dead = sum(1 for r in known if r["outcome"] == "Dead")
        ct = [_f(r.get("ct_gpc")) for r in group if _f(r.get("ct_gpc")) is not None]
        out.append({"group": name, "n": len(group), "outcome_known": len(known), "dead": dead,
                    "fatality_among_known": round(dead / len(known), 3) if known else "",
                    "median_ct_gpc": round(stats.median(ct), 2) if ct else "",
                    "mann_whitney_p": "",
                    "note": "compare these two rows before reading any sequenced-only table as a case series"})
    d = [_f(r.get("ct_gpc")) for r in seq if _f(r.get("ct_gpc")) is not None]
    n = [_f(r.get("ct_gpc")) for r in nos if _f(r.get("ct_gpc")) is not None]
    mw = stats.mann_whitney(d, n)
    out.append({"group": "sequenced_vs_not (Ct)", "n": len(d) + len(n), "outcome_known": "", "dead": "",
                "fatality_among_known": "", "median_ct_gpc": "",
                "mann_whitney_p": round(mw["p"], 4) if mw["p"] == mw["p"] else "",
                "note": "a difference here means sequencing success is tied to viral load: "
                        "sequenced-only tables are not representative of all cases"})
    return out


def turnaround(rows: list) -> list:
    """Onset -> collection -> sequencing turnaround, summarised rather than left as raw rows."""
    vals = {"onset_to_collection": [], "collection_to_sequencing": [], "onset_to_sequencing": []}
    for r in rows:
        try:
            o = dt.date.fromisoformat(r["onset_date"]) if r.get("onset_date") else None
            c = dt.date.fromisoformat(r["collection_date"]) if r.get("collection_date") else None
            s_ = dt.date.fromisoformat(r["sequencing_date"]) if r.get("sequencing_date") else None
        except ValueError:
            continue
        if o and c:
            vals["onset_to_collection"].append((c - o).days)
        if c and s_:
            vals["collection_to_sequencing"].append((s_ - c).days)
        if o and s_:
            vals["onset_to_sequencing"].append((s_ - o).days)
    out = []
    for k, v in vals.items():
        v = sorted(v)
        out.append({"interval": k, "n": len(v),
                    "median_days": round(stats.median(v), 1) if v else "",
                    "p25": v[len(v) // 4] if v else "", "p75": v[(3 * len(v)) // 4] if v else "",
                    "max": v[-1] if v else "",
                    "note": "" if v else "no dates available for this interval"})
    return out


def ct_vs_genome(rows: list) -> list:
    """Sequencing success vs viral load: Spearman of Ct against genome completeness."""
    out = []
    for col in ("ct_gpc", "ct_l"):
        x = [_f(r.get(col)) for r in rows if r.get("result") == "POSITIVE"]
        key = "completeness_primary" if any("completeness_primary" in r for r in rows) else "completeness_S"
        y = [_f(r.get(key)) for r in rows if r.get("result") == "POSITIVE"]
        sp = stats.spearman(x, y)
        out.append({"ct": col, "vs": key, **{k: (round(v, 4) if isinstance(v, float) else v)
                                                       for k, v in sp.items()}})
    return out
