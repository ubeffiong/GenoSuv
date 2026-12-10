"""Does an outside signal lead the genomic one, and by how many weeks? (syndromic, mobility, search, wastewater, animal or environmental series)

Fusing signals is only useful if one of them moves first. This takes two weekly series, the genomic one (for example sequenced cases of a lineage,
or a wastewater concentration) and an outside one, and scans lags: at lag L the outside series at week t is correlated with the genomic one at
week t+L. A positive best lag means the outside series LEADS.

Both series are log(1+x)-transformed and, by default, first-differenced, because two trending series correlate strongly by trend alone. The p
value comes from circularly shifting one series: that keeps its autocorrelation, which an ordinary permutation destroys, and the statistic is the
largest |r| across all lags so that scanning many lags is not rewarded.

What this does not do. A correlation at a lag is not a cause and not a forecast: it says the outside series is a candidate lead indicator on this
history, to be tested on later data. With fewer than about 26 overlapping weeks the scan is not run. Reporting delays differ between the series
and shift the lag. The outside series' own sampling (who searches, who is at the clinic) is untouched here. Not validated on real surveillance data.
"""
from __future__ import annotations

import datetime as dt

import numpy as np

from .core.dates import iso_date

MIN_WEEKS = 26
CAVEATS = [
    "A lagged correlation is a candidate lead indicator on past data, not a cause and not a forecast.",
    "Reporting delays differ between the two series and shift the apparent lag.",
    "The scan is not run below %d overlapping weeks." % MIN_WEEKS,
]


def weekly(rows: list, date_col: str, value_col: str, agg: str = "sum") -> dict:
    """{monday date: value}; rows without a readable date or number are skipped. agg is 'sum' (counts) or 'mean' (an index)."""
    acc: dict = {}
    for r in rows:
        d = iso_date(r.get(date_col))
        try:
            v = float(str(r.get(value_col, "")).strip())
        except ValueError:
            continue
        if d is None:
            continue
        acc.setdefault(d - dt.timedelta(days=d.weekday()), []).append(v)
    return {k: (sum(v) if agg == "sum" else sum(v) / len(v)) for k, v in acc.items()}


def align(a: dict, b: dict, fill: str = "zero") -> tuple:
    """Two arrays over the weeks both series span. A week missing inside the span is 0 when fill == 'zero' (counts) and skipped when 'skip'."""
    if not a or not b:
        return np.zeros(0), np.zeros(0), []
    lo, hi = max(min(a), min(b)), min(max(a), max(b))
    weeks, x, y = [], [], []
    d = lo
    while d <= hi:
        if fill == "zero" or (d in a and d in b):
            weeks.append(d)
            x.append(a.get(d, 0.0))
            y.append(b.get(d, 0.0))
        d += dt.timedelta(days=7)
    return np.array(x, float), np.array(y, float), weeks


def _r(x, y):
    if x.size < 5 or x.std() == 0 or y.std() == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def lag_scan(outside, genomic, max_lag: int = 8, permutations: int = 999, difference: bool = True, seed: int = 1) -> dict:
    """Scan lags -max_lag..max_lag. Row for lag L: correlation of outside[t] with genomic[t+L]."""
    x, y = np.log1p(np.asarray(outside, float)), np.log1p(np.asarray(genomic, float))
    if x.size != y.size:
        return {"status": "the two series must have the same length"}
    if difference:
        x, y = np.diff(x), np.diff(y)
    if x.size + (1 if difference else 0) < MIN_WEEKS:
        return {"status": f"{x.size + (1 if difference else 0)} overlapping weeks: at least {MIN_WEEKS} are needed"}
    if max_lag < 0 or max_lag >= x.size // 2:
        return {"status": "max_lag must be >= 0 and under half the number of weeks"}

    def scan(xx, yy):
        out = []
        for L in range(-max_lag, max_lag + 1):
            a, b = (xx[:xx.size - L], yy[L:]) if L >= 0 else (xx[-L:], yy[:yy.size + L])
            out.append((L, _r(a, b), a.size))
        return out

    obs = scan(x, y)
    valid = [(L, r, n) for L, r, n in obs if r == r]
    if not valid:
        return {"status": "one of the series does not vary: there is nothing to correlate"}
    best = max(valid, key=lambda t: abs(t[1]))
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(permutations):
        sh = np.roll(y, int(rng.integers(1, y.size)))
        cand = [abs(r) for _, r, _ in scan(x, sh) if r == r]
        if cand and max(cand) >= abs(best[1]) - 1e-12:
            exceed += 1
    p = (exceed + 1) / (permutations + 1)
    rows = [{"lag_weeks": L, "r": round(r, 4) if r == r else "", "weeks_used": n} for L, r, n in obs]
    who = ("the outside series LEADS the genomic one" if best[0] > 0 else "the genomic series leads the outside one" if best[0] < 0
           else "the two move together with no lag")
    return {"status": "ok", "rows": rows,
            "summary": {"best_lag_weeks": best[0], "best_r": round(best[1], 4), "p_value": round(p, 4), "permutations": permutations,
                        "weeks": int(x.size + (1 if difference else 0)), "differenced": difference,
                        "reading": f"strongest at lag {best[0]} week(s), r = {best[1]:.2f}, p = {p:.3f} (max over {2 * max_lag + 1} lags): "
                                   + (who if p <= 0.05 else "not distinguishable from chance")},
            "caveats": CAVEATS}
