"""Which lineages are taking a larger share of what gets sequenced, and why that is not a growth rate.

A lineage rising from a tenth of sequenced cases to a third over four quarters is the standard surveillance
output this pipeline lacked. It is also the one most often overread. What is measured is a share of *what was
sequenced*, and sequencing is not a sample of infections: it follows where the laboratories are, which
outbreaks drew attention, and which specimens happened to be good enough. A share can rise because a lineage
spread, or because the places it was already in started sequencing more.

So this fits the share honestly and refuses to go further. A multinomial logistic regression on time gives
each lineage's change in log-odds against a reference lineage, with Wald intervals, and a likelihood-ratio
test of whether the lineages differ in that at all. There is no forecast, no doubling time, and no wording
about transmissibility: those need a denominator this data does not have.

The gates matter. Four periods is the minimum for a slope to mean anything, a lineage needs enough genomes to
contribute, and small lineages are collapsed rather than fitted as noise.
"""
from __future__ import annotations

import math

MIN_PERIODS = 4
MIN_PER_LINEAGE = 10
MIN_LINEAGES = 3


def _softmax(scores):
    top = max(scores)
    exps = [math.exp(min(500.0, s - top)) for s in scores]
    total = sum(exps) or 1.0
    return [e / total for e in exps]


def fit(counts, min_periods: int = MIN_PERIODS, min_per_lineage: int = MIN_PER_LINEAGE,
        min_lineages: int = MIN_LINEAGES, ridge: float = 1e-3, iters: int = 200) -> dict:
    """Multinomial logistic regression of lineage share on time.

    `counts` maps (period_index, lineage) to a count. The reference is the largest lineage, so every slope
    reads as "against the one that was most common", which is the comparison a reader can hold in mind.
    """
    from .modeling import _inverse, _solve

    periods = sorted({p for p, _ in counts})
    totals = {}
    for (p, lin), n in counts.items():
        totals[lin] = totals.get(lin, 0) + n
    lineages = sorted([l for l, n in totals.items() if n >= min_per_lineage], key=lambda l: -totals[l])
    pooled = sorted(l for l, n in totals.items() if n < min_per_lineage)
    if len(periods) < min_periods or len(lineages) < min_lineages:
        return {"status": "insufficient", "periods": len(periods), "lineages": len(lineages),
                "need": (f"a growth comparison needs at least {min_periods} periods and {min_lineages} lineages with "
                         f"{min_per_lineage} or more genomes each; this run has {len(periods)} period(s) and "
                         f"{len(lineages)} such lineage(s)."), "rows": [], "exploratory": True}

    reference = lineages[0]
    others = lineages[1:]
    # Time is centred so the intercept is the share in the middle of the window, not at year zero.
    xs = {p: (i - (len(periods) - 1) / 2.0) for i, p in enumerate(periods)}
    k = 2 * len(others)                                            # intercept and slope per non-reference lineage
    beta = [0.0] * k

    def scores_for(x):
        out = [0.0]
        for j in range(len(others)):
            out.append(beta[2 * j] + beta[2 * j + 1] * x)
        return out

    for _ in range(iters):
        grad = [0.0] * k
        hess = [[0.0] * k for _ in range(k)]
        for p in periods:
            x = xs[p]
            n_here = [counts.get((p, reference), 0)] + [counts.get((p, l), 0) for l in others]
            n = sum(n_here)
            if not n:
                continue
            probs = _softmax(scores_for(x))
            for j in range(len(others)):
                resid = n_here[j + 1] - n * probs[j + 1]
                grad[2 * j] += resid
                grad[2 * j + 1] += resid * x
                for m in range(len(others)):
                    shared = n * probs[j + 1] * ((1.0 if j == m else 0.0) - probs[m + 1])
                    hess[2 * j][2 * m] += shared
                    hess[2 * j][2 * m + 1] += shared * x
                    hess[2 * j + 1][2 * m] += shared * x
                    hess[2 * j + 1][2 * m + 1] += shared * x * x
        for i in range(k):
            grad[i] -= ridge * beta[i]
            hess[i][i] += ridge
        try:
            step = _solve(hess, grad)
        except ValueError:
            break
        beta = [b + s for b, s in zip(beta, step)]
        if max(abs(s) for s in step) < 1e-9:
            break
    try:
        cov = _inverse(hess)
        se = [math.sqrt(max(cov[i][i], 0.0)) for i in range(k)]
    except ValueError:
        se = [float("nan")] * k

    rows = []
    for j, lin in enumerate(others):
        slope, s = beta[2 * j + 1], se[2 * j + 1]
        lo = slope - 1.96 * s if s == s else None
        hi = slope + 1.96 * s if s == s else None
        rows.append({"lineage": lin, "genomes": totals[lin], "slope": round(slope, 4),
                     "se": (round(s, 4) if s == s else None),
                     "low": (round(lo, 4) if lo is not None else None),
                     "high": (round(hi, 4) if hi is not None else None),
                     "odds_per_period": round(math.exp(max(-30.0, min(30.0, slope))), 4),
                     "crosses_zero": (None if lo is None else bool(lo <= 0.0 <= hi))})
    # Does any lineage's share move at all? A likelihood-ratio test against a model with no time terms.
    ll_full = _loglik(counts, periods, xs, reference, others, beta)
    flat = list(beta)
    for j in range(len(others)):
        flat[2 * j + 1] = 0.0
    ll_flat = _loglik(counts, periods, xs, reference, others, flat)
    stat = max(0.0, 2 * (ll_full - ll_flat))
    return {"status": "ok", "periods": len(periods), "reference": reference, "rows": rows,
            "pooled_lineages": pooled, "lrt_stat": round(stat, 3), "lrt_df": len(others),
            "lrt_p": round(_chi2_sf(stat, len(others)), 5), "exploratory": True}


def _loglik(counts, periods, xs, reference, others, beta) -> float:
    total = 0.0
    for p in periods:
        x = xs[p]
        scores = [0.0] + [beta[2 * j] + beta[2 * j + 1] * x for j in range(len(others))]
        probs = _softmax(scores)
        for lin, prob in zip([reference] + list(others), probs):
            n = counts.get((p, lin), 0)
            if n:
                total += n * math.log(max(prob, 1e-300))
    return total


def _chi2_sf(x: float, df: int) -> float:
    """Upper tail of a chi-square, by the regularised upper incomplete gamma (Lentz's continued fraction)."""
    if x <= 0 or df <= 0:
        return 1.0
    a, s = df / 2.0, x / 2.0
    if s < a + 1:
        term, total, n = 1.0 / a, 1.0 / a, 0
        while abs(term) > abs(total) * 1e-15 and n < 1000:
            n += 1
            term *= s / (a + n)
            total += term
        return max(0.0, min(1.0, 1.0 - total * math.exp(-s + a * math.log(s) - math.lgamma(a))))
    tiny = 1e-300
    b, c, d = s + 1.0 - a, 1.0 / tiny, 1.0 / (s + 1.0 - a)
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return max(0.0, min(1.0, h * math.exp(-s + a * math.log(s) - math.lgamma(a))))


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'counts': {(period, lineage): n}}; periods are anything sortable, usually quarters."""
    params = params or {}
    return fit(inputs["counts"], min_periods=int(params.get("min_periods", MIN_PERIODS)),
               min_per_lineage=int(params.get("min_per_lineage", MIN_PER_LINEAGE)),
               min_lineages=int(params.get("min_lineages", MIN_LINEAGES)))
