"""Two estimators for counts that are mostly zero, which is what target-site surveillance actually produces.

Most markers in most runs are seen in nobody. The two honest questions that follow are what this module
answers, and neither is served by printing a share:

**A1, the zero-carrier upper bound.** "0 of 48" does not mean absent. It means the data are consistent with
any prevalence up to some bound, and that bound depends entirely on 48. The exact (Clopper-Pearson) upper
limit says what that is, and the same arithmetic run backwards says how many callable genomes would be needed
before a prevalence of 1% or 5% could be ruled out. A panel that prints "0/48" beside "up to 7.4%" is saying
something true; one that prints "0%" is not.

**A2, partial pooling across groups.** Split a run by state and quarter and the cells become small, and small
cells swing. A beta-binomial fit asks whether the spread between groups is more than sampling noise, and
shrinks each group toward the common rate by how much the data support it being different. The raw x/n is
always kept beside the shrunk value: the shrunk number is for reading the pattern, never for making a claim
about one group.

Both work on counts that have already been through the disclosure rules, so nothing here can reveal a cell the
page withheld. Neither produces a p-value for a trend, and neither is a forecast.
"""
from __future__ import annotations

import math

# A group needs at least this many observations, and a fit needs at least this many such groups, before the
# shrinkage is anything other than the overall rate repeated back.
MIN_PER_GROUP = 5
MIN_GROUPS = 5


# ---------------------------------------------------------------- A1: what a zero does and does not say
def _binom_cdf(k: int, n: int, p: float) -> float:
    """P(X <= k) for X ~ Binomial(n, p), summed in log space so large n does not overflow."""
    if p <= 0:
        return 1.0
    if p >= 1:
        return 0.0 if k < n else 1.0
    total = 0.0
    log_p, log_q = math.log(p), math.log1p(-p)
    for i in range(0, k + 1):
        total += math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                          + i * log_p + (n - i) * log_q)
    return min(1.0, total)


def clopper_pearson(carriers: int, callable_n: int, level: float = 0.95) -> tuple:
    """The exact (Clopper-Pearson) interval for a share, as (low, high).

    Found by bisection on the binomial tail rather than by a beta quantile, so this module needs nothing but
    the standard library. The interval is conservative by construction: its coverage is at least `level`,
    which is the property wanted when the honest answer is "we cannot rule much out".
    """
    if callable_n <= 0:
        return 0.0, 1.0                                            # nothing was read: everything is possible
    carriers = max(0, min(int(carriers), int(callable_n)))
    alpha = 1.0 - level

    def bisect(f, rising: bool):
        """Root of a monotone f on [0, 1]. The two limits move in opposite directions, so the direction is
        stated rather than assumed: reading it off the sign alone is how a lower limit comes back as 1.0."""
        lo, hi = 0.0, 1.0
        for _ in range(200):
            mid = (lo + hi) / 2
            below = f(mid) < 0 if rising else f(mid) > 0
            if below:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    # P(X >= c) rises with p, so the lower limit is where it first reaches alpha/2; P(X <= c) falls with p,
    # so the upper limit is where it drops to alpha/2.
    low = 0.0 if carriers == 0 else bisect(lambda p: 1 - _binom_cdf(carriers - 1, callable_n, p) - alpha / 2, True)
    high = 1.0 if carriers == callable_n else bisect(lambda p: _binom_cdf(carriers, callable_n, p) - alpha / 2, False)
    return low, high


def genomes_needed(prevalence: float, confidence: float = 0.95) -> int:
    """How many callable genomes it takes to see at least one carrier, with `confidence`, at that prevalence.

    The familiar rule of three is this with prevalence 0.03: about 100 genomes. It is reported so a reader can
    answer "how much more sequencing would settle it?" without doing the arithmetic themselves.
    """
    if not 0 < prevalence < 1:
        return 0
    return int(math.ceil(math.log(1 - confidence) / math.log(1 - prevalence)))


def zero_carrier_bound(carriers: int, callable_n: int, level: float = 0.95,
                       reference: tuple = (0.01, 0.05)) -> dict:
    """What this count can and cannot rule out.

    Returns status, the exact interval, the rule-of-three cross-check where it applies, how many callable
    genomes would be needed to exclude each reference prevalence, and a sentence a panel can print.
    """
    n = int(callable_n or 0)
    c = int(carriers or 0)
    if n <= 0:
        return {"status": "not_assessed", "n": 0, "carriers": 0, "low": None, "high": None,
                "rule_of_three": None, "needed": {}, "sentence": "No genome could be read at this site, so nothing "
                "is ruled in or out here.", "exploratory": True}
    low, high = clopper_pearson(c, n, level)
    needed = {f"{p:.0%}": genomes_needed(p, level) for p in reference}
    rule = (3.0 / n) if c == 0 else None
    if c == 0:
        sentence = (f"No carrier among {n} readable genome(s). That is consistent with any prevalence up to "
                    f"{high:.1%}, so it is not the same as absence.")
        excluded = [p for p in reference if n >= genomes_needed(p, level)]
        if excluded:
            sentence += (" At this number of genomes a prevalence of "
                         + " or ".join(f"{p:.0%}" for p in excluded) + " would most likely have shown itself.")
        else:
            smallest = min(reference)
            sentence += (f" {needed[f'{smallest:.0%}']} readable genome(s) would be needed before even "
                         f"{smallest:.0%} could be ruled out.")
    else:
        sentence = (f"{c} of {n} readable genome(s): {c / n:.1%}, and the data are consistent with anything from "
                    f"{low:.1%} to {high:.1%}.")
    return {"status": "ok", "n": n, "carriers": c, "low": round(low, 6), "high": round(high, 6),
            "rule_of_three": (round(rule, 6) if rule is not None else None),
            "needed": needed, "level": level, "sentence": sentence, "exploratory": True}


# ---------------------------------------------------------------- A2: how much of the spread is real
def _beta_binomial_loglik(a: float, b: float, counts) -> float:
    if a <= 0 or b <= 0:
        return -math.inf
    total = 0.0
    for c, n in counts:
        total += (math.lgamma(n + 1) - math.lgamma(c + 1) - math.lgamma(n - c + 1)
                  + math.lgamma(c + a) + math.lgamma(n - c + b) - math.lgamma(n + a + b)
                  + math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b))
    return total


def _binomial_loglik(p: float, counts) -> float:
    if not 0 < p < 1:
        p = min(max(p, 1e-12), 1 - 1e-12)
    total = 0.0
    for c, n in counts:
        total += (math.lgamma(n + 1) - math.lgamma(c + 1) - math.lgamma(n - c + 1)
                  + c * math.log(p) + (n - c) * math.log1p(-p))
    return total


def fit_beta_binomial(counts, grid: int = 60) -> dict:
    """Fit Beta(a, b) to (carriers, callable) pairs by marginal likelihood.

    A coarse grid over the mean and the concentration, then a local refinement: with a handful of groups the
    likelihood is flat and a derivative-based search is more likely to wander than to help. The grid is over
    log-concentration because that is the parameter the data are least informative about.
    """
    usable = [(int(c), int(n)) for c, n in counts if int(n) > 0]
    if not usable:
        return {"a": None, "b": None, "loglik": None}
    total_c = sum(c for c, _ in usable)
    total_n = sum(n for _, n in usable)
    mean0 = min(max(total_c / total_n, 1e-4), 1 - 1e-4)
    best = None
    for log_k in [(-2 + 10 * i / grid) for i in range(grid + 1)]:            # concentration from ~0.14 to ~3000
        k = math.exp(log_k) * 10
        for mu in [min(max(mean0 * f, 1e-4), 1 - 1e-4) for f in (0.5, 0.75, 1.0, 1.5, 2.0)]:
            a, b = mu * k, (1 - mu) * k
            ll = _beta_binomial_loglik(a, b, usable)
            if best is None or ll > best[0]:
                best = (ll, a, b)
    ll, a, b = best
    for _ in range(200):                                                      # local refinement, coordinate-wise
        improved = False
        for scale in (1.3, 1.1, 1.02):
            for na, nb in ((a * scale, b), (a / scale, b), (a, b * scale), (a, b / scale)):
                cand = _beta_binomial_loglik(na, nb, usable)
                if cand > ll + 1e-9:
                    ll, a, b, improved = cand, na, nb, True
        if not improved:
            break
    return {"a": a, "b": b, "loglik": ll}


def shrink(groups: dict, level: float = 0.95, min_per_group: int = MIN_PER_GROUP,
           min_groups: int = MIN_GROUPS) -> dict:
    """Partial pooling of carrier shares across groups.

    `groups` maps a label to (carriers, callable). Returns the fitted beta-binomial, the intraclass
    correlation (how much of the spread survives as real difference), a likelihood-ratio test against one
    common rate, and per-group shrunk estimates with credible intervals beside the raw counts.

    The gate matters more than the arithmetic: with four groups of six, a fit will produce numbers, and those
    numbers will be the overall rate with decoration. The caller is told to show raw counts instead.
    """
    usable = {g: (int(c), int(n)) for g, (c, n) in groups.items() if int(n) >= min_per_group}
    if len(usable) < min_groups:
        return {"status": "insufficient", "groups": len(usable), "needed": min_groups,
                "need": (f"partial pooling needs at least {min_groups} groups with {min_per_group} or more readable "
                         f"genomes each; this run has {len(usable)}. Until then the raw counts are the honest view."),
                "rows": [], "exploratory": True}
    counts = list(usable.values())
    fit = fit_beta_binomial(counts)
    a, b = fit["a"], fit["b"]
    if not a or not b:
        return {"status": "insufficient", "groups": len(usable), "needed": min_groups,
                "need": "the pooled fit did not converge on these counts", "rows": [], "exploratory": True}

    total_c = sum(c for c, _ in counts)
    total_n = sum(n for _, n in counts)
    pooled = total_c / total_n if total_n else 0.0
    ll_bb = fit["loglik"]
    ll_bin = _binomial_loglik(pooled, counts)
    # The null sits on the boundary (infinite concentration), so the usual chi-square is conservative here;
    # the 50:50 mixture is the standard correction and is what the p-value below uses.
    stat = max(0.0, 2 * (ll_bb - ll_bin))
    p = 0.5 * _chi2_sf(stat, 1) + (0.5 if stat <= 0 else 0.0)
    icc = 1.0 / (a + b + 1.0)

    rows = []
    for label, (c, n) in sorted(usable.items()):
        post_a, post_b = c + a, n - c + b
        mean = post_a / (post_a + post_b)
        lo, hi = _beta_interval(post_a, post_b, level)
        rows.append({"group": label, "carriers": c, "callable": n,
                     "raw": (c / n if n else None), "shrunk": mean, "low": lo, "high": hi,
                     "pulled": abs(mean - (c / n if n else 0.0))})
    return {"status": "ok", "groups": len(usable), "a": a, "b": b, "pooled": pooled,
            "icc": icc, "lrt_stat": stat, "lrt_p": p, "rows": rows, "level": level, "exploratory": True}


def _chi2_sf(x: float, df: int = 1) -> float:
    """Upper tail of a chi-square with one degree of freedom, from the error function."""
    if x <= 0:
        return 1.0
    if df != 1:
        raise ValueError("only one degree of freedom is needed here")
    return math.erfc(math.sqrt(x / 2.0))


def _beta_interval(a: float, b: float, level: float = 0.95) -> tuple:
    """Equal-tailed credible interval of Beta(a, b), by bisection on its own cumulative function."""
    alpha = (1.0 - level) / 2.0

    def cdf(x):
        return _beta_cdf(x, a, b)

    def solve(target):
        lo, hi = 0.0, 1.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if cdf(mid) < target:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    return solve(alpha), solve(1 - alpha)


def _beta_cdf(x: float, a: float, b: float) -> float:
    """Regularised incomplete beta, by its continued fraction (Lentz), good to about 1e-12."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(a * math.log(x) + b * math.log1p(-x) - lbeta)
    if x > (a + 1) / (a + b + 2):
        return 1.0 - _beta_cdf(1 - x, b, a)
    tiny = 1e-30
    f, c, d = 1.0, 1.0, 0.0
    for i in range(0, 300):
        m = i // 2
        if i == 0:
            num = 1.0
        elif i % 2 == 0:
            num = (m * (b - m) * x) / ((a + 2 * m - 1) * (a + 2 * m))
        else:
            num = -((a + m) * (a + b + m) * x) / ((a + 2 * m) * (a + 2 * m + 1))
        d = 1.0 + num * d
        if abs(d) < tiny:
            d = tiny
        d = 1.0 / d
        c = 1.0 + num / c
        if abs(c) < tiny:
            c = tiny
        f *= c * d
        if abs(1.0 - c * d) < 1e-14:
            break
    return front * (f - 1.0) / a
