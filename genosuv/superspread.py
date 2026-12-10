"""Superspreading: do a few cases cause most onward transmission, and how sure can we be?

Input is who-infected-whom, from `transmission-run` (`transmission_links.tsv`) or any two-column edge list. Each sampled case gets an offspring
count; the counts are fitted with a negative binomial (mean R, dispersion k). Small k means a few cases cause most spread (k < 1: strong
superspreading; k near 1: geometric; k large: Poisson, no overdispersion). The share of cases responsible for 80% of onward infections is
reported too, as a direct reading that needs no model.

The interval is a bootstrap over cases. It is wide for fewer than about 50 cases, and the module says so instead of narrowing it.

What this does not do. The edges are INFERRED, not observed, and inference spreads offspring more evenly or more unevenly depending on the
method: k from an inferred tree is a hypothesis. Unsampled cases are invisible: a sampled case's infectees that were never sequenced are not
counted, so R and k are biased low and the share responsible is biased. The newest cases have not had time to infect anyone, which also biases R
down; `--exclude-recent` is not applied here, drop them from the edge list first. Lassa is mostly rodent-to-human spillover, so a person-to-person
offspring distribution describes only the chains that exist. Not validated on real chains.
"""
from __future__ import annotations

import math

import numpy as np

CAVEATS = [
    "Edges are inferred, not observed; k from an inferred tree is a hypothesis.",
    "Unsampled infectees are invisible, so R is biased low and k is uncertain in both directions.",
    "The newest cases have had little time to infect anyone; they pull R down.",
    "With fewer than about 50 cases the interval on k is very wide.",
]
MIN_CASES = 10


def offspring_counts(edges: list, min_probability: float = 0.0, ids: list | None = None) -> dict:
    """{case: number of infectees}. `edges` are dicts with 'infector' and 'infectee' (and optionally 'probability', 'best_for_infectee').
    'unsampled' infectors are ignored. Every case that appears as either end is counted, with 0 offspring when it infects nobody."""
    best, named = {}, set()
    for e in edges:
        a, b = str(e.get("infector", "")).strip(), str(e.get("infectee", "")).strip()
        unsampled = a.lower() in ("unsampled", "na", "none")
        if b:
            named.add(b)
        if a and not unsampled:
            named.add(a)
        if not a or not b or unsampled or a == b:
            continue
        try:
            p = float(e.get("probability", 1.0) or 1.0)
        except ValueError:
            p = 1.0
        if p < min_probability:
            continue
        if b not in best or p > best[b][1]:
            best[b] = (a, p)                         # one infector per infectee: the most probable one
    cases = set(ids or []) | named
    counts = {c: 0 for c in cases}
    for b, (a, _) in best.items():
        counts[a] += 1
    return counts


def _nb_loglik(x: np.ndarray, m: float, k: float) -> float:
    from math import lgamma
    return float(sum(lgamma(xi + k) - lgamma(k) - lgamma(xi + 1) + k * math.log(k / (k + m)) + xi * math.log(m / (k + m)) for xi in x))


def fit_nb(x) -> dict:
    """{'mean', 'k'} with k = inf when the counts are not overdispersed (variance <= mean). The mean is the sample mean (its MLE)."""
    x = np.asarray(x, float)
    m = float(x.mean())
    if m <= 0:
        return {"mean": 0.0, "k": math.inf}
    if x.var(ddof=1) <= m or x.size < 2:
        return {"mean": m, "k": math.inf}
    lo, hi = math.log(0.01), math.log(1000.0)
    g = (math.sqrt(5) - 1) / 2
    f = lambda t: _nb_loglik(x, m, math.exp(t))             # noqa: E731 (a one-line objective)
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    for _ in range(60):
        if f(c) > f(d):
            b = d
        else:
            a = c
        c, d = b - g * (b - a), a + g * (b - a)
    k = math.exp((a + b) / 2)
    return {"mean": m, "k": k if k < 999 else math.inf}


def share_for(x, fraction: float = 0.8) -> float:
    """Smallest share of cases that together account for `fraction` of all onward infections (0 if there are none)."""
    x = np.sort(np.asarray(x, float))[::-1]
    tot = x.sum()
    if tot <= 0:
        return 0.0
    need = np.searchsorted(np.cumsum(x), fraction * tot - 1e-12) + 1
    return float(need) / x.size


def analyse(counts: dict, n_boot: int = 500, seed: int = 1) -> dict:
    x = np.array(list(counts.values()), float)
    if x.size < MIN_CASES:
        return {"status": f"{x.size} case(s) in the edge list: at least {MIN_CASES} are needed", "caveats": CAVEATS}
    fit = fit_nb(x)
    rng = np.random.default_rng(seed)
    ks, ms, sh = [], [], []
    for _ in range(max(n_boot, 0)):
        s = rng.choice(x, x.size, replace=True)
        f = fit_nb(s)
        ks.append(f["k"])
        ms.append(f["mean"])
        sh.append(share_for(s))
    q = lambda v, p: float(np.quantile(v, p)) if v else float("nan")        # noqa: E731
    k_fin = [k for k in ks if math.isfinite(k)]
    share = share_for(x)
    res = {"status": "ok", "cases": int(x.size), "transmitters": int((x > 0).sum()), "edges": int(x.sum()),
           "R_mean": round(fit["mean"], 3), "R_lo": round(q(ms, 0.025), 3), "R_hi": round(q(ms, 0.975), 3),
           "k": fit["k"] if math.isinf(fit["k"]) else round(fit["k"], 3),
           "k_lo": round(q(k_fin, 0.025), 3) if k_fin else "", "k_hi": ("inf" if len(k_fin) < len(ks) * 0.975 else round(q(k_fin, 0.975), 3)) if ks else "",
           "share_of_cases_for_80pct": round(share, 3), "share_lo": round(q(sh, 0.025), 3), "share_hi": round(q(sh, 0.975), 3),
           "max_offspring": int(x.max()), "bootstrap": n_boot, "caveats": CAVEATS}
    k = fit["k"]
    if math.isinf(k):
        res["reading"] = "no overdispersion detectable: transmission looks even, or there are too few edges to see otherwise"
    elif k < 0.3:
        res["reading"] = "strong overdispersion: a small share of cases accounts for most onward infections"
    elif k < 1.0:
        res["reading"] = "moderate overdispersion: transmission is uneven"
    else:
        res["reading"] = "mild or no overdispersion"
    if x.size < 50:
        res["reading"] += "; with fewer than 50 cases the interval is very wide"
    return res
