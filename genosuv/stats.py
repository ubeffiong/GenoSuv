"""Small, dependency-free statistics used by the surveillance reports."""
from __future__ import annotations

import math
import random
from collections import Counter


def mean(x):
    return sum(x) / len(x) if x else float("nan")


def median(x):
    s = sorted(x)
    n = len(s)
    if not n:
        return float("nan")
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def quantile(x, q):
    s = sorted(x)
    if not s:
        return float("nan")
    pos = (len(s) - 1) * q
    lo, hi = int(math.floor(pos)), int(math.ceil(pos))
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def _rank(x):
    order = sorted(range(len(x)), key=lambda i: x[i])
    ranks = [0.0] * len(x)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and x[order[j + 1]] == x[order[i]]:
            j += 1
        r = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = r
        i = j + 1
    return ranks


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = mean(x), mean(y)
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def spearman(x, y, n_perm: int = 5000, seed: int = 1):
    """Spearman rho with permutation p-value (two-sided)."""
    pairs = [(a, b) for a, b in zip(x, y) if a is not None and b is not None and a == a and b == b]
    n = len(pairs)
    if n < 4:
        return {"n": n, "rho": float("nan"), "p": float("nan")}
    xs, ys = [p[0] for p in pairs], [p[1] for p in pairs]
    rx = _rank(xs)
    ry = _rank(ys)
    rho = pearson(rx, ry)
    if rho != rho:
        return {"n": n, "rho": rho, "p": float("nan")}
    rnd = random.Random(seed)
    cnt = 0
    ry2 = ry[:]
    for _ in range(n_perm):
        rnd.shuffle(ry2)
        if abs(pearson(rx, ry2)) >= abs(rho) - 1e-12:
            cnt += 1
    return {"n": n, "rho": rho, "p": (cnt + 1) / (n_perm + 1)}


def mann_whitney(a, b):
    """Two-sided Mann-Whitney U (normal approx with tie correction)."""
    a = [v for v in a if v == v]
    b = [v for v in b if v == v]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return {"n1": n1, "n2": n2, "U": float("nan"), "p": float("nan")}
    allv = a + b
    ranks = _rank(allv)
    r1 = sum(ranks[:n1])
    u1 = r1 - n1 * (n1 + 1) / 2
    n = n1 + n2
    ties = Counter(allv)
    tcorr = sum(t ** 3 - t for t in ties.values())
    sd = math.sqrt(n1 * n2 / 12 * ((n + 1) - tcorr / (n * (n - 1)))) if n > 1 else 0
    if sd == 0:
        return {"n1": n1, "n2": n2, "U": u1, "p": float("nan")}
    z = (u1 - n1 * n2 / 2) / sd
    p = math.erfc(abs(z) / math.sqrt(2))
    return {"n1": n1, "n2": n2, "U": u1, "z": z, "p": p}


def _logc(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact(a, b, c, d):
    """Two-sided Fisher exact for [[a,b],[c,d]] plus odds ratio (Haldane-corrected if zero)."""
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d

    def pr(x):
        return math.exp(_logc(r1, x) + _logc(r2, c1 - x) - _logc(n, c1))

    obs = pr(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    p = sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= obs * (1 + 1e-9))
    aa, bb, cc, dd = (a, b, c, d) if min(a, b, c, d) > 0 else (a + .5, b + .5, c + .5, d + .5)
    return {"p": min(1.0, p), "odds_ratio": (aa * dd) / (bb * cc)}


def mcnemar_exact(b: int, c: int) -> dict:
    """Exact McNemar for paired before-and-after data: `b` and `c` are the discordant pairs.

    Only the pairs that changed carry information. A pair that was a carrier both times, or neither time,
    says nothing about change, so the test is a two-sided binomial on b against b + c with p = 0.5. The exact
    form is used rather than the chi-square approximation because the discordant counts here are small, which
    is exactly where the approximation is worst.

    Returns p, the discordant counts, and the odds ratio b/c (Haldane-corrected when either is zero), which
    describes direction only: it is a ratio of changes, not a risk.
    """
    n = b + c
    if n == 0:
        return {"p": 1.0, "b": 0, "c": 0, "discordant": 0, "odds_ratio": None}
    k = min(b, c)
    tail = sum(math.exp(_logc(n, i) - n * math.log(2)) for i in range(0, k + 1))
    p = min(1.0, 2 * tail)
    bb, cc = (b, c) if min(b, c) > 0 else (b + .5, c + .5)
    return {"p": p, "b": b, "c": c, "discordant": n, "odds_ratio": bb / cc}


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, centre - half), min(1.0, centre + half))


def summarize(x):
    x = [v for v in x if v == v]
    if not x:
        return {"n": 0}
    return {"n": len(x), "mean": mean(x), "median": median(x), "q1": quantile(x, .25),
            "q3": quantile(x, .75), "min": min(x), "max": max(x)}
