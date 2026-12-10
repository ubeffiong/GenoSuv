"""Validation harness for any predictive model in GenoSuv: splits that cannot leak, honest scores, and a baseline.

A model that looks good because near-identical isolates sit on both sides of the split, or because it was
scored on the data it was fitted to, is worse than no model. Everything a model needs to be believed lives
here, pure numpy, so a model can be added later without redoing the discipline:

* `temporal_split`, `group_split`, `leakage_free_folds`: hold out by time, by place, or by genetic cluster.
* `leakage_report`: how many test items have a near-identical twin in the training set.
* `brier`, `calibration`: whether a stated probability means what it says.
* `bootstrap_ci`: an interval on any score.
* `compare_to_baseline`: a model is reported only next to the simplest alternative (the majority class, or
  the base rate), on the same held-out items.

Nothing here fits a model. It never reads patient data by itself; callers pass arrays.
"""
from __future__ import annotations

import numpy as np


def temporal_split(times, cutoff):
    """Train on everything dated before `cutoff`, test on the rest. Undated items are in neither."""
    tr, te = [], []
    for i, t in enumerate(times):
        if t is None or t != t:
            continue
        (tr if t < cutoff else te).append(i)
    return tr, te


def group_split(groups, held_out):
    """Hold out whole groups (for example states). `held_out` is a set of group labels."""
    held = set(held_out)
    tr = [i for i, g in enumerate(groups) if g not in held]
    te = [i for i, g in enumerate(groups) if g in held]
    return tr, te


def clusters_from_distance(dist, threshold):
    """Single-linkage clusters of a square distance matrix (list of lists or array); NaN is 'unknown, not close'."""
    d = np.asarray(dist, dtype=float)
    n = len(d)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i in range(n):
        for j in range(i + 1, n):
            if d[i, j] == d[i, j] and d[i, j] <= threshold:
                parent[find(i)] = find(j)
    roots = {}
    return [roots.setdefault(find(i), len(roots)) for i in range(n)]


def leakage_free_folds(cluster_ids, k=5, seed=0):
    """k folds where a genetic cluster is never split across folds. Returns a list of (train, test) index lists."""
    ids = sorted(set(cluster_ids))
    rng = np.random.default_rng(seed)
    rng.shuffle(ids)
    k = max(2, min(k, len(ids)))
    fold_of = {c: n % k for n, c in enumerate(ids)}
    out = []
    for f in range(k):
        te = [i for i, c in enumerate(cluster_ids) if fold_of[c] == f]
        tr = [i for i, c in enumerate(cluster_ids) if fold_of[c] != f]
        if te and tr:
            out.append((tr, te))
    return out


def leakage_report(dist, train, test, threshold):
    """Share of test items that have a training item within `threshold`. Above a few percent, the score is inflated."""
    d = np.asarray(dist, dtype=float)
    if not len(train) or not len(test):
        return {"n_test": len(test), "twins": 0, "share": None}
    sub = d[np.ix_(test, train)]
    twins = int(np.sum(np.any((sub == sub) & (sub <= threshold), axis=1)))
    return {"n_test": len(test), "twins": twins, "share": round(twins / len(test), 4)}


def brier(p, y):
    p, y = np.asarray(p, float), np.asarray(y, float)
    return float(np.mean((p - y) ** 2)) if len(p) else float("nan")


def calibration(p, y, bins=10):
    """Reliability bins and the expected calibration error. Empty bins are omitted, not zero-filled."""
    p, y = np.asarray(p, float), np.asarray(y, float)
    edges = np.linspace(0, 1, bins + 1)
    rows, ece = [], 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (p >= lo) & ((p < hi) if hi < 1 else (p <= hi))
        if not m.any():
            continue
        rows.append({"lo": float(lo), "hi": float(hi), "n": int(m.sum()), "mean_p": float(p[m].mean()), "observed": float(y[m].mean())})
        ece += m.sum() / len(p) * abs(p[m].mean() - y[m].mean())
    return {"bins": rows, "ece": float(ece) if len(p) else float("nan")}


def bootstrap_ci(score_fn, *arrays, n=500, seed=0, alpha=0.05):
    """Percentile interval for `score_fn(*arrays)` resampling items together. Fixed seed: reruns are identical."""
    arrs = [np.asarray(a) for a in arrays]
    m = len(arrs[0])
    if m < 2:
        return None
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        idx = rng.integers(0, m, m)
        try:
            vals.append(score_fn(*[a[idx] for a in arrs]))
        except (ValueError, ZeroDivisionError):
            continue
    if not vals:
        return None
    lo, hi = np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return [float(lo), float(hi)]


def compare_to_baseline(p, y):
    """Model Brier against the constant base-rate predictor on the same items. `beats_baseline` is the only claim made."""
    p, y = np.asarray(p, float), np.asarray(y, float)
    if len(y) == 0:
        return {"n": 0, "model": None, "baseline": None, "beats_baseline": None}
    base = brier(np.full(len(y), y.mean()), y)
    mod = brier(p, y)
    return {"n": int(len(y)), "model": round(mod, 4), "baseline": round(base, 4), "beats_baseline": bool(mod < base),
            "interval": bootstrap_ci(lambda a, b: brier(a, b) - brier(np.full(len(b), b.mean()), b), p, y)}


def min_events_ok(y, predictors, per_predictor=10):
    """Events-per-predictor rule: refuse to claim a fitted effect when the smaller class is too small."""
    y = np.asarray(y)
    events = int(min(np.sum(y == 1), np.sum(y == 0))) if len(y) else 0
    return {"events": events, "predictors": predictors, "ok": events >= per_predictor * max(1, predictors)}
