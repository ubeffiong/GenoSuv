"""Serial-interval PROXY from onset gaps between genetically close pairs (model C8, exploratory).

Question: what range of onset-to-onset gaps fits pairs of people whose viruses are nearly identical, once the gaps that close
pairs show by chance are allowed for?  The answer is a proxy for the magnitude of the serial interval, not the serial interval.

How it works
  1. Pairs.  Each dated person is paired with their closest genetic neighbour(s) within `snp_threshold` SNPs ("nearest", default), or
     with every person within the threshold ("all", a sensitivity run).  Ties share one unit of weight.
  2. Background.  The gaps between pairs that are NOT close (more than `far_factor` x the threshold apart) give the gap distribution
     expected when nothing links two people.  It is taken as a smoothed empirical distribution, not assumed.
  3. Mixture.  A close pair's |gap| is a mix of the background and a gamma "linked" component.  EM fits the mix share and the gamma
     mean and SD (weighted moments with a rounding correction; no SciPy).
  4. Test.  H0: close pairs show the same gaps as chance.  Onset dates are permuted among the dated people (the pair structure is
     kept, so people appearing in several pairs are not treated as independent) and the median close-pair gap compared.
  5. Uncertainty.  A bootstrap over PEOPLE (a pair counts as often as both ends are drawn), not over pairs.

Gaps are absolute because the direction of transmission is unknown, so a negative serial interval cannot be told from a positive one.
What this is NOT: a serial interval.  A person's closest genetic neighbour is often a sibling case from a shared source (or a
rodent-to-human spillover cluster, for Lassa), not the infector; that makes gaps larger than the true interval for a clustered
outbreak and smaller when sampling is dense.  The default serial interval in the epidemic models stays in place unless every gate
passes, and even then it is a suggestion for a person to read, never a silent replacement.
"""
from __future__ import annotations

import datetime as dt
import math

import numpy as np

from .epimodels import gamma_cdf

MIN_PAIRS = 30             # weighted close pairs
MIN_PEOPLE = 20            # distinct people in the close pairs
MIN_BACKGROUND = 100       # far pairs needed to describe chance
MAX_GAP = 365
DEFAULTS = dict(snp_threshold=2, far_factor=3, pairing="nearest", perms=999, boot=200, seed=1, alpha=0.05, min_share=0.2)
ID_COLUMNS = ("sample_id", "key", "lab_id", "id")


def _day(s):
    try:
        return dt.date.fromisoformat(str(s).strip()[:10]).toordinal()
    except (ValueError, TypeError):
        return None


def _id_column(rows):
    for c in ID_COLUMNS:
        if rows and c in rows[0]:
            return c
    return None


def discretised_gamma(mean: float, sd: float, top: int = MAX_GAP) -> np.ndarray:
    """pmf over whole-day gaps 0..top; day g takes the mass of (g-0.5, g+0.5], day 0 takes (0, 0.5]."""
    k, theta = (mean / sd) ** 2, sd * sd / mean
    cdf = np.array([gamma_cdf(g + 0.5, k, theta) for g in range(top + 1)])
    p = np.diff(np.concatenate([[0.0], cdf]))
    p = np.maximum(p, 1e-300)
    return p / p.sum()


def background_pmf(gaps, top: int = MAX_GAP) -> np.ndarray:
    """Empirical pmf of background gaps, smoothed with a small add-constant so no day has zero chance."""
    c = np.bincount(np.clip(np.asarray(gaps, dtype=int), 0, top), minlength=top + 1).astype(float)
    p = c + 0.5 / (top + 1)
    return p / p.sum()


def fit_mixture(gaps, weights, bg: np.ndarray, iters: int = 200, tol: float = 1e-7):
    """EM for  f(g) = share * Gamma(mean, sd) + (1 - share) * background(g).  -> dict(share, mean, sd, loglik, converged)."""
    g = np.asarray(gaps, dtype=float)
    w = np.asarray(weights, dtype=float)
    gi = np.clip(g.astype(int), 0, len(bg) - 1)
    if w.sum() <= 0:
        return None
    mean = max(float(np.average(g, weights=w)), 1.0)
    sd = max(float(np.sqrt(np.average((g - mean) ** 2, weights=w))), 1.0)
    share, last, ok = 0.5, -math.inf, False
    for _ in range(iters):
        h = discretised_gamma(mean, sd, len(bg) - 1)
        a = share * h[gi]
        b = (1.0 - share) * bg[gi]
        r = a / (a + b)
        loglik = float(np.sum(w * np.log(a + b)))
        share = float(np.clip(np.average(r, weights=w), 1e-4, 1 - 1e-4))
        rw = r * w
        if rw.sum() <= 0:
            break
        mean = max(float(np.average(g, weights=rw)), 0.5)
        var = float(np.average((g - mean) ** 2, weights=rw)) - 1.0 / 12.0      # rounding of whole days
        sd = max(math.sqrt(max(var, 0.25)), 0.5)
        if abs(loglik - last) < tol * max(1.0, abs(loglik)):
            ok = True
            break
        last = loglik
    return {"share": share, "mean": mean, "sd": sd, "loglik": loglik, "converged": ok}


def _pairs(ids, onset, dist, threshold, far, pairing):
    """-> (close: [(i, j, weight)], background gaps ndarray, distinct people in close pairs). dist: {(a, b): snps}."""
    idx = {p: n for n, p in enumerate(ids)}
    close, far_gaps = [], []
    best: dict = {}
    for (a, b), d in dist.items():
        if a not in idx or b not in idx or a == b:
            continue
        i, j = idx[a], idx[b]
        if d >= far:
            far_gaps.append(abs(onset[i] - onset[j]))
        elif d <= threshold:
            if pairing == "all":
                close.append((i, j, 1.0))
            else:
                for u, v in ((i, j), (j, i)):
                    cur = best.get(u)
                    if cur is None or d < cur[0]:
                        best[u] = (d, [v])
                    elif d == cur[0]:
                        cur[1].append(v)
    if pairing != "all":
        seen: dict = {}
        for u, (d, vs) in best.items():
            for v in vs:
                key = (min(u, v), max(u, v))
                seen[key] = seen.get(key, 0.0) + 1.0 / len(vs)      # each person gives one unit, shared over ties
        close = [(i, j, w) for (i, j), w in seen.items()]
    people = {x for i, j, _ in close for x in (i, j)}
    return close, np.asarray(far_gaps, dtype=int), len(people)


def estimate(close, onset, bg, boot: int, seed: int, perms: int, n_people: int):
    """Fit, permutation test and a person-level bootstrap. `close` is [(i, j, weight)] over indices into `onset`."""
    rng = np.random.default_rng(seed)
    onset = np.asarray(onset, dtype=int)
    I = np.array([c[0] for c in close])
    J = np.array([c[1] for c in close])
    W = np.array([c[2] for c in close], dtype=float)
    gaps = np.abs(onset[I] - onset[J])
    keep = gaps <= MAX_GAP
    fit = fit_mixture(gaps[keep], W[keep], bg)
    if fit is None:
        return None

    def wmedian(x, w):
        o = np.argsort(x)
        c = np.cumsum(w[o])
        return float(x[o][np.searchsorted(c, c[-1] / 2.0)])

    obs = wmedian(gaps[keep], W[keep])
    people = np.array(sorted({*I.tolist(), *J.tolist()}))
    all_people = np.arange(onset.size)
    ge = 0
    for _ in range(perms):
        perm = rng.permutation(onset)
        g = np.abs(perm[I] - perm[J])
        k = g <= MAX_GAP
        if k.any() and wmedian(g[k], W[k]) <= obs:
            ge += 1
    p = (ge + 1) / (perms + 1)
    means, sds, shares = [], [], []
    for _ in range(boot):
        draw = np.bincount(rng.choice(all_people, size=all_people.size, replace=True), minlength=all_people.size)
        wt = W * draw[I] * draw[J]
        m = (wt > 0) & keep
        if wt[m].sum() < 5:
            continue
        f = fit_mixture(gaps[m], wt[m], bg, iters=60)
        if f:
            means.append(f["mean"]); sds.append(f["sd"]); shares.append(f["share"])

    def ci(v):
        return [round(float(np.percentile(v, 2.5)), 2), round(float(np.percentile(v, 97.5)), 2)] if len(v) >= 20 else None

    return {"fit": fit, "median_gap": obs, "p_perm": p, "ci": {"mean": ci(means), "sd": ci(sds), "share": ci(shares)},
            "boot_used": len(means), "weighted_pairs": float(W[keep].sum()), "people": int(people.size)}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs: rows (sample table with an onset_date), distances ({(a, b): snps}, or rows with a, b, snps).
    -> status ok | insufficient | not_assessed, and the proxy with its uncertainty."""
    c = {**DEFAULTS, **(params or {})}
    rows = inputs.get("rows") or []
    col = _id_column(rows)
    dist = inputs.get("distances") or {}
    if isinstance(dist, list):
        dist = {(r["a"], r["b"]): int(float(r["snps"])) for r in dist if str(r.get("snps", "")) != ""}
    if not rows or col is None or not any("onset_date" in r for r in rows):
        return {"status": "not_assessed", "need": "a sample table with an onset_date and a sample id column", "n": 0}
    if not dist:
        return {"status": "not_assessed", "need": "pairwise SNP distances between the samples", "n": 0}
    ids, onset = [], []
    for r in rows:
        d = _day(r.get("onset_date"))
        if d is not None and r.get(col):
            ids.append(str(r[col])); onset.append(d)
    if len(set(ids)) != len(ids):
        return {"status": "not_assessed", "need": "one row per person: the sample id column has duplicates", "n": len(ids)}
    far = int(c["snp_threshold"] * c["far_factor"]) + 1
    close, far_gaps, people = _pairs(ids, onset, dist, c["snp_threshold"], far, c["pairing"])
    weighted = sum(w for _, _, w in close)
    base = {"n": round(weighted, 1), "people": people, "background_pairs": int(far_gaps.size),
            "min_pairs": MIN_PAIRS, "parameters": {k: c[k] for k in DEFAULTS}}
    if weighted < MIN_PAIRS or people < MIN_PEOPLE:
        return {**base, "status": "insufficient",
                "need": f"{weighted:.0f} close pairs among {people} people with onset dates; at least {MIN_PAIRS} pairs among "
                        f"{MIN_PEOPLE} people are needed (a pair is two people within {c['snp_threshold']} SNPs)"}
    if far_gaps.size < MIN_BACKGROUND:
        return {**base, "status": "insufficient",
                "need": f"only {far_gaps.size} pairs more than {far - 1} SNPs apart to describe chance; at least {MIN_BACKGROUND} needed"}
    bg = background_pmf(far_gaps)
    got = estimate(close, onset, bg, c["boot"], c["seed"], c["perms"], people)
    if got is None:
        return {**base, "status": "insufficient", "need": "no close pair had an onset gap inside a year"}
    f = got["fit"]
    separated = got["p_perm"] < c["alpha"] and f["share"] >= c["min_share"] and f["converged"]
    return {**base, "status": "ok",
            "estimates": {"linked_share": round(f["share"], 3), "mean_days": round(f["mean"], 2), "sd_days": round(f["sd"], 2),
                          "median_gap_days": got["median_gap"]},
            "intervals": {k: v for k, v in got["ci"].items()},
            "tests": {"p_close_pairs_closer_than_chance": round(got["p_perm"], 4), "permutations": c["perms"]},
            "converged": bool(f["converged"]), "bootstrap_used": got["boot_used"],
            "separated_from_chance": bool(separated),
            "suggest_replacing_default": bool(separated and got["ci"]["mean"] is not None),
            "caveats": ["A proxy for the size of the onset-to-onset gap, not the serial interval: the direction of transmission is unknown, "
                        "so gaps are absolute.",
                        "A closest genetic neighbour is often a case from the same source rather than the infector; for a clustered "
                        "outbreak or rodent spillover this inflates the gap.",
                        "The interval is a bootstrap over people; it does not include error in onset dates.",
                        "The default serial interval stays in place; this is a figure for a person to read."]}


CAVEAT = ("Exploratory proxy built from onset gaps between genetically close pairs; it is not a serial interval, and the "
          "defaults in the epidemic models are not replaced by it.")


def write(res: dict, outdir) -> None:
    """One-row summary table the dashboard can read."""
    from pathlib import Path

    from . import metadata
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    e, ci = res.get("estimates") or {}, res.get("intervals") or {}
    row = {"status": res["status"], "weighted_pairs": res.get("n", ""), "people": res.get("people", ""),
           "background_pairs": res.get("background_pairs", ""), "linked_share": e.get("linked_share", ""),
           "mean_days": e.get("mean_days", ""), "mean_ci": "-".join(map(str, ci["mean"])) if ci.get("mean") else "",
           "sd_days": e.get("sd_days", ""), "median_gap_days": e.get("median_gap_days", ""),
           "p_vs_chance": (res.get("tests") or {}).get("p_close_pairs_closer_than_chance", ""),
           "separated_from_chance": res.get("separated_from_chance", ""), "pairing": (res.get("parameters") or {}).get("pairing", ""),
           "need": res.get("need", ""), "note": CAVEAT}
    metadata.write_tsv([row], out / "serial_interval_proxy.tsv")
