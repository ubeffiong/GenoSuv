"""Which genomes are unlike the rest, across all of their quality measures at once?

Every quality threshold in this pipeline looks at one number. A genome passes depth, passes breadth, passes
duplication, passes GC - and is still unlike every other genome in the run, because it is a little low on
all four at once in a way no single threshold notices. That combination is what this looks for.

It is unsupervised on purpose. `callrisk` already asks a supervised question - given these features, will
this position be callable - and answers it against a known outcome. There is no label for "this genome is
odd", so inventing one and training on it would be inventing the finding. What there is instead is a
distance: how far each genome sits from the middle of the run, measured in the units the run's own spread
provides, with the correlations between measures taken into account so that two features that always move
together are not counted twice.

Three things make that distance trustworthy rather than decorative.

**The middle is robust.** Centre and scale come from the median and the median absolute deviation, not the
mean and the standard deviation. One extreme genome inflates a standard deviation enough to hide itself,
which is the classic way an outlier detector misses the outlier it exists to find.

**Each genome is measured against the others, not against itself.** The centre and covariance used for a
genome are estimated with that genome left out. Otherwise an extreme genome drags the centre toward itself
and looks ordinary - masking, the same failure in a different place.

**An odd genome is usually an odd batch.** The most common reason a genome is unlike the rest is that it
came from a different run, kit or primer scheme. So where batches are known, the model reports whether the
flagged genomes are concentrated in one of them, with a permutation p-value. A flagged set that sits inside
one run is a statement about that run, not about those samples, and reading it the other way round gets
people to re-extract perfectly good material.

**What it cannot see.** A distance is measured against the other genomes, so a batch large enough to
redefine what usual looks like is not flagged at all: in testing, a shifted run of three genomes among
fifty is found and a shifted run of six is not, because by then the shifted genomes are each other's
neighbours. This finds the minority that differs, never a run that is wholly different, and the panel says
so rather than letting a clean result be read as a clean run.

What this is not. It is not a quality gate and nothing here fails a genome: the thresholds in the pipeline
decide that, and this looks at what passed them. A distance is not a reason - it says a genome is unusual,
never why - and the features that contributed most are offered as somewhere to start looking, not as a
diagnosis. With few genomes the estimate of how the measures vary together is poor, which is why the model
refuses below a floor rather than returning confident numbers from a handful of samples.
"""
from __future__ import annotations

import math
import random

import numpy as np

MIN_SAMPLES = 20
MIN_FEATURES = 2
MIN_PRESENT = 0.8                    # a feature missing in more than a fifth of genomes is not comparable
EXTRA_OVER_FEATURES = 5              # the covariance needs more genomes than measures, with room to spare
DEFAULT_ALPHA = 0.999                # the cut-off quantile, stated rather than tuned until something is found
DEFAULT_REPLICATES = 999
SHRINKAGE = 0.1                      # pulls the covariance toward a diagonal, so it stays invertible


def _num(value):
    try:
        got = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    return got if math.isfinite(got) else None


def features(rows, columns=None, min_present: float = MIN_PRESENT) -> dict:
    """Numeric columns worth comparing, as a matrix with the genomes that have them all.

    `rows` are dicts with an `id` (or `sample`/`genome`) and numeric quality measures. A column present in
    too few genomes is left out and named; a genome missing any kept column is left out and counted, because
    filling a gap with the median would place that genome at the centre by construction.
    """
    rows = [r for r in rows if r]
    if not rows:
        return {"status": "insufficient", "need": "no genomes were given", "names": [], "ids": []}
    keys = [k for k in dict.fromkeys(k for r in rows for k in r)
            if k not in ("id", "sample", "genome", "batch", "run")]
    wanted = list(columns) if columns else keys
    kept, dropped = [], []
    for k in wanted:
        present = sum(1 for r in rows if _num(r.get(k)) is not None)
        spread = {_num(r.get(k)) for r in rows if _num(r.get(k)) is not None}
        if present < min_present * len(rows):
            dropped.append({"name": k, "why": f"present in {present} of {len(rows)} genomes"})
        elif len(spread) < 2:
            dropped.append({"name": k, "why": "every genome has the same value, so it separates nothing"})
        else:
            kept.append(k)
    if len(kept) < MIN_FEATURES:
        return {"status": "insufficient", "names": kept, "dropped": dropped, "ids": [],
                "need": (f"{len(kept)} comparable quality measure(s) were found and at least {MIN_FEATURES} "
                         "are needed before genomes can be compared across them")}
    ids, matrix, incomplete = [], [], 0
    for r in rows:
        values = [_num(r.get(k)) for k in kept]
        if any(v is None for v in values):
            incomplete += 1
            continue
        ids.append(str(r.get("id") or r.get("sample") or r.get("genome") or f"row{len(ids) + 1}"))
        matrix.append(values)
    return {"status": "ok", "names": kept, "dropped": dropped, "ids": ids,
            "matrix": np.asarray(matrix, dtype=float), "incomplete": incomplete}


def robust_scale(X: np.ndarray) -> tuple:
    """Median and a median-absolute-deviation scale per column, so one extreme value cannot hide itself."""
    centre = np.median(X, axis=0)
    mad = np.median(np.abs(X - centre), axis=0) * 1.4826           # matched to a standard deviation
    floor = np.where(mad > 0, mad, np.std(X, axis=0))
    floor = np.where(floor > 0, floor, 1.0)
    return centre, floor


def _covariance(Z: np.ndarray, shrinkage: float = SHRINKAGE) -> np.ndarray:
    """Covariance pulled toward its own diagonal, so it inverts even when measures move together."""
    S = np.cov(Z, rowvar=False)
    S = np.atleast_2d(S)
    target = np.eye(S.shape[0]) * (np.trace(S) / max(S.shape[0], 1))
    return (1 - shrinkage) * S + shrinkage * target


def distances(X: np.ndarray, shrinkage: float = SHRINKAGE, leave_one_out: bool = True) -> np.ndarray:
    """Squared Mahalanobis distance per genome, each measured against the others.

    Leaving a genome out of its own centre and covariance is what stops an extreme genome from pulling the
    middle toward itself and so appearing ordinary.
    """
    n = X.shape[0]
    out = np.zeros(n)
    for i in range(n):
        rest = np.delete(X, i, axis=0) if (leave_one_out and n > 2) else X
        centre, scale = robust_scale(rest)
        Z = (rest - centre) / scale
        try:
            inverse = np.linalg.inv(_covariance(Z, shrinkage))
        except np.linalg.LinAlgError:
            inverse = np.eye(X.shape[1])
        z = (X[i] - centre) / scale
        out[i] = float(z @ inverse @ z)
    return out


def _chi2_quantile(p: float, df: int) -> float:
    """The value a chi-square with `df` degrees of freedom falls below with probability `p`, by bisection."""
    from .growth import _chi2_sf
    lo, hi = 0.0, max(10.0 * df, 10.0)
    while _chi2_sf(hi, df) > 1 - p:
        hi *= 2
        if hi > 1e6:
            break
    for _ in range(200):
        mid = (lo + hi) / 2
        if _chi2_sf(mid, df) > 1 - p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def contributors(x: np.ndarray, centre: np.ndarray, scale: np.ndarray, names) -> list:
    """Which measures put this genome where it is, largest first: somewhere to look, never a diagnosis."""
    z = (x - centre) / scale
    order = np.argsort(-np.abs(z))
    return [{"name": names[int(j)], "z": round(float(z[int(j)]), 2),
             "direction": "above" if z[int(j)] > 0 else "below"} for j in order[:3]]


def batch_concentration(flagged, batches, replicates: int = DEFAULT_REPLICATES, seed: int = 31) -> dict:
    """Are the flagged genomes concentrated in one batch more than chance would put them?

    `flagged` is a list of booleans, `batches` the batch of each genome in the same order.

    The statistic has to account for batch size, and the obvious one does not. "What share of the unusual
    genomes came from one batch" is maximised by whichever batch is biggest: with two flagged genomes among
    fifty from one run and four from another, both flags land in the big run almost every time, so a real
    batch effect in the small run scores p = 0.9. The statistic used instead is the largest standardised
    excess over batches, (observed - expected) / sqrt(expected), where expected is the batch's size times
    the overall flagged rate. That asks whether a batch holds more unusual genomes than its size implies,
    which is the actual question, and the permutation null over which genomes are flagged carries the
    multiplicity of looking at every batch.
    """
    pairs = [(f, str(b)) for f, b in zip(flagged, batches) if str(b or "").strip()]
    if not pairs or sum(1 for f, _ in pairs if f) < 2 or len({b for _, b in pairs}) < 2:
        return {"status": "insufficient",
                "need": "fewer than two flagged genomes, or only one batch, so concentration means nothing"}
    labels = [b for _, b in pairs]
    marks = [f for f, _ in pairs]

    sizes: dict = {}
    for batch in labels:
        sizes[batch] = sizes.get(batch, 0) + 1
    rate = sum(1 for f in marks if f) / len(marks)

    def excess(flags):
        counts: dict = {}
        for flag, batch in zip(flags, labels):
            if flag:
                counts[batch] = counts.get(batch, 0) + 1
        best, where = None, ""
        for batch, size in sizes.items():
            expected = size * rate
            if expected <= 0:
                continue
            got = (counts.get(batch, 0) - expected) / math.sqrt(expected)
            if best is None or got > best:
                best, where = got, batch
        return (best if best is not None else 0.0), where

    statistic, batch = excess(marks)
    rng = random.Random(seed)
    pool = list(marks)
    at_least = 0
    for _ in range(replicates):
        rng.shuffle(pool)
        if excess(pool)[0] >= statistic:
            at_least += 1
    p = (1 + at_least) / (replicates + 1)
    observed = sum(1 for f, b in zip(marks, labels) if f and b == batch)
    expected = sizes[batch] * rate
    return {"status": "ok", "batch": batch, "p": round(p, 5), "statistic": round(statistic, 3),
            "observed": observed, "expected": round(expected, 2), "batch_size": sizes[batch],
            "share": round(observed / max(sum(1 for f in marks if f), 1), 4),
            "flagged": sum(1 for f in marks if f), "batches": len(sizes),
            "concentrated": p <= 0.05,
            "reading": (f"{batch} holds {observed} of the unusual genomes where its size implies "
                        f"{expected:.1f} (p = {p:.3g}): this is a statement about that batch, not about "
                        "those samples"
                        if p <= 0.05 else
                        "no batch holds more unusual genomes than its size implies")}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'rows': [{id, batch, <numeric measures>}]}; params {'columns', 'alpha', 'shrinkage'}."""
    params = params or {}
    rows = list(inputs.get("rows") or ())
    got = features(rows, params.get("columns"))
    if got["status"] != "ok":
        return dict(got, exploratory=True)
    X, ids, names = got["matrix"], got["ids"], got["names"]
    n, p = X.shape
    if n < int(params.get("min_samples", MIN_SAMPLES)):
        return {"status": "insufficient", "genomes": n, "needed": int(params.get("min_samples", MIN_SAMPLES)),
                "need": (f"{n} genome(s) with every measure present is too few to say what usual looks like; "
                         f"{int(params.get('min_samples', MIN_SAMPLES))} are needed."),
                "names": names, "exploratory": True}
    if n < p + EXTRA_OVER_FEATURES:
        return {"status": "insufficient", "genomes": n, "measures": p,
                "need": (f"{n} genome(s) across {p} measures is too few to estimate how the measures vary "
                         f"together; at least {p + EXTRA_OVER_FEATURES} genomes are needed for this many"),
                "names": names, "exploratory": True}
    shrinkage = float(params.get("shrinkage", SHRINKAGE))
    d = distances(X, shrinkage=shrinkage)
    alpha = float(params.get("alpha", DEFAULT_ALPHA))
    cutoff = _chi2_quantile(alpha, p)
    centre, scale = robust_scale(X)
    flags = [bool(v > cutoff) for v in d]
    order = np.argsort(-d)
    rows_out = []
    for j in order:
        i = int(j)
        rows_out.append({"id": ids[i], "distance": round(float(d[i]), 3), "unusual": flags[i],
                         "contributors": contributors(X[i], centre, scale, names)})
    batches = {str(r.get("id") or r.get("sample") or r.get("genome") or ""): str(r.get("batch")
                                                                                 or r.get("run") or "")
               for r in rows}
    concentration = batch_concentration(flags, [batches.get(i, "") for i in ids],
                                        replicates=int(params.get("replicates", DEFAULT_REPLICATES)))
    flagged = sum(1 for f in flags if f)
    return {"status": "ok", "genomes": n, "measures": names, "incomplete": got["incomplete"],
            "dropped": got["dropped"], "cutoff": round(cutoff, 3), "alpha": alpha,
            "rows": rows_out, "flagged": flagged, "batch": concentration,
            "reading": (f"{flagged} of {n} genome(s) sit further from the middle of this run than "
                        f"{alpha:.1%} of genomes would if the measures behaved as they do here"
                        if flagged else
                        f"no genome sits further from the middle of this run than {alpha:.1%} of genomes "
                        "would, which is not the same as every genome being in order: a group large enough "
                        "to redefine the middle would not be flagged"),
            "exploratory": True}
