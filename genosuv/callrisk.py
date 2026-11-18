"""Which positions of the reference are likely to be unreadable, and what about the sequence explains it.

The assessment funnel says, after the fact, that a marker could not be read in half the genomes. This asks the
question one step earlier: given what the sequence looks like around a position, how likely is it to be read
at all? A marker sitting in a GC-poor, homopolymer-ridden stretch that this protocol has never covered well is
a marker whose "0 of 40" means something quite different from one in a well-covered region.

The model is a logistic regression of the share of genomes that called each bin of the reference on features
of the reference sequence there: GC content, the longest homopolymer, and distance from the ends of the
segment, where coverage characteristically falls away. It is fitted per segment on the run's own evidence map,
so it describes this protocol rather than sequencing in general.

What it produces is a hint, not data. A predicted probability is drawn under the callable strip and labelled
as a prediction; the observed callable share stays the thing on the chart. The distinction matters because a
prediction that a site is risky is a reason to check it, never a reason to discount what was actually seen
there.
"""
from __future__ import annotations

import math

MIN_BINS = 20
MIN_SPREAD = 0.02          # if nearly every bin is called, there is no variation to explain
EDGE_WINDOW = 500          # bases from either end, where coverage characteristically falls away


def gc_fraction(seq: str) -> float:
    seq = (seq or "").upper()
    usable = [b for b in seq if b in "ACGT"]
    if not usable:
        return 0.0
    return sum(1 for b in usable if b in "GC") / len(usable)


def longest_homopolymer(seq: str) -> int:
    best = run = 0
    last = ""
    for base in (seq or "").upper():
        if base == last and base in "ACGT":
            run += 1
        else:
            run = 1 if base in "ACGT" else 0
            last = base
        best = max(best, run)
    return best


def features(reference: str, start: int, end: int, length: int) -> dict:
    """The sequence features of one bin, as fractions and counts a reader can check by eye."""
    window = (reference or "")[max(0, start - 1):end]
    centre = (start + end) / 2.0
    edge = min(centre, max(0.0, length - centre))
    return {"gc": gc_fraction(window),
            "homopolymer": float(longest_homopolymer(window)),
            "near_edge": 1.0 if edge <= EDGE_WINDOW else 0.0,
            "edge_distance": min(edge, 5000.0) / 1000.0}


def fit(bins, min_bins: int = MIN_BINS, ridge: float = 1.0) -> dict:
    """Fit callability against sequence features.

    `bins` are dicts with `called`, `genomes` and the feature values. The outcome is the share of genomes that
    called the bin, fitted as a binomial proportion: a bin that 40 of 50 genomes read is worth more than one
    that 4 of 5 did, and weighting by genomes is how that is said.
    """
    from .modeling import logistic

    usable = [b for b in bins if int(b.get("genomes") or 0) > 0]
    if len(usable) < min_bins:
        return {"status": "insufficient", "bins": len(usable), "needed": min_bins,
                "need": (f"a callable-risk model needs at least {min_bins} bins of the evidence map with genomes behind "
                         f"them; this segment has {len(usable)}."), "exploratory": True}
    shares = [float(b["called"]) / float(b["genomes"]) for b in usable]
    if max(shares) - min(shares) < MIN_SPREAD:
        return {"status": "insufficient", "bins": len(usable), "needed": min_bins,
                "need": ("every bin of this segment was called about equally often, so there is no variation in "
                         "callability for sequence features to explain. That is a good position to be in."),
                "exploratory": True}

    names = ["gc", "homopolymer", "near_edge"]
    # One row per genome-bin outcome would be the exact likelihood; expanding that is wasteful at 50 genomes
    # per bin, so each bin contributes one success row and one failure row, weighted by its counts.
    X, y, w = [], [], []
    for b in usable:
        row = [float(b["gc"]), float(b["homopolymer"]), float(b["near_edge"])]
        called = float(b["called"])
        missed = max(0.0, float(b["genomes"]) - called)
        if called:
            X.append(row)
            y.append(1)
            w.append(called)
        if missed:
            X.append(row)
            y.append(0)
            w.append(missed)
    # modeling.logistic has no weights, so a bin's rows are repeated in proportion to its counts, capped so a
    # deep run cannot blow the fit up. The cap keeps the relative weights, which is what the fit uses.
    scale = 20.0 / max(w) if max(w) > 20 else 1.0
    Xr, yr = [], []
    for row, label, weight in zip(X, y, w):
        for _ in range(max(1, int(round(weight * scale)))):
            Xr.append(row)
            yr.append(label)
    got = logistic(Xr, yr, names=names, ridge=ridge)
    coefs = {n: {"coef": round(got[n]["coef"], 4), "odds_ratio": round(got[n]["odds_ratio"], 4),
                 "p": got[n]["p"]} for n in names}
    b0 = got["intercept"]["coef"]

    def predict(b):
        z = b0 + sum(got[n]["coef"] * float(b[n]) for n in names)
        return 1 / (1 + math.exp(-max(-30.0, min(30.0, z))))

    rows = []
    for b in usable:
        p = predict(b)
        rows.append({"start": int(b["start"]), "end": int(b["end"]),
                     "observed": round(float(b["called"]) / float(b["genomes"]), 4),
                     "predicted": round(p, 4),
                     "risk": ("high" if p < 0.5 else "medium" if p < 0.8 else "low"),
                     "gc": round(float(b["gc"]), 3), "homopolymer": int(b["homopolymer"]),
                     "near_edge": bool(b["near_edge"])})
    observed = [r["observed"] for r in rows]
    predicted = [r["predicted"] for r in rows]
    return {"status": "ok", "bins": len(rows), "coefficients": coefs, "intercept": round(b0, 4),
            "rows": rows, "calibration": _calibration(observed, predicted),
            "risky": sum(1 for r in rows if r["risk"] != "low"), "exploratory": True}


def _calibration(observed, predicted) -> dict:
    """How closely the predictions track what happened: mean absolute error, and the two means side by side.

    A model that predicts the overall rate for every bin scores well on error and explains nothing, so the
    spread of the predictions is reported beside it. A flat prediction is visible as a spread near zero.
    """
    n = len(observed)
    if not n:
        return {}
    mae = sum(abs(o - p) for o, p in zip(observed, predicted)) / n
    mean_p = sum(predicted) / n
    spread = max(predicted) - min(predicted)
    return {"mean_absolute_error": round(mae, 4), "mean_observed": round(sum(observed) / n, 4),
            "mean_predicted": round(mean_p, 4), "prediction_spread": round(spread, 4)}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'reference': str, 'bins': rows of the site matrix for one segment}; params the gates."""
    params = params or {}
    reference = inputs.get("reference") or ""
    length = len(reference) or max((int(b.get("end") or 0) for b in inputs.get("bins", [])), default=0)
    prepared = []
    for b in inputs.get("bins", []):
        try:
            start, end = int(b["start"]), int(b["end"])
            genomes = float(b["genomes"])
        except (KeyError, TypeError, ValueError):
            continue
        if genomes <= 0:
            continue
        # The site matrix already reports both per position: `genomes` is the average number of genomes with
        # any evidence at a position in the bin, and `called_share` the share of those that called it. Taking
        # the raw `called` instead means dividing a per-bin total by a per-position count, which silently
        # inflates the share by the bin width.
        share = b.get("called_share")
        if share is None:
            width = max(1, end - start + 1)
            share = float(b.get("called", 0.0)) / (genomes * width) if genomes else 0.0
        share = min(1.0, max(0.0, float(share)))
        prepared.append(dict(features(reference, start, end, length), start=start, end=end,
                             called=share * genomes, genomes=genomes))
    return fit(prepared, min_bins=int(params.get("min_bins", MIN_BINS)), ridge=float(params.get("ridge", 1.0)))
