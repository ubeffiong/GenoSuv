"""C6 - does the trend have any skill, or is it a line through four points?

Every model in this project that fits a share against time can be extended one period forward. None of them
should be, unless something has checked whether the extension would have been right. A slope with an
interval that clears zero says the share moved; it says nothing about whether next quarter can be called.

So this scores the fit the way a forecast is scored, by walking it forward. For each period in turn, the
model is fitted on everything before it and asked for that period's share; the answer is compared with what
happened, using the Brier score and the logarithmic score. Both are proper, meaning a forecaster minimises
them by reporting what it actually believes rather than by hedging.

A score on its own is a number with no scale, so it is reported against two baselines that cost nothing:

* **persistence** - next period's share is this period's share. Hard to beat over short horizons, and the
  one most forecasts quietly fail to.
* **climatology** - next period's share is the average so far. What a model that has learned nothing from
  time still gets.

Skill is one minus the model's score over the baseline's: positive means better than the baseline, zero
means no better, negative means worse. A model that cannot beat persistence has no claim on the next period,
and that is a finding worth printing rather than hiding.

What this is not. It scores one-period-ahead predictions of a share of what was sequenced, on the periods
this run happens to hold - usually a handful. A model can score well on four quarters and be useless on the
fifth, and nothing here measures that. Scoring well does not make the quantity meaningful either: a share of
sequenced genomes is not incidence, so a well-calibrated forecast of it is a well-calibrated forecast of
sequencing, not of an epidemic.
"""
from __future__ import annotations

import math

MIN_HISTORY = 3                      # fewer points than this and the fit is drawing a line through noise
MIN_SCORED = 3                       # fewer scored periods than this and the comparison means nothing
EPS = 1e-6


def brier(forecast: float, successes: int, trials: int) -> float:
    """Mean squared error of the forecast against each genome's own outcome in that period."""
    if trials <= 0:
        return 0.0
    p = min(1 - EPS, max(EPS, float(forecast)))
    return (successes * (1 - p) ** 2 + (trials - successes) * p ** 2) / trials


def log_score(forecast: float, successes: int, trials: int) -> float:
    """Mean negative log-likelihood per genome; lower is better. Clipped, so a confident miss is finite."""
    if trials <= 0:
        return 0.0
    p = min(1 - EPS, max(EPS, float(forecast)))
    return -(successes * math.log(p) + (trials - successes) * math.log(1 - p)) / trials


def _fit_forecast(history) -> float | None:
    """A logistic fit of share on period index over `history`, extended one period forward."""
    from .modeling import logistic

    X, y = [], []
    for i, (successes, trials) in enumerate(history):
        X += [[float(i)]] * trials
        y += [1.0] * successes + [0.0] * (trials - successes)
    if not X or len(set(y)) < 2:
        return None
    got = logistic(X, y, names=["period"])
    a = float((got.get("intercept") or {}).get("coef", 0.0))
    b = float((got.get("period") or {}).get("coef", 0.0))
    z = a + b * len(history)
    return 1 / (1 + math.exp(-max(-30.0, min(30.0, z))))


def persistence(history) -> float | None:
    successes, trials = history[-1]
    return (successes / trials) if trials else None


def climatology(history) -> float | None:
    s = sum(a for a, _ in history)
    t = sum(b for _, b in history)
    return (s / t) if t else None


def backtest(series, min_history: int = MIN_HISTORY) -> dict:
    """Walk forward: fit on what came before each period, predict it, score the prediction.

    `series` is [(successes, trials)] in period order. Each period from `min_history` onward is predicted
    once, by the fit and by both baselines, so all three are scored on exactly the same periods.
    """
    rows = [(int(a), int(b)) for a, b in series if int(b) > 0]
    if len(rows) <= min_history:
        return {"status": "insufficient", "periods": len(rows), "needed": min_history + 1,
                "need": (f"scoring a one-period-ahead forecast needs more than {min_history} period(s) with "
                         f"genomes in them; this run has {len(rows)}."), "exploratory": True}
    scored, skipped = [], 0
    for t in range(min_history, len(rows)):
        history, (successes, trials) = rows[:t], rows[t]
        predictions = {"model": _fit_forecast(history), "persistence": persistence(history),
                       "climatology": climatology(history)}
        if any(v is None for v in predictions.values()):
            skipped += 1                                           # a period nothing could be fitted on
            continue
        scored.append({"index": t, "observed": round(successes / trials, 4), "trials": trials,
                       "forecast": {k: round(v, 4) for k, v in predictions.items()},
                       "brier": {k: round(brier(v, successes, trials), 6) for k, v in predictions.items()},
                       "log": {k: round(log_score(v, successes, trials), 6)
                               for k, v in predictions.items()}})
    if len(scored) < MIN_SCORED:
        return {"status": "insufficient", "periods": len(rows), "scored": len(scored), "skipped": skipped,
                "need": (f"only {len(scored)} period(s) could be scored, and a comparison against the "
                         f"baselines needs {MIN_SCORED}"), "exploratory": True}
    means = {}
    for rule in ("brier", "log"):
        means[rule] = {k: round(sum(r[rule][k] for r in scored) / len(scored), 6)
                       for k in ("model", "persistence", "climatology")}
    skill = {rule: {base: (round(1 - means[rule]["model"] / means[rule][base], 4)
                           if means[rule][base] > 0 else None)
                    for base in ("persistence", "climatology")}
             for rule in ("brier", "log")}
    beats = {base: all(means[rule]["model"] < means[rule][base] for rule in ("brier", "log"))
             for base in ("persistence", "climatology")}
    return {"status": "ok", "periods": len(rows), "scored": len(scored), "skipped": skipped,
            "rows": scored, "mean": means, "skill": skill, "beats": beats,
            "reading": ("the fit scores better than both doing nothing and assuming no change"
                        if beats["persistence"] and beats["climatology"] else
                        "the fit scores better than assuming no change, but not better than carrying the last "
                        "period forward" if beats["climatology"] else
                        "the fit scores better than carrying the last period forward, but not better than "
                        "assuming no change" if beats["persistence"] else
                        "the fit scores no better than either baseline, so it has no claim on the next "
                        "period"),
            "exploratory": True}


def calibration(rows, bins: int = 4) -> dict:
    """Were the forecasts the right size? Predicted share against observed, in bins of predicted.

    A model can score well and still be systematically over-confident; this is what shows that. The bins are
    coarse on purpose: with a handful of periods, finer bins describe noise.
    """
    if not rows:
        return {"status": "insufficient", "need": "nothing was scored", "exploratory": True}
    buckets: dict = {}
    for r in rows:
        p = float(r["forecast"]["model"])
        b = min(bins - 1, int(p * bins))
        got = buckets.setdefault(b, {"n": 0, "predicted": 0.0, "observed": 0.0, "trials": 0})
        got["n"] += 1
        got["predicted"] += p * r["trials"]
        got["observed"] += float(r["observed"]) * r["trials"]
        got["trials"] += r["trials"]
    out = []
    for b in sorted(buckets):
        got = buckets[b]
        out.append({"bin": f"{b / bins:.2f}-{(b + 1) / bins:.2f}", "periods": got["n"],
                    "genomes": got["trials"],
                    "predicted": round(got["predicted"] / got["trials"], 4) if got["trials"] else None,
                    "observed": round(got["observed"] / got["trials"], 4) if got["trials"] else None})
    gap = max((abs(r["predicted"] - r["observed"]) for r in out
               if r["predicted"] is not None and r["observed"] is not None), default=None)
    return {"status": "ok", "rows": out, "largest_gap": round(gap, 4) if gap is not None else None,
            "exploratory": True}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'series': [(successes, trials)] in period order}; params {'min_history', 'bins'}."""
    params = params or {}
    series = list(inputs.get("series") or ())
    if not series:
        return {"status": "insufficient", "need": "needs a share per period to score", "exploratory": True}
    got = backtest(series, min_history=int(params.get("min_history", MIN_HISTORY)))
    if got["status"] != "ok":
        return got
    got["calibration"] = calibration(got["rows"], bins=int(params.get("bins", 4)))
    return got
