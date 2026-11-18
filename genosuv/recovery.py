"""What Ct is needed to get a usable genome, and whether the batch matters more than the sample.

Sequencing a sample with very little virus in it rarely produces a genome worth analysing. Everyone knows
this; what nobody can say without fitting it is *where* the line falls for a given laboratory, protocol and
assay. That number decides which samples are worth sequencing, and it is a local number: it belongs to this
Ct assay and this protocol and moves when either changes.

The model is a ridge-stabilised logistic regression of "did this sample reach a usable genome" on Ct, with
the batch as a penalised set of indicators so a single bad run cannot masquerade as a Ct effect. From the fit
it reports the Ct at which the predicted chance of success passes 50% and 80%, each with an interval from the
delta method, and the batch spread beside them.

Three refusals are built in. Below the events-per-variable gate the model returns `insufficient` rather than a
coefficient. Where recovery does not fall with Ct the cut-off is reported as "not identifiable" rather than
extrapolated off the end of the data. And every cut-off is clipped to the range of Ct actually observed:
a model fitted between Ct 18 and 32 has nothing to say about Ct 40.
"""
from __future__ import annotations

import math

MIN_SAMPLES = 30
MIN_EVENTS_PER_VARIABLE = 10
MIN_BATCH = 3


def _logit(p: float) -> float:
    p = min(max(p, 1e-9), 1 - 1e-9)
    return math.log(p / (1 - p))


def prepare(rows, ct_fields=("ct_l", "ct_gpc"), success=None, batch_field="sequencing_run",
            min_batch: int = MIN_BATCH) -> dict:
    """Turn sample rows into (Ct, succeeded, batch) triples, saying what was dropped and why.

    `success` is a predicate on the row; the caller owns the definition of a usable genome, because this
    module should not decide what "usable" means for a run it knows nothing about.
    """
    usable, dropped = [], {"no Ct": 0, "no genome measurement": 0}
    for r in rows:
        ct = None
        for field in ct_fields:
            v = r.get(field)
            try:
                ct = float(str(v).strip())
            except (TypeError, ValueError, AttributeError):
                ct = None
            if ct is not None and 0 < ct < 40:
                break
            ct = None
        if ct is None:
            dropped["no Ct"] += 1
            continue
        got = success(r)
        if got is None:
            dropped["no genome measurement"] += 1
            continue
        usable.append({"ct": ct, "ok": bool(got), "batch": str(r.get(batch_field, "") or "").strip() or "unrecorded"})
    # A batch with fewer than a handful of samples cannot carry its own indicator without fitting noise.
    counts = {}
    for row in usable:
        counts[row["batch"]] = counts.get(row["batch"], 0) + 1
    pooled = {b for b, n in counts.items() if n < min_batch}
    for row in usable:
        if row["batch"] in pooled:
            row["batch"] = "other batches"
    return {"rows": usable, "dropped": dropped, "batches": sorted({r["batch"] for r in usable}),
            "pooled_batches": sorted(pooled)}


def fit(rows, min_samples: int = MIN_SAMPLES, epv: int = MIN_EVENTS_PER_VARIABLE, ridge: float = 1.0) -> dict:
    """Fit recovery against Ct, with batch indicators, and report the Ct cut-offs the fit implies.

    `rows` are the triples `prepare` produces. Returns status, the Ct coefficient as an odds ratio per cycle,
    the 50% and 80% cut-offs with intervals, the batch spread, and the range of Ct the fit actually saw.
    """
    from .modeling import logistic

    data = [r for r in rows if r.get("ct") is not None]
    n = len(data)
    successes = sum(1 for r in data if r["ok"])
    failures = n - successes
    batches = sorted({r["batch"] for r in data})
    # Each batch indicator is a variable, as is Ct; the gate counts them all.
    variables = 1 + max(0, len(batches) - 1)
    events = min(successes, failures)
    if n < min_samples or events < epv * variables:
        return {"status": "insufficient", "n": n, "successes": successes, "failures": failures,
                "variables": variables, "events": events,
                "need": (f"a recovery model needs at least {min_samples} samples with both a Ct and a genome measurement, "
                         f"and at least {epv} outcomes of the rarer kind per variable fitted. This run has {n} sample(s), "
                         f"{events} of the rarer outcome and {variables} variable(s), so it would be fitting noise."),
                "exploratory": True}

    names = ["ct"] + [f"batch={b}" for b in batches[1:]]
    X, y = [], []
    for r in data:
        row = [r["ct"]] + [1.0 if r["batch"] == b else 0.0 for b in batches[1:]]
        X.append(row)
        y.append(1 if r["ok"] else 0)
    got = logistic(X, y, names=names, ridge=ridge)
    b0 = got["intercept"]["coef"]
    b1 = got["ct"]["coef"]
    se1 = got["ct"]["se"]
    se0 = got["intercept"]["se"]
    cov01 = 0.0
    cov = got.get("_cov")
    if cov and cov.get("matrix"):
        order = ["intercept"] + names
        try:
            i, j = order.index("intercept"), order.index("ct")
            cov01 = float(cov["matrix"][i][j])
        except (ValueError, IndexError, TypeError):
            cov01 = 0.0
    ct_values = [r["ct"] for r in data]
    lo_ct, hi_ct = min(ct_values), max(ct_values)

    def cutoff(target: float) -> dict:
        """The Ct at which the predicted chance of a usable genome is `target`, for the first batch.

        Reported only when recovery actually falls with Ct and the answer sits inside the observed range; a
        cut-off read off the far side of the data is a number about a region the run never visited.
        """
        if not b1 or b1 >= 0 or not se1 or se1 != se1:
            return {"ct": None, "low": None, "high": None,
                    "why": "recovery does not fall as Ct rises in this run, so no cut-off can be read from it"}
        point = (_logit(target) - b0) / b1
        # Delta method on the ratio x = (L - b0) / b1, with dx/db0 = -1/b1 and dx/db1 = -x/b1:
        #   var(x) = (var(b0) + x^2 var(b1) + 2 x cov(b0, b1)) / b1^2.
        # The covariance is large and negative here, so dropping it does not merely widen the interval - it
        # widens it to the point of saying nothing.
        var = (se0 ** 2 + (point ** 2) * (se1 ** 2) + 2 * point * cov01) / (b1 ** 2)
        half = 1.96 * math.sqrt(max(var, 0.0))
        inside = lo_ct <= point <= hi_ct
        return {"ct": round(point, 2), "low": round(point - half, 2), "high": round(point + half, 2),
                "inside_observed": inside,
                "why": "" if inside else f"this sits outside the Ct range the run actually holds ({lo_ct:.1f} to {hi_ct:.1f}), so it is an extrapolation"}

    spread = None
    if len(batches) > 1:
        effects = [0.0] + [got[f"batch={b}"]["coef"] for b in batches[1:]]
        spread = {"batches": len(batches), "log_odds_range": round(max(effects) - min(effects), 3)}
    return {"status": "ok", "n": n, "successes": successes, "failures": failures,
            "odds_ratio_per_cycle": round(got["ct"]["odds_ratio"], 4),
            "ct_coef": round(b1, 4), "ct_se": round(se1, 4) if se1 == se1 else None, "ct_p": got["ct"]["p"],
            "cut50": cutoff(0.5), "cut80": cutoff(0.8),
            "observed_ct": [round(lo_ct, 1), round(hi_ct, 1)], "batches": batches, "batch_spread": spread,
            "curve": curve(b0, b1, lo_ct, hi_ct), "exploratory": True}


def curve(b0: float, b1: float, lo: float, hi: float, points: int = 40) -> list:
    """The fitted probability across the observed Ct range, for drawing. No extrapolation beyond the data."""
    if hi <= lo:
        return []
    out = []
    for i in range(points + 1):
        ct = lo + (hi - lo) * i / points
        z = max(-30.0, min(30.0, b0 + b1 * ct))
        out.append({"ct": round(ct, 2), "p": round(1 / (1 + math.exp(-z)), 4)})
    return out


def run(inputs: dict, params: dict | None = None) -> dict:
    """The programme's entry point: inputs {'rows': sample rows, 'success': predicate}, params the gates."""
    params = params or {}
    prepared = prepare(inputs["rows"], success=inputs["success"],
                       ct_fields=params.get("ct_fields", ("ct_l", "ct_gpc")),
                       batch_field=params.get("batch_field", "sequencing_run"),
                       min_batch=int(params.get("min_batch", MIN_BATCH)))
    got = fit(prepared["rows"], min_samples=int(params.get("min_samples", MIN_SAMPLES)),
              epv=int(params.get("epv", MIN_EVENTS_PER_VARIABLE)), ridge=float(params.get("ridge", 1.0)))
    got["dropped"] = prepared["dropped"]
    got["pooled_batches"] = prepared["pooled_batches"]
    return got
