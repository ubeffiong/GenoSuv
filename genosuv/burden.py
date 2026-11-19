"""What explains how many within-host variants a sample carries — and what merely explains how hard we looked.

Counting minority variants per sample produces a number that rises with sequencing depth, because deeper
reads find more. Any comparison between samples that does not hold depth still is partly a comparison of
sequencing effort. That is the whole difficulty, and the reason this model exists rather than a bar chart.

A negative binomial with an offset is the standard shape for this: the offset is the callable bases a sample
actually had, so the model is about the *rate* of variants per readable base rather than their number, and
the overdispersion parameter absorbs the fact that samples differ for reasons the covariates do not name. The
coefficients come back as incidence-rate ratios, which read as "this many times the rate, per unit".

The gates are the point as much as the fit. Below ten events per variable the model returns `insufficient`
with the arithmetic shown, and depth stays in the model whatever else is asked for, because dropping it is
how a depth effect gets reported as biology.
"""
from __future__ import annotations

import math

MIN_SAMPLES = 30
MIN_EPV = 10


def _dot(row, beta):
    return sum(b * x for b, x in zip(beta, row))


def _nb_loglik(y, mu, alpha: float) -> float:
    """Negative binomial (NB2) log-likelihood with dispersion alpha; alpha -> 0 is Poisson."""
    if alpha <= 1e-9:
        return sum(-m + yi * math.log(max(m, 1e-300)) - math.lgamma(yi + 1) for yi, m in zip(y, mu))
    r = 1.0 / alpha
    total = 0.0
    for yi, m in zip(y, mu):
        m = max(m, 1e-300)
        total += (math.lgamma(yi + r) - math.lgamma(r) - math.lgamma(yi + 1)
                  + r * math.log(r / (r + m)) + yi * math.log(m / (r + m)))
    return total


def fit(rows, names, min_samples: int = MIN_SAMPLES, epv: int = MIN_EPV, ridge: float = 1e-3,
        iters: int = 200) -> dict:
    """Fit counts against covariates with an offset, by iteratively reweighted least squares.

    `rows` carry `count`, `offset` (callable bases, or any exposure) and one value per name in `names`.
    Returns incidence-rate ratios with Wald intervals, the dispersion, and the gate arithmetic.
    """
    from .modeling import _inverse, _solve

    data = [r for r in rows if r.get("count") is not None and (r.get("offset") or 0) > 0]
    n = len(data)
    events = sum(int(r["count"]) for r in data)
    variables = len(names)
    if n < min_samples or events < epv * max(1, variables):
        return {"status": "insufficient", "n": n, "events": events, "variables": variables,
                "need": (f"a burden model needs at least {min_samples} samples with a count and an exposure, and at "
                         f"least {epv} events per variable fitted. This run has {n} sample(s), {events} event(s) and "
                         f"{variables} variable(s), so it would be fitting noise."),
                "exploratory": True}

    X = [[1.0] + [float(r[nm]) for nm in names] for r in data]
    y = [float(r["count"]) for r in data]
    log_off = [math.log(float(r["offset"])) for r in data]
    k = len(X[0])
    beta = [0.0] * k
    beta[0] = math.log(max(1e-9, sum(y) / sum(math.exp(o) for o in log_off)))
    alpha = 0.1
    for _ in range(iters):
        mu = [math.exp(max(-30.0, min(30.0, _dot(x, beta) + o))) for x, o in zip(X, log_off)]
        # NB2 working weights: w = mu / (1 + alpha*mu), which is the Poisson weight shrunk by overdispersion.
        w = [m / (1.0 + alpha * m) for m in mu]
        z = [_dot(x, beta) + (yi - m) / max(m, 1e-9) for x, yi, m in zip(X, y, mu)]
        A = [[sum(w[i] * X[i][a] * X[i][b] for i in range(n)) + (ridge if a == b else 0.0) for b in range(k)]
             for a in range(k)]
        rhs = [sum(w[i] * X[i][a] * z[i] for i in range(n)) for a in range(k)]
        try:
            new = _solve(A, rhs)
        except ValueError:
            break
        step = max(abs(nb - ob) for nb, ob in zip(new, beta))
        beta = new
        # Re-estimate dispersion by matching the Pearson statistic to its degrees of freedom, which is the
        # usual moment estimator and needs no second optimiser.
        mu = [math.exp(max(-30.0, min(30.0, _dot(x, beta) + o))) for x, o in zip(X, log_off)]
        chi = sum((yi - m) ** 2 / max(m * (1 + alpha * m), 1e-9) for yi, m in zip(y, mu))
        df = max(1, n - k)
        alpha = max(0.0, alpha * chi / df) if alpha > 0 else 0.0
        alpha = min(alpha, 50.0)
        if step < 1e-8:
            break

    mu = [math.exp(max(-30.0, min(30.0, _dot(x, beta) + o))) for x, o in zip(X, log_off)]
    w = [m / (1.0 + alpha * m) for m in mu]
    A = [[sum(w[i] * X[i][a] * X[i][b] for i in range(n)) + (ridge if a == b else 0.0) for b in range(k)]
         for a in range(k)]
    try:
        cov = _inverse(A)
        se = [math.sqrt(max(cov[i][i], 0.0)) for i in range(k)]
    except ValueError:
        se = [float("nan")] * k

    out = {}
    for i, nm in enumerate(["intercept"] + list(names)):
        b, s = beta[i], se[i]
        irr = math.exp(max(-30.0, min(30.0, b)))
        lo = math.exp(max(-30.0, min(30.0, b - 1.96 * s))) if s == s else None
        hi = math.exp(max(-30.0, min(30.0, b + 1.96 * s))) if s == s else None
        out[nm] = {"coef": round(b, 5), "se": (round(s, 5) if s == s else None),
                   "irr": round(irr, 4), "low": (round(lo, 4) if lo else None), "high": (round(hi, 4) if hi else None),
                   "crosses_one": (None if lo is None else bool(lo <= 1.0 <= hi))}
    ll = _nb_loglik(y, mu, alpha)
    ll_poisson = _nb_loglik(y, mu, 0.0)
    return {"status": "ok", "n": n, "events": events, "variables": variables,
            "dispersion": round(alpha, 4), "terms": out,
            "overdispersed": bool(alpha > 0.05),
            "loglik": round(ll, 3), "loglik_poisson": round(ll_poisson, 3),
            "exploratory": True}


def prepare(rows, covariates, count_field="isnv_count", offset_field="callable_bases") -> dict:
    """Keep the samples that have a count, an exposure and every covariate; say what was dropped and why."""
    usable, dropped = [], {"no count": 0, "no exposure": 0, "missing a covariate": 0}
    for r in rows:
        try:
            count = int(float(str(r.get(count_field)).strip()))
        except (TypeError, ValueError, AttributeError):
            dropped["no count"] += 1
            continue
        try:
            offset = float(str(r.get(offset_field)).strip())
        except (TypeError, ValueError, AttributeError):
            offset = 0.0
        if offset <= 0:
            dropped["no exposure"] += 1
            continue
        values, ok = {}, True
        for name, get in covariates.items():
            v = get(r)
            if v is None:
                ok = False
                break
            values[name] = float(v)
        if not ok:
            dropped["missing a covariate"] += 1
            continue
        usable.append(dict(values, count=count, offset=offset, sample=r.get("sample_id")))
    return {"rows": usable, "dropped": dropped}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'rows': sample rows, 'covariates': {name: f(row) -> value or None}}."""
    params = params or {}
    covariates = inputs["covariates"]
    prepared = prepare(inputs["rows"], covariates,
                       count_field=params.get("count_field", "isnv_count"),
                       offset_field=params.get("offset_field", "callable_bases"))
    got = fit(prepared["rows"], list(covariates),
              min_samples=int(params.get("min_samples", MIN_SAMPLES)),
              epv=int(params.get("epv", MIN_EPV)))
    got["dropped"] = prepared["dropped"]
    return got
