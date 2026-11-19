"""C7 - is this a season, or is it the one epidemic this run happens to cover?

A curve that rises in the dry months and falls in the wet ones looks seasonal. So does a single outbreak
that happened to start in November. The two are indistinguishable in one year of data, and no amount of
statistics inside that year separates them: a season is a claim that the pattern repeats, and a repeat needs
more than one chance to happen.

So the gate comes first here, before the model. Fewer than two full years of months and the answer is that
seasonality cannot be assessed, with the reason given. This is the opposite of the usual failure, where a
harmonic is fitted to fourteen months and reported as a season because the fit converged.

Past that gate, the model is a Poisson regression with a log link on counts per month, carrying a linear
trend and one annual harmonic - a cosine and a sine of the month, which together are a wave of any phase.
The test is a likelihood-ratio against the same model without the harmonic, on two degrees of freedom, so
it asks whether the wave earns its place over a plain trend rather than whether the wave is non-zero.

From the fitted wave come two readable numbers: the month the fit peaks in, and the peak-to-trough ratio,
which says how much of a season it is rather than only that there is one.

What this is not. Counts of sequenced genomes are counts of sequencing: if the laboratory works less in
December the model sees a December trough, and it cannot tell that from the disease. Pass case counts where
they exist, or an offset, and the fit describes something closer to what was reported. It is also not a
forecast: a peak month estimated from three years says where the peaks were, not where the next one will be,
and `scoring` is the model that asks whether anything here can call a period it has not seen.
"""
from __future__ import annotations

import math

MIN_MONTHS = 24                      # two full years: a season is a claim that the pattern repeats
MIN_TOTAL = 60
MONTHS = ["January", "February", "March", "April", "May", "June",
          "July", "August", "September", "October", "November", "December"]


def _chi2_sf(x: float, df: int) -> float:
    """Upper tail of the chi-square distribution, from `growth`, so there is one implementation."""
    from .growth import _chi2_sf as tail
    return tail(x, df)


def design(months, harmonic: bool = True) -> list:
    """Intercept, a linear trend in months, and - when asked - one annual cosine and sine.

    `months` are indices from the first month of the series, so the trend is in months and the harmonic
    repeats every twelve of them whatever month the series starts in.
    """
    rows = []
    for m in months:
        row = [1.0, float(m)]
        if harmonic:
            angle = 2 * math.pi * (m % 12) / 12
            row += [math.cos(angle), math.sin(angle)]
        rows.append(row)
    return rows


def fit_poisson(X, y, offset=None, iters: int = 60) -> dict:
    """Poisson GLM with a log link by iteratively reweighted least squares."""
    n, k = len(X), len(X[0])
    off = [math.log(max(float(v), 1e-9)) for v in (offset or [1.0] * n)]
    beta = [0.0] * k
    beta[0] = math.log(max(sum(y) / n, 1e-6))
    for _ in range(iters):
        mu = [math.exp(min(30.0, max(-30.0, sum(b * x for b, x in zip(beta, X[i])) + off[i])))
              for i in range(n)]
        g = [sum((y[i] - mu[i]) * X[i][j] for i in range(n)) for j in range(k)]
        H = [[sum(mu[i] * X[i][a] * X[i][b] for i in range(n)) + (1e-8 if a == b else 0.0)
              for b in range(k)] for a in range(k)]
        try:
            step = _solve(H, g)
        except ValueError:
            break
        beta = [b + s for b, s in zip(beta, step)]
        if max(abs(s) for s in step) < 1e-9:
            break
    mu = [math.exp(min(30.0, max(-30.0, sum(b * x for b, x in zip(beta, X[i])) + off[i]))) for i in range(n)]
    loglik = sum(y[i] * math.log(max(mu[i], 1e-12)) - mu[i] - _lgamma_int(y[i]) for i in range(n))
    return {"beta": beta, "loglik": loglik, "fitted": [round(v, 4) for v in mu]}


def _lgamma_int(y) -> float:
    return math.lgamma(int(y) + 1)


def _solve(A, b):
    n = len(A)
    M = [list(map(float, A[i])) + [float(b[i])] for i in range(n)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[pivot][col]) < 1e-12:
            raise ValueError("singular")
        M[col], M[pivot] = M[pivot], M[col]
        for r in range(n):
            if r == col:
                continue
            factor = M[r][col] / M[col][col]
            for c in range(col, n + 1):
                M[r][c] -= factor * M[col][c]
    return [M[i][n] / M[i][i] for i in range(n)]


def months_between(labels) -> list:
    """Month indices from the first label, so gaps in the series stay gaps rather than closing up."""
    parsed = []
    for label in labels:
        text = str(label or "").strip()
        if len(text) < 7 or not text[:4].isdigit() or not text[5:7].isdigit():
            return []
        parsed.append(int(text[:4]) * 12 + int(text[5:7]) - 1)
    first = min(parsed)
    return [p - first for p in parsed]


def seasonality(series: dict, offsets: dict | None = None, min_months: int = MIN_MONTHS,
                min_total: int = MIN_TOTAL) -> dict:
    """series {YYYY-MM: count}; offsets {YYYY-MM: exposure}. The gate comes before the model."""
    labels = sorted(series)
    months = months_between(labels)
    if not months:
        return {"status": "insufficient", "need": "the periods are not months of the form YYYY-MM",
                "exploratory": True}
    span = max(months) - min(months) + 1
    total = sum(int(series[k]) for k in labels)
    if span < min_months:
        return {"status": "insufficient", "months": span, "needed": min_months, "total": total,
                "need": (f"seasonality cannot be assessed from {span} month(s): a single epidemic that began "
                         f"in one month looks exactly like a season until the pattern has had a second year "
                         f"to repeat in, and {min_months} months are needed before it can."),
                "exploratory": True}
    if total < min_total:
        return {"status": "insufficient", "months": span, "total": total, "needed": min_total,
                "need": (f"{total} observation(s) across {span} months is too few to fit a wave to; "
                         f"{min_total} are needed."), "exploratory": True}
    y = [float(series[k]) for k in labels]
    off = [float((offsets or {}).get(k, 1.0)) for k in labels]
    full = fit_poisson(design(months, True), y, off)
    null = fit_poisson(design(months, False), y, off)
    statistic = 2 * (full["loglik"] - null["loglik"])
    p = _chi2_sf(max(statistic, 0.0), 2)
    _, trend, cos_b, sin_b = full["beta"]
    amplitude = math.hypot(cos_b, sin_b)
    phase = math.atan2(sin_b, cos_b)                               # the angle at which the wave peaks
    peak = (phase / (2 * math.pi) * 12) % 12
    return {"status": "ok", "months": span, "total": total, "observations": len(labels),
            "p": round(p, 5), "statistic": round(statistic, 4),
            "trend_per_month": round(trend, 5),
            "amplitude": round(amplitude, 4),
            "peak_to_trough": round(math.exp(2 * amplitude), 3),
            "peak_month": MONTHS[int(round(peak)) % 12],
            "peak_index": round(peak, 2),
            "seasonal": p <= 0.05,
            "years": round(span / 12, 2),
            "reading": (f"the counts rise and fall with the calendar, peaking around {MONTHS[int(round(peak)) % 12]}, "
                        f"by a factor of {math.exp(2 * amplitude):.1f} between peak and trough"
                        if p <= 0.05 else
                        "the counts do not rise and fall with the calendar any more than a plain trend "
                        "explains"),
            "exploratory": True}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'series': {YYYY-MM: count}, 'offsets': {YYYY-MM: exposure}}; params {'min_months'}."""
    params = params or {}
    series = {str(k): int(v) for k, v in (inputs.get("series") or {}).items() if str(v).lstrip("-").isdigit()}
    if not series:
        return {"status": "insufficient", "need": "needs a count per month", "exploratory": True}
    got = seasonality(series, inputs.get("offsets"),
                      min_months=int(params.get("min_months", MIN_MONTHS)),
                      min_total=int(params.get("min_total", MIN_TOTAL)))
    got["offset_used"] = bool(inputs.get("offsets"))
    return got
