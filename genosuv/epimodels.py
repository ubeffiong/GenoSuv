"""Optional case-count models: effective reproduction number (Rt), nowcasting, outbreak-signal detection and a SEIR scenario.

Where these come from. The author's earlier REACH platform (services `nowcasting.py`, `outbreak_anomaly.py`, `compartmental_ode.py`) was
READ for what it offered; nothing was copied, because on reading it several pieces were not what their names say (see "Rejected from REACH"
in docs/research_plan.md once added, and the notes at the top of each function). Everything here is rewritten and checked against
synthetic data with known truth (`tests/test_epi_models.py`).

What these are NOT.
* They are not incidence unless you supply a case-count file. A sequenced-sample table holds the samples that were collected, selected for
  sequencing and had a usable date; it is not "all cases". Every output built from it says so (caveats.txt and the `basis` column).
* Real-data accuracy is NOT validated. Validation is on simulated epidemics only: the method recovers a known Rt, a known truncated tail and
  planted spikes when the simulation's own assumptions hold (Poisson counts, known serial interval, known delay distribution). Real
  surveillance data breaks those assumptions.
* REACH's claims about its own accuracy were not checked and are not repeated.
* The SEIR model is a SCENARIO, not a prediction. It is not fitted to your data.
* Placeholder parameters (serial interval, SEIR rates, population) are defaults so the step can run; they are NOT estimates for any
  disease. Set them from your own epidemiology.

Privacy. Outputs made from the sample table never show a count below k (`export.MIN_K` is the floor), and an estimate is withheld when the
window behind it holds fewer than k cases. A user-supplied case-count file is the user's own aggregate data: k is not applied to it.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from . import export
from .core.dates import iso_date

PLACEHOLDER_NOTE = ("PLACEHOLDER default, not an estimate for any disease. Set it from your own epidemiology (serial interval from "
                    "contact tracing or the literature for your pathogen).")

CAVEAT_SAMPLES = ("Built from sequenced samples only, not incidence: these are the samples that were collected, chosen for sequencing and "
                  "dated. Their weekly counts follow sampling effort as much as transmission. Treat every number as a description of this "
                  "sample set. Give a real case-count file (setting case_counts) to remove this limit.")
CAVEAT_COUNTS = "Built from the case-count file you supplied. Its quality (completeness, reporting by date of report or onset) decides what these numbers mean."


# ---------------------------------------------------------------- dates and series
def _date(s):
    return iso_date(s)


def read_case_counts(path) -> list:
    """CSV/TSV with columns date, place, cases[, deaths]. Rows with a bad date or a negative/non-numeric count are skipped and counted."""
    p = Path(path)
    text = p.read_text(encoding="utf-8-sig")
    delim = "\t" if text.splitlines()[0].count("\t") > text.splitlines()[0].count(",") else ","
    rows, bad = [], 0
    for r in csv.DictReader(text.splitlines(), delimiter=delim):
        r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items()}
        d = _date(r.get("date"))
        try:
            n = float(r.get("cases", ""))
        except ValueError:
            n = -1
        if d is None or n < 0 or math.isnan(n):
            bad += 1
            continue
        rows.append({"date": d, "place": r.get("place") or "ALL", "cases": n})
    if not rows:
        raise ValueError(f"{p.name}: no usable rows (need columns date, place, cases)")
    for r in rows:
        r["_skipped"] = bad
    return rows


def daily_from_table(rows: list, datecol: str = "auto", place_col: str = "state", place: str | None = None):
    """(start_date, daily counts ndarray, used Counter). datecol auto = onset_date, else collection_date."""
    dates, used = [], Counter()
    for r in rows:
        if place is not None and (r.get(place_col) or "Unknown") != place:
            continue
        d = None
        if datecol in ("auto", "onset_date"):
            d, which = _date(r.get("onset_date")), "onset_date"
        if d is None and datecol in ("auto", "collection_date"):
            d, which = _date(r.get("collection_date")), "collection_date"
        if d is None:
            used["no usable date"] += 1
            continue
        used[which] += 1
        dates.append(d)
    if not dates:
        return None, np.zeros(0), used
    start = min(dates)
    arr = np.zeros((max(dates) - start).days + 1)
    for d in dates:
        arr[(d - start).days] += 1
    return start, arr, used


def daily_from_counts(rows: list, place: str):
    """Spread each count over the days it covers: a row's period is the median spacing between that place's dates (1 = daily, 7 = weekly)."""
    pr = sorted((r for r in rows if r["place"] == place), key=lambda r: r["date"])
    if not pr:
        return None, np.zeros(0), Counter()
    ds = sorted({r["date"] for r in pr})
    gaps = [(b - a).days for a, b in zip(ds, ds[1:])]
    period = max(1, int(round(float(np.median(gaps))))) if gaps else 1
    start = ds[0] - dt.timedelta(days=period - 1)
    arr = np.zeros((ds[-1] - start).days + 1)
    for r in pr:
        end = (r["date"] - start).days
        arr[end - period + 1:end + 1] += r["cases"] / period
    return start, arr, Counter({"case_counts": len(pr)})


def weekly(start: dt.date, daily: np.ndarray):
    """(Monday week starts, counts). Weeks are ISO weeks, so they are comparable between places and runs."""
    if daily.size == 0:
        return [], np.zeros(0)
    w0 = start - dt.timedelta(days=start.weekday())
    off = (start - w0).days
    n = int(math.ceil((daily.size + off) / 7))
    pad = np.concatenate([np.zeros(off), daily, np.zeros(n * 7 - daily.size - off)])
    return [w0 + dt.timedelta(days=7 * i) for i in range(n)], pad.reshape(n, 7).sum(axis=1)


def _mask(n, k: int, apply_k: bool):
    return "" if n is None else (f"<{k}" if apply_k and 0 < n < k else (int(n) if float(n).is_integer() else round(float(n), 2)))


# ---------------------------------------------------------------- 1. Rt (Cori-style)
def gamma_cdf(x: float, k: float, theta: float) -> float:
    """Regularised lower incomplete gamma P(k, x/theta) by series / continued fraction (no scipy needed)."""
    x = x / theta
    if x <= 0:
        return 0.0
    if x < k + 1:
        term = total = 1.0 / k
        n = k
        for _ in range(400):
            n += 1
            term *= x / n
            total += term
            if abs(term) < abs(total) * 1e-14:
                break
        return total * math.exp(-x + k * math.log(x) - math.lgamma(k))
    b, c, d = x + 1 - k, 1e300, 1.0 / (x + 1 - k)
    h = d
    for i in range(1, 400):
        an = -i * (i - k)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-14:
            break
    return 1.0 - h * math.exp(-x + k * math.log(x) - math.lgamma(k))


def serial_interval_pmf(mean: float, sd: float, max_days: int | None = None) -> np.ndarray:
    """Discrete serial-interval weights w[1..], index 0 unused (= 0). Gamma(mean, sd), day d gets the mass of (d-0.5, d+0.5], day 1 also takes (0, 0.5]."""
    if mean <= 0 or sd <= 0:
        raise ValueError("serial interval mean and sd must be positive")
    k, theta = (mean / sd) ** 2, sd * sd / mean
    top = max_days or int(math.ceil(mean + 6 * sd)) + 2
    cdf = [gamma_cdf(d + 0.5, k, theta) for d in range(top + 1)]
    w = np.zeros(top + 1)
    w[1] = cdf[1]
    for d in range(2, top + 1):
        w[d] = cdf[d] - cdf[d - 1]
    return w / w.sum()


def rt_cori(daily: np.ndarray, w: np.ndarray, window: int = 14, prior_shape: float = 1.0, prior_scale: float = 5.0,
            step: int = 7, draws: int = 4000, seed: int = 1, provisional_days: int = 0) -> list:
    """Sliding-window Rt with a Gamma posterior (Cori et al. 2013). Rewritten; the estimator's formula:

        Rt | data ~ Gamma(shape = a + sum_{window} I_s,  rate = 1/b + sum_{window} Lambda_s),   Lambda_s = sum_k I_{s-k} w_k

    One row per `step` days, counting back from the last day so the newest window always ends on the last date. Windows start only once
    one serial-interval mean of history exists. A window whose Lambda is zero has no estimate. Intervals are the 2.5-97.5% of the posterior.
    Not accounted for: uncertainty in the serial interval (see rtadjust.rt_pooled), reporting delay (rtadjust.adjust_daily), under-reporting that
    changes over time, and imported cases."""
    n = daily.size
    lam = np.convolve(daily, w)[:n]
    first = window - 1 + int(round(float(np.dot(np.arange(w.size), w))))        # one serial-interval mean of history before the first window
    out = []
    ends = list(range(n - 1, first - 1, -step))[::-1]
    for t in ends:
        lo = t - window + 1
        if lo < 0:
            continue
        sI, sL = float(daily[lo:t + 1].sum()), float(lam[lo:t + 1].sum())
        if sL <= 0:
            continue
        shape, scale = prior_shape + sI, 1.0 / (1.0 / prior_scale + sL)
        g = np.random.default_rng(seed + t).gamma(shape, scale, draws)
        out.append({"t": t, "window_cases": sI, "mean": shape * scale, "median": float(np.median(g)),
                    "lo": float(np.quantile(g, 0.025)), "hi": float(np.quantile(g, 0.975)), "provisional": (n - 1 - t) < provisional_days})
    return out


# ---------------------------------------------------------------- 2. nowcast (reporting-delay correction)
def lags_from_table(rows: list, place_col: str = "state", place: str | None = None):
    """[(onset_date, collection_date)] with 0 <= lag, and a count of rows dropped (missing date or collection before onset)."""
    pairs, bad = [], 0
    for r in rows:
        if place is not None and (r.get(place_col) or "Unknown") != place:
            continue
        o, c = _date(r.get("onset_date")), _date(r.get("collection_date"))
        if o is None or c is None:
            continue
        if c < o:
            bad += 1
            continue
        pairs.append((o, c))
    return pairs, bad


def delay_pmf_from_lags(lags, max_delay: int) -> np.ndarray:
    """Empirical delay distribution on 0..max_delay from lags that are <= max_delay (later ones are ignored and the rest renormalised)."""
    a = np.bincount([l for l in lags if 0 <= l <= max_delay], minlength=max_delay + 1).astype(float)
    return a / a.sum() if a.sum() else a


def delay_pmf_gamma(mean: float, sd: float, max_delay: int) -> np.ndarray:
    k, theta = (mean / sd) ** 2, sd * sd / mean
    c = [gamma_cdf(d + 1.0, k, theta) for d in range(-1, max_delay + 1)]      # P(delay in [d, d+1))
    p = np.diff([0.0] + c[1:])
    return p / p.sum()


def nowcast(pairs: list, max_delay: int = 28, min_pairs: int = 30, boot: int = 300, seed: int = 1, delay_mean: float | None = None,
            delay_sd: float | None = None, min_fraction: float = 0.2) -> dict:
    """Weekly onset counts corrected for cases not yet collected.

    As-of date A = the latest collection date. A case with onset day o has been observed only if its delay was <= A - o, so recent weeks are
    short. With F(a) = P(delay <= a), the expected observed share of a week is the mean of F(A - day) over its days (onset spread evenly). Given y
    observed, the true count N satisfies N - y ~ NegBin(y + 1, f), the posterior for a binomially thinned count with a flat prior; delay
    uncertainty is carried by bootstrapping the lags. The delay law comes from cases whose onset is at least `max_delay` days before A (nothing
    can still be missing for them), or from a gamma with the mean and sd you give. Weeks with f below `min_fraction` are withheld.
    Not accounted for: a delay law that changes over time, onset dates that are themselves reported late, and cases that never get collected."""
    if not pairs:
        return {"ok": False, "reason": "no case has both an onset date and a collection date"}
    A = max(c for _, c in pairs)
    complete = [(c - o).days for o, c in pairs if o <= A - dt.timedelta(days=max_delay)]
    if delay_mean and delay_sd:
        base = delay_pmf_gamma(delay_mean, delay_sd, max_delay)
        boots = [base]
        method = f"gamma delay (mean {delay_mean}, sd {delay_sd}) given as settings"
    else:
        if len(complete) < min_pairs:
            return {"ok": False, "reason": f"only {len(complete)} cases with onset at least {max_delay} days before the latest collection "
                                           f"(need {min_pairs}) to learn the reporting delay; give a delay mean and sd instead"}
        rng = np.random.default_rng(seed)
        base = delay_pmf_from_lags(complete, max_delay)
        boots = [delay_pmf_from_lags(rng.choice(complete, size=len(complete), replace=True), max_delay) for _ in range(boot)]
        method = f"empirical delay from {len(complete)} fully observed cases (0-{max_delay} days; longer delays ignored)"
    start = min(o for o, _ in pairs)
    daily = np.zeros((A - start).days + 1)
    for o, _ in pairs:
        if o <= A:
            daily[(o - start).days] += 1
    weeks, y = weekly(start, daily)
    rng = np.random.default_rng(seed + 7)
    rows = []
    for wk, yy in zip(weeks, y):
        days = [wk + dt.timedelta(days=i) for i in range(7) if wk + dt.timedelta(days=i) <= A]
        if not days:
            continue

        def share(p):
            cdf = np.cumsum(p)
            return float(np.mean([cdf[min(max((A - d).days, 0), max_delay)] for d in days]))
        f0 = share(base)
        row = {"week_start": wk, "observed": float(yy), "fraction_observed": f0}
        if f0 >= 0.999:
            row.update(nowcast=float(yy), lo=float(yy), hi=float(yy), note="complete")
        elif f0 < min_fraction:
            row.update(nowcast=None, lo=None, hi=None, note=f"too recent: only {100 * f0:.0f}% of cases expected to be collected so far")
        else:
            fs = np.array([share(b) for b in boots])
            fs = np.clip(fs, 1e-6, 1.0)
            draws = yy + rng.negative_binomial(yy + 1, fs, size=len(fs) * (20 if len(fs) == 1 else 1)) if len(fs) else np.array([yy])
            row.update(nowcast=float(np.median(draws)), lo=float(np.quantile(draws, 0.025)), hi=float(np.quantile(draws, 0.975)), note="corrected")
        rows.append(row)
    return {"ok": True, "method": method, "as_of": A, "rows": rows, "n_complete": len(complete), "max_delay": max_delay}


# ---------------------------------------------------------------- 3. outbreak-signal detection
def _poisson_irls(y: np.ndarray, X: np.ndarray, w: np.ndarray, iters: int = 30):
    beta = np.zeros(X.shape[1])
    beta[0] = math.log(max(float(np.average(y, weights=w)), 0.1))
    for _ in range(iters):
        mu = np.exp(np.clip(X @ beta, -20, 20))
        z = X @ beta + (y - mu) / np.maximum(mu, 1e-9)
        W = w * mu
        A = X.T @ (X * W[:, None]) + 1e-9 * np.eye(X.shape[1])
        new = np.linalg.solve(A, X.T @ (W * z))
        if np.max(np.abs(new - beta)) < 1e-9:
            beta = new
            break
        beta = new
    mu = np.exp(np.clip(X @ beta, -20, 20))
    A = X.T @ (X * (w * mu)[:, None]) + 1e-9 * np.eye(X.shape[1])
    cov = np.linalg.inv(A)
    n, p = len(y), X.shape[1]
    phi = max(1.0, float(np.sum(w * (y - mu) ** 2 / np.maximum(mu, 1e-9)) / max(n - p, 1)))
    return beta, cov, mu, phi


def farrington(counts, baseline: int = 26, guard: int = 2, alpha: float = 0.05, min_cases: int = 5) -> list:
    """Farrington-style quasi-Poisson exceedance (simplified; after Farrington et al. 1996 / Noufaily et al. 2013).

    For each week, fit log(mean) = a + b*time to the `baseline` weeks that end `guard` weeks earlier (so a rising outbreak does not contaminate its
    own baseline), keep the trend only if it is significant (|z| >= 1.96), down-weight past weeks whose Anscombe residual exceeds 1 (one
    reweighting pass), scale the variance by the over-dispersion phi >= 1, and flag the week when it exceeds the one-sided upper limit built on the
    2/3 power scale. Not implemented: seasonality (the original uses same-week-of-year reference years), a full 3-stage reweighting. REACH's
    function of this name used only a window mean and variance (no regression, zeros dropped), which is biased; it is not reproduced."""
    y = np.asarray(counts, dtype=float)
    z = _norm_ppf(1 - alpha)
    rows = []
    for t in range(baseline + guard, len(y)):
        yy = y[t - baseline - guard:t - guard]
        tt = np.arange(len(yy), dtype=float)
        xs = {"const": np.ones((len(yy), 1)), "trend": np.column_stack([np.ones(len(yy)), tt - tt.mean()])}
        wts = np.ones(len(yy))
        used, beta, cov, mu, phi = "const", *_poisson_irls(yy, xs["const"], wts)
        for _ in range(2):
            b2, c2, m2, p2 = _poisson_irls(yy, xs["trend"], wts)
            if abs(b2[1] / math.sqrt(max(c2[1, 1] * p2, 1e-12))) >= 1.96:
                used, beta, cov, mu, phi = "trend", b2, c2, m2, p2
            else:
                used, (beta, cov, mu, phi) = "const", _poisson_irls(yy, xs["const"], wts)
            anscombe = 1.5 * (yy ** (2 / 3) - mu ** (2 / 3)) / np.maximum(mu, 1e-9) ** (1 / 6) / math.sqrt(phi)
            wts = np.where(anscombe > 1, 1.0 / np.maximum(anscombe, 1.0) ** 2, 1.0)
        x0 = np.array([1.0]) if used == "const" else np.array([1.0, float(len(yy) + guard - tt.mean())])
        m0 = float(math.exp(float(x0 @ beta)))
        var_m = m0 * m0 * float(x0 @ cov @ x0) * phi
        var_g = (4.0 / 9.0) * m0 ** (-2 / 3) * (phi * m0 + var_m)
        upper = (m0 ** (2 / 3) + z * math.sqrt(var_g)) ** 1.5
        rows.append({"index": t, "observed": float(y[t]), "expected": m0, "upper": upper, "phi": phi, "trend": used == "trend",
                     "alert": bool(y[t] > upper and y[t] >= min_cases)})
    return rows


def ears_c2(counts, window: int = 7, guard: int = 2, z: float = 3.0, min_cases: int = 5) -> list:
    """CDC EARS C2: mean and sd of `window` weeks that end `guard` weeks earlier; alert when (x - mean)/sd > z. The sd is floored at sqrt(mean)
    (the Poisson sd), because a window of identical small counts has sd 0 and would alert on anything. REACH floored it at 1.0, which over-alerts for large counts."""
    y = np.asarray(counts, dtype=float)
    rows = []
    for t in range(window + guard, len(y)):
        b = y[t - window - guard:t - guard]
        m = float(b.mean())
        sd = max(float(b.std(ddof=1)), math.sqrt(max(m, 0.5)))
        rows.append({"index": t, "observed": float(y[t]), "expected": m, "upper": m + z * sd, "phi": None, "trend": False,
                     "alert": bool(y[t] > m + z * sd and y[t] >= min_cases)})
    return rows


def _norm_ppf(p: float) -> float:
    """Inverse normal CDF (Acklam's rational approximation, relative error ~1e-9)."""
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00]
    if p < 0.02425:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    if p > 1 - 0.02425:
        q = math.sqrt(-2 * math.log(1 - p))
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)


# ---------------------------------------------------------------- 4. SEIR scenario
def seir_ode(N: float, r0: float, incubation: float, infectious: float, i0: float, e0: float = 0.0, days: int = 180, dt_: float = 0.05,
             reduction: float = 0.0, intervention_day: int = 30) -> dict:
    """Deterministic SEIR integrated with fixed-step RK4. beta = r0 / infectious period; transmission is cut by `reduction` from `intervention_day`.
    S + E + I + R equals N at every step up to rounding (checked in the tests). Daily rows: S, E, I, R and new infections that day (fall in S)."""
    sigma, gamma = 1.0 / incubation, 1.0 / infectious
    beta0 = r0 * gamma

    def f(t, y):
        beta = beta0 * (1.0 - reduction) if t >= intervention_day else beta0
        S, E, I, R = y
        inf = beta * S * I / N
        return np.array([-inf, inf - sigma * E, sigma * E - gamma * I, gamma * I])
    y = np.array([N - i0 - e0, e0, i0, 0.0])
    out, steps = [], int(round(1.0 / dt_))
    for day in range(days + 1):
        out.append((day, *y))
        for k in range(steps):
            t = day + k * dt_
            k1 = f(t, y)
            k2 = f(t + dt_ / 2, y + dt_ / 2 * k1)
            k3 = f(t + dt_ / 2, y + dt_ / 2 * k2)
            k4 = f(t + dt_, y + dt_ * k3)
            y = y + dt_ / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    arr = np.array(out)
    new = np.concatenate([[0.0], -np.diff(arr[:, 1])])
    return {"day": arr[:, 0], "S": arr[:, 1], "E": arr[:, 2], "I": arr[:, 3], "R": arr[:, 4], "new": new, "N": N,
            "growth_rate": early_growth_rate(r0, incubation, infectious)}


def early_growth_rate(r0: float, incubation: float, infectious: float) -> float:
    """Exponential growth rate of the SEIR model near the start: the larger root of r^2 + (s+g) r + s g (1 - R0) = 0."""
    s, g = 1.0 / incubation, 1.0 / infectious
    return (-(s + g) + math.sqrt((s - g) ** 2 + 4.0 * s * g * r0)) / 2.0


def final_size(r0: float) -> float:
    """Attack rate z solving z = 1 - exp(-R0 z) (large population, one introduction). Zero when R0 <= 1."""
    if r0 <= 1:
        return 0.0
    z = 0.5
    for _ in range(200):
        z = 1 - math.exp(-r0 * z)
    return z


def seir_stochastic(N: int, r0: float, incubation: float, infectious: float, i0: int, days: int, runs: int, seed: int = 1,
                    reduction: float = 0.0, intervention_day: int = 30) -> np.ndarray:
    """Chain-binomial SEIR, daily steps, `runs` replicates. Returns I(t) with shape (runs, days+1). Demographic noise only: parameters are held fixed."""
    rng = np.random.default_rng(seed)
    beta0, p_ei, p_ir = r0 / infectious, 1 - math.exp(-1.0 / incubation), 1 - math.exp(-1.0 / infectious)
    S = np.full(runs, N - i0, dtype=np.int64)
    E = np.zeros(runs, dtype=np.int64)
    I = np.full(runs, i0, dtype=np.int64)
    out = np.zeros((runs, days + 1))
    out[:, 0] = I
    for d in range(1, days + 1):
        beta = beta0 * (1 - reduction) if d >= intervention_day else beta0
        p_se = 1 - np.exp(-beta * I / N)
        se, ei, ir = rng.binomial(S, p_se), rng.binomial(E, p_ei), rng.binomial(I, p_ir)
        S, E, I = S - se, E + se - ei, I + ei - ir
        out[:, d] = I
    return out


# ---------------------------------------------------------------- tables, plots and the orchestrator
def _write_tsv(path: Path, header: list, rows: list):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def _svg(path: Path, title: str, xs: list, series: list, ylabel: str = ""):
    """Minimal line chart as SVG (no plotting library is a dependency). series = [(label, ys, lo or None, hi or None)], None = gap."""
    W, H, L, B, T, R = 720, 340, 60, 40, 34, 20
    vals = [v for s in series for arr in (s[1], s[2], s[3]) if arr is not None for v in arr if v is not None]
    if not vals or len(xs) < 2:
        return False
    y0, y1 = 0.0, max(vals) * 1.05 or 1.0
    px = lambda i: L + (W - L - R) * i / (len(xs) - 1)
    py = lambda v: T + (H - T - B) * (1 - (v - y0) / (y1 - y0))
    cols = ["#14529e", "#b3261e", "#1b7a3a", "#8a5a00"]
    g = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="11">',
         f'<rect width="{W}" height="{H}" fill="white"/><text x="{L}" y="18" font-size="13" font-weight="bold">{title}</text>',
         f'<line x1="{L}" y1="{H - B}" x2="{W - R}" y2="{H - B}" stroke="#888"/><line x1="{L}" y1="{T}" x2="{L}" y2="{H - B}" stroke="#888"/>',
         f'<text x="{L}" y="{H - 8}">{xs[0]}</text><text x="{W - R - 60}" y="{H - 8}">{xs[-1]}</text>',
         f'<text x="4" y="{T + 8}">{y1:.3g}</text><text x="4" y="{H - B}">0</text><text x="4" y="{T - 6 + 14}" fill="#555">{ylabel}</text>']
    for si, (label, ys, lo, hi) in enumerate(series):
        c = cols[si % len(cols)]
        if lo is not None and hi is not None:
            pts = [(i, a, b) for i, (a, b) in enumerate(zip(lo, hi)) if a is not None and b is not None]
            if len(pts) > 1:
                poly = [f"{px(i):.1f},{py(b):.1f}" for i, a, b in pts] + [f"{px(i):.1f},{py(a):.1f}" for i, a, b in reversed(pts)]
                g.append(f'<polygon points="{" ".join(poly)}" fill="{c}" fill-opacity="0.15" stroke="none"/>')
        seg = [(i, v) for i, v in enumerate(ys) if v is not None]
        if len(seg) > 1:
            g.append(f'<polyline points="{" ".join(f"{px(i):.1f},{py(v):.1f}" for i, v in seg)}" fill="none" stroke="{c}" stroke-width="2"/>')
        g.append(f'<text x="{L + 8 + 150 * si}" y="{T + 12}" fill="{c}">{label}</text>')
    g.append("</svg>")
    path.write_text("\n".join(g), encoding="utf-8")
    return True


def _validation_line() -> str:
    """Status of rt_cori from the validation record (genosuv/data/model_validation.json), written by `genosuv model-check --write`."""
    from . import modelcheck
    return "Rt: " + modelcheck.label("rt_cori")


def caveats(basis: str, cfg: dict) -> str:
    L = ["GenoSuv case-count models: read this before using any file in this folder.", "",
         "1. " + (CAVEAT_COUNTS if basis == "case_counts" else CAVEAT_SAMPLES),
         "2. " + _validation_line() + " The other parts (nowcast, signals, SEIR) were checked only by unit tests on synthetic data.",
         "3. Rt: sliding-window Gamma posterior (Cori et al. 2013). The serial interval is a setting "
         f"(mean {cfg.get('rt_si_mean')} d, sd {cfg.get('rt_si_sd')} d). {PLACEHOLDER_NOTE} Uncertainty in the serial interval is not carried into the intervals of rt.tsv; "
         "set rt_si_mean_sd / rt_si_sd_sd (your own widths) to get rt_adjusted.tsv, which carries it, and rt_delay_adjust to correct recent windows for late reports. "
         "Without that, recent windows are only marked provisional because late reports are still arriving.",
         "4. Nowcast: corrects recent weeks for cases not yet collected, using the delay between onset and collection. It assumes that delay does not change over time.",
         "5. Signals: a week is flagged when it exceeds a statistical limit on past weeks. A flag is a prompt to look, not an outbreak. About "
         f"{100 * float(cfg.get('anomaly_alpha', 0.05)):.0f}% of normal weeks are expected to be flagged by chance.",
         "6. SEIR: a SCENARIO, not a prediction. It is not fitted to your data and is not a forecast. " + PLACEHOLDER_NOTE,
         "7. A weekly count below k is shown as <k and no estimate is given for a window with fewer than k cases (small groups can identify people)."
         if basis != "case_counts" else "7. Your case-count file is used as given; no small-cell masking is applied to it.",
         "8. These outputs are different from 19_forecast: that step projects monthly sample counts with exponential smoothing against a naive baseline. "
         "These estimate transmission (Rt), correct for reporting delay, flag unusual weeks, and run a transmission scenario."]
    return "\n".join(L) + "\n"


DEFAULTS = dict(epi_date_column="auto", epi_by="all", epi_min_cases=20, rt_si_mean=8.0, rt_si_sd=4.0, rt_window_days=14,
                rt_si_mean_sd=0.0, rt_si_sd_sd=0.0, rt_delay_adjust=0, rt_delay_min_fraction=0.5,
                nowcast_max_delay_days=28, nowcast_delay_mean=0.0, nowcast_delay_sd=0.0,
                anomaly_method="both", anomaly_baseline_weeks=26, anomaly_alpha=0.05, anomaly_min_cases=5,
                seir_population=100000, seir_r0=1.5, seir_incubation_days=7.0, seir_infectious_days=8.0, seir_initial_infectious=10,
                seir_horizon_days=180, seir_reduction=0.0, seir_intervention_day=30, seir_stochastic_runs=0, epi_seed=1)


def _rt_adjusted(adj_rows: list, status: dict, place: str, daily, start, rows: list, cc, c: dict, k: int, apply_k: bool, basis: str):
    """Rt with serial-interval uncertainty and/or reporting-delay adjustment for one place; rows go to rt_adjusted.tsv."""
    from . import rtadjust
    window = int(c["rt_window_days"])
    adj_on, si_unc = bool(int(c["rt_delay_adjust"])), float(c["rt_si_mean_sd"]) > 0 or float(c["rt_si_sd_sd"]) > 0
    ser, adjusted, notes = daily, False, []
    if adj_on:
        if cc is not None:
            status["parts"][f"rt_adjusted:{place}"] = ("delay adjustment needs onset and collection dates, which a case-count file lacks: "
                                                       "only the serial-interval uncertainty was applied")
        else:
            pairs, _bad = lags_from_table(rows)
            pmf, how = _delay_for_adjust(pairs, c)
            if pmf is None:
                status["parts"][f"rt_adjusted:{place}"] = "delay adjustment not applied: " + how
            else:
                cut = max(cl for _o, cl in pairs)
                ages = [(cut - (start + dt.timedelta(days=i))).days for i in range(daily.size)]
                a = rtadjust.adjust_daily(daily, ages, pmf, float(c["rt_delay_min_fraction"]))
                if a["kept"] < 3 * window:
                    status["parts"][f"rt_adjusted:{place}"] = (f"only {a['kept']} day(s) remain after dropping the {a['dropped']} newest day(s) "
                                                               f"with under {float(c['rt_delay_min_fraction']):.0%} of cases expected reported: too short")
                    return
                ser, adjusted = a["daily"], True
                notes.append(f"{how}; the newest {a['dropped']} day(s) were dropped (under {float(c['rt_delay_min_fraction']):.0%} of their cases "
                             "expected to be reported); adjusted counts are estimates, so the interval is still somewhat too narrow at the end")
    if not adjusted and not si_unc:
        return
    if si_unc:
        notes.append(f"serial interval drawn around mean {c['rt_si_mean']} d (+/-{c['rt_si_mean_sd']}), sd {c['rt_si_sd']} d (+/-{c['rt_si_sd_sd']}): "
                     "the widths are yours, not measured")
    for r in rtadjust.rt_pooled(ser, float(c["rt_si_mean"]), float(c["rt_si_sd"]), float(c["rt_si_mean_sd"]), float(c["rt_si_sd_sd"]),
                                window, seed=int(c["epi_seed"])):
        t = r["t"]
        raw = float(daily[t - window + 1:t + 1].sum())          # masking uses the OBSERVED count, never the inflated adjusted one
        hide = apply_k and raw < k
        adj_rows.append([place, (start + dt.timedelta(days=t)).isoformat(), _mask(raw, k, apply_k),
                         "" if hide else f"{r['median']:.3f}", "" if hide else f"{r['lo']:.3f}", "" if hide else f"{r['hi']:.3f}",
                         "" if hide else f"{r['mean']:.3f}", "yes" if adjusted else "no", "yes" if si_unc else "no",
                         f"fewer than k={k} cases in window: withheld" if hide else "; ".join(notes), basis])


def _delay_for_adjust(pairs: list, c: dict):
    """(pmf, how) for the delay adjustment of Rt, or (None, reason). Same law as the nowcast: set by hand, or learned from complete cases."""
    md = int(c["nowcast_max_delay_days"])
    if float(c["nowcast_delay_mean"]) > 0 and float(c["nowcast_delay_sd"]) > 0:
        return delay_pmf_gamma(float(c["nowcast_delay_mean"]), float(c["nowcast_delay_sd"]), md), "delay set by hand"
    if not pairs:
        return None, "no cases with both an onset and a collection date"
    cut = max(cl for _o, cl in pairs)
    complete = [(cl - o).days for o, cl in pairs if (cut - o).days >= md]
    if len(complete) < 30:
        return None, f"only {len(complete)} case(s) with onset at least {md} days before the latest collection (30 needed) to learn the delay"
    return delay_pmf_from_lags(complete, md), "delay learned from the data"


def run_all(table: str | None, outdir: str, case_counts: str | None = None, k: int = 5, which=("rt", "nowcast", "anomaly", "seir"),
            cfg: dict | None = None) -> dict:
    """Write every requested output into `outdir`. Never raises for missing inputs: each part records why it did not run in epi_models_status.json."""
    c = dict(DEFAULTS, **{kk: v for kk, v in (cfg or {}).items() if v is not None})
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    apply_k = not case_counts
    if apply_k and int(k) < export.MIN_K:
        raise ValueError(f"k must be at least {export.MIN_K}")
    status: dict = {"basis": "case_counts" if case_counts else "sequenced_samples", "parts": {}}
    rows, cc = [], None
    if case_counts:
        cc = read_case_counts(case_counts)
        places = sorted({r["place"] for r in cc}) if c["epi_by"] == "state" else ["ALL"]
        if c["epi_by"] != "state" and len({r["place"] for r in cc}) > 1:
            cc = [dict(r, place="ALL") for r in cc]          # sum places into one series
            merged: dict = {}
            for r in cc:
                merged[r["date"]] = merged.get(r["date"], 0) + r["cases"]
            cc = [{"date": d, "place": "ALL", "cases": n} for d, n in sorted(merged.items())]
    else:
        from . import metadata
        rows = metadata.read_tsv(table) if table and Path(table).exists() else []
        if not rows:
            status["parts"]["all"] = "no sample table was found: nothing to analyse"
            _finish(out, status, "sequenced_samples", c)
            return status
        places = ["ALL"]
        if c["epi_by"] == "state":
            cnt = Counter((r.get("state") or "Unknown") for r in rows)
            places += [p for p, n in sorted(cnt.items()) if n >= max(int(c["epi_min_cases"]), int(k)) and p != "Unknown"]
    basis = status["basis"]
    wk_rows, rt_rows, nc_rows, an_rows, adj_rows = [], [], [], [], []
    adj_on, si_unc = bool(int(c["rt_delay_adjust"])), float(c["rt_si_mean_sd"]) > 0 or float(c["rt_si_sd_sd"]) > 0
    w = serial_interval_pmf(float(c["rt_si_mean"]), float(c["rt_si_sd"]))
    rt_series = []
    for place in places:
        if cc is not None:
            start, daily, used = daily_from_counts(cc, "ALL" if place == "ALL" else place)
        else:
            start, daily, used = daily_from_table(rows, c["epi_date_column"], "state", None if place == "ALL" else place)
        total = float(daily.sum()) if daily.size else 0.0
        if total <= 0:
            status["parts"][f"series:{place}"] = "no dated cases"
            continue
        if apply_k and total < k:
            status["parts"][f"series:{place}"] = f"fewer than k={k} dated cases: not shown"
            continue
        weeks, wc = weekly(start, daily)
        src = "+".join(f"{kk}:{v}" for kk, v in used.items())
        for wd, n in zip(weeks, wc):
            wk_rows.append([place, wd.isoformat(), _mask(n, k, apply_k), basis, src])
        if "rt" in which:
            if daily.size < 3 * int(c["rt_window_days"]):
                status["parts"][f"rt:{place}"] = f"series too short ({daily.size} days) for a {c['rt_window_days']}-day window"
            else:
                lagrows, _bad = lags_from_table(rows) if cc is None else ([], 0)
                prov = 0
                if lagrows:
                    prov = min(28, int(np.quantile([(cl - o).days for o, cl in lagrows], 0.9)))
                for r in rt_cori(daily, w, int(c["rt_window_days"]), provisional_days=prov, seed=int(c["epi_seed"])):
                    end = start + dt.timedelta(days=r["t"])
                    hide = apply_k and r["window_cases"] < k
                    rt_rows.append([place, end.isoformat(), _mask(r["window_cases"], k, apply_k), "" if hide else f"{r['median']:.3f}",
                                    "" if hide else f"{r['lo']:.3f}", "" if hide else f"{r['hi']:.3f}", "" if hide else f"{r['mean']:.3f}",
                                    "yes" if r["provisional"] else "no", f"fewer than k={k} cases in window: withheld" if hide else "", basis])
                    if place == "ALL":
                        rt_series.append((end.isoformat(), None if hide else r["median"], None if hide else r["lo"], None if hide else r["hi"]))
                if adj_on or si_unc:
                    _rt_adjusted(adj_rows, status, place, daily, start, rows, cc, c, k, apply_k, basis)
        if "nowcast" in which:
            if cc is not None:
                status["parts"]["nowcast"] = "not provided for a case-count file (it has no onset-to-collection delays); use the sample table"
            else:
                pairs, _ = lags_from_table(rows, "state", None if place == "ALL" else place)
                nc = nowcast(pairs, int(c["nowcast_max_delay_days"]), seed=int(c["epi_seed"]),
                             delay_mean=float(c["nowcast_delay_mean"]) or None, delay_sd=float(c["nowcast_delay_sd"]) or None)
                if not nc["ok"]:
                    status["parts"][f"nowcast:{place}"] = nc["reason"]
                else:
                    for r in nc["rows"]:
                        hide = apply_k and r["observed"] < k
                        nc_rows.append([place, r["week_start"].isoformat(), _mask(r["observed"], k, apply_k), f"{r['fraction_observed']:.3f}",
                                        "" if hide or r["nowcast"] is None else f"{r['nowcast']:.1f}",
                                        "" if hide or r["lo"] is None else f"{r['lo']:.1f}", "" if hide or r["hi"] is None else f"{r['hi']:.1f}",
                                        f"fewer than k={k} cases: withheld" if hide else r["note"], nc["method"]])
        if "anomaly" in which:
            meths = {"farrington": [farrington], "ears": [ears_c2], "both": [farrington, ears_c2]}[c["anomaly_method"]]
            for fn in meths:
                try:
                    base = min(int(c["anomaly_baseline_weeks"]), len(wc) - 2 - 3)         # a short series gets a shorter baseline (never below 8 weeks)
                    if fn is farrington and base < int(c["anomaly_baseline_weeks"]) and base >= 8:
                        status["parts"][f"anomaly:{place}:farrington_baseline"] = f"baseline shortened to {base} weeks (series has {len(wc)})"
                    res = fn(wc, **({"baseline": max(base, 8), "alpha": float(c["anomaly_alpha"]), "min_cases": int(c["anomaly_min_cases"])}
                                    if fn is farrington else {"min_cases": int(c["anomaly_min_cases"])}))
                except np.linalg.LinAlgError:
                    res = []
                if not res:
                    status["parts"][f"anomaly:{place}:{fn.__name__}"] = f"too few weeks ({len(wc)}) for the baseline"
                for r in res:
                    hide = apply_k and r["observed"] < k
                    an_rows.append([place, weeks[r["index"]].isoformat(), fn.__name__, _mask(r["observed"], k, apply_k), f"{r['expected']:.2f}",
                                    f"{r['upper']:.2f}", "" if hide else ("ALERT" if r["alert"] else "no"), "" if r["phi"] is None else f"{r['phi']:.2f}", basis])
    _write_tsv(out / "weekly_series.tsv", ["place", "week_start", "cases", "basis", "date_source"], wk_rows)
    if "rt" in which:
        _write_tsv(out / "rt.tsv", ["place", "window_end", "cases_in_window", "rt_median", "rt_lo95", "rt_hi95", "rt_mean", "provisional", "note", "basis"], rt_rows)
        if rt_series:
            _svg(out / "rt.svg", "Effective reproduction number (95% interval)", [x[0] for x in rt_series], [("Rt", [x[1] for x in rt_series],
                 [x[2] for x in rt_series], [x[3] for x in rt_series])], "Rt")
    if "rt" in which and (adj_on or si_unc):
        _write_tsv(out / "rt_adjusted.tsv", ["place", "window_end", "cases_in_window", "rt_median", "rt_lo95", "rt_hi95", "rt_mean",
                                             "delay_adjusted", "si_uncertainty", "note", "basis"], adj_rows)
    if "nowcast" in which:
        _write_tsv(out / "nowcast.tsv", ["place", "week_start", "observed", "fraction_expected_observed", "nowcast", "lo95", "hi95", "note", "method"], nc_rows)
    if "anomaly" in which:
        _write_tsv(out / "anomalies.tsv", ["place", "week_start", "method", "observed", "expected", "upper_limit", "signal", "dispersion", "basis"], an_rows)
    if "seir" in which:
        _seir_outputs(out, c, status)
    status["n_rt"], status["n_nowcast"], status["n_anomaly_rows"] = len(rt_rows), len(nc_rows), len(an_rows)
    _finish(out, status, basis, c)
    return status


def _seir_outputs(out: Path, c: dict, status: dict):
    N, days = int(c["seir_population"]), int(c["seir_horizon_days"])
    scen = [("baseline", 0.0)]
    if float(c["seir_reduction"]) > 0:
        scen.append((f"transmission_reduced_{int(100 * float(c['seir_reduction']))}pct_from_day_{int(c['seir_intervention_day'])}", float(c["seir_reduction"])))
    rows, series = [], []
    for name, red in scen:
        m = seir_ode(N, float(c["seir_r0"]), float(c["seir_incubation_days"]), float(c["seir_infectious_days"]), float(c["seir_initial_infectious"]),
                     0.0, days, reduction=red, intervention_day=int(c["seir_intervention_day"]))
        st = None
        if int(c["seir_stochastic_runs"]) > 0:
            st = seir_stochastic(N, float(c["seir_r0"]), float(c["seir_incubation_days"]), float(c["seir_infectious_days"]), int(c["seir_initial_infectious"]),
                                 days, int(c["seir_stochastic_runs"]), int(c["epi_seed"]), red, int(c["seir_intervention_day"]))
        for d in range(0, days + 1, 7):
            q = ["", "", ""] if st is None else [f"{np.quantile(st[:, d], p):.0f}" for p in (0.05, 0.5, 0.95)]
            rows.append([name, d, f"{m['S'][d]:.0f}", f"{m['E'][d]:.0f}", f"{m['I'][d]:.0f}", f"{m['R'][d]:.0f}", f"{m['new'][d]:.0f}", *q,
                         "SCENARIO, not a prediction; placeholder parameters unless you set them"])
        series.append((name[:18], list(m["I"][::7]), None, None))
    _write_tsv(out / "seir_scenarios.tsv", ["scenario", "day", "susceptible", "exposed", "infectious", "recovered", "new_infections_that_day",
                                           "stochastic_I_p5", "stochastic_I_p50", "stochastic_I_p95", "note"], rows)
    _svg(out / "seir.svg", "SEIR scenario: people infectious (not a prediction)", [d for d in range(0, days + 1, 7)], series, "infectious")
    g = early_growth_rate(float(c["seir_r0"]), float(c["seir_incubation_days"]), float(c["seir_infectious_days"]))
    status["parts"]["seir"] = f"early growth {g:.4f}/day (doubling {math.log(2) / g:.1f} d)" if g > 0 else "R0 <= 1: no sustained growth"


def _finish(out: Path, status: dict, basis: str, c: dict):
    from . import modelcheck
    status["validation"] = {"rt_cori": modelcheck.label("rt_cori")}
    (out / "caveats.txt").write_text(caveats(basis, c), encoding="utf-8")
    (out / "epi_models_status.json").write_text(json.dumps(status, indent=1, default=str), encoding="utf-8")
