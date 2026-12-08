"""Exploratory short-horizon case-count forecasting with honest baselines.

With a few hundred sequenced cases this is a demonstration of method, not a forecasting product:
every output states the number of months used and whether the model beat the naive baseline."""
from __future__ import annotations

import datetime as dt
from collections import Counter

from . import stats


def monthly_series(rows: list, datecol="collection_date", result=None, by=None) -> dict:
    """{group: [(YYYY-MM, count)...]} with gaps filled by zero."""
    c: Counter = Counter()
    for r in rows:
        d = r.get(datecol)
        if not d or (result and r.get("result") != result):
            continue
        c[((r.get(by) or "Unknown") if by else "ALL", d[:7])] += 1
    groups = sorted({g for g, _ in c})
    out = {}
    for g in groups:
        months = sorted(m for gg, m in c if gg == g)
        y, m = map(int, months[0].split("-"))
        ey, em = map(int, months[-1].split("-"))
        series = []
        while (y, m) <= (ey, em):
            key = f"{y:04d}-{m:02d}"
            series.append((key, c.get((g, key), 0)))
            m += 1
            if m == 13:
                y, m = y + 1, 1
        out[g] = series
    return out


def _ses(train: list, alpha: float) -> float:
    lvl = train[0]
    for v in train[1:]:
        lvl = alpha * v + (1 - alpha) * lvl
    return lvl


def _fit_alpha(train: list) -> float:
    best, a_best = None, 0.3
    for a in (0.1, 0.2, 0.3, 0.5, 0.7, 0.9):
        err, lvl = 0.0, train[0]
        for v in train[1:]:
            err += abs(v - lvl)
            lvl = a * v + (1 - a) * lvl
        if best is None or err < best:
            best, a_best = err, a
    return a_best


def models(train: list, season: int = 12) -> dict:
    out = {"naive_last": float(train[-1]), "mean_last3": sum(train[-3:]) / len(train[-3:])}
    out["exp_smoothing"] = _ses(train, _fit_alpha(train))
    if len(train) >= 2 * season:
        out["seasonal_naive"] = float(train[-season])
    return out


def rolling_eval(counts: list, min_train: int = 6, horizon: int = 1) -> list:
    errs: dict = {}
    for t in range(min_train, len(counts) - horizon + 1):
        train, actual = counts[:t], counts[t + horizon - 1]
        for name, pred in models(train).items():
            errs.setdefault(name, []).append(abs(pred - actual))
    rows = []
    base = stats.mean(errs["naive_last"]) if errs.get("naive_last") else None
    for name, e in errs.items():
        mae = stats.mean(e)
        rows.append({"model": name, "n_forecasts": len(e), "mae": round(mae, 3),
                     "mae_vs_naive": round(mae / base, 3) if base else "",
                     "beats_naive": int(base is not None and mae < base * 0.95)})
    return sorted(rows, key=lambda r: r["mae"])


def forecast(rows: list, horizon: int = 3, by=None, min_months: int = 12, **kw) -> tuple:
    """Returns (evaluation_rows, forecast_rows)."""
    ev, fc = [], []
    for g, ser in monthly_series(rows, by=by, **kw).items():
        counts = [v for _, v in ser]
        if len(counts) < min_months:
            ev.append({"group": g, "months": len(counts), "model": "NONE", "n_forecasts": 0, "mae": "", "mae_vs_naive": "",
                       "beats_naive": 0, "note": f"fewer than {min_months} months: no forecast attempted"})
            continue
        # The backtest must evaluate the horizon that is actually forecast: scoring one-month-
        # ahead accuracy and then publishing a three-month-ahead number reported an error the
        # forecast never had. Each horizon is backtested separately.
        per_h = {h: rolling_eval(counts, horizon=h) for h in range(1, horizon + 1)}
        res = per_h.get(1) or []
        for h, rows_h in per_h.items():
            for r in rows_h:
                ev.append({"group": g, "months": len(counts), "horizon": h, **r, "note": "exploratory"})
        if not any(per_h.values()):
            continue
        y0, m0 = map(int, ser[-1][0].split("-"))
        y, m = y0, m0
        for h in range(1, horizon + 1):
            rh = per_h.get(h) or []
            if not rh:
                continue
            best = rh[0]["model"]
            point = models(counts)[best]
            # The interval widens with the horizon, taken from that horizon's own backtest
            # errors: a constant band implied the three-month forecast was as certain as the
            # one-month forecast.
            band = _band(counts, h, best)
            m += 1
            if m == 13:
                y, m = y + 1, 1
            fc.append({"group": g, "month": f"{y:04d}-{m:02d}", "horizon": h, "model": best,
                       "forecast": round(point, 2),
                       "low_80": round(max(0.0, point - band), 2), "high_80": round(point + band, 2),
                       "backtest_mae": rh[0]["mae"], "beats_naive_in_backtest": rh[0]["beats_naive"],
                       "note": "EXPLORATORY: reported cases are sequencing/testing-dependent, not incidence; "
                               "the interval comes from this horizon's own backtest errors"})
    return ev, fc


def _band(counts: list, horizon: int, model: str, min_train: int = 6) -> float:
    """80th percentile of the chosen model's absolute backtest errors at this horizon."""
    errs = []
    for t in range(min_train, len(counts) - horizon + 1):
        train, actual = counts[:t], counts[t + horizon - 1]
        preds = models(train)
        if model in preds:
            errs.append(abs(preds[model] - actual))
    return stats.quantile(errs, 0.8) if errs else 0.0


# ---- probabilistic scoring (plan C6) -----------------------------------------------------------
# A point forecast with one 80% band says nothing about whether the band is honest. This scores
# forecasts the way forecast hubs do: a weighted interval score (lower is better) and the share of
# actual values that fell inside the 50% and 90% intervals (should sit near 50 and 90).
# Intervals come from each model's OWN earlier errors at the same horizon, using only origins that
# were already resolved when the forecast was made - no look-ahead. No random numbers are used, so
# the same series always gives the same scores.

ALPHAS = (0.1, 0.5)               # 90% and 50% central intervals
MIN_RESIDUALS = 4                 # earlier errors needed before a model may issue an interval


def interval_score(actual: float, low: float, high: float, alpha: float) -> float:
    """Gneiting-Raftery interval score: width plus a penalty, scaled by 2/alpha, for a miss."""
    miss = (low - actual) if actual < low else (actual - high) if actual > high else 0.0
    return (high - low) + (2.0 / alpha) * miss


def weighted_interval_score(actual: float, median: float, intervals: dict) -> float:
    """WIS = (0.5*|y - median| + sum(alpha/2 * IS_alpha)) / (K + 0.5); `intervals` maps alpha -> (low, high)."""
    k = len(intervals)
    total = 0.5 * abs(actual - median)
    for alpha, (lo, hi) in intervals.items():
        total += (alpha / 2.0) * interval_score(actual, lo, hi, alpha)
    return total / (k + 0.5)


def _ensemble(preds: dict) -> float:
    base = [v for k, v in preds.items() if k != "seasonal_naive"] or list(preds.values())
    return sum(base) / len(base)


def _all_predictions(train: list) -> dict:
    preds = models(train)
    preds["ensemble"] = _ensemble(preds)
    return preds


def probabilistic_eval(counts: list, horizon: int = 1, min_train: int = 6) -> list:
    """Rolling-origin WIS and coverage per model (including the ensemble of the baselines).
    Rows carry `relative_wis` against `naive_last`; below 1 means better than the naive forecast."""
    resid: dict = {}      # model -> [(origin, error)] with the error known only once actual was observed
    scored: dict = {}     # model -> [(wis, in50, in90)]
    for t in range(min_train, len(counts) - horizon + 1):
        actual = counts[t + horizon - 1]
        preds = _all_predictions(counts[:t])
        for name, point in preds.items():
            # an earlier origin's error is usable only if its target month is before this origin
            known = [e for (origin, e) in resid.get(name, []) if origin + horizon - 1 < t]
            if len(known) >= MIN_RESIDUALS:
                ints = {}
                for a in ALPHAS:
                    lo = point + stats.quantile(known, a / 2)
                    hi = point + stats.quantile(known, 1 - a / 2)
                    ints[a] = (max(0.0, lo), max(0.0, hi))
                med = max(0.0, point + stats.quantile(known, 0.5))
                scored.setdefault(name, []).append((
                    weighted_interval_score(actual, med, ints),
                    int(ints[0.5][0] <= actual <= ints[0.5][1]),
                    int(ints[0.1][0] <= actual <= ints[0.1][1])))
            resid.setdefault(name, []).append((t, actual - point))
    rows = []
    base = stats.mean([w for w, _, _ in scored["naive_last"]]) if scored.get("naive_last") else None
    for name, vals in scored.items():
        wis = stats.mean([w for w, _, _ in vals])
        rows.append({"model": name, "horizon": horizon, "n_scored": len(vals), "wis": round(wis, 3),
                     "coverage_50": round(sum(v[1] for v in vals) / len(vals), 3),
                     "coverage_90": round(sum(v[2] for v in vals) / len(vals), 3),
                     "relative_wis": round(wis / base, 3) if base else ""})
    return sorted(rows, key=lambda r: r["wis"])


def forecast_scores(rows: list, horizon: int = 3, by=None, min_months: int = 12, **kw) -> list:
    """One scoreboard row per group, model and horizon. Groups with a short series say so instead of scoring."""
    out = []
    for g, ser in monthly_series(rows, by=by, **kw).items():
        counts = [v for _, v in ser]
        if len(counts) < min_months:
            out.append({"group": g, "months": len(counts), "model": "NONE", "note": f"fewer than {min_months} months: not scored"})
            continue
        for h in range(1, horizon + 1):
            for r in probabilistic_eval(counts, horizon=h):
                out.append({"group": g, "months": len(counts), **r,
                            "note": "backtest only: how past forecasts of this kind scored, not a promise about the next one"})
    return out
