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
