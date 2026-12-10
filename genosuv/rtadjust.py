"""Rt that carries two things the plain sliding-window estimate leaves out: serial-interval uncertainty and reporting delay.

`epimodels.rt_cori` treats the serial interval as exactly known and only FLAGS recent windows as provisional. Two consequences:

* the interval is too narrow whenever the serial interval is itself uncertain (and for Lassa it is not known: see the PLACEHOLDER notes);
* the newest windows are biased low while late reports are still arriving, and the flag says so without correcting it.

This module adds the two corrections as separate, optional functions, so the plain estimate is unchanged.

  si_draws()      draws (mean, sd) pairs around the central serial interval. The widths are the USER'S: nothing here knows a real
                  serial interval, so with both widths at 0 there is no uncertainty to carry and the result equals the plain estimate.
  adjust_daily()  divides each day's count by the share of its cases expected to have been reported by the data cut, and DROPS the days
                  where that share is below `min_fraction` (dividing by a tiny share only multiplies noise). Days dropped are reported.
  rt_pooled()     the Cori posterior for each serial-interval draw, pooled: the interval is the 2.5-97.5% of the mixture.

What this does not do. It does not know the delay or the serial interval: both come from the data or from settings. The delay is assumed
the same on every day, and the adjusted counts are treated as counts although they are estimates, so the interval is still somewhat too
narrow at the end of the series (the adjustment's own uncertainty is not propagated). Not validated on real surveillance data.
"""
from __future__ import annotations

import numpy as np

from .epimodels import serial_interval_pmf

MIN_SI_MEAN = 0.5        # a draw below these is clipped: a serial interval of under half a day is not a serial interval
MIN_SI_SD = 0.25


def si_draws(mean: float, sd: float, mean_sd: float = 0.0, sd_sd: float = 0.0, n: int = 50, seed: int = 1) -> list:
    """[(mean, sd), ...]. One pair, the central one, when both widths are 0; otherwise `n` normal draws clipped to positive values."""
    if mean <= 0 or sd <= 0:
        raise ValueError("serial interval mean and sd must be positive")
    if mean_sd < 0 or sd_sd < 0:
        raise ValueError("the uncertainty widths cannot be negative")
    if mean_sd == 0 and sd_sd == 0:
        return [(float(mean), float(sd))]
    rng = np.random.default_rng(seed)
    m = np.maximum(rng.normal(mean, mean_sd, n), MIN_SI_MEAN)
    s = np.maximum(rng.normal(sd, sd_sd, n), MIN_SI_SD)
    return [(float(a), float(b)) for a, b in zip(m, s)]


def delay_fraction(pmf, ages) -> np.ndarray:
    """Share of cases expected to be reported `age` days after onset. Negative ages (onset after the data cut) give 0."""
    p = np.asarray(pmf, float)
    if p.size == 0 or p.sum() <= 0:
        raise ValueError("the delay distribution is empty")
    cdf = np.cumsum(p / p.sum())
    a = np.asarray(ages, int)
    return np.where(a < 0, 0.0, cdf[np.clip(a, 0, cdf.size - 1)])


def adjust_daily(daily, ages, pmf, min_fraction: float = 0.5) -> dict:
    """{'daily': adjusted counts, 'kept': days kept, 'dropped': days dropped from the end, 'fraction': share reported per kept day}.

    `ages[t]` is the number of days from day t to the data cut. The expected share reported grows with age, so the days dropped are always
    the newest ones."""
    if not 0 < min_fraction <= 1:
        raise ValueError("min_fraction must be in (0, 1]")
    d = np.asarray(daily, float)
    f = delay_fraction(pmf, ages)
    ok = np.flatnonzero(f >= min_fraction)
    kept = int(ok[-1]) + 1 if ok.size else 0
    return {"daily": d[:kept] / f[:kept] if kept else np.zeros(0), "kept": kept, "dropped": int(d.size - kept), "fraction": f[:kept]}


def rt_pooled(daily, si_mean: float, si_sd: float, si_mean_sd: float = 0.0, si_sd_sd: float = 0.0, window: int = 14, step: int = 7,
              n_si: int = 50, draws_per: int = 300, prior_shape: float = 1.0, prior_scale: float = 5.0, seed: int = 1) -> list:
    """Sliding-window Rt (Cori et al. 2013) with the serial interval drawn from `si_draws` and the posteriors pooled.

    Windows are laid out from the CENTRAL serial interval, as `epimodels.rt_cori` does, so the rows line up with the plain estimate.
    Row: {t, window_cases, mean, median, lo, hi, n_si} where n_si is how many serial-interval draws contributed."""
    d = np.asarray(daily, float)
    n = d.size
    central = serial_interval_pmf(si_mean, si_sd)
    first = window - 1 + int(round(float(np.dot(np.arange(central.size), central))))
    pairs = si_draws(si_mean, si_sd, si_mean_sd, si_sd_sd, n_si, seed)
    lams = [np.convolve(d, serial_interval_pmf(m, s))[:n] for m, s in pairs]
    out = []
    for t in list(range(n - 1, first - 1, -step))[::-1]:
        lo = t - window + 1
        if lo < 0:
            continue
        sI = float(d[lo:t + 1].sum())
        rng = np.random.default_rng(seed + t)
        pool, used = [], 0
        for lam in lams:
            sL = float(lam[lo:t + 1].sum())
            if sL <= 0:
                continue
            pool.append(rng.gamma(prior_shape + sI, 1.0 / (1.0 / prior_scale + sL), draws_per))
            used += 1
        if not used:
            continue
        g = np.concatenate(pool)
        out.append({"t": t, "window_cases": sI, "mean": float(g.mean()), "median": float(np.median(g)),
                    "lo": float(np.quantile(g, 0.025)), "hi": float(np.quantile(g, 0.975)), "n_si": used})
    return out
