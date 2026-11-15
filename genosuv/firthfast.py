"""Firth penalised logistic regression in numpy: the same algorithm as genosuv.modeling.firth (Jeffreys-prior penalty, constrained Newton step for profiles,
profile-penalised-likelihood intervals by bisection), vectorised.

modeling.firth is pure Python and takes tens of seconds for a handful of fits at n of a few hundred; a dashboard needs about a hundred fits. This module returns the same
numbers (tests/test_dashboard_outcomes.py compares the two on the same data) in milliseconds. Use modeling.firth when a result must be reproduced without numpy.
"""
from __future__ import annotations

import math

import numpy as np

LEVEL = 3.841459      # chi-square(1) 95%


def _mu(Z, beta):
    return 1.0 / (1.0 + np.exp(-np.clip(Z @ beta, -30, 30)))


def pen_ll(Z, y, beta) -> float:
    mu = np.clip(_mu(Z, beta), 1e-12, 1 - 1e-12)
    ll = float(np.sum(y * np.log(mu) + (1 - y) * np.log(1 - mu)))
    I = (Z * (mu * (1 - mu))[:, None]).T @ Z
    sign, ld = np.linalg.slogdet(I)
    return ll + 0.5 * ld if sign > 0 else float("-inf")


def fit(Z, y, iters: int = 100, tol: float = 1e-8, fixed=None, start=None):
    """(beta, Iinv or None, converged). `fixed` = (index, value) profiles that coefficient out. `start` = initial coefficients (a nearby solution converges in a few steps)."""
    n, k = Z.shape
    beta = np.zeros(k) if start is None else np.array(start, float)
    if fixed:
        beta[fixed[0]] = fixed[1]
    Iinv = None
    for _ in range(iters):
        mu = _mu(Z, beta)
        w = mu * (1 - mu)
        I = (Z * w[:, None]).T @ Z
        try:
            Iinv = np.linalg.inv(I)
        except np.linalg.LinAlgError:
            return beta, None, False
        h = w * np.einsum("ij,jk,ik->i", Z, Iinv, Z)
        U = Z.T @ (y - mu + h * (0.5 - mu))
        if fixed:
            free = [a for a in range(k) if a != fixed[0]]
            step = np.zeros(k)
            if free:
                try:
                    step[free] = np.linalg.solve(I[np.ix_(free, free)], U[free])
                except np.linalg.LinAlgError:
                    return beta, Iinv, False
        else:
            step = Iinv @ U
        mx = float(np.max(np.abs(step)))
        if mx > 5:
            step = step * 5 / mx
        beta = beta + step
        if float(np.max(np.abs(step))) < tol:
            return beta, Iinv, True
    return beta, Iinv, False


def _profile(Z, y, j, bh, llh, span: float = 10.0, xtol: float = 1e-7):
    """Profile-likelihood bounds for coefficient j by bisection (to `xtol` on the log-odds scale; 40 halvings at most).
    Each constrained fit starts from the last accepted solution inside the interval, so it needs a few Newton steps instead of a cold start."""
    def stat(v, start):
        b, _, _ = fit(Z, y, fixed=(j, v), start=start)
        ll = pen_ll(Z, y, b)
        return (2 * (llh - ll) if ll != float("-inf") else float("inf")), b

    out = []
    for d in (-1.0, 1.0):
        lo, hi = bh[j], bh[j] + d * span
        warm = np.array(bh, float)
        s_hi, _ = stat(hi, None)
        if s_hi < LEVEL:
            out.append(float("nan"))
            continue
        for _ in range(40):
            if abs(hi - lo) < xtol:
                break
            mid = (lo + hi) / 2
            s, b = stat(mid, warm)
            if s < LEVEL:
                lo, warm = mid, b
            else:
                hi = mid
        out.append((lo + hi) / 2)
    return out[0], out[1]


def firth(X, y, names=None, profile_ci: bool = False, profile_terms=None) -> dict:
    """Same result layout as modeling.firth: {'_converged', name: {coef, se, odds_ratio, p, ci_low_or, ci_high_or, lr_p}} (intercept first).
    `profile_terms` (names) limits the profile intervals and LR p to those terms; the others get Wald p only. None = every term, as modeling.firth does."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    if X.ndim == 1:
        X = X[:, None]
    Z = np.column_stack([np.ones(len(y)), X])
    names = ["intercept"] + (list(names) if names else [f"x{i}" for i in range(X.shape[1])])
    beta, Iinv, conv = fit(Z, y)
    se = np.sqrt(np.maximum(np.diag(Iinv), 0)) if Iinv is not None else np.full(len(beta), np.nan)
    llh = pen_ll(Z, y, beta) if profile_ci else None
    out = {"_converged": conv}
    for i, nm in enumerate(names):
        z = beta[i] / se[i] if se[i] and np.isfinite(se[i]) else float("nan")
        r = {"coef": float(beta[i]), "se": float(se[i]), "odds_ratio": math.exp(max(-30, min(30, beta[i]))),
             "p": math.erfc(abs(z) / math.sqrt(2)) if z == z else float("nan"), "converged": conv}
        if profile_ci and conv and llh is not None and llh != float("-inf") and (profile_terms is None or nm in profile_terms):
            lo, hi = _profile(Z, y, i, beta, llh)
            r["ci_low_or"] = math.exp(max(-30, min(30, lo))) if lo == lo else float("nan")
            r["ci_high_or"] = math.exp(max(-30, min(30, hi))) if hi == hi else float("nan")
            b0, _, _ = fit(Z, y, fixed=(i, 0.0), start=beta)
            ll0 = pen_ll(Z, y, b0)
            lr = 2 * (llh - ll0) if ll0 != float("-inf") else float("nan")
            r["lr_p"] = math.erfc(math.sqrt(max(lr, 0.0) / 2)) if lr == lr and lr >= 0 else float("nan")
        out[nm] = r
    return out
