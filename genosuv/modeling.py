"""Small modelling helpers (standard library): BH correction, ridge logistic regression."""
from __future__ import annotations

import math


def bh(pvals: list) -> list:
    """Benjamini-Hochberg adjusted p-values (None/NaN preserved)."""
    idx = [i for i, p in enumerate(pvals) if p is not None and p == p]
    m = len(idx)
    out = [None] * len(pvals)
    order = sorted(idx, key=lambda i: pvals[i])
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * m / rank)
        out[i] = prev
    return out


def _solve(A, b):
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        if abs(M[piv][c]) < 1e-12:
            raise ValueError("singular matrix")
        M[c], M[piv] = M[piv], M[c]
        for r in range(n):
            if r != c:
                f = M[r][c] / M[c][c]
                for k in range(c, n + 1):
                    M[r][k] -= f * M[c][k]
    return [M[i][n] / M[i][i] for i in range(n)]


def _inverse(A):
    n = len(A)
    cols = [_solve(A, [1.0 if i == j else 0.0 for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def _norm_p(z):
    return math.erfc(abs(z) / math.sqrt(2))


def logistic(X: list, y: list, names: list | None = None, ridge: float = 1e-4, iters: int = 100) -> dict:
    """Ridge-stabilised logistic regression by Newton-Raphson. X rows exclude the intercept.

    Returns {names: {coef, se, odds_ratio, p}}; the tiny ridge keeps separable data finite
    (it is not a substitute for Firth regression - treat extreme ORs as unstable)."""
    n = len(X)
    k = len(X[0]) + 1 if n else 1
    names = ["intercept"] + (names or [f"x{i}" for i in range(k - 1)])
    Z = [[1.0] + list(map(float, r)) for r in X]
    beta = [0.0] * k
    for _ in range(iters):
        mu = [1 / (1 + math.exp(-max(-30, min(30, sum(b * z for b, z in zip(beta, row)))))) for row in Z]
        g = [sum((y[i] - mu[i]) * Z[i][j] for i in range(n)) - (ridge * beta[j] if j else 0) for j in range(k)]
        H = [[sum(mu[i] * (1 - mu[i]) * Z[i][a] * Z[i][b] for i in range(n)) + (ridge if a == b and a else 0)
              for b in range(k)] for a in range(k)]
        try:
            step = _solve(H, g)
        except ValueError:
            break
        beta = [b + s for b, s in zip(beta, step)]
        if max(abs(s) for s in step) < 1e-8:
            break
    try:
        cov = _inverse(H)
        se = [math.sqrt(max(cov[i][i], 0)) for i in range(k)]
    except ValueError:
        se = [float("nan")] * k
    out = {}
    for i, nm in enumerate(names):
        z = beta[i] / se[i] if se[i] and se[i] == se[i] else float("nan")
        out[nm] = {"coef": beta[i], "se": se[i], "odds_ratio": math.exp(max(-30, min(30, beta[i]))),
                   "p": _norm_p(z) if z == z else float("nan")}
    # The covariance matrix, in the fitted order, for callers that need more than the standard errors: a
    # cut-off read off two coefficients has a variance the two errors alone cannot give.
    try:
        out["_cov"] = {"names": list(names), "matrix": cov}
    except NameError:
        out["_cov"] = None
    return out


def _logdet(A) -> float:
    """log|A| by Gaussian elimination; -inf when singular."""
    n = len(A)
    M = [row[:] for row in A]
    s = 0.0
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        if abs(M[piv][c]) < 1e-300:
            return float("-inf")
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
        s += math.log(abs(M[c][c]))
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            for kk in range(c, n):
                M[r][kk] -= f * M[c][kk]
    return s


def _penalised_ll(Z, y, beta) -> float:
    """Firth-penalised log-likelihood: l(beta) + 0.5*log|I(beta)|."""
    n, k = len(Z), len(beta)
    ll = 0.0
    w = []
    for i in range(n):
        eta = max(-30.0, min(30.0, sum(b * z for b, z in zip(beta, Z[i]))))
        mu = 1 / (1 + math.exp(-eta))
        mu = min(max(mu, 1e-12), 1 - 1e-12)
        ll += y[i] * math.log(mu) + (1 - y[i]) * math.log(1 - mu)
        w.append(mu * (1 - mu))
    I = [[sum(w[i] * Z[i][a] * Z[i][b] for i in range(n)) for b in range(k)] for a in range(k)]
    ld = _logdet(I)
    return ll + 0.5 * ld if ld != float("-inf") else float("-inf")


def _firth_fit(Z, y, iters=100, tol=1e-8, fixed=None):
    """Newton iteration for the Firth score equations. `fixed` = (index, value) profiles that
    coefficient out. Returns (beta, Iinv_or_None, converged)."""
    n, k = len(Z), len(Z[0])
    beta = [0.0] * k
    if fixed:
        beta[fixed[0]] = fixed[1]
    Iinv = None
    converged = False
    for _ in range(iters):
        mu = [1 / (1 + math.exp(-max(-30, min(30, sum(b * z for b, z in zip(beta, row)))))) for row in Z]
        w = [m * (1 - m) for m in mu]
        I = [[sum(w[i] * Z[i][a] * Z[i][b] for i in range(n)) for b in range(k)] for a in range(k)]
        try:
            Iinv = _inverse(I)
        except ValueError:
            break
        h = []
        for i in range(n):
            q = sum(Z[i][a] * sum(Iinv[a][b] * Z[i][b] for b in range(k)) for a in range(k))
            h.append(w[i] * q)
        U = [sum((y[i] - mu[i] + h[i] * (0.5 - mu[i])) * Z[i][j] for i in range(n)) for j in range(k)]
        if fixed:
            # Constrained Newton step: solve on the free-coefficient block only. Zeroing one
            # component of the full-model step I^-1 U (the earlier code) is NOT the constrained
            # step - it converges to the wrong point while still reporting convergence. The
            # hat values h above still come from the full information matrix, because the
            # Jeffreys penalty is defined on the full model.
            free = [a for a in range(k) if a != fixed[0]]
            step = [0.0] * k
            if free:
                sub = [[I[a][b] for b in free] for a in free]
                try:
                    sub_inv = _inverse(sub)
                except ValueError:
                    break
                for ia, a in enumerate(free):
                    step[a] = sum(sub_inv[ia][ib] * U[b] for ib, b in enumerate(free))
        else:
            step = [sum(Iinv[a][b] * U[b] for b in range(k)) for a in range(k)]
        mx = max(abs(s) for s in step)
        if mx > 5:                                  # step halving for stability
            step = [s * 5 / mx for s in step]
        beta = [b + s for b, s in zip(beta, step)]
        if max(abs(s) for s in step) < tol:
            converged = True
            break
    return beta, Iinv, converged


def _profile_ci(Z, y, j, beta_hat, ll_hat, level: float = 3.841459, span: float = 10.0):
    """Profile-penalised-likelihood CI for coefficient j by bisection on the LR statistic."""
    def stat(v):
        b, _, _ = _firth_fit(Z, y, fixed=(j, v))
        ll = _penalised_ll(Z, y, b)
        return 2 * (ll_hat - ll) if ll != float("-inf") else float("inf")

    out = []
    for direction in (-1.0, 1.0):
        lo, hi = beta_hat[j], beta_hat[j] + direction * span
        if stat(hi) < level:                        # bound not reached within span
            out.append(float("nan"))
            continue
        for _ in range(40):
            mid = (lo + hi) / 2
            if stat(mid) < level:
                lo = mid
            else:
                hi = mid
        out.append((lo + hi) / 2)
    return out[0], out[1]


def firth(X: list, y: list, names: list | None = None, iters: int = 100, tol: float = 1e-8,
          profile_ci: bool = False) -> dict:
    """Firth bias-reduced logistic regression (Jeffreys-prior penalty): finite estimates under separation.

    Wald p-values by default; `profile_ci=True` adds profile-penalised-likelihood confidence
    limits and a likelihood-ratio p-value, which are the right choice at very small n.
    The result carries '_converged'; callers must not report estimates from a non-converged fit."""
    n = len(X)
    k = len(X[0]) + 1
    names = ["intercept"] + (names or [f"x{i}" for i in range(k - 1)])
    Z = [[1.0] + list(map(float, r)) for r in X]
    beta, Iinv, converged = _firth_fit(Z, y, iters=iters, tol=tol)
    try:
        se = [math.sqrt(max(Iinv[i][i], 0)) for i in range(k)] if Iinv else [float("nan")] * k
    except Exception:
        se = [float("nan")] * k
    ll_hat = _penalised_ll(Z, y, beta) if profile_ci else None
    out = {"_converged": converged}
    for i, nm in enumerate(names):
        z = beta[i] / se[i] if se[i] and se[i] == se[i] else float("nan")
        r = {"coef": beta[i], "se": se[i], "odds_ratio": math.exp(max(-30, min(30, beta[i]))),
             "p": _norm_p(z) if z == z else float("nan"), "converged": converged}
        if profile_ci and converged and ll_hat is not None and ll_hat != float("-inf"):
            lo, hi = _profile_ci(Z, y, i, beta, ll_hat)
            r["ci_low_or"] = math.exp(max(-30, min(30, lo))) if lo == lo else float("nan")
            r["ci_high_or"] = math.exp(max(-30, min(30, hi))) if hi == hi else float("nan")
            b0, _, _ = _firth_fit(Z, y, iters=iters, tol=tol, fixed=(i, 0.0))
            ll0 = _penalised_ll(Z, y, b0)
            lr = 2 * (ll_hat - ll0) if ll0 != float("-inf") else float("nan")
            r["lr_p"] = _chisq1_p(lr) if lr == lr and lr >= 0 else float("nan")
        out[nm] = r
    return out


def _chisq1_p(x: float) -> float:
    """Upper tail of chi-square with 1 df."""
    return math.erfc(math.sqrt(max(x, 0.0) / 2))
