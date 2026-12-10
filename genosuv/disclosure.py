"""The one small-count rule. Every release path (the export package, the dashboard, DAVT tables, epidemic-model and quarterly reports)
takes its floor and its masking from here, so the same table is suppressed the same way wherever it is shown.

Before this module the export used a floor of 3, the dashboard a floor of 2 and DAVT's self-check a fixed 5, so a count of 2 was shown on
one page and withheld on the next.

* MIN_K     the lowest k any path accepts. A count below k is never shown as a number.
* DEFAULT_K what the settings use when the user does not choose (`k_anonymity`).
* effective_k(k)  k raised to the floor (dashboard/DAVT: quietly) ; require_k(k) refuses a k under the floor (export: loudly).
* is_small(n, k)  True for a count between 1 and k-1 (0 reveals nothing and is shown).
* mask(n, k)      '<k' for a small count, the count otherwise.
* pool_small(counts, k)  categories below k folded into a pool topped up to k, so no hidden count can be got back by subtraction.
"""
from __future__ import annotations

MIN_K = 3
DEFAULT_K = 5


def effective_k(k=None) -> int:
    """`k` raised to the floor; None or unreadable means DEFAULT_K."""
    try:
        v = int(k) if k is not None else DEFAULT_K
    except (TypeError, ValueError):
        v = DEFAULT_K
    return max(MIN_K, v)


def require_k(k) -> int:
    """k as an int, refusing one under the floor (a release with a smaller k hands out single people)."""
    if int(k) < MIN_K:
        raise ValueError(f"k must be at least {MIN_K}: with a smaller k single people are released as they are")
    return int(k)


def is_small(n, k: int) -> bool:
    return n is not None and 0 < n < k


def mask(n, k: int):
    """A single count for display: '<k' when it is between 1 and k-1."""
    return f"<{k}" if is_small(n, k) else n


def pool_small(counts: dict, k: int):
    """Return (kept, pooled, hidden_labels): categories with at least k members stay; the rest are pooled.

    Hiding one small cell is not enough while a total is shown: total minus the visible cells gives the hidden count back. So the pool is
    topped up with the next-smallest visible category until it holds at least k (or nothing visible is left). The pooled number is therefore
    either 0 or at least k, and no single category below k can be recovered by subtraction.
    `hidden_labels` are the categories folded into the pool (their own counts are not shown)."""
    items = sorted(((n, lab) for lab, n in counts.items() if n), key=lambda t: (t[0], str(t[1])))
    kept = [t for t in items if t[0] >= k]
    pool = [t for t in items if t[0] < k]
    pooled = sum(n for n, _ in pool)
    while 0 < pooled < k and kept:
        t = kept.pop(0)
        pool.append(t)
        pooled += t[0]
    return {lab: n for n, lab in kept}, pooled, [lab for _, lab in pool]
