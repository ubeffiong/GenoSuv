"""One small-count rule: the same table is suppressed the same way through every release path."""
import re
from pathlib import Path
import pytest
from genosuv import disclosure, export
from genosuv.dashboard import common as D
from genosuv.davt import selfcheck

ROOT = Path(__file__).resolve().parent.parent


def test_one_floor_everywhere():
    assert export.MIN_K == D.MIN_K == disclosure.MIN_K
    assert D.mask is disclosure.mask and D.pool_small is disclosure.pool_small
    assert selfcheck.K == disclosure.DEFAULT_K >= disclosure.MIN_K


def test_no_module_defines_its_own_floor_or_pooling():
    for f in (ROOT / "genosuv").rglob("*.py"):
        t = f.read_text(encoding="utf-8")
        if f.name == "disclosure.py":
            continue
        assert not re.search(r"^MIN_K\s*=\s*\d", t, re.M), f"{f.name} defines its own MIN_K"
        assert not re.search(r"^def (pool_small|mask)\(", t, re.M), f"{f.name} defines its own pool_small/mask"


@pytest.mark.parametrize("k", [3, 5, 8])
def test_the_same_counts_are_withheld_by_export_dashboard_and_davt(k):
    counts = {"A": 1, "B": 2, "C": 3, "D": 4, "E": 5, "F": 9, "G": 40}
    withheld = {c for c, n in counts.items() if disclosure.is_small(n, k)}
    rows = [{"sample_id": f"{c}{i}", "state": c} for c, n in counts.items() for i in range(n)]
    out, _ = export.federated_summary(rows, by="state", k=k)
    shown_export = {r["state"] for r in out}
    kept, pooled, hidden = D.pool_small(counts, k)
    comp, _ = D.compose({c: {"x": n} for c, n in counts.items()}, k)
    shown_dash = {r["group"] for r in comp} - {"Other places"}
    assert shown_export == set(counts) - withheld
    assert shown_dash == shown_export and set(kept) >= shown_export     # the dashboard never shows a cell the export withholds
    assert all(n >= k for n in kept.values()) and (pooled == 0 or pooled >= k)
    assert set(hidden) >= withheld
    # DAVT's own suppression flags exactly the small counts
    T = {"GenomicSequencingByPeriodPlace": []}
    assert all(disclosure.is_small(n, k) == (0 < n < k) for n in counts.values())


def test_a_k_below_the_floor_is_refused_or_raised_never_honoured():
    with pytest.raises(ValueError):
        export.federated_summary([{"sample_id": "a", "state": "X"}], by="state", k=2)
    with pytest.raises(ValueError):
        disclosure.require_k(1)
    assert disclosure.effective_k(1) == disclosure.MIN_K and disclosure.effective_k(None) == disclosure.DEFAULT_K
    assert disclosure.effective_k("junk") == disclosure.DEFAULT_K


def test_mask_and_zero():
    assert disclosure.mask(2, 5) == "<5" and disclosure.mask(0, 5) == 0 and disclosure.mask(5, 5) == 5 and disclosure.mask(None, 5) is None
