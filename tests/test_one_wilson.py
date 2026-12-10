"""Every Wilson interval in the dashboards is the one in genosuv.stats, with each caller's own empty-denominator convention."""
import math

import pytest

from genosuv import stats
from genosuv.dashboard import common as C
from genosuv.dashboard.interp import generic as G

GRID = [(0, 5), (5, 5), (1, 200), (3, 10), (50, 100), (0, 1), (1, 1)]


@pytest.mark.parametrize("k,n", GRID)
def test_callers_agree_with_stats(k, n):
    ref = stats.wilson(k, n)
    for fn in (C.wilson, G.wilson):
        lo, hi = fn(k, n)
        assert lo == pytest.approx(ref[0]) and hi == pytest.approx(ref[1])
        assert 0.0 <= lo <= hi <= 1.0


def test_zero_denominator_conventions():
    assert C.wilson(0, 0) == (None, None) and G.wilson(0, 0) is None
    assert all(math.isnan(v) for v in stats.wilson(0, 0))


def test_other_packs_delegate_not_copy():
    import inspect
    from genosuv.dashboard import alignment, amr, cohort, negatives, operations
    for mod in (alignment, amr, cohort, operations):
        assert "C.wilson" in inspect.getsource(mod._wilson)
    assert "stats.wilson" in inspect.getsource(negatives.wilson)
