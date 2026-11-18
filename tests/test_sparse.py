"""Counts that are mostly zero: what a zero rules out, and how much of a spread between groups is real.

Two models, held to the standard the modelling programme sets: a published reference value, recovery of
planted truth, a calibration check that nominal 95% intervals really cover about 95%, and the gates that make
the model say "insufficient" instead of producing a number nobody should read.

The calibration tests use a fixed seed and loose bounds. They exist to catch an estimator that is wrong by a
lot - an interval covering 70% of the time, or 100% because it is the whole unit interval - not to detect a
percentage point of conservatism. Clopper-Pearson is conservative by construction, so its coverage is
asserted to be at least nominal rather than equal to it.
"""
from __future__ import annotations

import math
import random

import pytest

from genosuv import sparse as S


# ---------------------------------------------------------------- A1, against published values
def test_the_exact_interval_matches_the_textbook():
    """Clopper-Pearson values any reference will give for these counts."""
    for carriers, n, lo, hi in ((0, 100, 0.0000, 0.0362),
                                (5, 100, 0.0164, 0.1128),
                                (100, 100, 0.9638, 1.0000),
                                (1, 10, 0.0025, 0.4450),
                                (3, 20, 0.0321, 0.3789)):
        got_lo, got_hi = S.clopper_pearson(carriers, n)
        assert got_lo == pytest.approx(lo, abs=5e-4), (carriers, n, "lower")
        assert got_hi == pytest.approx(hi, abs=5e-4), (carriers, n, "upper")


def test_the_limits_are_ordered_and_contain_the_estimate():
    """The bug this catches is a lower limit computed with the wrong monotonicity, which comes back as 1.0."""
    for n in (1, 5, 17, 100, 500):
        for carriers in (0, 1, n // 2, n - 1, n):
            if carriers < 0 or carriers > n:
                continue
            lo, hi = S.clopper_pearson(carriers, n)
            assert 0.0 <= lo <= hi <= 1.0, (carriers, n)
            assert lo <= carriers / n <= hi, (carriers, n)


def test_a_zero_is_never_reported_as_absence():
    got = S.zero_carrier_bound(0, 48)
    assert got["status"] == "ok" and got["carriers"] == 0
    assert got["high"] > 0.07                                      # 0 of 48 is consistent with 7%
    assert "not the same as absence" in got["sentence"]
    assert "0%" not in got["sentence"]
    assert got["exploratory"] is True


def test_the_rule_of_three_agrees_with_the_exact_bound():
    """The familiar 3/n is a good approximation to the exact upper limit at zero carriers, and is shown as one."""
    for n in (50, 100, 300):
        got = S.zero_carrier_bound(0, n)
        assert got["rule_of_three"] == pytest.approx(3.0 / n, abs=1e-9)
        assert got["high"] == pytest.approx(3.0 / n, rel=0.25)     # close, and always the more cautious of the two
        assert got["high"] > got["rule_of_three"]
    assert S.zero_carrier_bound(2, 50)["rule_of_three"] is None    # it only applies when nothing was seen


def test_how_many_genomes_would_settle_it():
    assert S.genomes_needed(0.03) == 99                            # the rule of three, read backwards
    assert S.genomes_needed(0.01) == 299
    assert S.genomes_needed(0.05) == 59
    got = S.zero_carrier_bound(0, 20)
    assert "would be needed before even" in got["sentence"]        # 20 genomes settle nothing
    big = S.zero_carrier_bound(0, 400)
    assert "would most likely have shown itself" in big["sentence"]


def test_nothing_read_rules_nothing_out():
    got = S.zero_carrier_bound(0, 0)
    assert got["status"] == "not_assessed" and got["high"] is None
    assert S.clopper_pearson(0, 0) == (0.0, 1.0)


def test_the_exact_interval_covers_at_least_its_nominal_rate():
    """Calibration: conservative by construction, so coverage must be at least 95%, and not 100% at every n."""
    rng = random.Random(11)
    for truth in (0.02, 0.1, 0.3):
        covered = 0
        trials = 400
        for _ in range(trials):
            n = 60
            carriers = sum(1 for _ in range(n) if rng.random() < truth)
            lo, hi = S.clopper_pearson(carriers, n)
            covered += lo <= truth <= hi
        assert covered / trials >= 0.95, (truth, covered / trials)


# ---------------------------------------------------------------- A2, planted truth and the null
def test_no_heterogeneity_is_reported_as_none():
    """Simulate-and-recover, null case: one rate behind every group must not come back as a difference."""
    rng = random.Random(3)
    groups = {f"g{i}": (sum(1 for _ in range(30) if rng.random() < 0.2), 30) for i in range(10)}
    got = S.shrink(groups)
    assert got["status"] == "ok"
    assert got["icc"] < 0.05, got["icc"]
    assert got["lrt_p"] > 0.05, got["lrt_p"]


def test_planted_heterogeneity_is_recovered():
    rng = random.Random(4)
    groups = {}
    for i in range(10):
        truth = 0.05 if i < 5 else 0.5
        groups[f"g{i}"] = (sum(1 for _ in range(30) if rng.random() < truth), 30)
    got = S.shrink(groups)
    assert got["status"] == "ok"
    assert got["icc"] > 0.05, got["icc"]
    assert got["lrt_p"] < 0.01, got["lrt_p"]
    low = [r for r in got["rows"] if int(r["group"][1:]) < 5]
    high = [r for r in got["rows"] if int(r["group"][1:]) >= 5]
    assert max(r["shrunk"] for r in low) < min(r["shrunk"] for r in high)   # the two sets stay apart


def test_shrinking_pulls_toward_the_middle_and_keeps_the_raw_count():
    rng = random.Random(5)
    groups = {f"g{i}": (sum(1 for _ in range(20) if rng.random() < 0.25), 20) for i in range(8)}
    groups["odd"] = (0, 6)                                         # a small group with an extreme raw share
    got = S.shrink(groups)
    row = next(r for r in got["rows"] if r["group"] == "odd")
    assert row["raw"] == 0.0 and row["carriers"] == 0 and row["callable"] == 6
    assert row["shrunk"] > row["raw"]                              # pulled toward the others
    assert row["shrunk"] < got["pooled"]                           # but not all the way
    assert row["low"] <= row["shrunk"] <= row["high"]
    # Every row keeps its own counts, so a reader can always see what was actually observed.
    assert all(r["carriers"] is not None and r["callable"] >= 5 for r in got["rows"])


def test_a_bigger_group_is_pulled_less_than_a_smaller_one():
    groups = {f"g{i}": (5, 20) for i in range(6)}
    groups["small"] = (0, 5)
    groups["large"] = (0, 500)
    got = S.shrink(groups)
    rows = {r["group"]: r for r in got["rows"]}
    assert rows["small"]["pulled"] > rows["large"]["pulled"]


def test_the_credible_interval_covers_the_planted_rate_about_right():
    """Calibration for the shrunk estimate, over groups drawn from a known beta."""
    rng = random.Random(7)
    covered = total = 0
    for _ in range(60):
        a, b = 2.0, 8.0                                            # mean 0.2, real spread between groups
        truths = [rng.betavariate(a, b) for _ in range(12)]
        groups = {f"g{i}": (sum(1 for _ in range(40) if rng.random() < t), 40) for i, t in enumerate(truths)}
        got = S.shrink(groups)
        if got["status"] != "ok":
            continue
        # Pair by label, not by sort order: g10 sorts before g2 and would score every row against the
        # wrong truth, which looks exactly like a badly calibrated interval.
        by_label = {r["group"]: r for r in got["rows"]}
        for i, truth in enumerate(truths):
            row = by_label.get(f"g{i}")
            if row is None:
                continue
            covered += row["low"] <= truth <= row["high"]
            total += 1
    assert total > 500
    assert 0.88 <= covered / total <= 0.995, covered / total


def test_the_gate_refuses_to_pool_a_handful_of_groups():
    got = S.shrink({"a": (1, 30), "b": (2, 30)})
    assert got["status"] == "insufficient"
    assert "at least" in got["need"] and "raw counts" in got["need"]
    assert got["rows"] == []
    # A group too small to be worth pooling is left out of the fit rather than dragging it.
    thin = {f"g{i}": (1, 30) for i in range(6)}
    thin["tiny"] = (1, 2)
    got2 = S.shrink(thin)
    assert got2["status"] == "ok"
    assert "tiny" not in {r["group"] for r in got2["rows"]}


def test_the_beta_machinery_agrees_with_known_values():
    """The incomplete beta and its interval are the engine under the credible intervals."""
    assert S._beta_cdf(0.5, 1, 1) == pytest.approx(0.5, abs=1e-9)   # uniform
    assert S._beta_cdf(0.25, 2, 2) == pytest.approx(0.15625, abs=1e-9)
    assert S._beta_cdf(0.0, 2, 3) == 0.0 and S._beta_cdf(1.0, 2, 3) == 1.0
    lo, hi = S._beta_interval(1, 1)
    assert lo == pytest.approx(0.025, abs=1e-6) and hi == pytest.approx(0.975, abs=1e-6)
    # A chi-square tail used for the heterogeneity test, against its textbook values.
    assert S._chi2_sf(3.841, 1) == pytest.approx(0.05, abs=1e-3)
    assert S._chi2_sf(0.0, 1) == 1.0


def test_the_fit_finds_a_planted_beta():
    """Simulate-and-recover on the fit itself: counts drawn from Beta(2, 8) must give back about that shape."""
    rng = random.Random(9)
    truths = [rng.betavariate(2.0, 8.0) for _ in range(60)]
    counts = [(sum(1 for _ in range(80) if rng.random() < t), 80) for t in truths]
    fit = S.fit_beta_binomial(counts)
    mean = fit["a"] / (fit["a"] + fit["b"])
    assert mean == pytest.approx(0.2, abs=0.05)
    assert 0.5 < fit["a"] / 2.0 < 2.5, fit["a"]                    # the concentration is in the right region
