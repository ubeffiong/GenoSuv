"""Two sensitivity models: how fragile an association is, and whether a marker is clustered or scattered.

**Bias bounds** replace an unfalsifiable caveat with a number. "Sequenced patients are not all patients" is
true of every odds ratio on the page and tells a reader nothing about how much to discount one. The E-value
says how strong an unmeasured difference would have to be to account for the whole effect, which can be
compared against the differences that *were* measured. The published worked example is used as the reference.

**Phylogenetic signal** separates two stories behind one carrier share: a change that arose once and spread,
and one that keeps arising. The test is simulate-and-recover against both of its own null distributions — a
single clade, and random labelling — because D on its own is a number without a scale.
"""
from __future__ import annotations

import math
import random

import pytest

from genosuv import bias as B
from genosuv import signal as S

TIPS_A = [f"a{i}" for i in range(15)]
TIPS_B = [f"b{i}" for i in range(15)]
ALL = TIPS_A + TIPS_B
TREE = ("((" + ",".join(f"{t}:0.01" for t in TIPS_A) + "):0.2,("
        + ",".join(f"{t}:0.01" for t in TIPS_B) + "):0.2);")


# ---------------------------------------------------------------- C5, against the published example
def test_the_e_value_is_the_published_formula_evaluated_exactly():
    """E = RR + sqrt(RR * (RR - 1)), checked against values anyone can compute by hand.

    3.9 + sqrt(3.9 * 2.9) = 7.263, the figure quoted for the worked example in VanderWeele and Ding; and
    1.8 + sqrt(1.8 * 0.8) = 1.8 + 1.2 = 3.0 exactly, which is worth asserting as arithmetic rather than as a
    remembered number.
    """
    assert B.e_value(3.9) == pytest.approx(7.263, abs=0.001)
    assert B.e_value(1.8) == pytest.approx(3.0, abs=1e-12)
    assert B.e_value(2.0) == pytest.approx(2.0 + math.sqrt(2.0), abs=1e-12)
    assert B.e_value(1.0) == pytest.approx(1.0, abs=1e-9)


def test_a_protective_effect_gives_the_same_bound_as_its_inverse():
    assert B.e_value(0.5) == pytest.approx(B.e_value(2.0), abs=1e-9)
    assert B.e_value(0.25) == pytest.approx(B.e_value(4.0), abs=1e-9)


def test_an_interval_that_already_includes_no_effect_needs_nothing_explained_away():
    got = B.bound(1.5, 0.8, 2.9, baseline=0.4)
    assert got["interval_includes_no_effect"] is True
    assert got["e_value_limit"] == 1.0
    assert "nothing has to be explained away" in got["sentence"]


def test_a_common_outcome_is_not_pretended_to_be_rare():
    """An odds ratio overstates a risk ratio when the outcome is common, which death among these cases is."""
    common = B.bound(4.0, 2.0, 8.0, baseline=0.5)
    rare = B.bound(4.0, 2.0, 8.0, baseline=0.01)
    assert common["risk_ratio"] == pytest.approx(2.0, abs=1e-9)     # square root of the odds ratio
    assert rare["risk_ratio"] == pytest.approx(4.0, abs=1e-9)
    assert common["e_value"] < rare["e_value"]                      # and so a smaller bound, honestly
    assert "square-root approximation" in common["approximation"]


def test_the_bound_is_reported_for_the_limit_as_well_as_the_estimate():
    got = B.bound(3.9, 1.8, 8.7, baseline=0.02)
    assert got["e_value"] > got["e_value_limit"] > 1.0
    assert "push the interval past no effect" in got["sentence"]


def test_the_unknown_outcome_bounds_are_the_two_extremes():
    got = B.unknown_outcome_bounds(dead=67, alive=41, unknown=83)
    assert got["complete_case"] == pytest.approx(67 / 108, abs=1e-4)
    assert got["lowest"] == pytest.approx(67 / 191, abs=1e-4)       # every unknown survived
    assert got["highest"] == pytest.approx(150 / 191, abs=1e-4)     # every unknown died
    assert got["width"] > 0.4                                       # and the gap is the point
    none_missing = B.unknown_outcome_bounds(dead=10, alive=10, unknown=0)
    assert none_missing["width"] == 0.0


def test_the_run_names_the_weakest_estimate():
    got = B.run({"estimates": [{"label": "state", "odds_ratio": 4.0, "low": 2.0, "high": 8.0, "baseline": 0.3},
                               {"label": "age", "odds_ratio": 1.4, "low": 1.05, "high": 1.9, "baseline": 0.3}],
                 "outcomes": {"dead": 67, "alive": 41, "unknown": 83}}, {})
    assert got["status"] == "ok"
    assert got["weakest"] == "age"                                  # the one least able to survive a confounder
    assert got["outcome_bounds"]["width"] > 0
    assert all(r["exploratory"] for r in got["rows"])


# ---------------------------------------------------------------- B3, simulate and recover
def test_a_marker_in_one_clade_is_clustered_no_more_than_descent_explains():
    got = S.d_statistic(TREE, {t: (t in TIPS_A) for t in ALL}, simulations=300)
    assert got["status"] == "ok"
    assert got["d"] < 0.5
    assert got["p_random"] < 0.05                                   # not random labelling
    assert got["p_brownian"] > 0.05                                 # but descent alone accounts for it
    assert "descent alone would produce" in got["reading"]


def test_a_marker_scattered_at_random_reads_as_arising_more_than_once():
    rng = random.Random(2)
    chosen = set(rng.sample(ALL, 15))
    got = S.d_statistic(TREE, {t: (t in chosen) for t in ALL}, simulations=300)
    assert got["status"] == "ok"
    assert got["d"] > 0.5
    assert got["p_random"] > 0.05
    assert "arising more than once" in got["reading"]


def test_the_two_nulls_bracket_the_observed_value():
    """D is a scale between the two simulated worlds, so it is only meaningful when they differ."""
    got = S.d_statistic(TREE, {t: (t in TIPS_A) for t in ALL}, simulations=300)
    assert got["mean_brownian"] < got["mean_random"]
    assert got["observed"] <= got["mean_random"]


def test_a_marker_too_small_or_too_one_sided_is_refused():
    few = S.d_statistic(TREE, {t: (t in TIPS_A[:2]) for t in ALL}, simulations=50)
    assert few["status"] == "insufficient"
    assert "on each side" in few["need"]
    nobody = S.d_statistic(TREE, {t: False for t in ALL}, simulations=50)
    assert nobody["status"] == "insufficient"


def test_tips_that_could_not_be_read_are_left_out_not_counted_as_non_carriers():
    states = {t: (t in TIPS_A) for t in ALL}
    for t in TIPS_B[:5]:
        states[t] = None
    got = S.d_statistic(TREE, states, simulations=200)
    assert got["tips"] == len(ALL) - 5
    assert got["others"] == len(TIPS_B) - 5


def test_an_unreadable_tree_says_so():
    got = S.d_statistic("not a tree", {t: True for t in ALL})
    assert got["status"] == "not_assessed"
    assert "could not be read" in got["need"]


def test_the_run_reports_every_marker_and_refuses_as_a_whole_when_none_can_be_tested():
    markers = {"clustered": {t: (t in TIPS_A) for t in ALL},
               "tiny": {t: (t in TIPS_A[:2]) for t in ALL}}
    got = S.run({"tree": TREE, "markers": markers}, {"simulations": 150})
    assert got["status"] == "ok"
    assert {r["marker"] for r in got["rows"]} == {"clustered", "tiny"}
    assert any(r["status"] == "insufficient" for r in got["rows"])

    only_tiny = S.run({"tree": TREE, "markers": {"tiny": markers["tiny"]}}, {"simulations": 150})
    assert only_tiny["status"] == "insufficient" and only_tiny["need"]
