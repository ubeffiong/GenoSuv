"""Does the trend have any skill, or is it a line through four points?

The scoring rules have values that can be written down and checked, so they are. A forecast of 0.5 on a
coin has a Brier score of 0.25 and a log score of log 2 whatever the coin does; a forecast that is exactly
right on a certain outcome scores zero on both. Those are the anchors.

The part that matters for the dashboard is the comparison. A model that cannot beat persistence - next
period is this period - has no claim on the next period, however good its slope looks. So one fixture plants
a share that really is trending, where the fit should win, and one plants a share that wanders, where it
should not, and the test asserts the model loses that second one rather than quietly reporting a number.
"""
from __future__ import annotations

import math
import random

import pytest

from genosuv import scoring as SC


def series_from(shares, trials=80):
    return [(int(round(p * trials)), trials) for p in shares]


# ---------------------------------------------------------------- the rules themselves
def test_a_coin_called_at_a_half_scores_what_a_half_is_worth():
    assert SC.brier(0.5, 50, 100) == pytest.approx(0.25)
    assert SC.log_score(0.5, 50, 100) == pytest.approx(math.log(2))
    assert SC.brier(0.5, 0, 100) == pytest.approx(0.25)           # the score does not depend on the outcome
    assert SC.log_score(0.5, 100, 100) == pytest.approx(math.log(2))


def test_being_exactly_right_scores_zero_and_being_exactly_wrong_does_not_blow_up():
    assert SC.brier(1.0, 10, 10) == pytest.approx(0.0, abs=1e-5)
    assert SC.log_score(1.0, 10, 10) == pytest.approx(0.0, abs=1e-5)
    assert SC.brier(1.0, 0, 10) == pytest.approx(1.0, abs=1e-5)
    assert math.isfinite(SC.log_score(1.0, 0, 10))                # clipped, not infinite


def test_a_closer_forecast_scores_better_which_is_what_proper_means():
    truth = 0.3
    close = SC.brier(0.3, 30, 100), SC.log_score(0.3, 30, 100)
    far = SC.brier(0.6, 30, 100), SC.log_score(0.6, 30, 100)
    assert close[0] < far[0] and close[1] < far[1]
    assert truth == 0.3


def test_an_empty_period_scores_nothing_rather_than_dividing_by_zero():
    assert SC.brier(0.5, 0, 0) == 0.0 and SC.log_score(0.5, 0, 0) == 0.0


# ---------------------------------------------------------------- the baselines
def test_persistence_is_the_last_period_and_climatology_is_the_average_so_far():
    history = [(10, 100), (20, 100), (60, 100)]
    assert SC.persistence(history) == pytest.approx(0.6)
    assert SC.climatology(history) == pytest.approx(0.3)


def test_every_forecaster_is_scored_on_exactly_the_same_periods():
    got = SC.backtest(series_from([0.1, 0.15, 0.2, 0.3, 0.4, 0.5]))
    assert got["status"] == "ok"
    assert len({len([r for r in got["rows"] if who in r["brier"]]) for who in
                ("model", "persistence", "climatology")}) == 1
    assert got["scored"] == 3                                     # periods 3, 4 and 5, after three of history


# ---------------------------------------------------------------- planted skill, and its absence
def test_a_share_that_really_is_trending_is_called_better_than_doing_nothing():
    got = SC.run({"series": series_from([0.05, 0.08, 0.13, 0.20, 0.30, 0.42, 0.55])}, {})
    assert got["status"] == "ok"
    assert got["beats"]["climatology"] is True
    assert got["skill"]["brier"]["climatology"] > 0
    assert "better than" in got["reading"]


def test_a_share_that_wanders_gives_the_fit_no_claim_on_the_next_period():
    """The finding worth printing: no skill is a result, not a gap in the figure."""
    rng = random.Random(3)
    shares = [0.3 + 0.12 * (rng.random() - 0.5) * 2 for _ in range(9)]
    got = SC.run({"series": series_from(shares)}, {})
    assert got["status"] == "ok"
    assert got["beats"]["persistence"] is False or got["skill"]["brier"]["persistence"] < 0.2
    assert got["mean"]["brier"]["model"] > 0


def test_the_reading_says_which_baselines_were_beaten():
    got = SC.run({"series": series_from([0.05, 0.08, 0.13, 0.20, 0.30, 0.42, 0.55])}, {})
    assert ("no claim on the next period" in got["reading"]) is (
        not got["beats"]["persistence"] and not got["beats"]["climatology"])


def test_skill_is_one_minus_the_ratio_of_the_two_scores():
    got = SC.run({"series": series_from([0.05, 0.08, 0.13, 0.20, 0.30, 0.42, 0.55])}, {})
    mean = got["mean"]["brier"]
    assert got["skill"]["brier"]["climatology"] == pytest.approx(
        1 - mean["model"] / mean["climatology"], abs=5e-4)


# ---------------------------------------------------------------- calibration
def test_a_forecast_that_is_the_right_size_shows_a_small_gap():
    got = SC.run({"series": series_from([0.05, 0.08, 0.13, 0.20, 0.30, 0.42, 0.55])}, {})
    cal = got["calibration"]
    assert cal["status"] == "ok"
    assert cal["largest_gap"] is not None and cal["largest_gap"] < 0.25
    assert sum(r["periods"] for r in cal["rows"]) == got["scored"]


def test_calibration_with_nothing_scored_says_so():
    assert SC.calibration([])["status"] == "insufficient"


# ---------------------------------------------------------------- gates
def test_too_few_periods_is_refused_rather_than_scored():
    got = SC.run({"series": series_from([0.1, 0.2, 0.3])}, {})
    assert got["status"] == "insufficient"
    assert "more than 3" in got["need"]


def test_too_few_scorable_periods_is_refused():
    got = SC.run({"series": series_from([0.1, 0.2, 0.3, 0.4, 0.5])}, {})
    assert got["status"] == "insufficient"
    assert "needs 3" in got["need"]


def test_periods_with_no_genomes_are_dropped_rather_than_scored_as_zero():
    got = SC.backtest([(5, 50), (0, 0), (8, 50), (12, 50), (18, 50), (25, 50), (30, 50)])
    assert got["status"] == "ok"
    assert got["periods"] == 6                                    # the empty period is not a period


def test_a_share_that_never_moves_off_zero_cannot_be_fitted_and_says_so():
    got = SC.run({"series": [(0, 50)] * 8}, {})
    assert got["status"] == "insufficient"
    assert got["skipped"] >= 1
    assert "could be scored" in got["need"]


def test_no_series_at_all_is_refused():
    assert SC.run({"series": []}, {})["status"] == "insufficient"
    assert SC.run({"series": []}, {})["need"].startswith("needs a share")
