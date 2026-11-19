"""Is it a season, or the one epidemic this run happens to cover?

The gate is the model's most important part, so it is tested first and hardest. A single epidemic peak
inside fourteen months fits a harmonic beautifully, and reporting that as a season is the failure this
exists to prevent: the test plants exactly that series and asserts it is refused rather than fitted.

Past the gate the planted truth is a wave with a known peak month and a known peak-to-trough ratio, and both
have to come back. The trend and the wave are planted together in one series too, because a model that
cannot separate "rising every year" from "higher in November" would call every growing series seasonal.
"""
from __future__ import annotations

import math
import random

import pytest

from genosuv import seasonality as SN


def label(index, start_year=2020, start_month=1):
    total = (start_year * 12 + start_month - 1) + index
    return f"{total // 12:04d}-{total % 12 + 1:02d}"


def wave(n_months, base=30, amplitude=0.0, peak_month=0, trend=0.0, seed=1, noise=False):
    """A Poisson-ish series with a planted annual wave, trend and peak month."""
    rng = random.Random(seed)
    out = {}
    for i in range(n_months):
        angle = 2 * math.pi * ((i % 12) - peak_month) / 12
        mu = base * math.exp(amplitude * math.cos(angle) + trend * i)
        out[label(i)] = max(0, int(round(mu + (rng.gauss(0, math.sqrt(mu)) if noise else 0))))
    return out


# ---------------------------------------------------------------- the gate
def test_one_epidemic_inside_fourteen_months_is_refused_rather_than_called_a_season():
    """The failure this model exists to prevent."""
    series = {label(i): int(400 * math.exp(-((i - 7) ** 2) / 8)) + 2 for i in range(14)}
    got = SN.run({"series": series}, {})
    assert got["status"] == "insufficient"
    assert "looks exactly like a season" in got["need"]
    assert "24 months" in got["need"]


def test_exactly_two_years_is_enough_and_one_month_less_is_not():
    enough = SN.run({"series": wave(24, amplitude=0.6)}, {})
    short = SN.run({"series": wave(23, amplitude=0.6)}, {})
    assert enough["status"] == "ok"
    assert short["status"] == "insufficient" and short["months"] == 23


def test_a_long_series_with_too_few_observations_is_refused_too():
    series = {label(i): (1 if i % 6 == 0 else 0) for i in range(36)}
    got = SN.run({"series": series}, {})
    assert got["status"] == "insufficient"
    assert "too few to fit a wave to" in got["need"]


def test_a_gap_in_the_series_stays_a_gap_rather_than_closing_up():
    full = wave(36, amplitude=0.6)
    with_gap = {k: v for i, (k, v) in enumerate(sorted(full.items())) if not 12 <= i < 18}
    got = SN.run({"series": with_gap}, {})
    assert got["status"] == "ok"
    assert got["months"] == 36 and got["observations"] == 30      # the span is still three years


def test_periods_that_are_not_months_are_refused():
    got = SN.run({"series": {"2020-Q1": 10, "2020-Q2": 12}}, {})
    assert got["status"] == "insufficient"
    assert "not months" in got["need"]


# ---------------------------------------------------------------- planted waves
def test_a_planted_season_is_found_with_its_peak_month():
    got = SN.run({"series": wave(48, amplitude=0.7, peak_month=10)}, {})      # peaks in November
    assert got["status"] == "ok"
    assert got["seasonal"] is True and got["p"] <= 0.05
    assert got["peak_month"] == "November", got
    assert "peaking around November" in got["reading"]


def test_the_peak_to_trough_ratio_is_the_size_of_the_wave_that_was_planted():
    got = SN.run({"series": wave(48, amplitude=0.5, peak_month=3)}, {})
    assert got["peak_to_trough"] == pytest.approx(math.exp(1.0), rel=0.15)    # exp(2 x 0.5)
    assert got["amplitude"] == pytest.approx(0.5, abs=0.08)


def test_a_flat_series_is_not_called_seasonal():
    got = SN.run({"series": wave(48, amplitude=0.0)}, {})
    assert got["status"] == "ok"
    assert got["seasonal"] is False and got["p"] > 0.05
    assert "do not rise and fall with the calendar" in got["reading"]


def test_a_rising_series_with_no_wave_is_not_called_seasonal():
    """A model that cannot separate a trend from a season calls every growing series seasonal."""
    got = SN.run({"series": wave(48, amplitude=0.0, trend=0.02)}, {})
    assert got["seasonal"] is False, got
    assert got["trend_per_month"] == pytest.approx(0.02, abs=0.01)


def test_a_wave_on_top_of_a_trend_is_found_and_so_is_the_trend():
    got = SN.run({"series": wave(48, amplitude=0.6, peak_month=6, trend=0.015)}, {})
    assert got["seasonal"] is True
    assert got["peak_month"] == "July"
    assert got["trend_per_month"] == pytest.approx(0.015, abs=0.008)


def test_noise_alone_is_not_called_a_season_more_often_than_it_should_be():
    called = 0
    trials = 12
    for t in range(trials):
        got = SN.run({"series": wave(36, amplitude=0.0, seed=100 + t, noise=True)}, {})
        if got["status"] == "ok" and got["seasonal"]:
            called += 1
    assert called <= 3, f"{called} of {trials} noise series called seasonal"


# ---------------------------------------------------------------- the denominator
def test_an_offset_changes_the_answer_when_the_exposure_is_what_is_seasonal():
    """Counts of sequenced genomes are counts of sequencing: with the exposure given, the season goes."""
    effort = {label(i): 1.0 + 0.9 * math.cos(2 * math.pi * (i % 12) / 12) for i in range(48)}
    series = {k: max(1, int(round(30 * effort[k]))) for k in effort}
    raw = SN.run({"series": series}, {})
    adjusted = SN.run({"series": series, "offsets": effort}, {})
    assert raw["seasonal"] is True                                # the counts rise and fall
    assert adjusted["seasonal"] is False, adjusted                # but only because the effort did
    assert adjusted["offset_used"] is True and raw["offset_used"] is False


def test_the_fit_is_marked_exploratory_and_says_how_many_years_it_saw():
    got = SN.run({"series": wave(36, amplitude=0.5)}, {})
    assert got["exploratory"] is True
    assert got["years"] == pytest.approx(3.0)


def test_no_series_at_all_is_refused():
    assert SN.run({"series": {}}, {})["status"] == "insufficient"
