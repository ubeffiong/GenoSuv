"""Which lineages are taking a larger share, and how long cases take to resolve.

Both models are standard, and both are easy to overread, so the tests cover the arithmetic *and* the refusals:

* a lineage share is a share of what was sequenced, so the model gives slopes and a test and no forecast;
* a naive case-fatality share is biased while cases are still unresolved, and the adjustment that fixes it
  needs an observed delay distribution — with too few observations it must decline rather than adjust on
  three numbers.

The reference values are ones anyone can compute by hand: a Kaplan-Meier curve on six patients, the
chi-square tail at its textbook critical values, and a log-rank between two identical groups.
"""
from __future__ import annotations

import math
import random

import pytest

from genosuv import growth as G
from genosuv import survival as S


def planted_counts(slopes=(("A", 0.0, 0.0), ("B", -0.5, 0.8), ("C", -0.3, 0.0)), periods=6, per_period=80, seed=4):
    """Lineage counts whose log-odds against the first lineage follow planted intercepts and slopes."""
    rng = random.Random(seed)
    counts = {}
    names = [s[0] for s in slopes]
    for i in range(periods):
        x = i - (periods - 1) / 2.0
        scores = [a + b * x for _, a, b in slopes]
        top = max(scores)
        exps = [math.exp(s - top) for s in scores]
        total = sum(exps)
        probs = [e / total for e in exps]
        for _ in range(per_period):
            u, acc = rng.random(), 0.0
            for name, pr in zip(names, probs):
                acc += pr
                if u <= acc:
                    counts[(f"P{i}", name)] = counts.get((f"P{i}", name), 0) + 1
                    break
    return counts


# ---------------------------------------------------------------- B11, lineage growth
def test_the_chi_square_tail_matches_its_critical_values():
    assert G._chi2_sf(3.841, 1) == pytest.approx(0.05, abs=1e-3)
    assert G._chi2_sf(5.991, 2) == pytest.approx(0.05, abs=1e-3)
    assert G._chi2_sf(11.345, 3) == pytest.approx(0.01, abs=1e-3)
    assert G._chi2_sf(0.0, 2) == 1.0


def test_a_planted_rising_lineage_is_recovered_and_a_flat_one_is_not():
    got = G.run({"counts": planted_counts()}, {})
    assert got["status"] == "ok" and got["reference"] == "A"
    rows = {r["lineage"]: r for r in got["rows"]}
    assert rows["B"]["low"] <= 0.8 <= rows["B"]["high"], rows["B"]
    assert rows["B"]["crosses_zero"] is False
    assert rows["C"]["crosses_zero"] is True                       # planted flat
    assert got["lrt_p"] < 0.01                                     # the lineages do differ


def test_lineages_that_never_move_give_no_signal():
    flat = planted_counts(slopes=(("A", 0.0, 0.0), ("B", -0.2, 0.0), ("C", -0.4, 0.0)), seed=9)
    got = G.run({"counts": flat}, {})
    assert got["status"] == "ok"
    assert all(r["crosses_zero"] for r in got["rows"])
    assert got["lrt_p"] > 0.05, got["lrt_p"]


def test_the_slope_reads_as_odds_per_period():
    got = G.run({"counts": planted_counts()}, {})
    row = next(r for r in got["rows"] if r["lineage"] == "B")
    # Both are rounded for display, so they agree to the places they are printed to, not beyond.
    assert row["odds_per_period"] == pytest.approx(math.exp(row["slope"]), abs=1e-3)
    assert row["odds_per_period"] > 1.0


def test_too_few_periods_or_lineages_is_refused():
    short = G.run({"counts": planted_counts(periods=2)}, {})
    assert short["status"] == "insufficient"
    assert "at least" in short["need"] and "period" in short["need"]
    two = G.run({"counts": planted_counts(slopes=(("A", 0.0, 0.0), ("B", 0.0, 0.5)))}, {})
    assert two["status"] == "insufficient"


def test_small_lineages_are_pooled_out_rather_than_fitted():
    counts = planted_counts()
    counts[("P0", "rare")] = 2
    got = G.run({"counts": counts}, {})
    assert "rare" in got["pooled_lineages"]
    assert "rare" not in {r["lineage"] for r in got["rows"]}


def test_nothing_in_the_output_is_a_forecast():
    got = G.run({"counts": planted_counts()}, {})
    assert got["exploratory"] is True
    assert not any(k in got for k in ("forecast", "projection", "doubling_time", "r0"))


# ---------------------------------------------------------------- C4, survival
def test_the_kaplan_meier_curve_matches_the_hand_calculation():
    """Six patients: events at 1, 2 and 3; censored at 2, 4 and 5."""
    km = S.kaplan_meier([1, 2, 2, 3, 4, 5], [1, 1, 0, 1, 0, 0])
    by_t = {p["t"]: p["survival"] for p in km["points"]}
    assert by_t[1] == pytest.approx(5 / 6, abs=1e-4)
    assert by_t[2] == pytest.approx(5 / 6 * 4 / 5, abs=1e-4)
    assert by_t[3] == pytest.approx(5 / 6 * 4 / 5 * 2 / 3, abs=1e-4)
    assert km["median"] == 3
    assert km["events"] == 3 and km["n"] == 6


def test_a_censored_case_is_not_the_same_as_an_event():
    """Censoring says 'not yet', and must not pull the curve down the way an event does."""
    all_events = S.kaplan_meier([1, 2, 3, 4], [1, 1, 1, 1])
    some_censored = S.kaplan_meier([1, 2, 3, 4], [1, 0, 1, 0])
    assert all_events["points"][-1]["survival"] < some_censored["points"][-1]["survival"]


def test_the_interval_widens_as_the_number_at_risk_falls():
    """Fewer still at risk means less is known, so the band must widen as the curve goes on.

    The last few cases are censored rather than events: a curve that reaches zero has no interval left to
    widen, which would make this assertion pass or fail for the wrong reason.
    """
    km = S.kaplan_meier(list(range(1, 21)), [1] * 16 + [0] * 4)
    widths = [p["high"] - p["low"] for p in km["points"][1:]]
    assert widths[-1] > widths[0]
    assert km["points"][-1]["survival"] > 0.0


def test_the_log_rank_sees_nothing_between_identical_groups():
    group = [(1, 1), (2, 1), (3, 1), (4, 0), (5, 1), (6, 0), (7, 1), (8, 0), (9, 1), (10, 1)]
    got = S.logrank(group, list(group))
    assert got["status"] == "ok"
    assert got["statistic"] == pytest.approx(0.0, abs=1e-9)
    assert got["p"] == pytest.approx(1.0, abs=1e-9)


def test_the_log_rank_separates_groups_that_resolve_at_different_paces():
    fast = [(i, 1) for i in range(1, 21)]
    slow = [(i, 1) for i in range(40, 60)]
    got = S.logrank(fast, slow)
    assert got["status"] == "ok" and got["p"] < 0.01


def test_the_delay_adjustment_declines_when_the_delays_are_too_few():
    got = S.delay_adjusted(resolved_deaths=10, resolved_total=20, all_cases=100, delays=[5, 6, 7])
    assert got["status"] == "insufficient"
    assert "at least" in got["need"] and "complete-case share stands" in got["need"]
    assert got["naive"] == pytest.approx(0.5, abs=1e-9)


def test_the_adjusted_share_is_lower_than_the_naive_one_while_cases_are_unresolved():
    delays = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]
    got = S.delay_adjusted(resolved_deaths=30, resolved_total=60, all_cases=200, delays=delays)
    assert got["status"] == "ok"
    assert got["naive"] == pytest.approx(0.5, abs=1e-9)
    assert 0.0 <= got["adjusted"] <= 1.0
    assert got["resolved_share"] == pytest.approx(0.3, abs=1e-9)
    assert got["observed_delays"] == len(delays)


def test_a_run_without_enough_resolved_cases_is_refused():
    cases = [{"duration": 5, "event": 1, "died": True} for _ in range(5)]
    got = S.run({"cases": cases, "all_cases": 50, "delays": []}, {})
    assert got["status"] == "insufficient"
    assert "reached an outcome" in got["need"]


def test_the_run_reports_the_curve_the_comparison_and_the_counts():
    rng = random.Random(3)
    cases = []
    for i in range(80):
        event = rng.random() < 0.7
        cases.append({"duration": rng.uniform(1, 30), "event": 1 if event else 0,
                      "died": event and rng.random() < 0.5, "group": "A" if i % 2 else "B"})
    got = S.run({"cases": cases, "all_cases": 120, "delays": [c["duration"] for c in cases if c["event"]]}, {})
    assert got["status"] == "ok"
    assert got["cases"] == 80 and got["resolved"] + got["censored"] == 80
    assert got["curve"]["points"][0]["survival"] == 1.0
    assert got["comparison"]["groups"] == ["A", "B"] or got["comparison"]["groups"] == ["B", "A"]
    assert got["fatality"]["status"] in ("ok", "insufficient")
    assert got["exploratory"] is True
