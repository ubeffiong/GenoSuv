"""Is the cluster growing, or did the sequencing just stop?

Two confusions make a cluster-size chart misleading, and each has a planted test here.

* A cluster's count rises when sequencing rises, with no change in the cluster at all. The fit is on share
  for that reason, and `test_a_cluster_whose_count_rises_only_because_sequencing_rose_is_flat_on_share`
  plants exactly that case: the count triples while the share does not move.
* The most recent period is always incomplete, because sequencing lags collection, so every cluster ends in
  a decline the calendar produced. The trailing periods inside the run's delay are dropped, and the model
  says how many and whether it had to assume the number.

The direction and size of the fitted slope are planted too: a share that doubles in odds each quarter must
come back as a slope near log 2.
"""
from __future__ import annotations

import math

import pytest

from genosuv import clusterdynamics as CD

QUARTERS = ["2024-01-15", "2024-04-15", "2024-07-15", "2024-10-15", "2025-01-15"]


def build(per_period):
    """per_period: [(in the cluster, sequenced in all)] in quarter order -> (members, dates)."""
    members, dates, n = [], {}, 0
    for date, (inside, total) in zip(QUARTERS, per_period):
        for i in range(total):
            name = f"g{n}"
            n += 1
            dates[name] = date
            if i < inside:
                members.append(name)
    return members, dates


# ---------------------------------------------------------------- periods and counts
def test_a_date_becomes_the_quarter_it_falls_in():
    assert CD._period("2024-02-29", "quarter") == "2024-Q1"
    assert CD._period("2024-12-01", "quarter") == "2024-Q4"
    assert CD._period("2024-12-01", "month") == "2024-12"
    assert CD._period("2024-12-01", "year") == "2024"
    assert CD._period("rubbish", "quarter") == ""


def test_counts_hold_the_cluster_and_the_denominator_it_is_a_share_of():
    members, dates = build([(2, 10), (4, 10)])
    got = CD.counts(members, dates)
    assert got == {"2024-Q1": (2, 10), "2024-Q2": (4, 10)}


def test_a_period_with_too_few_genomes_sequenced_carries_no_share():
    members, dates = build([(1, 2), (4, 10), (5, 10)])
    kept, dropped, thin = CD.usable_periods(CD.counts(members, dates), drop_last=0)
    assert "2024-Q1" in thin and "2024-Q1" not in kept
    assert kept == ["2024-Q2", "2024-Q3"]


def test_the_trailing_periods_inside_the_sequencing_delay_are_dropped():
    members, dates = build([(2, 10), (4, 10), (6, 10), (1, 10)])
    kept, dropped, _ = CD.usable_periods(CD.counts(members, dates), drop_last=1)
    assert dropped == ["2024-Q4"]                                 # the incomplete edge, not a decline
    assert kept == ["2024-Q1", "2024-Q2", "2024-Q3"]


# ---------------------------------------------------------------- planted trends
def test_a_share_that_doubles_in_odds_each_quarter_comes_back_as_that_slope():
    # Odds 0.125, 0.25, 0.5, 1.0: exactly doubling. 90 genomes a period keeps the interval tight.
    table = {"2024-Q1": (10, 90), "2024-Q2": (18, 90), "2024-Q3": (30, 90), "2024-Q4": (45, 90)}
    got = CD.trend(table, sorted(table))
    assert got["status"] == "ok"
    assert got["slope"] == pytest.approx(math.log(2), abs=0.25), got
    assert got["low"] > 0                                         # and the interval clears zero
    assert got["odds_per_period"] == pytest.approx(2.0, abs=0.5)
    assert got["periods_fitted"] == 4 and got["genomes"] == 360


def test_a_cluster_whose_count_rises_only_because_sequencing_rose_is_flat_on_share():
    """The case a count chart gets exactly backwards."""
    members, dates = build([(2, 20), (4, 40), (6, 60), (8, 80)])
    got = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 0})
    row = got["rows"][0]
    assert row["series"][0]["cluster"] == 2 and row["series"][-1]["cluster"] == 8   # the count quadrupled
    assert all(s["share"] == pytest.approx(0.1) for s in row["series"])             # the share did not move
    assert row["crosses_zero"] is True
    assert got["growing"] == 0


def test_a_cluster_whose_share_falls_is_not_called_growing():
    members, dates = build([(20, 40), (12, 40), (6, 40), (2, 40)])
    got = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 0})
    row = got["rows"][0]
    assert row["slope"] < 0 and row["high"] < 0
    assert got["growing"] == 0
    assert "no cluster is taking a larger share" in got["reading"]


def test_a_growing_cluster_is_named_as_growing():
    members, dates = build([(10, 90), (18, 90), (30, 90), (45, 90)])
    got = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 0})
    assert got["growing"] == 1
    assert "1 of 1 cluster(s) are taking a larger share" in got["reading"]


# ---------------------------------------------------------------- the incomplete edge
def test_a_cluster_is_not_called_quiet_because_of_a_period_that_is_still_being_sequenced():
    members, dates = build([(6, 40), (6, 40), (6, 40), (0, 40)])
    with_edge = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 0})
    without = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 1})
    assert with_edge["rows"][0]["activity"]["quiet_periods"] == 1   # looks like it stopped
    assert without["rows"][0]["activity"]["quiet_periods"] == 0     # once the incomplete edge is set aside
    assert "still appearing" in without["rows"][0]["activity"]["reading"]


def test_the_model_says_when_it_had_to_assume_the_delay():
    members, dates = build([(4, 40), (6, 40), (8, 40), (10, 40), (12, 40)])
    assumed = CD.run({"clusters": {"c1": members}, "dates": dates}, {})
    told = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 2})
    assert assumed["delay_assumed"] is True and assumed["dropped_periods"] == 1
    assert told["delay_assumed"] is False and told["dropped_periods"] == 2
    assert assumed["rows"][0]["dropped"] == ["2025-Q1"]
    assert told["rows"][0]["dropped"] == ["2024-Q4", "2025-Q1"]


def test_genomes_seen_only_in_the_dropped_periods_are_reported_rather_than_lost():
    members, dates = build([(4, 40), (6, 40), (8, 40), (9, 40)])
    got = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 1})
    assert got["rows"][0]["activity"]["seen_in_dropped"] == ["2024-Q4"]


# ---------------------------------------------------------------- gates
def test_a_cluster_with_too_few_dated_genomes_is_refused_and_said_so():
    members, dates = build([(2, 10), (1, 10)])
    got = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 0})
    assert got["status"] == "insufficient"
    assert got["refused"][0]["cluster"] == "c1"
    assert "collection date" in got["refused"][0]["need"] or "trend needs" in got["refused"][0]["need"]


def test_a_cluster_spanning_too_few_periods_is_refused():
    members, dates = build([(5, 20), (5, 20)])
    got = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 0})
    assert got["status"] == "insufficient"
    assert "trend needs" in got["refused"][0]["need"]


def test_a_cluster_that_is_every_genome_in_every_period_cannot_be_fitted_and_says_why():
    members, dates = build([(20, 20), (20, 20), (20, 20)])
    got = CD.run({"clusters": {"c1": members}, "dates": dates}, {"drop_last": 0})
    row = got["rows"][0]
    assert row["fitted"] is False
    assert "every sequenced genome" in row["need"]


def test_no_clusters_or_no_dates_is_refused_rather_than_answered():
    assert CD.run({"clusters": {}, "dates": {"g": "2024-01-01"}}, {})["status"] == "insufficient"
    got = CD.run({"clusters": {"c1": ["g"]}, "dates": {}}, {})
    assert got["status"] == "insufficient" and "collection date" in got["need"]


def test_several_clusters_are_each_fitted_on_their_own_share():
    up, dates_up = build([(10, 90), (18, 90), (30, 90), (45, 90)])
    down = [f"d{i}" for i in range(30)]
    dates = dict(dates_up)
    for i, name in enumerate(down):
        dates[name] = QUARTERS[min(i // 10, 3)]
    got = CD.run({"clusters": {"up": up, "down": down}, "dates": dates}, {"drop_last": 0})
    assert {r["cluster"] for r in got["rows"]} == {"up", "down"}
    assert got["exploratory"] is True
