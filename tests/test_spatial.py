"""Is a cluster on the map real, and do neighbouring places behave alike?

A choropleth always has a darkest area, so the question is never "is there a hotspot" but "is this one more
than the map being uneven". Both models here are standard and both are easy to misuse, so the tests cover the
usual failures:

* a scan that reports its best window's plain p-value finds a cluster in pure noise, because the maximum over
  thousands of overlapping windows is not distributed like one of them — the Monte Carlo null is what fixes
  that, and the type-I error is measured here rather than assumed;
* Moran's I quoted without a null is a number, not a finding;
* smoothing that pulls everything to the mean hides what it was meant to stabilise, so the weight each area
  keeps on its own count is asserted to depend on how much that count carries.
"""
from __future__ import annotations

import random

import pytest

from genosuv import spatial as SP

AREAS = ["A", "B", "C", "D", "E", "F"]
CENTROIDS = {a: (float(i), 0.0) for i, a in enumerate(AREAS)}
PERIODS = [f"P{i}" for i in range(6)]


def uniform_cases(per_cell=5):
    return [(a, p) for p in PERIODS for a in AREAS for _ in range(per_cell)]


# ---------------------------------------------------------------- geometry
def test_the_centroid_is_the_average_of_the_outer_ring():
    square = {"type": "Polygon", "coordinates": [[[0, 0], [2, 0], [2, 2], [0, 2]]]}
    assert SP.centroid(square) == (1.0, 1.0)
    multi = {"type": "MultiPolygon", "coordinates": [[[[0, 0], [2, 0], [2, 2], [0, 2]]],
                                                     [[[4, 0], [6, 0], [6, 2], [4, 2]]]]}
    assert SP.centroid(multi) == (3.0, 1.0)
    assert SP.centroid({"type": "Polygon", "coordinates": []}) is None


def test_areas_sharing_a_boundary_are_neighbours():
    left = {"type": "Polygon", "coordinates": [[[0, 0], [1, 0], [1, 1], [0, 1]]]}
    right = {"type": "Polygon", "coordinates": [[[1, 0], [2, 0], [2, 1], [1, 1]]]}
    away = {"type": "Polygon", "coordinates": [[[5, 5], [6, 5], [6, 6], [5, 6]]]}
    got = SP.adjacency({"left": left, "right": right, "away": away})
    assert got["left"] == ["right"] and got["right"] == ["left"]
    assert got["away"] == []


# ---------------------------------------------------------------- C1, the scan
def test_a_planted_cluster_is_found_in_the_right_place_and_time():
    cases = []
    for p in PERIODS:
        for a in AREAS:
            cases += [(a, p)] * (20 if (a == "C" and p == "P3") else 5)
    got = SP.scan(cases, CENTROIDS, replicates=199)
    assert got["status"] == "ok"
    top = got["clusters"][0]
    assert "C" in top["areas"] and "P3" in top["periods"]
    assert top["observed"] > top["expected"]
    assert top["p"] <= 0.05, top


def test_noise_is_not_reported_as_a_cluster_more_often_than_it_should_be():
    """The maximum over thousands of overlapping windows is not distributed like one of them.

    Without the Monte Carlo null nearly every run would produce a significant best window. With it, the rate
    should sit near the nominal level; the bound here is loose because twelve trials cannot pin 5%.
    """
    rng = random.Random(11)
    significant = 0
    trials = 12
    for t in range(trials):
        cases = [(rng.choice(AREAS), rng.choice(PERIODS)) for _ in range(180)]
        got = SP.scan(cases, CENTROIDS, replicates=99, seed=100 + t)
        if got["status"] == "ok" and got["clusters"][0]["p"] is not None and got["clusters"][0]["p"] <= 0.05:
            significant += 1
    assert significant <= 3, f"{significant} of {trials} random runs called significant"


def test_perfectly_uniform_data_has_no_candidate_window_at_all():
    got = SP.scan(uniform_cases(), CENTROIDS, replicates=49)
    assert got["status"] == "insufficient"
    assert "more cases than its margins imply" in got["need"]


def test_secondary_clusters_do_not_overlap_the_first():
    cases = []
    for p in PERIODS:
        for a in AREAS:
            n = 5
            if a == "A" and p == "P1":
                n = 25
            if a == "F" and p == "P4":
                n = 25
            cases += [(a, p)] * n
    got = SP.scan(cases, CENTROIDS, replicates=99)
    assert got["status"] == "ok"
    seen = set()
    for cluster in got["clusters"]:
        assert not (set(cluster["areas"]) & seen)
        seen |= set(cluster["areas"])
    assert got["clusters"][0]["rank"] == 1


def test_a_window_covering_most_of_the_map_is_not_a_cluster():
    cases = uniform_cases(4) + [("A", "P0")] * 40
    got = SP.scan(cases, CENTROIDS, replicates=49)
    if got["status"] == "ok":
        for cluster in got["clusters"]:
            assert len(cluster["areas"]) <= max(1, len(AREAS) // 2)
            assert len(cluster["periods"]) <= len(PERIODS) * SP.MAX_WINDOW_SHARE + 1


def test_too_few_cases_or_areas_is_refused():
    got = SP.scan([("A", "P0"), ("B", "P1")], CENTROIDS, replicates=9)
    assert got["status"] == "insufficient"
    assert "at least" in got["need"]


# ---------------------------------------------------------------- C2, autocorrelation and smoothing
def line_of(n=24):
    names = [f"a{i}" for i in range(n)]
    neighbours = {name: [f"a{i - 1}", f"a{i + 1}"] for i, name in enumerate(names)}
    neighbours = {k: [v for v in vals if v in set(names)] for k, vals in neighbours.items()}
    return names, neighbours


def test_a_structured_map_and_a_random_one_are_told_apart():
    names, neighbours = line_of()
    structured = SP.morans_i({n: float(i) for i, n in enumerate(names)}, neighbours, replicates=199)
    assert structured["status"] == "ok"
    assert structured["i"] > 0.5 and structured["p"] < 0.05
    assert "similar values" in structured["reading"]

    rng = random.Random(5)
    noise = SP.morans_i({n: rng.random() for n in names}, neighbours, replicates=199)
    assert abs(noise["i"]) < 0.3 and noise["p"] > 0.05


def test_moran_needs_enough_areas_to_mean_anything():
    names, neighbours = line_of(6)
    got = SP.morans_i({n: float(i) for i, n in enumerate(names)}, neighbours, replicates=49)
    assert got["status"] == "insufficient"
    assert "at least" in got["need"]


def test_a_map_where_every_area_is_the_same_has_no_structure_to_find():
    names, neighbours = line_of()
    got = SP.morans_i({n: 1.0 for n in names}, neighbours, replicates=49)
    assert got["status"] == "insufficient"
    assert "no variation to be structured" in got["need"]


def test_the_same_area_keeps_more_of_its_own_rate_when_it_has_more_behind_it():
    """The weight is variance over variance plus prior-over-population, so it rises with the population.

    The neighbourhood has to actually vary for this to be visible: where every neighbour holds the same rate
    there is no evidence of real between-area difference and the area is pulled fully to the prior, which is
    the estimator working rather than failing.
    """
    names, neighbours = line_of(10)
    base = {n: (1000 if i % 2 else 100) for i, n in enumerate(names)}    # a real alternation, not Poisson noise

    def weight_for(count, population):
        counts = dict(base, a5=count)
        pops = {n: 10000.0 for n in names}
        pops["a5"] = population
        got = SP.smooth(counts, pops, neighbours)
        row = next(r for r in got["rows"] if r["area"] == "a5")
        assert row["raw"] == pytest.approx(0.1, abs=1e-9)                # the same rate in both cases
        assert row["cases"] == count                                     # and the observed count is never hidden
        return row["weight_on_own"]

    # The same rate, resting on fifty times less: the thinner one keeps less of itself.
    assert weight_for(20, 200.0) < weight_for(1000, 10000.0)


def test_a_neighbourhood_that_all_agrees_is_pulled_fully_to_its_mean():
    names, neighbours = line_of(10)
    got = SP.smooth({n: 10 for n in names}, {n: 1000.0 for n in names}, neighbours)
    assert all(r["weight_on_own"] == 0.0 for r in got["rows"])
    assert all(r["smoothed"] == pytest.approx(0.01, abs=1e-9) for r in got["rows"])


def test_a_smoothed_value_sits_between_the_raw_one_and_its_neighbourhood():
    names, neighbours = line_of(10)
    counts = {n: 5 for n in names}
    counts["a5"] = 50
    got = SP.smooth(counts, {n: 100.0 for n in names}, neighbours)
    row = next(r for r in got["rows"] if r["area"] == "a5")
    assert row["smoothed"] <= row["raw"]                           # pulled toward quieter neighbours
    assert row["smoothed"] > 0.05                                  # but not all the way to them


def test_the_run_reports_whichever_halves_it_was_given():
    polygons = {a: {"type": "Polygon", "coordinates": [[[i, 0], [i + 1, 0], [i + 1, 1], [i, 1]]]}
                for i, a in enumerate(AREAS)}
    cases = []
    for p in PERIODS:
        for a in AREAS:
            cases += [(a, p)] * (20 if (a == "C" and p == "P3") else 5)
    got = SP.run({"cases": cases, "polygons": polygons}, {"replicates": 49})
    assert got["status"] == "ok" and "scan" in got and "moran" not in got
    assert got["exploratory"] is True
