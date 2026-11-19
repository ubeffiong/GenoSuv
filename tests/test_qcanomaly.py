"""Which genomes are unlike the rest, and is it the genome or the batch?

An outlier detector has two classic ways of failing, and both are planted here rather than argued about.

* **Masking.** An extreme genome inflates the spread enough to hide itself. The fixture plants one genome
  far out on every measure and asserts it is still found, which is what the robust centre and the
  leave-one-out distance are for.
* **Counting correlated measures twice.** Depth and read count move together; a genome ordinary on both
  should not be called unusual for being a little high on each. The fixture plants exactly that genome and
  asserts it is not flagged.

The third test is the one that matters operationally: a batch that ran differently produces a set of
"unusual" genomes that are really one unusual run, and reading it the other way round sends people to
re-extract good material.
"""
from __future__ import annotations

import random

import numpy as np
import pytest

from genosuv import qcanomaly as QA

MEASURES = ("depth", "breadth", "duplication", "gc")


def ordinary(n=60, seed=1, batch="R1"):
    """Genomes drawn from one well-behaved run, with depth and read count deliberately correlated."""
    rng = random.Random(seed)
    rows = []
    for i in range(n):
        depth = rng.gauss(500, 60)
        rows.append({"id": f"s{i}", "batch": batch,
                     "depth": round(depth, 2),
                     "reads": round(depth * 2000 + rng.gauss(0, 20000), 1),   # moves with depth
                     "breadth": round(min(1.0, rng.gauss(0.97, 0.01)), 4),
                     "duplication": round(abs(rng.gauss(0.08, 0.02)), 4),
                     "gc": round(rng.gauss(0.42, 0.01), 4)})
    return rows


# ---------------------------------------------------------------- the features
def test_a_measure_missing_from_most_genomes_is_left_out_and_named():
    rows = ordinary(30)
    for i, r in enumerate(rows):
        if i > 3:
            r.pop("gc")
    got = QA.features(rows)
    assert "gc" not in got["names"]
    assert any(d["name"] == "gc" and "present in" in d["why"] for d in got["dropped"])


def test_a_measure_that_never_varies_separates_nothing_and_is_left_out():
    rows = [dict(r, flat=1.0) for r in ordinary(30)]
    got = QA.features(rows)
    assert "flat" not in got["names"]
    assert any(d["name"] == "flat" and "separates nothing" in d["why"] for d in got["dropped"])


def test_a_genome_missing_a_kept_measure_is_counted_out_rather_than_filled_in():
    """Filling a gap with the median would place that genome at the centre by construction."""
    rows = ordinary(30)
    rows[0].pop("depth")
    got = QA.features(rows)
    assert got["incomplete"] == 1
    assert "s0" not in got["ids"]
    assert got["matrix"].shape[0] == 29


def test_too_few_comparable_measures_is_refused():
    got = QA.features([{"id": f"s{i}", "depth": i} for i in range(30)])
    assert got["status"] == "insufficient"
    assert "at least 2" in got["need"]


# ---------------------------------------------------------------- planted outliers
def test_a_genome_extreme_on_every_measure_is_found_rather_than_hidden_by_itself():
    """Masking: with a mean and a standard deviation, this genome inflates the spread enough to hide."""
    rows = ordinary(60)
    rows.append({"id": "odd", "batch": "R1", "depth": 120.0, "reads": 240000.0,
                 "breadth": 0.80, "duplication": 0.38, "gc": 0.49})
    got = QA.run({"rows": rows}, {})
    assert got["status"] == "ok"
    top = got["rows"][0]
    assert top["id"] == "odd", got["rows"][:3]
    assert top["unusual"] is True
    assert got["flagged"] >= 1


def test_the_measures_that_put_it_there_are_offered_as_somewhere_to_look():
    rows = ordinary(60)
    rows.append({"id": "odd", "batch": "R1", "depth": 500.0, "reads": 1000000.0,
                 "breadth": 0.97, "duplication": 0.45, "gc": 0.42})
    got = QA.run({"rows": rows}, {})
    top = next(r for r in got["rows"] if r["id"] == "odd")
    assert top["contributors"][0]["name"] == "duplication"
    assert top["contributors"][0]["direction"] == "above"
    assert len(top["contributors"]) == 3


def test_a_genome_ordinary_on_two_measures_that_move_together_is_not_flagged_twice():
    """Depth and read count are correlated; being a little high on both is ordinary, not unusual."""
    rows = ordinary(60)
    rows.append({"id": "consistent", "batch": "R1", "depth": 600.0, "reads": 600.0 * 2000,
                 "breadth": 0.97, "duplication": 0.08, "gc": 0.42})
    got = QA.run({"rows": rows}, {})
    row = next(r for r in got["rows"] if r["id"] == "consistent")
    assert row["unusual"] is False, row


def test_a_genome_high_on_one_of_two_linked_measures_is_the_one_that_stands_out():
    """The same depth, the wrong number of reads for it: only the combination says anything."""
    rows = ordinary(60)
    rows.append({"id": "mismatched", "batch": "R1", "depth": 600.0, "reads": 200.0 * 2000,
                 "breadth": 0.97, "duplication": 0.08, "gc": 0.42})
    got = QA.run({"rows": rows}, {})
    row = next(r for r in got["rows"] if r["id"] == "mismatched")
    assert row["distance"] > next(r["distance"] for r in got["rows"] if r["id"] == "s0")


def test_a_clean_run_flags_few_or_none_of_its_genomes():
    got = QA.run({"rows": ordinary(80, seed=7)}, {})
    assert got["status"] == "ok"
    assert got["flagged"] <= 2, got["reading"]


# ---------------------------------------------------------------- the batch
def shifted_run(main=50, odd=3, seed=3):
    rows = ordinary(main, seed=seed, batch="R1")
    shifted = ordinary(odd, seed=9, batch="R2")
    for r in shifted:                                              # a run that simply ran differently
        r["id"] = "b" + r["id"]
        r["duplication"] = round(r["duplication"] + 0.30, 4)
        r["breadth"] = round(r["breadth"] - 0.12, 4)
    return rows + shifted


def test_unusual_genomes_concentrated_in_one_run_are_called_a_batch_effect():
    got = QA.run({"rows": shifted_run(odd=3)}, {})
    assert got["status"] == "ok"
    assert got["batch"]["status"] == "ok"
    assert got["batch"]["concentrated"] is True, got["batch"]
    assert got["batch"]["batch"] == "R2"
    assert got["batch"]["observed"] == 3 and got["batch"]["expected"] < 1
    assert "statement about that batch, not about those samples" in got["batch"]["reading"]


def test_the_big_batch_does_not_win_for_being_big():
    """The statistic that counts shares of the flagged is maximised by whichever batch is biggest.

    With three genomes flagged in a run of three, against fifty ordinary ones, "what share of the unusual
    genomes came from one batch" is 1.0 under almost every shuffle too, and a real batch effect scores
    p = 0.9. The standardised excess asks whether a batch holds more than its size implies, which is the
    question, and the flagged run comes back at p = 0.001.
    """
    got = QA.run({"rows": shifted_run(odd=3)}, {})
    assert got["batch"]["p"] <= 0.01, got["batch"]
    assert got["batch"]["batch_size"] == 3
    assert got["batch"]["statistic"] > 3


def test_a_run_too_different_to_stand_out_against_is_not_flagged_and_the_panel_says_so():
    """The blind spot, asserted rather than hoped about.

    A distance is measured against the other genomes, so once the shifted genomes are numerous enough to be
    each other's neighbours they stop being unusual. Six of fifty-six is already past that line. A clean
    result here is not a clean run, and the reading has to say so.
    """
    got = QA.run({"rows": shifted_run(odd=12)}, {})
    assert got["status"] == "ok"
    assert got["flagged"] == 0
    assert "not the same as every genome being in order" in got["reading"]
    assert "redefine the middle" in got["reading"]


def test_unusual_genomes_spread_across_runs_are_not_called_a_batch_effect():
    rows = ordinary(30, seed=3, batch="R1") + [dict(r, id="b" + r["id"], batch="R2")
                                               for r in ordinary(30, seed=4)]
    for i in (0, 35):
        rows[i]["duplication"] = 0.45
    got = QA.run({"rows": rows}, {})
    if got["batch"]["status"] == "ok":
        assert got["batch"]["concentrated"] is False, got["batch"]


def test_concentration_needs_two_batches_and_two_flagged_genomes():
    got = QA.batch_concentration([True, False, False], ["R1", "R1", "R1"])
    assert got["status"] == "insufficient"
    assert "only one batch" in got["need"]


# ---------------------------------------------------------------- the machinery
def test_the_scale_is_robust_rather_than_inflated_by_the_outlier():
    X = np.array([[1.0], [1.1], [0.9], [1.0], [50.0]])
    centre, scale = QA.robust_scale(X)
    assert centre[0] == pytest.approx(1.0)
    assert scale[0] < 1.0                                          # a standard deviation here is about 22
    assert float(np.std(X)) > 10


def test_leaving_a_genome_out_of_its_own_centre_stops_it_hiding():
    rows = ordinary(40)
    rows.append({"id": "odd", "batch": "R1", "depth": 100.0, "reads": 200000.0,
                 "breadth": 0.75, "duplication": 0.40, "gc": 0.50})
    got = QA.features(rows)
    out = QA.distances(got["matrix"], leave_one_out=True)
    within = QA.distances(got["matrix"], leave_one_out=False)
    i = got["ids"].index("odd")
    assert out[i] > within[i]                                      # it was holding its own estimate down


def test_the_cut_off_is_a_stated_quantile_not_something_tuned_until_it_fires():
    assert QA._chi2_quantile(0.95, 1) == pytest.approx(3.841, abs=0.02)
    assert QA._chi2_quantile(0.95, 2) == pytest.approx(5.991, abs=0.02)
    assert QA._chi2_quantile(0.99, 4) == pytest.approx(13.277, abs=0.05)


# ---------------------------------------------------------------- gates
def test_too_few_genomes_is_refused_rather_than_answered():
    got = QA.run({"rows": ordinary(12)}, {})
    assert got["status"] == "insufficient"
    assert "too few to say what usual looks like" in got["need"]


def test_too_few_genomes_for_the_number_of_measures_is_refused():
    rows = ordinary(21)
    for i, r in enumerate(rows):
        for j in range(20):
            r[f"extra{j}"] = i * (j + 1) + (i % 3)
    got = QA.run({"rows": rows}, {})
    assert got["status"] == "insufficient"
    assert "vary together" in got["need"]


def test_no_genomes_at_all_is_refused():
    got = QA.run({"rows": []}, {})
    assert got["status"] == "insufficient"
    assert "no genomes" in got["need"]


def test_the_result_is_marked_exploratory_and_names_what_it_measured():
    got = QA.run({"rows": ordinary(60)}, {})
    assert got["exploratory"] is True
    assert set(got["measures"]) == set(MEASURES) | {"reads"}
    assert got["alpha"] == QA.DEFAULT_ALPHA
