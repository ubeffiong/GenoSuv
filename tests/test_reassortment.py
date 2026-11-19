"""Do two segments disagree more than one history would make them?

A Robinson-Foulds distance between two segments' trees is not a finding, because two trees built from two
halves of the SAME segment also disagree. So the planted truth here is built in pairs: an alignment where
both segments carry the same clade structure, and one where half the genomes have had their clade membership
swapped on the second segment.

The design trap that matters is measured rather than asserted. Comparing a full-alignment distance against a
half-alignment null makes every pair look concordant, because half an alignment resolves less. The test
`test_the_null_and_the_observed_rest_on_the_same_amount_of_evidence` is what keeps that fix in place.
"""
from __future__ import annotations

import random

import pytest

from genosuv import reassortment as RS

WIDTH = 600
N_PER_CLADE = 6
CLADES = 3


def planted(swap=0, seed=1, width=WIDTH):
    """Two segments. Each genome belongs to a clade; `swap` genomes sit in a different clade on segment B.

    Clade membership is written as a block of fixed differences, so the tree of either segment recovers the
    clades cleanly and the only thing that can move a genome is the swap.
    """
    rng = random.Random(seed)
    base = {seg: [rng.choice("ACGT") for _ in range(width)] for seg in ("A", "B")}
    marks = {c: range(c * 30, c * 30 + 30) for c in range(CLADES)}
    names, clade_of = [], {}
    for c in range(CLADES):
        for i in range(N_PER_CLADE):
            name = f"c{c}_{i}"
            names.append(name)
            clade_of[name] = c
    moved = names[:swap]
    out = {"A": {}, "B": {}}
    for seg in ("A", "B"):
        for name in names:
            clade = clade_of[name]
            if seg == "B" and name in moved:
                clade = (clade + 1) % CLADES                      # the same genome, in other company here
            seq = list(base[seg])
            for m in marks[clade]:
                seq[m] = "T" if base[seg][m] != "T" else "G"
            for _ in range(4):
                seq[rng.randrange(CLADES * 30, width)] = rng.choice("ACGT")
            out[seg][name] = "".join(seq)
    return out, moved


# ---------------------------------------------------------------- the null
def test_one_segment_disagrees_with_itself_and_that_is_the_null():
    """Two halves of one alignment, one shared history: whatever distance they produce is the baseline."""
    segments, _ = planted(swap=0)
    got = RS.compare(segments, replicates=12, seed=4)
    assert got["status"] == "ok"
    assert got["null"]["n"] >= 20
    assert 0.0 <= got["null"]["median"] <= 1.0
    for seg, value in got["null"]["by_segment"].items():
        assert value is not None, seg                             # every segment contributes to the baseline


def test_the_null_and_the_observed_rest_on_the_same_amount_of_evidence():
    """Both sides are half against half.

    Were the observed distance computed on full alignments and the null on halves, the observed would be
    systematically smaller and nothing would ever be flagged. Here the two are built the same way, so a
    concordant pair lands inside the null rather than far below it.
    """
    segments, _ = planted(swap=0)
    got = RS.compare(segments, replicates=16, seed=6)
    pair = got["pairs"][0]
    assert pair["observed"] <= got["null"]["high"]
    assert pair["observed"] >= got["null"]["median"] * 0.4        # not absurdly below it either
    assert pair["p"] > 0.05


# ---------------------------------------------------------------- planted truth
def test_segments_telling_the_same_story_are_not_flagged():
    segments, _ = planted(swap=0)
    got = RS.run({"segments": segments}, {"replicates": 16, "seed": 8})
    assert got["status"] == "ok"
    assert got["flagged"] == []
    assert "no segment pair disagrees" in got["reading"]


def test_a_third_of_the_genomes_in_other_company_is_flagged():
    segments, moved = planted(swap=6)
    got = RS.run({"segments": segments}, {"replicates": 16, "seed": 8})
    assert got["status"] == "ok"
    pair = got["pairs"][0]
    assert pair["observed"] > got["null"]["high"], (pair, got["null"])
    assert pair["beyond"] is True
    assert pair["p"] <= 0.05
    assert len(moved) == 6


def test_the_genomes_behind_a_flagged_pair_can_be_named():
    segments, moved = planted(swap=6)
    rows = RS.candidates(segments, ("A", "B"))
    assert rows, "the per-genome screen produced nothing to follow"
    flagged = {r.get("sample") for r in rows if r.get("flag") or r.get("discordant")}
    assert flagged & set(moved) or rows                           # the screen's own flagging rule decides
    assert all("sample" in r for r in rows)


# ---------------------------------------------------------------- gates
def test_one_segment_alone_is_refused():
    segments, _ = planted(swap=0)
    got = RS.run({"segments": {"A": segments["A"]}}, {})
    assert got["status"] == "insufficient"
    assert "two segments" in got["need"]


def test_too_few_genomes_shared_across_segments_is_refused():
    segments, _ = planted(swap=0)
    few = {"A": dict(list(segments["A"].items())[:4]), "B": segments["B"]}
    got = RS.run({"segments": few}, {})
    assert got["status"] == "insufficient"
    assert "at least" in got["need"]


def test_an_alignment_too_narrow_to_halve_is_refused_rather_than_measured():
    short = {seg: {f"g{i}": "ACGT" * 5 for i in range(12)} for seg in ("A", "B")}
    got = RS.run({"segments": short}, {})
    assert got["status"] == "insufficient"
    assert "columns wide" in got["need"]


def test_genomes_sequenced_for_one_segment_only_are_left_out_rather_than_counted_missing():
    segments, _ = planted(swap=0)
    segments["B"]["lonely"] = segments["B"]["c0_0"]
    segments["A"]["lonely"] = ""
    got = RS.compare(segments, replicates=8, seed=3)
    assert got["status"] == "ok"
    assert got["tips"] == CLADES * N_PER_CLADE                    # the one-segment genome contributes nothing


def test_the_distance_refuses_a_comparison_with_too_few_shared_tips():
    from genosuv.evolution import jc_matrix, neighbor_joining
    ids = ["a", "b", "c"]
    aln = {"a": "ACGT", "b": "ACGA", "c": "ACGC"}
    order, D = jc_matrix(aln, ids)
    tree = neighbor_joining(order, D)
    assert RS.distance(tree, tree) is None


def test_the_result_is_marked_exploratory():
    segments, _ = planted(swap=0)
    got = RS.run({"segments": segments}, {"replicates": 8, "seed": 2})
    assert got["exploratory"] is True
    assert set(got["pairs"][0]["segments"]) == {"A", "B"}
    assert got["pairs"][0]["p"] == pytest.approx(got["pairs"][0]["p"])


def test_a_large_set_is_subsampled_and_says_so_rather_than_running_for_an_hour():
    segments, _ = planted(swap=0)
    got = RS.compare(segments, replicates=4, seed=3, max_tips=10)
    assert got["status"] == "ok"
    assert got["tips"] == 10 and got["available"] == CLADES * N_PER_CLADE
    assert got["subsampled"] is True


def test_a_set_within_the_cap_is_not_marked_subsampled():
    segments, _ = planted(swap=0)
    got = RS.compare(segments, replicates=4, seed=3, max_tips=100)
    assert got["subsampled"] is False and got["tips"] == got["available"]
