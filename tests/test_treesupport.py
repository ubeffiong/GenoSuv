"""Would the finding survive a different tree?

Support has a planted truth available: build a sample where a grouping is present in a known number of trees
and the support must come back as that number over the sample size. So these tests plant the answer rather
than assert that something looks reasonable.

The traps covered are the ones that make a support value silently wrong:

* a split and its mirror image are the same claim, and counting both counts every grouping twice;
* trivial splits - one tip, or everything but one tip - are present in every tree and would inflate every
  summary toward 100%;
* a tree the parser cannot read must be counted and reported, not skipped silently, because support over
  eleven trees is not support over twenty.
"""
from __future__ import annotations

import pytest

from genosuv import phylo
from genosuv import treesupport as TS

A = "((a,b),(c,d),(e,f));"                 # (a,b) and (c,d) and (e,f)
B = "((a,c),(b,d),(e,f));"                 # (a,b) broken, (e,f) kept


def tree(text):
    return phylo.parse_newick(text)


def sample_of(text, n):
    return [text] * n


# ---------------------------------------------------------------- splits
def test_a_split_and_its_mirror_image_are_one_claim():
    root, nodes = tree(A)
    got = TS.splits(root, nodes)
    assert frozenset({"a", "b"}) in got
    assert frozenset({"c", "d", "e", "f"}) not in got             # the same division, counted once
    assert len(got) == 3


def test_trivial_splits_are_not_claims_and_are_left_out():
    root, nodes = tree("((a,b),c,d);")
    got = TS.splits(root, nodes)
    assert all(2 <= len(s) <= 2 for s in got)                     # only (a,b): the single tips say nothing
    assert len(got) == 1


def test_a_tree_too_small_to_group_anything_has_no_splits():
    root, nodes = tree("(a,b,c);")
    assert TS.splits(root, nodes) == set()


def test_the_same_tree_written_differently_gives_the_same_splits():
    first = TS.splits(*tree("((a,b),(c,d),(e,f));"))
    second = TS.splits(*tree("((e,f),(d,c),(b,a));"))
    assert first == second


# ---------------------------------------------------------------- planted support
def test_support_is_the_share_of_trees_the_grouping_appears_in():
    got = TS.support(A, sample_of(A, 15) + sample_of(B, 5))
    assert got["status"] == "ok" and got["trees"] == 20
    by_tips = {tuple(r["tips"]): r for r in got["rows"]}
    assert by_tips[("a", "b")]["support"] == pytest.approx(0.75)   # present in 15 of 20, by construction
    assert by_tips[("e", "f")]["support"] == pytest.approx(1.0)    # every tree keeps it


def test_a_grouping_no_tree_in_the_sample_holds_is_reported_as_zero_rather_than_dropped():
    got = TS.support(A, sample_of(B, 12))
    by_tips = {tuple(r["tips"]): r for r in got["rows"]}
    assert by_tips[("a", "b")]["support"] == 0.0
    assert by_tips[("a", "b")]["trees"] == 0


def test_the_reading_names_how_many_groupings_are_weak():
    got = TS.support(A, sample_of(A, 10) + sample_of(B, 10))
    assert got["weak"] == 2                                       # (a,b) and (c,d) at 0.5
    assert got["strong"] == 1                                     # (e,f) at 1.0
    assert "fewer than 70%" in got["reading"]
    full = TS.support(A, sample_of(A, 12))
    assert full["weak"] == 0 and "at least 70%" in full["reading"]


def test_an_unreadable_tree_is_counted_and_said_rather_than_quietly_skipped():
    got = TS.support(A, sample_of(A, 12) + ["not a tree", "also not"])
    assert got["status"] == "ok"
    assert got["trees"] == 12 and got["unreadable"] == 2


def test_too_few_trees_is_refused():
    got = TS.support(A, sample_of(A, 4))
    assert got["status"] == "insufficient"
    assert "at least" in got["need"]


def test_an_unreadable_reference_says_so_instead_of_raising():
    got = TS.support("not a tree", sample_of(A, 12))
    assert got["status"] == "insufficient"
    assert "could not be read" in got["need"]


def test_a_reference_with_nothing_to_support_says_what_it_needed():
    got = TS.support("(a,b,c);", sample_of(A, 12))
    assert got["status"] == "insufficient"
    assert "no grouping to support" in got["need"]


# ---------------------------------------------------------------- the spread of a recomputed number
def test_a_statistic_that_is_the_same_on_every_tree_has_no_spread():
    got = TS.across(sample_of(A, 12), lambda root, nodes: 7.0)
    assert got["status"] == "ok"
    assert got["median"] == 7.0 and got["spread"] == 0.0


def test_the_interval_covers_the_middle_of_the_values_it_was_given():
    got = TS.interval(list(range(101)))                           # 0..100
    assert got["median"] == pytest.approx(50.0)
    assert got["low"] == pytest.approx(2.5, abs=0.01)
    assert got["high"] == pytest.approx(97.5, abs=0.01)


def test_a_statistic_recomputed_over_disagreeing_trees_carries_its_disagreement():
    sample = sample_of(A, 10) + sample_of(B, 10)
    got = TS.across(sample, lambda root, nodes: float(len(TS.splits(root, nodes))))
    assert got["status"] == "ok" and got["n"] == 20
    assert got["median"] == 3.0                                   # both trees hold three groupings
    counts = TS.across(sample, lambda root, nodes: 1.0 if frozenset({"a", "b"}) in TS.splits(root, nodes) else 0.0)
    assert counts["median"] == pytest.approx(0.5)                 # the grouping is there in half of them
    assert counts["low"] == 0.0 and counts["high"] == 1.0         # and the interval refuses to hide that


def test_a_statistic_that_fails_on_some_trees_reports_the_failures():
    def picky(root, nodes):
        if len(nodes) > 1:
            raise RuntimeError("no")
        return 1.0

    got = TS.across(sample_of(A, 12), picky)
    assert got["status"] == "insufficient"
    assert got["failed"] == 12
    assert "at least" in got["need"]


def test_a_spread_over_too_few_trees_is_refused_rather_than_narrowed():
    got = TS.across(sample_of(A, 3), lambda root, nodes: 1.0)
    assert got["status"] == "insufficient"


# ---------------------------------------------------------------- the entry point
def test_the_run_reports_the_support_it_could_compute():
    got = TS.run({"reference": A, "sample": sample_of(A, 15) + sample_of(B, 5)}, {})
    assert got["status"] == "ok"
    assert got["support"]["weak"] == 0 or got["support"]["weak"] == 2
    assert got["tips"] == 6
    assert got["exploratory"] is True


def test_a_run_with_no_sample_says_what_it_needed():
    got = TS.run({"reference": A, "sample": []}, {})
    assert got["status"] == "insufficient"
    assert "sample of trees" in got["need"]


# ---------------------------------------------------------------- a tree sample built from the alignment
def planted_alignment(n_per_clade=5, width=400, seed=2):
    """Two clades separated by many fixed differences, and within each clade, noise only.

    A grouping with real evidence behind it should survive resampling; one drawn from noise should not. Both
    are in the same alignment here, so one run of the model has to tell them apart.
    """
    import random as _r
    rng = _r.Random(seed)
    base = [rng.choice("ACGT") for _ in range(width)]
    seqs = {}
    for clade in (0, 1):
        marks = range(clade * 40, clade * 40 + 40)               # 40 differences that define the clade
        for i in range(n_per_clade):
            seq = list(base)
            for m in marks:
                seq[m] = "T" if base[m] != "T" else "G"
            for _ in range(3):                                   # a little private noise per genome
                seq[rng.randrange(80, width)] = rng.choice("ACGT")
            seqs[f"c{clade}_{i}"] = "".join(seq)
    return seqs


def test_a_grouping_with_fixed_differences_behind_it_survives_resampling():
    seqs = planted_alignment()
    got = TS.bootstrap_trees(seqs, replicates=40, seed=5)
    assert got["status"] == "ok" and got["replicates"] == 40
    sup = TS.support(got["reference"], got["trees"], min_trees=10)
    assert sup["status"] == "ok"
    planted = frozenset(f"c0_{i}" for i in range(5))
    row = next((r for r in sup["rows"] if frozenset(r["tips"]) == planted), None)
    assert row is not None, [r["tips"] for r in sup["rows"]]
    assert row["support"] >= 0.95, row                            # 40 fixed differences is not a fragile claim


def test_a_grouping_inside_a_clade_of_near_identical_genomes_does_not_survive():
    """The groupings a tree draws among genomes that differ by noise are the tree's drawing, not the data's."""
    seqs = planted_alignment()
    got = TS.bootstrap_trees(seqs, replicates=40, seed=5)
    sup = TS.support(got["reference"], got["trees"], min_trees=10)
    planted = {frozenset(f"c{c}_{i}" for i in range(5)) for c in (0, 1)}
    inside = [r for r in sup["rows"] if frozenset(r["tips"]) not in planted]
    assert inside, "the reference tree drew no sub-grouping to test"
    assert min(r["support"] for r in inside) < 0.7


def test_a_sample_too_small_to_resample_is_refused():
    got = TS.bootstrap_trees({f"g{i}": "ACGT" * 10 for i in range(4)}, replicates=5)
    assert got["status"] == "insufficient"
    assert "at least" in got["need"]


def test_too_many_genomes_is_refused_rather_than_run_for_an_hour():
    got = TS.bootstrap_trees({f"g{i}": "ACGT" * 10 for i in range(40)}, replicates=2, max_tips=20)
    assert got["status"] == "insufficient"
    assert "branch support" in got["need"]


# ---------------------------------------------------------------- support already on the tree
def test_branch_labels_are_read_rather_than_recomputed():
    labelled = "(((a,b)98,(c,d)54)100,(e,f)72);"
    got = TS.from_labels(*tree(labelled))
    by_tips = {tuple(r["tips"]): r["support"] for r in got["rows"]}
    assert by_tips[("a", "b")] == 0.98
    assert by_tips[("c", "d")] == 0.54
    assert by_tips[("a", "b", "c", "d")] == 1.0                   # the labelled branch above them counts too
    assert got["clades"] == 4
    assert got["weak"] == 1 and got["strong"] == 2                # (c,d) weak; (a,b) and the branch above it strong


def test_a_pair_of_support_values_takes_the_bootstrap_one():
    got = TS.from_labels(*tree("(((a,b)85.3/61,(c,d)100/99)100,(e,f)90);"))
    by_tips = {tuple(r["tips"]): r["support"] for r in got["rows"]}
    assert by_tips[("a", "b")] == 0.61                            # SH-aLRT/UFBoot: the second is the bootstrap


def test_a_tree_with_no_labels_says_there_is_no_sample_behind_it():
    got = TS.from_labels(*tree(A))
    assert got["status"] == "insufficient"
    assert "no branch support" in got["need"]
