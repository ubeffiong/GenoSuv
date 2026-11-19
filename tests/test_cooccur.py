"""Do two markers travel together, or does the tree only make it look that way?

Genomes are related, so two changes that arose once in the same lineage are carried by the same descendants.
A Fisher test on the genomes calls that an association with a vanishing p-value, and it is an association —
with shared ancestry, not with each other. Every test here is built around that one distinction:

* descent alone must come back as no evidence under the tree-aware null, while the naive test calls it certain;
* a pairing that holds *within* clades must survive;
* without a tree, the module must say so rather than letting a tree-free p-value pass as if it accounted
  for ancestry.
"""
from __future__ import annotations

import pytest

from genosuv import cooccur as CO

TIPS_A = [f"a{i}" for i in range(20)]
TIPS_B = [f"b{i}" for i in range(20)]
TREE = ("((" + ",".join(f"{t}:0.01" for t in TIPS_A) + "):0.1,("
        + ",".join(f"{t}:0.01" for t in TIPS_B) + "):0.1);")
ALL = TIPS_A + TIPS_B


def states_from(carriers_a, carriers_b):
    return {"M1": {t: (t in set(carriers_a)) for t in ALL},
            "M2": {t: (t in set(carriers_b)) for t in ALL}}


def run(states, tree=TREE, **params):
    params.setdefault("permutations", 499)
    return CO.run({"states": states, "tree": tree}, params)


# ---------------------------------------------------------------- the distinction this model exists for
def test_shared_ancestry_alone_is_not_an_association():
    """Both markers arose once, in the same clade. Every carrier of one carries the other, by descent."""
    got = run(states_from(TIPS_A, TIPS_A))
    row = got["pairs"][0]
    assert row["p_naive"] < 1e-6                                   # the naive test is certain
    assert row["p_permutation"] > 0.2, row                         # the tree-aware null is not
    assert got["tree_aware"] is True and got["clades"] == 2


def test_a_pairing_that_holds_within_a_clade_survives_the_tree_aware_null():
    half = TIPS_A[:10]
    got = run(states_from(half, half))
    row = got["pairs"][0]
    assert row["p_permutation"] < 0.05, row
    assert row["phi"] > 0.5
    assert row["both"] == 10 and row["a_only"] == 0 and row["b_only"] == 0


def test_two_markers_in_different_clades_are_not_called_associated():
    got = run(states_from(TIPS_A, TIPS_B))
    row = got["pairs"][0]
    assert row["both"] == 0
    assert row["phi"] < 0                                          # they exclude each other
    assert row["p_permutation"] > 0.5                              # and the null says so


def test_without_a_tree_the_naive_test_is_reported_and_flagged():
    got = run(states_from(TIPS_A, TIPS_A), tree=None)
    assert got["tree_aware"] is False
    assert "no tree was supplied" in got["tree_note"]
    row = got["pairs"][0]
    assert row["tree_aware"] is False
    assert "p_naive" in row and "p_permutation" in row


def test_an_unreadable_tree_says_so_rather_than_pretending():
    got = run(states_from(TIPS_A, TIPS_A), tree="this is not newick")
    assert got["tree_aware"] is False
    assert "could not be read" in got["tree_note"]


# ---------------------------------------------------------------- the arithmetic
def test_the_two_by_two_counts_only_genomes_that_read_both():
    states = states_from(TIPS_A[:10], TIPS_A[:10])
    for t in TIPS_A[:5]:
        states["M2"][t] = None                                     # unreadable at the second marker
    got = CO.table(states["M1"], states["M2"], ALL)
    assert sum(got) == len(ALL) - 5
    assert got[0] == 5                                             # only the five that could be read as both


def test_phi_is_the_correlation_anyone_would_compute():
    assert CO.phi(10, 0, 0, 10) == pytest.approx(1.0)
    assert CO.phi(0, 10, 10, 0) == pytest.approx(-1.0)
    assert CO.phi(5, 5, 5, 5) == pytest.approx(0.0)
    assert CO.phi(0, 0, 0, 0) is None


def test_markers_carried_by_too_few_genomes_are_left_out():
    states = states_from(TIPS_A[:2], TIPS_A[:10])
    got = run(states)
    assert got["status"] == "insufficient"
    assert "at least two markers" in got["need"]


def test_every_pair_is_adjusted_across_the_pairs_tested():
    states = {f"M{i}": {t: (t in set(TIPS_A[: 5 + i])) for t in ALL} for i in range(4)}
    got = run(states)
    assert len(got["pairs"]) == 6                                  # four markers, six pairs
    for row in got["pairs"]:
        assert row["q_permutation"] >= row["p_permutation"] - 1e-12
        assert row["q_naive"] >= row["p_naive"] - 1e-12
    assert got["exploratory"] is True


def test_the_clade_split_never_descends_to_single_tips():
    """Shuffling within a group of one is the identity, and would make every p-value 1."""
    from genosuv.phylo import parse_newick
    root, nodes = parse_newick(TREE)
    tips = {n.name: n for n in nodes if not n.children and n.name}
    groups = CO._clades(root, nodes, tips)
    assert len(groups) >= 2
    assert min(len(g) for g in groups) >= CO.MIN_GROUP
    assert sum(len(g) for g in groups) == len(ALL)
