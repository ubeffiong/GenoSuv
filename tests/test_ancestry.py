"""Did the change arise once, or over and over?

The reconstruction has a planted truth available to it that most models do not: a character evolved down a
tree with a known number of changes has a known parsimony score, and it can be written out by hand. So these
tests plant histories rather than assert properties:

* a change on one branch, inherited by everything below it, must cost exactly one step;
* the same change planted in two separate clades must cost two, which is the whole point of the model;
* a site shuffled across the tips must cost what chance costs, which is the null the p-value is measured
  against - and the type-I error of that p-value is measured here rather than asserted.

The classical indices are checked against arithmetic a reader can redo: CI is minimum over steps and RI is
how far down from the maximum the tree brought the site, so both are pinned on a site whose three numbers are
written into the test.
"""
from __future__ import annotations

import random

import pytest

from genosuv import ancestry as AN
from genosuv import phylo

# A balanced tree of 32 tips: ((t0,t1),(t2,t3)),... so clades are easy to name and easy to plant into.
def balanced(n=32):
    names = [f"t{i}" for i in range(n)]
    level = list(names)
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]})" for i in range(0, len(level), 2)]
    root, nodes = phylo.parse_newick(level[0] + ";")
    return names, root, nodes


def column(names, carriers, carrier="T", other="A"):
    return {n: (carrier if n in set(carriers) else other) for n in names}


# ---------------------------------------------------------------- planted truth
def test_a_change_inherited_from_one_ancestor_costs_exactly_one_step():
    names, root, _ = balanced()
    half = names[:16]                                            # exactly one clade of the balanced tree
    got = AN.site(root, column(names, half), replicates=99)
    assert got["steps"] == 1
    assert got["minimum"] == 1 and got["extra"] == 0
    assert got["ci"] == 1.0                                       # nothing is left unexplained by descent
    assert got["ri"] == 1.0
    assert got["p"] <= 0.05                                       # and chance does not produce it


def test_the_same_change_in_two_separate_clades_costs_two():
    names, root, _ = balanced()
    two = names[:8] + names[16:24]                                # two clades that share no recent ancestor
    got = AN.site(root, column(names, two), replicates=99)
    assert got["steps"] == 2, got
    assert got["extra"] == 1                                      # one more than descent alone would need
    assert got["ci"] == 0.5
    assert 0 < got["ri"] < 1


def test_eight_separate_origins_cost_eight():
    names, root, _ = balanced()
    scattered = [names[i] for i in range(0, 32, 4)]               # one tip from each of eight clades
    got = AN.site(root, column(names, scattered), replicates=99)
    assert got["steps"] == 8
    assert got["extra"] == 7


def test_the_indices_are_the_arithmetic_a_reader_can_redo():
    names, root, _ = balanced()
    two = names[:8] + names[16:24]
    got = AN.site(root, column(names, two), replicates=49)
    # 32 tips, 16 carriers and 16 not, so the commonest state holds 16: maximum steps is 32 - 16 = 16.
    assert got["called"] == 32 and got["maximum"] == 16 and got["minimum"] == 1
    assert got["ci"] == pytest.approx(got["minimum"] / got["steps"], abs=5e-5)
    assert got["ri"] == pytest.approx((got["maximum"] - got["steps"]) / (got["maximum"] - got["minimum"]), abs=5e-5)


def test_a_site_that_does_not_vary_is_reported_as_constant_rather_than_scored():
    names, root, _ = balanced()
    got = AN.site(root, {n: "A" for n in names}, replicates=9)
    assert got["status"] == "constant"
    assert got["steps"] == 0 and got["ci"] is None


def test_an_uncalled_tip_takes_what_its_neighbours_imply_rather_than_a_state():
    names, root, _ = balanced()
    full = column(names, names[:16])
    partial = dict(full)
    for n in names[:4]:
        partial[n] = ""                                           # not called, not a third state
    got = AN.site(root, partial, replicates=49)
    assert got["called"] == 28
    assert got["steps"] == 1                                      # the clade is still one inherited change


# ---------------------------------------------------------------- the null
def test_a_shuffled_site_is_not_called_structured_more_often_than_it_should_be():
    """The p-value's own type-I error, measured on sites that carry no history at all."""
    names, root, _ = balanced()
    rng = random.Random(4)
    called = 0
    trials = 20
    for t in range(trials):
        carriers = rng.sample(names, 16)
        got = AN.site(root, column(names, carriers), replicates=99, seed=200 + t)
        if got["p"] <= 0.05:
            called += 1
    assert called <= 4, f"{called} of {trials} shuffled sites called structured"


def test_a_scattered_site_is_not_rescued_by_having_few_states():
    """Two states cost at least one step however they arose, so the count alone cannot be the finding."""
    names, root, _ = balanced()
    scattered = [names[i] for i in range(0, 32, 2)]
    got = AN.site(root, column(names, scattered), replicates=199, seed=11)
    assert got["extra"] > 0
    assert got["p"] > 0.05                                        # chance produces this routinely
    flagged = AN.recurrent([dict(got, site="s1")])
    assert flagged and flagged[0]["structured"] is False
    assert "knows nothing" in flagged[0]["reading"]


# ---------------------------------------------------------------- the alignment
def test_the_whole_alignment_indices_pool_the_sites_they_are_computed_over():
    names, root, _ = balanced()
    columns = {"s_clean": column(names, names[:16]),
               "s_twice": column(names, names[:8] + names[16:24]),
               "s_flat": {n: "A" for n in names},
               "s_singleton": column(names, names[:1])}
    got = AN.homoplasy(root, columns, replicates=49)
    assert got["status"] == "ok"
    assert got["sites"] == 2 and got["skipped"] == 2              # the constant and the singleton are left out
    assert got["steps"] == 3 and got["minimum"] == 2
    assert got["ci"] == pytest.approx(2 / 3, abs=1e-4)


def test_a_run_separates_what_arose_once_from_what_arose_again():
    names, root, _ = balanced()
    newick = "(" + ",".join(names) + ");"                         # deliberately flat: see the next test
    columns = {"s_clean": column(names, names[:16]),
               "s_twice": column(names, names[:8] + names[16:24])}
    got = AN.run({"newick": _balanced_newick(names), "columns": columns}, {"replicates": 49})
    assert got["status"] == "ok" and got["tips"] == 32
    assert got["arose_once"] == ["s_clean"]
    assert [r["site"] for r in got["recurrent"]] == ["s_twice"]
    assert got["exploratory"] is True
    assert newick                                                 # kept for the flat-tree test below


def _balanced_newick(names):
    level = list(names)
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]})" for i in range(0, len(level), 2)]
    return level[0] + ";"


def test_a_tree_with_multifurcations_says_its_count_is_a_bound():
    names = [f"t{i}" for i in range(24)]
    flat = "(" + ",".join(names) + ");"                           # one node, 24 children: Fitch is not exact here
    got = AN.run({"newick": flat, "columns": {"s": column(names, names[:12])}}, {"replicates": 29})
    assert got["status"] == "ok"
    assert got["exact"] is False


def test_too_few_tips_is_refused_rather_than_answered():
    names = [f"t{i}" for i in range(8)]
    got = AN.run({"newick": _balanced_newick(names), "columns": {"s": column(names, names[:4])}}, {})
    assert got["status"] == "insufficient"
    assert "at least" in got["need"]


def test_an_unreadable_tree_says_so_instead_of_raising():
    got = AN.run({"newick": "not a tree", "columns": {}}, {})
    assert got["status"] == "insufficient"
    assert "could not be read" in got["need"]


def test_an_alignment_with_nothing_to_settle_says_what_it_needed():
    names, _, _ = balanced()
    got = AN.run({"newick": _balanced_newick(names), "columns": {"s": {n: "A" for n in names}}}, {})
    assert got["status"] == "insufficient"
    assert "two states" in got["need"]


def test_tips_the_tree_does_not_hold_are_dropped_rather_than_scored():
    names, _, _ = balanced()
    col = column(names, names[:16])
    col["someone_else"] = "T"
    got = AN.run({"newick": _balanced_newick(names), "columns": {"s": col}}, {"replicates": 29})
    assert got["rows"][0]["called"] == 32
