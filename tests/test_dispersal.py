"""Where were the lineages, and did they really move less than chance?

The planted truth here is geographic: a tree whose clades each come from one place, against the same tree
with the same places shuffled across its tips. The first must travel less distance along its branches than
the second, and the model must say so with a p-value rather than with a picture.

The trap this covers is the one that makes continuous phylogeography easy to over-read. A tree with any
structure at all puts related tips near each other in space whenever related tips came from the same place,
so a small speed is not evidence on its own - it is what the sampling already implies. Only the comparison
against shuffled coordinates separates the two, and `test_a_tree_whose_places_are_random_carries_no_signal`
is what keeps that honest.
"""
from __future__ import annotations

import random

import pytest

from genosuv import dispersal as DP
from genosuv import phylo

# Four corners of a wide box, so "same place" and "other place" are far apart in kilometres.
PLACES = {"nw": (3.0, 12.0), "ne": (13.0, 12.0), "sw": (3.0, 5.0), "se": (13.0, 5.0)}
PER_PLACE = 8


def newick(names):
    """A balanced tree with every branch the same length, so distance alone decides the speed."""
    level = [f"{n}:0.01" for n in names]
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]}):0.01" for i in range(0, len(level), 2)]
    return level[0].rsplit(":", 1)[0] + ";"


def names_and_tree():
    names = [f"{p}_{i}" for p in PLACES for i in range(PER_PLACE)]
    root, nodes = phylo.parse_newick(newick(names))
    return names, root, nodes


def by_clade(names):
    """Each genome at the place its name says: the balanced tree keeps the eight of a place together."""
    return {n: PLACES[n.split("_")[0]] for n in names}


def shuffled(names, seed=1):
    rng = random.Random(seed)
    values = [PLACES[n.split("_")[0]] for n in names]
    rng.shuffle(values)
    return dict(zip(names, values))


# ---------------------------------------------------------------- the geometry
def test_the_distance_between_two_points_is_the_great_circle_one():
    assert DP.km((0.0, 0.0), (0.0, 0.0)) == 0.0
    one_degree = DP.km((0.0, 0.0), (1.0, 0.0))
    assert one_degree == pytest.approx(111.19, abs=0.5)           # a degree of longitude at the equator
    assert DP.km((3.0, 5.0), (13.0, 5.0)) == pytest.approx(DP.km((13.0, 5.0), (3.0, 5.0)))


# ---------------------------------------------------------------- the reconstruction
def test_a_node_whose_descendants_share_a_place_is_pulled_toward_it_but_not_planted_in_it():
    """An ancestral position is informed by the whole tree, not only by what sits below it.

    A clade of eight genomes all from the north-west is estimated nearest the north-west, but shrunk toward
    the rest of the tree, because the branch above it is evidence too. A reconstruction that put the node
    exactly on its descendants' place would be ignoring half the tree.
    """
    names, root, nodes = names_and_tree()
    placed = DP.positions(root, nodes, by_clade(names))
    clade = next(n for n in nodes if n.children and
                 {t.split("_")[0] for t in _tips_below(n)} == {"nw"})
    here = placed[clade.idx]
    assert DP.km(here, PLACES["nw"]) < min(DP.km(here, PLACES[p]) for p in ("ne", "sw", "se"))
    assert here != pytest.approx(PLACES["nw"], abs=1e-6)
    assert DP.km(here, PLACES["nw"]) < DP.km(placed[root.idx], PLACES["nw"])


def _tips_below(node):
    out, stack = [], [node]
    while stack:
        cur = stack.pop()
        if cur.children:
            stack.extend(cur.children)
        elif cur.name:
            out.append(cur.name)
    return out


def test_a_node_above_two_places_sits_between_them_rather_than_in_one():
    names, root, nodes = names_and_tree()
    placed = DP.positions(root, nodes, by_clade(names))
    node = next(n for n in nodes if n.children and
                {t.split("_")[0] for t in _tips_below(n)} == {"nw", "ne"})
    lon, lat = placed[node.idx]
    assert PLACES["nw"][0] < lon < PLACES["ne"][0]                 # between them, in neither
    assert 5.0 < lat < 12.0                                        # and pulled south by the rest of the tree
    assert abs(lon - 8.0) < 1.0                                    # its own two places are symmetric about 8


def test_a_tip_is_left_where_it_was_sampled_rather_than_smoothed():
    names, root, nodes = names_and_tree()
    placed = DP.positions(root, nodes, by_clade(names))
    for node in nodes:
        if not node.children and node.name:
            assert placed[node.idx] == pytest.approx(PLACES[node.name.split("_")[0]])


def test_a_genome_with_no_position_contributes_nothing_rather_than_a_guess():
    """The failure this guards against is an unpositioned tip entering the average as (0, 0)."""
    names, root, nodes = names_and_tree()
    coords = by_clade(names)
    for n in [x for x in names if x.startswith("nw_")][:4]:
        coords.pop(n)
    partial = DP.positions(root, nodes, coords)
    clade = next(n for n in nodes if n.children and
                 {t.split("_")[0] for t in _tips_below(n)} == {"nw"})
    here = partial[clade.idx]
    assert 3.0 <= here[0] <= 13.0 and 5.0 <= here[1] <= 12.0       # inside the box, not dragged toward (0, 0)
    assert DP.km(here, PLACES["nw"]) < DP.km(here, PLACES["se"])   # and still nearest where its genomes are


# ---------------------------------------------------------------- planted signal
def test_a_tree_whose_clades_each_come_from_one_place_moves_less_than_chance():
    names, root, nodes = names_and_tree()
    got = DP.measure(root, nodes, by_clade(names), replicates=99, seed=4)
    assert got["status"] == "ok"
    assert got["speed"] < got["null_median"], got
    assert got["p"] <= 0.05
    assert got["structured"] is True
    assert "carries geographic signal" in got["reading"]


def test_a_tree_whose_places_are_random_carries_no_signal():
    """The test that stops a small distance being read as evidence on its own."""
    names, root, nodes = names_and_tree()
    got = DP.measure(root, nodes, shuffled(names, seed=7), replicates=99, seed=4)
    assert got["status"] == "ok"
    assert got["p"] > 0.05, got
    assert got["structured"] is False
    assert "no geographic signal" in got["reading"]


def test_the_speed_is_distance_over_the_branch_length_it_was_travelled_over():
    names, root, nodes = names_and_tree()
    placed = DP.positions(root, nodes, by_clade(names))
    got = DP.travelled(nodes, placed)
    assert got["branches"] > 0
    assert got["speed"] == pytest.approx(got["km"] / got["length"], rel=1e-3)
    assert got["diffusion"] > 0


# ---------------------------------------------------------------- what the units are
def test_the_units_are_carried_rather_than_assumed_to_be_years():
    names, root, nodes = names_and_tree()
    subs = DP.measure(root, nodes, by_clade(names), replicates=19, units="substitutions")
    years = DP.measure(root, nodes, by_clade(names), replicates=19, units="years")
    assert subs["units"] == "substitutions" and years["units"] == "years"
    assert subs["speed"] == years["speed"]                        # the number is the same; the reading is not


# ---------------------------------------------------------------- gates
def test_too_few_positioned_genomes_is_refused():
    names, root, nodes = names_and_tree()
    coords = {n: PLACES[n.split("_")[0]] for n in names[:10]}
    got = DP.measure(root, nodes, coords, replicates=9)
    assert got["status"] == "insufficient"
    assert "at least" in got["need"]


def test_genomes_all_at_the_same_point_are_refused_rather_than_measured():
    names, root, nodes = names_and_tree()
    got = DP.measure(root, nodes, {n: (3.0, 5.0) for n in names}, replicates=9)
    assert got["status"] == "insufficient"
    assert "distinct position" in got["need"]


def test_an_unreadable_tree_says_so_instead_of_raising():
    got = DP.run({"newick": "not a tree", "coords": {}}, {})
    assert got["status"] == "insufficient"
    assert "could not be read" in got["need"]


def test_the_run_reports_where_the_root_was_put():
    names, root, nodes = names_and_tree()
    got = DP.run({"newick": newick(names), "coords": by_clade(names)}, {"replicates": 29})
    assert got["status"] == "ok"
    assert got["root_position"] is not None
    lon, lat = got["root_position"]
    assert 3.0 <= lon <= 13.0 and 5.0 <= lat <= 12.0              # inside the box its tips span
    assert got["exploratory"] is True
