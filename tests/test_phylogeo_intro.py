"""Places on a tree: the fewest arrivals, and whether they survive even sampling.

The planted trees below have a known answer, so the test fails if parsimony drifts. Nothing here claims
transmission, and a test checks the pages do not either.
"""
import json

import pytest

from genosuv import phylo

# ((a,b)=X clade, (c,d)=Y clade): one change of place explains it
TWO_CLADES = "((a:1,b:1):1,(c:1,d:1):1);"
# places alternate between the clades: two changes are needed
LADDER = "(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);"


def _tree(newick):
    return phylo.parse_newick(newick)


def test_one_clade_per_place_needs_one_change():
    root, nodes = _tree(TWO_CLADES)
    got = phylo.fitch_states(root, nodes, {"a": "X", "b": "X", "c": "Y", "d": "Y"})
    assert got["changes"] == 1
    assert got["introductions"]["Y"] == 1
    assert got["introductions"][got["root"]] == 1                   # the starting place is itself one arrival
    assert set(got["transitions"]) == {(got["root"], "Y" if got["root"] == "X" else "X")}


def test_scattered_places_need_one_change_each():
    root, nodes = _tree(TWO_CLADES)
    got = phylo.fitch_states(root, nodes, {"a": "X", "b": "Y", "c": "X", "d": "Y"})
    assert got["changes"] == 2
    assert sum(got["introductions"].values()) == 3                  # two arrivals plus the place the tree starts in


def test_a_tip_without_a_place_does_not_invent_one():
    root, nodes = _tree(TWO_CLADES)
    known = phylo.fitch_states(root, nodes, {"a": "X", "b": "X", "c": "Y", "d": "Y"})
    partial = phylo.fitch_states(root, nodes, {"a": "X", "b": "", "c": "Y", "d": "Y"})
    assert partial["changes"] <= known["changes"]                   # an unknown tip can only cost fewer changes, never more
    assert "" not in set(partial["introductions"])


def test_every_tip_in_one_place_is_one_arrival_and_no_change():
    root, nodes = _tree(TWO_CLADES)
    got = phylo.fitch_states(root, nodes, {t: "X" for t in "abcd"})
    assert got["changes"] == 0 and got["introductions"] == {"X": 1} and got["root"] == "X"


def test_a_movement_that_depends_on_one_place_being_oversampled_does_not_survive_balancing():
    root, nodes = _tree(LADDER)
    # X is sequenced six times, Y twice, and the two Y tips sit apart: balancing should make the picture less certain.
    tips = {"a": "X", "b": "X", "c": "X", "d": "Y", "e": "X", "f": "X", "g": "X", "h": "Y"}
    full = phylo.fitch_states(root, nodes, tips)
    scan = phylo.fitch_subsample(root, nodes, tips, per_place=2, replicates=20, seed=3)
    assert scan["replicates"] == 20
    assert scan["roots"], "a balanced repeat must still place a starting place"
    shares = list(scan["transitions"].values())
    assert shares and max(shares) <= 1.0 and min(shares) > 0
    assert any(s < 1.0 for s in shares) or full["changes"] == len(scan["transitions"])


def test_balancing_is_deterministic_for_a_given_seed():
    root, nodes = _tree(LADDER)
    tips = {"a": "X", "b": "X", "c": "X", "d": "Y", "e": "X", "f": "Y", "g": "X", "h": "Y"}
    first = phylo.fitch_subsample(root, nodes, tips, per_place=2, replicates=10, seed=5)
    again = phylo.fitch_subsample(root, nodes, tips, per_place=2, replicates=10, seed=5)
    assert first == again


def test_one_place_cannot_be_subsampled_into_a_comparison():
    root, nodes = _tree(TWO_CLADES)
    scan = phylo.fitch_subsample(root, nodes, {t: "X" for t in "abcd"}, per_place=2)
    assert scan["replicates"] == 0 and scan["transitions"] == {}


# ---------------------------------------------------------------- the panels
@pytest.fixture(scope="module")
def pack(tmp_path_factory):
    import dashrun
    from genosuv.dashboard import common as C
    from genosuv.dashboard import phylodynamics as P
    fx = dashrun.make_results(tmp_path_factory.mktemp("phylogeo"))
    R = C.Results(fx["results"], fx["run"])
    return R, P.build(R)


def test_the_arrivals_panel_counts_genomes_and_arrivals_per_place(pack):
    R, p = pack
    panel = p["panels"]["pg_introductions"]
    assert panel["status"] == "ok"
    for row in panel["rows"]:
        assert row["genomes"] >= R.k                                # a place below k is not named at all
        assert row["arrivals"] >= 1 and row["arrivals"] <= row["genomes"]
        assert row["per_arrival"] == pytest.approx(row["genomes"] / row["arrivals"], abs=0.01)
    assert sum(1 for r in panel["rows"] if r["is_root"]) <= 1
    assert "minimum and not a count of events" in panel["note"]


def test_the_stability_panel_reports_shares_over_balanced_repeats(pack):
    _, p = pack
    panel = p["panels"]["pg_route_stability"]
    assert panel["status"] == "ok"
    assert panel["replicates"] >= 1
    for row in panel["rows"]:
        assert 0 < row["value"] <= 100 and row["n"] == panel["replicates"]
    assert panel["roots"], "the starting place is reported across the repeats too"


def test_cluster_cards_show_only_clusters_that_pass_k(pack):
    R, p = pack
    panel = p["panels"]["pg_cluster_cards"]
    assert panel["status"] == "ok"
    for card in panel["cards"]:
        assert card["n"] >= R.k
        assert card["reading"]
        assert 0 <= card["onset_share"] <= 100


def test_the_new_panels_claim_no_transmission_and_name_no_sample(pack):
    R, p = pack
    blob = json.dumps({k: p["panels"][k] for k in ("pg_introductions", "pg_route_stability", "pg_cluster_cards")})
    low = blob.lower()
    # Claims the pages must never make. The honest denials ("nothing here says a case was infected by another
    # case") are checked for separately below, so the banned list matches the claim, not the denial.
    for phrase in ("was infected by a case from", "transmitted from", "the source of the outbreak",
                   "the chain of transmission was", "shows who infected whom"):
        assert phrase not in low
    assert "not a transmission event" in low
    assert "none of it establishes that one case infected another" in low
    # A leaked identifier appears as its own token; a short numeric id can also fall inside an unrelated
    # number (a count, a share), which is not a leak.
    import re
    leaked = [r["sample_id"] for r in R.table
              if re.search(r"(?<![\w.\-/])" + re.escape(str(r["sample_id"])) + r"(?![\w.\-/])", blob)]
    assert not leaked, leaked[:3]
    assert "LAB/" not in blob
