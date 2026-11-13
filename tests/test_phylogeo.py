"""Phylogeography: hand-checkable values, an independent brute-force check of the ancestral probabilities, and the guards."""
import itertools
import math

import pytest

from genosuv import phylogeo
from genosuv.phylo import parse_newick


def _setup(newick, states_by_tip, min_tips=1):
    root, nodes = parse_newick(newick)
    tip_state, states, pooled = phylogeo.assign_states([n.name for n in nodes if not n.children], states_by_tip, min_tips)
    return nodes, tip_state, states


# ------------------------------------------------------------------ parsimony
def test_parsimony_counts_the_fewest_changes_hand_checked():
    nodes, ts, st = _setup("((a:1,b:1):1,(c:1,d:1):1);", dict(a="X", b="X", c="Y", d="Y"))
    assert phylogeo.sankoff_cost(nodes, ts, st) == 1                       # one change at the root split
    nodes, ts, st = _setup("((a:1,b:1):1,(c:1,d:1):1);", dict(a="X", b="Y", c="X", d="Y"))
    assert phylogeo.sankoff_cost(nodes, ts, st) == 2                       # alternating: two changes
    nodes, ts, st = _setup("(a:1,b:1,c:1);", dict(a="X", b="X", c="Y"))
    assert phylogeo.sankoff_cost(nodes, ts, st) == 1                       # a polytomy is handled exactly, not as a binary guess


def test_unknown_tips_add_no_information():
    nodes, ts, st = _setup("((a:1,b:1):1,(c:1,d:1):1);", dict(a="X", b="X", c="Y"))   # d has no value
    assert ts["d"] is None and phylogeo.sankoff_cost(nodes, ts, st) == 1


# ------------------------------------------------------------------ likelihood and ancestral probabilities
def test_the_likelihood_matches_the_closed_form_for_two_tips():
    nodes, ts, st = _setup("(x:0.3,y:0.5);", dict(x="A", y="B"))
    q = 0.7
    k = 2
    pAA = lambda t: 0.5 + 0.5 * math.exp(-k * q * t)
    pAB = lambda t: 0.5 - 0.5 * math.exp(-k * q * t)
    want = math.log(0.5 * (pAA(0.3) * pAB(0.5) + pAB(0.3) * pAA(0.5)))
    assert phylogeo.log_likelihood(nodes, ts, st, q) == pytest.approx(want, abs=1e-9)


def _brute_posteriors(nodes, ts, states, rate):
    """Enumerate every assignment of states to the internal nodes: exact, slow, independent of the pruning code."""
    k = len(states)
    internal = [n for n in nodes if n.children]
    leaves = {n.idx: n for n in nodes if not n.children}
    weights = {}
    post = {n.idx: [0.0] * k for n in internal}
    total = 0.0
    for combo in itertools.product(range(k), repeat=len(internal)):
        assign = {n.idx: combo[i] for i, n in enumerate(internal)}
        p = 1.0 / k                                                            # uniform root prior
        for n in nodes:
            if n.parent is None:
                continue
            d, o = phylogeo._p_matrix(k, rate, n.length)
            ps = assign[n.parent.idx]
            if n.children:
                p *= d if assign[n.idx] == ps else o
            else:
                s = ts.get(n.name)
                p *= 1.0 if s is None else (d if states.index(s) == ps else o)
        total += p
        for n in internal:
            post[n.idx][assign[n.idx]] += p
    return {i: [x / total for x in v] for i, v in post.items()}


def test_ancestral_probabilities_equal_the_brute_force_answer():
    """Every internal node, not only the root: this is what the first version got wrong."""
    nwk = "(((a:0.1,b:0.2):0.15,c:0.3):0.05,((d:0.1,e:0.1):0.4,f:0.2):0.1);"
    nodes, ts, st = _setup(nwk, dict(a="X", b="X", c="Y", d="Z", e="Z", f="Y"))
    rate = 0.9
    got = phylogeo.ancestral(nodes, ts, st, rate)["posterior"]
    want = _brute_posteriors(nodes, ts, st, rate)
    for idx, probs in want.items():
        assert got[idx] == pytest.approx(probs, abs=1e-9), idx
        assert sum(got[idx]) == pytest.approx(1.0)


def test_expected_transitions_are_probabilities_of_a_change_on_each_branch():
    nodes, ts, st = _setup("((a:0.1,b:0.1):0.1,(c:0.1,d:0.1):0.1);", dict(a="X", b="X", c="Y", d="Y"))
    rate = phylogeo.fit_rate(nodes, ts, st)[0]
    res = phylogeo.ancestral(nodes, ts, st, rate)
    for idx, J in res["branch"].items():
        assert sum(sum(r) for r in J) == pytest.approx(1.0)
    total_change = sum(res["branch"][n.idx][i][j] for n in nodes if n.parent is not None for i in range(2) for j in range(2) if i != j)
    assert 0.5 < total_change < 2.5                                              # the data need about one change


def test_the_fitted_rate_is_the_maximum_over_a_grid():
    nodes, ts, st = _setup("((a:0.2,b:0.2):0.1,(c:0.2,d:0.2):0.1);", dict(a="X", b="X", c="Y", d="Y"))
    rate, ll = phylogeo.fit_rate(nodes, ts, st)
    for r in (rate * 0.5, rate * 0.8, rate * 1.25, rate * 2):
        assert phylogeo.log_likelihood(nodes, ts, st, r) <= ll + 1e-6


# ------------------------------------------------------------------ the whole analysis and its guards
def _clustered(n=20):
    left = ",".join(f"A{i}:0.01" for i in range(n // 2))
    right = ",".join(f"B{i}:0.01" for i in range(n // 2))
    return f"(({left}):0.1,({right}):0.1);", {**{f"A{i}": "North" for i in range(n // 2)}, **{f"B{i}": "South" for i in range(n // 2)}}


def test_clustered_places_are_detected_against_the_shuffled_null():
    nwk, traits = _clustered()
    r = phylogeo.analyse(nwk, traits, min_tips=5, permutations=199, seed=3)
    s = r["summary"]
    assert r["status"] == "ok" and s["observed_changes"] == 1
    assert s["p_clustering"] <= 0.01 and s["null_mean"] > 4
    assert "closer on the tree than chance" in s["interpretation"]
    assert {t["from"] for t in r["transitions"]} <= {"North", "South"}


def test_random_labels_show_no_clustering_and_the_run_is_repeatable():
    nwk, _ = _clustered()
    import random
    rnd = random.Random(5)
    labels = ["North", "South"] * 10
    rnd.shuffle(labels)
    names = [f"A{i}" for i in range(10)] + [f"B{i}" for i in range(10)]
    traits = dict(zip(names, labels))
    a = phylogeo.analyse(nwk, traits, min_tips=5, permutations=199, seed=7)
    b = phylogeo.analyse(nwk, traits, min_tips=5, permutations=199, seed=7)
    assert a["summary"]["p_clustering"] > 0.05 and a["summary"] == b["summary"]


def test_small_places_are_pooled_and_pipeline_names_are_matched():
    nwk = "((s1|S:0.1,s2|S:0.1):0.1,(s3|S:0.1,s4|S:0.1):0.1,(s5|S:0.1,s6|S:0.1):0.1);"
    traits = dict(s1="Lagos", s2="Lagos", s3="Lagos", s4="Ondo", s5="Edo", s6="Edo")
    r = phylogeo.analyse(nwk, traits, min_tips=3, permutations=50)
    assert r["status"] == "ok"
    assert set(r["summary"]["states"].split(";")) == {"Lagos", "Other"}              # Ondo (1) and Edo (2) pooled
    assert set(r["pooled"]) == {"Ondo", "Edo"}


def test_it_refuses_clearly_when_there_is_nothing_to_reconstruct():
    nwk, traits = _clustered()
    assert "only" in phylogeo.analyse(nwk, {}, min_tips=5)["status"]
    one = {k: "North" for k in traits}
    assert "one state" in phylogeo.analyse(nwk, one)["status"]
    assert "could not be read" in phylogeo.analyse("not a tree", traits)["status"]


def test_a_large_tree_does_not_hit_the_recursion_limit():
    n = 1500
    nwk = "(" * (n - 1) + "t0:0.1" + "".join(f",t{i}:0.1):0.1" for i in range(1, n)) + ";"       # a ladder as deep as the tip count
    traits = {f"t{i}": ("X" if i % 3 else "Y") for i in range(n)}
    r = phylogeo.analyse(nwk, traits, min_tips=5, permutations=0)
    assert r["status"] == "ok"


def test_the_setup_check_reports_missing_places_before_the_run():
    from genosuv import setupcheck, wizard
    P = wizard.validate_params({"run_phylogeo": True}, None)
    out = setupcheck._Findings()
    setupcheck._places_for_phylogeo([], P, out)
    assert [f["code"] for f in out.items] == ["phylogeo_no_metadata"]
    out = setupcheck._Findings()
    setupcheck._places_for_phylogeo([{"state": ""}, {"state": "NA"}], P, out)
    assert [f["code"] for f in out.items if f["level"] == "error"] == ["phylogeo_no_trait"]
    out = setupcheck._Findings()
    setupcheck._places_for_phylogeo([{"state": "Edo"}] * 6 + [{"state": "Ondo"}] * 2, P, out)
    assert [f["code"] for f in out.items] == ["phylogeo_few_places"]
    out = setupcheck._Findings()
    setupcheck._places_for_phylogeo([{"state": "Edo"}] * 6 + [{"state": "Ondo"}] * 7, P, out)
    assert out.items == []


def test_the_command_writes_its_tables_and_a_thin_tree_is_a_result_not_a_failure(tmp_path):
    import csv
    import subprocess
    import sys
    nwk, traits = _clustered()
    (tmp_path / "S.treefile").write_text(nwk)
    with open(tmp_path / "table.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample_id", "state"])
        for k, v in traits.items():
            w.writerow([k, v])
    run = lambda *extra: subprocess.run([sys.executable, "-m", "genosuv", "phylogeo", str(tmp_path / "S.treefile"), "--table", str(tmp_path / "table.tsv"),
                                         "--outdir", str(tmp_path / "out"), "--prefix", "S", "--permutations", "100", *extra], capture_output=True, text=True)
    r = run()
    assert r.returncode == 0, r.stderr
    for f in ("S_phylogeo_status.tsv", "S_phylogeo_summary.tsv", "S_phylogeo_transitions.tsv", "S_phylogeo_nodes.tsv"):
        assert (tmp_path / "out" / f).is_file(), f
    assert "ok" in (tmp_path / "out" / "S_phylogeo_status.tsv").read_text()
    r = run("--trait", "no_such_column")                                    # nothing to analyse: reported, exit 0, no result tables
    assert r.returncode == 0 and "phylogeo:" in r.stdout
