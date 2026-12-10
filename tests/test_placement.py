"""Incremental parsimony placement (genosuv/placement.py): exact cases on hand-built trees, an independent Sankoff oracle,
a held-out-tip round trip, a simulated benchmark and a runtime check."""
import json
import time

import numpy as np
import pytest

from genosuv import phylo, placement
from genosuv.placement import place

BASE = "ACGTACGTACGTACGTACGT"
TREE6 = "(((A:0.1,B:0.1):0.05,(C:0.1,D:0.1):0.05):0.02,(E:0.1,F:0.1):0.07);"


def mut(seq, changes):
    s = list(seq)
    for site, b in changes.items():
        s[site - 1] = b
    return "".join(s)


def aln6():
    ab, cd, ef = {1: "T"}, {2: "G"}, {3: "A"}
    return {
        "A": mut(BASE, {**ab, 5: "G"}), "B": mut(BASE, {**ab, 6: "T"}),
        "C": mut(BASE, {**cd, 7: "A"}), "D": mut(BASE, {**cd, 8: "G"}),
        "E": mut(BASE, {**ef, 9: "T"}), "F": mut(BASE, {**ef, 10: "G"}),
    }


def tips_under(nodes):
    """parse index -> frozenset of tip names below it."""
    out = {}
    for n in reversed(nodes):
        out[n.idx] = frozenset([n.name]) if not n.children else frozenset().union(*[out[c.idx] for c in n.children])
    return out


def node_with_tips(tree, names):
    _, nodes = phylo.parse_newick(tree)
    t = tips_under(nodes)
    return [f"node{i}" if nodes[i].children else nodes[i].name for i, s in t.items() if s == frozenset(names)][0]


def row_of(res, name):
    return [r for r in res.rows if r["sequence"] == name][0]


# ------------------------------------------------------------------ hand-built 6-tip tree
def test_exact_placement_on_a_tip_edge():
    a = aln6()
    res = place(TREE6, a, {"X1": mut(a["B"], {4: "C"})})
    r = row_of(res, "X1")
    assert (r["status"], r["attach_kind"], r["attach_node"]) == ("placed", "edge", "B")
    assert r["pendant_subs"] == 1 and r["mutations"] == "4:T>C"
    assert r["n_equal_placements"] == 1 and r["confidence"] in ("high", "medium")
    assert float(r["pendant_length"]) == pytest.approx(1 / 20, rel=1e-3)
    # the extended tree has the new tip beside B under a split of B's edge; B's 0.1 is cut at the midpoint
    root, nodes = phylo.parse_newick(res.newick)
    x = [n for n in nodes if n.name == "X1"][0]
    b = [n for n in nodes if n.name == "B"][0]
    assert x.parent is b.parent and x.length == pytest.approx(0.05) and b.length == pytest.approx(0.05)
    assert x.parent.length == pytest.approx(0.05)


def test_tie_between_an_edge_and_its_two_tips():
    a = aln6()
    x = mut(a["A"], {5: "A", 4: "C"})          # the ancestor of A and B, plus one change of its own
    res = place(TREE6, a, {"X2": x})
    r = row_of(res, "X2")
    want = {"A", "B", node_with_tips(TREE6, {"A", "B"})}
    assert r["n_equal_placements"] == 3 and r["confidence"] == "low"
    assert set(r["alternatives"].split(";")) == want
    assert r["pendant_subs"] == 1 and r["mutations"] == "4:T>C"
    assert r["attach_node"] in want


def test_binary_root_edges_are_counted_once():
    tree = "((A:1,B:1):1,(C:1,D:1):1);"
    a = {"A": "AAAA", "B": "AAAA", "C": "CCCC", "D": "CCCC"}
    res = place(tree, a, {"X": "GGGG"})        # a state seen nowhere: 4 changes wherever it goes
    r = row_of(res, "X")
    assert r["pendant_subs"] == 4 and r["n_equal_placements"] == 5      # the 5 edges of an unrooted 4-tip tree, not 6


def test_identical_sequence_is_a_zero_length_sibling():
    a = aln6()
    res = place(TREE6, a, {"X3": a["C"]})
    r = row_of(res, "X3")
    assert "identical" in r["flags"] and r["identical_to"] == "C" and r["pendant_subs"] == 0 and r["mutations"] == ""
    root, nodes = phylo.parse_newick(res.newick)
    x = [n for n in nodes if n.name == "X3"][0]
    c = [n for n in nodes if n.name == "C"][0]
    assert x.parent is c.parent and x.length == 0 and c.length == 0
    assert x.parent.length == pytest.approx(0.1)
    assert res.summary["counts"]["identical"] == 1


def test_ambiguity_is_never_a_mismatch():
    a = aln6()
    x = list(a["A"])
    x[0], x[2], x[6], x[11] = "N", "R", "-", "Y"       # R = A/G ok at G? site 3 of A is G; Y = C/T at site 12 (T): compatible
    x = "".join(x)
    res = place(TREE6, a, {"X4": x})
    r = row_of(res, "X4")
    assert r["pendant_subs"] == 0 and r["mutations"] == "" and "identical" not in r["flags"]
    assert r["attach_node"] in ("A", node_with_tips(TREE6, {"A", "B"}), "B")
    assert r["n_ambiguous_sites"] == 4
    # lower case and U are read like upper case DNA
    assert place(TREE6, a, {"X5": a["A"].lower()}).rows[0]["pendant_subs"] == 0


def test_too_many_ambiguous_sites_is_flagged_and_not_placed():
    a = aln6()
    x = "N" * 8 + a["A"][8:]                           # 40% unknown
    res = place(TREE6, a, {"Xn": x, "Xok": a["B"]}, max_ambiguous=0.2)
    r = row_of(res, "Xn")
    assert r["status"] == "not_placed" and r["flags"] == "insufficient"
    assert "Xn" not in res.newick and "Xok" in res.newick
    assert res.summary["counts"]["insufficient"] == 1 and res.summary["counts"]["placed"] == 1
    assert place(TREE6, a, {"Xn": x}, max_ambiguous=0.5).rows[0]["status"] == "placed"


def test_polytomy_attach_and_ties():
    tree = "(A:1,B:1,C:1,D:1);"
    base = "ACGTACGTAC"
    a = {"A": mut(base, {1: "T"}), "B": mut(base, {2: "T"}), "C": mut(base, {3: "T"}), "D": mut(base, {4: "A"})}
    res = place(tree, a, {"X": base})
    r = row_of(res, "X")
    assert r["attach_kind"] == "polytomy" and r["pendant_subs"] == 0
    assert r["n_equal_placements"] == 6          # the polytomy, its 4 edges (each tip's own change is not shared) and the root edge
    root, nodes = phylo.parse_newick(res.newick)
    assert len(root.children) == 5 and {c.name for c in root.children} == {"A", "B", "C", "D", "X"}


def test_order_is_recorded_and_later_sequences_can_sit_under_earlier_ones():
    a = aln6()
    y1 = mut(a["A"], {4: "C"})
    y2 = mut(y1, {12: "G"})                           # y1 plus one change
    res = place(TREE6, a, {"y2": y2, "y1": y1}, order="name")
    assert res.summary["order_used"] == ["y1", "y2"]
    r2 = row_of(res, "y2")
    assert r2["attach_node"] == "y1" and "under_new_sequence" in r2["flags"] and r2["pendant_subs"] == 1
    assert [r["order"] for r in res.rows] == [1, 2]
    res2 = place(TREE6, a, {"y2": y2, "y1": y1}, order="input")
    assert res2.summary["order_used"] == ["y2", "y1"]
    res3 = place(TREE6, a, {"b": "N" * 3 + a["A"][3:], "a": a["A"]}, order="informative")
    assert res3.summary["order_used"] == ["a", "b"]


def test_input_errors():
    a = aln6()
    with pytest.raises(ValueError):
        place(TREE6, a, {"X": "ACGT"})                       # wrong length
    with pytest.raises(ValueError):
        place(TREE6, {k: v for k, v in a.items() if k != "F"}, {})
    with pytest.raises(ValueError):
        place(TREE6, a, {}, order="random")
    res = place(TREE6, a, {"A": a["A"]})
    assert res.rows[0]["flags"] == "name_in_tree" and res.summary["counts"]["placed"] == 0


def test_advisory_and_summary(tmp_path):
    a = aln6()
    res = place(TREE6, a, {"X1": a["A"], "X2": a["B"]}, rebuild_pct=20)       # 2 of 8 tips = 25 %
    adv = res.summary["advisory"]
    assert adv["rebuild_advised"] and adv["placed_incrementally_pct"] == 25.0
    assert "not a validated cutoff" in res.summary["settings"]["rebuild_pct_is"] and "UShER" in res.summary["method"]
    assert not place(TREE6, a, {"X1": a["A"]}, rebuild_pct=20).summary["advisory"]["rebuild_advised"]
    assert place(TREE6, a, {"X1": a["A"]}, rebuild_pct=20, already_placed=2).summary["advisory"]["rebuild_advised"]
    paths = placement.write_outputs(res, tmp_path)
    head = open(paths["table"]).read().splitlines()[0].split("\t")
    assert head[:3] == ["order", "sequence", "status"]
    assert json.load(open(paths["summary"]))["counts"]["placed"] == 2
    assert open(paths["tree"]).read().strip().endswith(";")


# ------------------------------------------------------------------ independent oracle (Sankoff on the explicit tree)
def sankoff(children, root, leafsets, L):
    total = 0
    for s in range(L):
        def cost(n):
            ch = children.get(n)
            if not ch:
                return [0 if "ACGT"[k] in leafsets[n][s] else 10**6 for k in range(4)]
            cs = [cost(c) for c in ch]
            return [sum(min(c[j] + (j != k) for j in range(4)) for c in cs) for k in range(4)]
        total += min(cost(root))
    return total


def sets_of(seq):
    code = {"R": "AG", "Y": "CT", "N": "ACGT", "-": "ACGT"}
    return [set(code.get(c, c)) for c in seq]


def oracle(tree, aln, x):
    """Minimum increase in parsimony over every attachment point, and how many attachments reach it."""
    root, nodes = phylo.parse_newick(tree)
    L = len(x)
    children = {n.idx: [c.idx for c in n.children] for n in nodes}
    leaf = {n.idx: sets_of(aln[n.name]) for n in nodes if not n.children}
    leaf[-1] = sets_of(x)
    base = sankoff(children, 0, leaf, L)
    deltas = []
    parent = {c.idx: n.idx for n in nodes for c in n.children}
    rc = children[0]
    for v in [n.idx for n in nodes if n.idx != 0]:
        if len(rc) == 2 and v == rc[1]:
            continue
        ch = {k: list(c) for k, c in children.items()}
        p = parent[v]
        ch[p][ch[p].index(v)] = -2
        ch[-2] = [v, -1]
        deltas.append(sankoff(ch, 0, leaf, L) - base)
    for u in [n.idx for n in nodes if len(n.children) >= 3]:
        ch = {k: list(c) for k, c in children.items()}
        ch[u].append(-1)
        deltas.append(sankoff(ch, 0, leaf, L) - base)
    if len(rc) != 2:
        ch = {k: list(c) for k, c in children.items()}
        ch[-2] = [0, -1]
        deltas.append(sankoff(ch, -2, leaf, L) - base)
    m = min(deltas)
    return m, deltas.count(m)


def random_tree(rng, n, L, theta=0.6, polytomy=0.0):
    """Yule-like tree with mutations on branches. Returns (children, lengths, seqs-by-tip-id, root)."""
    children, length, state = {0: []}, {0: 0.0}, {0: rng.integers(0, 4, L)}
    leaves = [0]
    nxt = 1
    while len(leaves) < n:
        v = leaves.pop(int(rng.integers(len(leaves))))
        for _ in range(2):
            children.setdefault(v, []).append(nxt)
            children[nxt] = []
            m = rng.poisson(theta * rng.exponential(1.0) * L / 10 + 0.0)
            s = state[v].copy()
            for site in rng.integers(0, L, m):
                s[site] = (s[site] + rng.integers(1, 4)) % 4
            state[nxt], length[nxt] = s, m / L
            leaves.append(nxt)
            nxt += 1
    return children, length, state


def to_newick(children, length, names, root=0):
    def rec(n):
        if not children[n]:
            return f"{names[n]}:{length.get(n, 0):.6f}"
        return "(" + ",".join(rec(c) for c in children[n]) + f"):{length.get(n, 0):.6f}"
    return rec(root)[: rec(root).rindex(":")] + ";"


def decode(arr):
    return "".join("ACGT"[i] for i in arr)


def sim(n, L, seed):
    rng = np.random.default_rng(seed)
    children, length, state = random_tree(rng, n, L)
    tips = [k for k, c in children.items() if not c]
    names = {k: f"t{k}" for k in tips}
    return children, length, state, tips, names


def test_matches_sankoff_oracle_on_random_trees_with_ambiguity():
    rng = np.random.default_rng(5)
    for rep in range(12):
        L = 24
        children, length, state, tips, names = sim(int(rng.integers(5, 9)), L, 100 + rep)
        aln = {names[t]: decode(state[t]) for t in tips}
        newick = to_newick(children, length, {**names, **{k: "" for k in children if k not in names}})
        # a new sequence: a copy of a random tip with a few changes and a couple of ambiguity codes
        src = decode(state[tips[int(rng.integers(len(tips)))]])
        x = list(src)
        for site in rng.integers(0, L, 3):
            x[site] = "ACGT"[int(rng.integers(4))]
        x[int(rng.integers(L))], x[int(rng.integers(L))] = "N", "R"
        x = "".join(x)
        res = place(newick, aln, {"X": x}, max_ambiguous=1.0)
        r = row_of(res, "X")
        want, n_equal = oracle(newick, aln, x)
        if "identical" in r["flags"]:
            continue
        assert r["pendant_subs"] == want, (rep, r)
        assert r["n_equal_placements"] == n_equal, (rep, r)


def test_oracle_with_a_polytomy_and_a_non_binary_root():
    tree = "((A:1,B:1,C:1):1,D:1,(E:1,F:1):1);"
    rng = np.random.default_rng(9)
    for rep in range(10):
        aln = {k: "".join(rng.choice(list("ACGT"), 16)) for k in "ABCDEF"}
        x = "".join(rng.choice(list("ACGT"), 16))
        r = row_of(place(tree, aln, {"X": x}, max_ambiguous=1.0), "X")
        want, n_equal = oracle(tree, aln, x)
        assert (r["pendant_subs"], r["n_equal_placements"]) == (want, n_equal)


# ------------------------------------------------------------------ held-out tips, benchmark, runtime
def prune(children, parent_of, tip):
    """Remove a tip and collapse its parent. Returns (new children, the node that took the parent's place = true sibling)."""
    ch = {k: list(c) for k, c in children.items()}
    p = parent_of[tip]
    ch[p].remove(tip)
    del ch[tip]
    sib = ch[p][0]
    gp = parent_of.get(p)
    if gp is None:                      # the parent was the root
        raise ValueError
    ch[gp][ch[gp].index(p)] = sib
    del ch[p]
    return ch, sib


def heldout_run(n, L, seed, k):
    children, length, state, tips, names = sim(n, L, seed)
    parent_of = {c: p for p, cs in children.items() for c in cs}
    rng = np.random.default_rng(seed)
    hits = chosen = tied_hit = 0
    trials = 0
    for t in rng.choice(tips, size=k, replace=False):
        t = int(t)
        if parent_of[t] == 0:
            continue
        ch, sib = prune(children, parent_of, t)
        keep = [x for x in tips if x != t]
        nm = {x: names[x] for x in keep}
        ln = dict(length)
        p = parent_of[t]
        ln[sib] = length[sib] + length[p]
        newick = to_newick(ch, ln, {**nm, **{x: "" for x in ch if x not in nm}})
        aln = {nm[x]: decode(state[x]) for x in keep}
        res = place(newick, aln, {names[t]: decode(state[t])}, max_ambiguous=1.0)
        r = row_of(res, names[t])
        _, nodes = phylo.parse_newick(newick)
        under = tips_under(nodes)
        sib_tips = frozenset(nm[x] for x in leaves_of(ch, sib))
        ids = {(f"node{i}" if nodes[i].children else nodes[i].name) for i, s in under.items() if s == sib_tips}
        trials += 1
        chosen += r["attach_node"] in ids
        tied_hit += bool(ids & set(r["alternatives"].split(";")))
        hits += r["n_equal_placements"] == 1 and r["attach_node"] in ids
    return trials, chosen, tied_hit, hits


def leaves_of(ch, n):
    return [n] if not ch[n] else [x for c in ch[n] for x in leaves_of(ch, c)]


def test_round_trip_clean_data_lands_on_its_sibling_edge():
    # long branches (many changes) make the held-out tip's position unambiguous; every held-out tip must come back to its sibling edge
    trials, chosen, tied_hit, _ = heldout_run(30, 400, seed=3, k=12)
    assert trials >= 8
    assert tied_hit == trials                     # the true edge is always among the equally parsimonious ones
    assert chosen / trials >= 0.7


def test_simulated_benchmark_true_sibling_edge_rate():
    tot = ch = th = un = 0
    for seed in range(4):
        t, c, h, u = heldout_run(40, 300, seed=20 + seed, k=15)
        tot, ch, th, un = tot + t, ch + c, th + h, un + u
    rate, rate_any = ch / tot, th / tot
    print(f"held-out tips {tot}: chosen on the true sibling edge {rate:.2f}, true edge among the tied {rate_any:.2f}")
    # loose lower bounds only; the observed rates are higher but depend on the simulation
    assert rate_any >= 0.6 and rate >= 0.4


def test_runtime_200_sequences_on_a_500_tip_tree():
    L = 1000
    children, length, state, tips, names = sim(500, L, 7)
    newick = to_newick(children, length, {**names, **{k: "" for k in children if k not in names}})
    aln = {names[t]: decode(state[t]) for t in tips}
    rng = np.random.default_rng(1)
    new = {}
    for i in range(200):
        s = list(decode(state[tips[int(rng.integers(len(tips)))]]))
        for site in rng.integers(0, L, 4):
            s[site] = "ACGT"[int(rng.integers(4))]
        new[f"new{i}"] = "".join(s)
    t0 = time.time()
    res = place(newick, aln, new)
    dt = time.time() - t0
    assert res.summary["counts"]["placed"] == 200 and dt < 60
    print(f"200 sequences on a 500-tip tree, {L} sites: {dt:.1f} s")
    root, nodes = phylo.parse_newick(res.newick)
    assert sum(1 for n in nodes if not n.children) == 700


# ------------------------------------------------------------------ dashboard panel
def _lineage_panel(results):
    from genosuv.dashboard import common as C
    from genosuv.dashboard import lineage as LN
    pack = LN.build(C.Results(results, None))
    return pack["panels"]["placement"]


def test_panel_is_not_assessed_without_the_step(tmp_path):
    p = _lineage_panel(tmp_path)
    assert p["status"] == "not_assessed" and "run_place" in p["need"]


def test_panel_counts_only_and_pools_small_groups(tmp_path):
    a = aln6()
    new = {f"n{i}": mut(a["A"], {4: "C"}) for i in range(12)}
    new.update({"odd1": mut(a["B"], {11: "A", 12: "A", 13: "A"}), "amb": "N" * 20})
    res = place(TREE6, a, new)
    placement.write_outputs(res, tmp_path / "22_placement")
    p = _lineage_panel(tmp_path)
    assert p["status"] == "ok"
    text = json.dumps(p)
    assert "odd1" not in text and "n3" not in text and "amb" not in text           # no sequence names
    for row in p["table"]["rows"]:
        assert not (isinstance(row[2], int) and 0 < row[2] < 5), row               # default k is 5: nothing small shown
    assert any(r[1] == "Other (pooled)" for r in p["table"]["rows"])
