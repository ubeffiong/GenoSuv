"""Small simulator for the phylodynamic tests: a serially sampled coalescent tree with sequences evolved along it.

Not a model of Lassa: it only needs to give BEAST / TransPhylo / outbreaker2 data with a real clock so that the modules can be run
and their outputs read. Used by tests/test_beast.py, tests/test_transmission.py and by hand (`python tests/phylodyn_sim.py OUTDIR`).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np


def simulate(n=24, length=1200, rate=4e-3, span=6.0, ne=3.0, seed=5, kappa=3.0, seg="S", latest=2024.9, trait=None):
    """-> dict(aln={'<id>|S': seq}, dates={'<id>': 'YYYY-MM-DD'}, newick, tips=[(id, decimal_date)], rate).

    trait (optional, for the discrete-trait tests): {"states": [...], "rates": {(from, to): per-year rate}, "root": state}. A place is evolved
    down the same tree as a continuous-time Markov chain; the result adds `places` {id: state}, `true_jumps` {(from, to): count of jumps on
    the branches}, `nodes`/`time` (tree structure, calendar time of every node) and `node_state`."""
    rng = np.random.default_rng(seed)
    ids = [f"X{i + 1:03d}" for i in range(n)]
    tip_t = {i: latest - float(rng.uniform(0, span)) for i in ids}                 # calendar time of each tip
    # coalescent backwards in time with heterochronous tips
    nodes = {}                                                                    # name -> (time, children)
    active, pending = [], sorted(ids, key=lambda i: -tip_t[i])
    t = max(tip_t.values())
    k = 0
    while pending or len(active) > 1:
        nxt_tip = tip_t[pending[0]] if pending else -1e9
        if len(active) >= 2:
            dt = rng.exponential(2 * ne / (len(active) * (len(active) - 1)))
            if t - dt > nxt_tip:
                t -= dt
                a, b = rng.choice(len(active), 2, replace=False)
                x, y = active[a], active[b]
                k += 1
                nm = f"N{k}"
                nodes[nm] = (t, [x, y])
                active = [z for z in active if z not in (x, y)] + [nm]
                continue
        t = nxt_tip
        active.append(pending.pop(0))
    root = active[0]
    time = {i: tip_t[i] for i in ids}
    time.update({nm: v[0] for nm, v in nodes.items()})

    def newick(nm):
        if nm in nodes:
            ch = nodes[nm][1]
            return "(" + ",".join(f"{newick(c)}:{time[c] - time[nm]:.6f}" for c in ch) + ")"
        return nm
    nwk = newick(root) + ";"
    places, true_jumps, node_state = {}, {}, {}
    if trait:
        Q, states = trait["rates"], trait["states"]
        node_state[root] = trait["root"]
        queue = [root]
        for nm in queue:
            if nm not in nodes:
                continue
            for c in nodes[nm][1]:
                bl, cur, tt = time[c] - time[nm], node_state[nm], 0.0
                while True:
                    out = [(b, Q.get((cur, b), 0.0)) for b in states if b != cur]
                    tot = sum(r for _, r in out)
                    if tot <= 0:
                        break
                    tt += float(rng.exponential(1 / tot))
                    if tt > bl:
                        break
                    nxt = out[int(rng.choice(len(out), p=[r / tot for _, r in out]))][0]
                    true_jumps[(cur, nxt)] = true_jumps.get((cur, nxt), 0) + 1
                    cur = nxt
                node_state[c] = cur
                queue.append(c)
        places = {i: node_state[i] for i in ids}
    # sequences evolve down the tree (HKY, no gamma)
    pi = np.array([0.3, 0.2, 0.2, 0.3])
    L = length
    base = rng.choice(4, size=L, p=pi)
    seqs = {root: base}
    order = [root]
    for nm in order:
        if nm in nodes:
            for c in nodes[nm][1]:
                bl = time[c] - time[nm]
                s = seqs[nm].copy()
                nmut = rng.poisson(bl * rate * L)
                pos = rng.integers(0, L, nmut)
                for p in pos:
                    cur = s[p]
                    if rng.random() < kappa / (kappa + 2):                        # transition
                        s[p] = {0: 2, 2: 0, 1: 3, 3: 1}[cur]
                    else:
                        s[p] = rng.choice([x for x in range(4) if x != cur and x != {0: 2, 2: 0, 1: 3, 3: 1}[cur]])
                seqs[c] = s
                order.append(c)
    aln = {f"{i}|{seg}": "".join("ACGT"[x] for x in seqs[i]) for i in ids}
    dates = {}
    for i in ids:
        y = int(tip_t[i])
        import datetime as dt
        d = dt.date(y, 1, 1) + dt.timedelta(days=int((tip_t[i] - y) * 365.25))
        dates[i] = d.isoformat()
    return {"aln": aln, "dates": dates, "newick": nwk, "tips": [(i, tip_t[i]) for i in ids], "root_time": time[root], "rate": rate, "latest": max(tip_t.values()),
            "places": places, "true_jumps": true_jumps, "nodes": nodes, "time": time, "node_state": node_state, "root": root}


def true_mrca_time(sim: dict, tip_ids) -> float:
    """Calendar time of the most recent common ancestor of the given tips in the simulated tree."""
    nodes, time = sim["nodes"], sim["time"]
    want = set(tip_ids)

    def leaves(nm):
        return {nm} if nm not in nodes else set().union(*(leaves(c) for c in nodes[nm][1]))
    best, stack = sim["root"], [sim["root"]]
    while stack:
        nm = stack.pop()
        if want <= leaves(nm):
            best = nm
            stack += list(nodes[nm][1]) if nm in nodes else []
    return time[best]


def write(out, **kw):
    from genosuv.seqio import write_fasta
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    d = simulate(**kw)
    write_fasta(d["aln"], out / "S.aln.fasta")
    (out / "sim_tree.nwk").write_text(d["newick"], encoding="utf-8")
    with open(out / "sample_table.tsv", "w", encoding="utf-8") as fh:
        fh.write("sample_id\tcollection_date\n")
        for i, dd in d["dates"].items():
            fh.write(f"{i}\t{dd}\n")
    return d


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    write(sys.argv[1] if len(sys.argv) > 1 else "sim_out")


def evolve_newick(nwk: str, length=8000, rate=0.04, seed=3, kappa=3.0):
    """Evolve sequences down a Newick tree (branch lengths in years) -> {tip label: sequence}. Rates are arbitrary: they only need to
    give an outbreak a few dozen mutations so that outbreaker2 has something to separate cases with."""
    import re
    rng = np.random.default_rng(seed)
    pos = 0
    s = nwk.strip()
    tips = {}

    def evolve(seq, bl):
        seq = seq.copy()
        for p in rng.integers(0, len(seq), rng.poisson(bl * rate * len(seq))):
            cur = seq[p]
            tr = {0: 2, 2: 0, 1: 3, 3: 1}[cur]
            seq[p] = tr if rng.random() < kappa / (kappa + 2) else rng.choice([x for x in range(4) if x not in (cur, tr)])
        return seq

    def parse(seq):
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = []
            while True:
                kids.append(parse(seq))
                if s[pos] == ",":
                    pos += 1
                    continue
                break
            pos += 1
            m = re.match(r"[^:,();]*", s[pos:])
            pos += m.end()
            # branch length of this internal node, then recurse into its children with the evolved sequence
            return ("n", kids, branch_len())
        m = re.match(r"[^:,();]+", s[pos:])
        name = m.group(0)
        pos += m.end()
        return ("t", name, branch_len())

    def branch_len():
        nonlocal pos
        m = re.match(r":([0-9.eE+-]+)", s[pos:])
        if m:
            pos += m.end()
            return float(m.group(1))
        return 0.0

    tree = parse(None)
    root = rng.choice(4, size=length, p=[0.3, 0.2, 0.2, 0.3])

    def walk(node, seq):
        if node[0] == "t":
            tips[node[1]] = evolve(seq, node[2])
        else:
            mine = evolve(seq, node[2])
            for k in node[1]:
                walk(k, mine)
    walk(tree, root)
    return {k: "".join("ACGT"[x] for x in v) for k, v in tips.items()}
