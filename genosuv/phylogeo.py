"""Discrete-trait phylogeography: how a place (or any category) is spread over a tree, and between which places it moves.

Adapted from the Fitch / Mk code in the author's earlier REACH platform (`phylogeography.py`), rewritten for what a
surveillance run needs:

* **Nothing is reported without a null.** A parsimony score means little alone: with five places and a hundred tips
  some number of changes is expected by chance. The score is compared with the same score on tip labels shuffled
  at random (a permutation test), so "places cluster on the tree" is a measured statement, not an impression.
* **Equal-rates Mk model with proper ancestral probabilities.** The old code took the most likely state of each
  internal node from the subtree below it only; that is correct at the root and wrong everywhere else. Here a second
  (outside) pass gives each node's probability given ALL the tips.
* **Transitions as expected counts.** Per branch, the probability that its two ends are in different places, summed
  over branches for each from-to pair. Counting branches where the best guesses differ would credit a transition
  to every uncertain node.
* **Small groups are pooled.** A place with fewer tips than `min_tips` becomes "Other": a statistic from two samples
  is noise, and a place with very few cases could identify them (the same reasoning as the k-anonymity setting).

What this does NOT show: how or why a lineage moved, who infected whom, or the direction of spread with any
reliability. The reconstruction describes the SAMPLE. Where most sequences come from, and which places sequence at
all, sets the answer more than biology does (sampling bias), and a state that is over-sampled is favoured as the
root. Treat the output as a map of where sequences link, not as a route.

Standard library plus NumPy. The rate is fitted by a bounded 1-D search, so SciPy is not needed.
"""
from __future__ import annotations

import math
import random

from .phylo import parse_newick

POOLED = "Other"
CAVEATS = [
    "The reconstruction describes the sampled sequences, not the epidemic: places that sequence more are over-represented, "
    "and an over-sampled place is favoured as the root.",
    "Transitions are expected counts of a place change along a branch; they show where lineages link, not the direction, "
    "timing or route of spread, and not who infected whom.",
    "Branch lengths are in substitutions per site, so the rate is per unit of divergence, not per year. Use a dated tree "
    "for rates per year.",
    "Places with few sequences are pooled as 'Other'; a small group cannot be analysed or reported separately.",
]


# ------------------------------------------------------------------ preparing the traits
def tip_label(name: str) -> str:
    """Tree tips are named `<sample>|<segment>` in the pipeline; the sample id is what the table is keyed on."""
    return (name or "").split("|")[0]


def assign_states(tip_names: list, traits: dict, min_tips: int = 5):
    """{tip name: state or None}, the list of states in use, and which places were pooled.

    A tip with no value is unknown (it adds no information, it is not a state of its own)."""
    raw = {}
    for n in tip_names:
        v = traits.get(tip_label(n))
        v = str(v).strip() if v is not None else ""
        raw[n] = v if v and v.lower() not in ("na", "n/a", "unknown", "none", "null") else None
    counts: dict = {}
    for v in raw.values():
        if v:
            counts[v] = counts.get(v, 0) + 1
    pooled = sorted(k for k, c in counts.items() if c < min_tips)
    out = {n: (POOLED if v in pooled else v) if v else None for n, v in raw.items()}
    states = sorted({v for v in out.values() if v})
    return out, states, pooled


# ------------------------------------------------------------------ tree helpers
def _postorder(nodes: list) -> list:
    """Children before parents. The parser creates a parent before its children, so reversing creation order works."""
    return list(reversed(nodes))


# ------------------------------------------------------------------ parsimony (Sankoff, unit cost: correct for polytomies)
def sankoff_cost(nodes: list, tip_state: dict, states: list) -> int:
    """Smallest number of state changes the tips need on this tree."""
    k = len(states)
    index = {s: i for i, s in enumerate(states)}
    INF = 10 ** 9
    cost = {}
    for n in _postorder(nodes):
        if not n.children:
            s = tip_state.get(n.name)
            cost[n.idx] = [0 if s is None else (0 if index[s] == j else INF) for j in range(k)]
            continue
        row = [0] * k
        for c in n.children:
            cc = cost[c.idx]
            m = min(cc)
            for j in range(k):
                row[j] += min(cc[j], m + 1)
        cost[n.idx] = row
    return min(cost[nodes[0].idx])


def association_test(nodes: list, tip_state: dict, states: list, permutations: int = 1000, seed: int = 1) -> dict:
    """Do tips of the same place sit closer on the tree than chance? One-sided permutation test on the parsimony score."""
    leaves = [n.name for n in nodes if not n.children]
    known = [n for n in leaves if tip_state.get(n)]
    observed = sankoff_cost(nodes, tip_state, states)
    if len(known) < 4 or len(states) < 2 or permutations < 1:
        return {"observed_changes": observed, "null_mean": "", "null_5th_percentile": "", "p_clustering": "", "permutations": 0}
    rng = random.Random(seed)
    values = [tip_state[n] for n in known]
    null = []
    for _ in range(permutations):
        rng.shuffle(values)
        shuffled = dict(tip_state)
        for n, v in zip(known, values):
            shuffled[n] = v
        null.append(sankoff_cost(nodes, shuffled, states))
    null.sort()
    p = (sum(1 for x in null if x <= observed) + 1) / (permutations + 1)
    return {"observed_changes": observed, "null_mean": round(sum(null) / len(null), 2),
            "null_5th_percentile": null[max(0, int(0.05 * len(null)) - 1)], "p_clustering": round(p, 4), "permutations": permutations}


# ------------------------------------------------------------------ Mk (equal rates) maximum likelihood
def _p_matrix(k: int, rate: float, t: float):
    """Transition probabilities of the equal-rates model: rate q to each other state, branch length t."""
    e = math.exp(-k * rate * max(t, 0.0))
    diag = 1.0 / k + (k - 1.0) / k * e
    off = 1.0 / k - 1.0 / k * e
    return diag, off


def _apply(k: int, diag: float, off: float, vec: list) -> list:
    s = sum(vec)
    return [off * s + (diag - off) * v for v in vec]


def _down(nodes: list, tip_state: dict, states: list, rate: float):
    """Likelihood of the data below each node, given that node's state (scaled per node to avoid underflow)."""
    k = len(states)
    index = {s: i for i, s in enumerate(states)}
    down, msg, log_scale = {}, {}, 0.0
    for n in _postorder(nodes):
        if not n.children:
            s = tip_state.get(n.name)
            v = [1.0] * k if s is None else [1.0 if index[s] == j else 0.0 for j in range(k)]
        else:
            v = [1.0] * k
            for c in n.children:
                v = [a * b for a, b in zip(v, msg[c.idx])]
            tot = max(v)
            if tot <= 0.0:
                tot = 1e-300
            v = [a / tot for a in v]
            log_scale += math.log(tot)
        down[n.idx] = v
        d, o = _p_matrix(k, rate, n.length)
        msg[n.idx] = _apply(k, d, o, v)                     # what this node tells its parent
    return down, msg, log_scale


def log_likelihood(nodes: list, tip_state: dict, states: list, rate: float) -> float:
    k = len(states)
    down, _, ls = _down(nodes, tip_state, states, rate)
    return ls + math.log(max(sum(down[nodes[0].idx]) / k, 1e-300))


def fit_rate(nodes: list, tip_state: dict, states: list) -> tuple:
    """Maximum-likelihood rate by golden-section search on log(rate); returns (rate, log likelihood)."""
    lo, hi = math.log(1e-4), math.log(1e3)
    g = (math.sqrt(5.0) - 1.0) / 2.0

    def f(x):
        return -log_likelihood(nodes, tip_state, states, math.exp(x))

    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(60):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
    x = (a + b) / 2.0
    return math.exp(x), -f(x)


def ancestral(nodes: list, tip_state: dict, states: list, rate: float) -> dict:
    """Posterior state probabilities for every node and expected transitions per branch, given ALL tips.

    Returns {'posterior': {idx: [p...]}, 'branch': {idx: joint matrix of (parent state, child state)}}."""
    k = len(states)
    down, msg, _ = _down(nodes, tip_state, states, rate)
    out = {nodes[0].idx: [1.0 / k] * k}                      # evidence from outside the root: a uniform prior
    posterior, branch = {}, {}
    root_post = [a * b for a, b in zip(down[nodes[0].idx], out[nodes[0].idx])]
    z = sum(root_post) or 1e-300
    posterior[nodes[0].idx] = [x / z for x in root_post]
    for n in nodes:                                          # parents before children
        if not n.children:
            continue
        for c in n.children:
            excl = list(out[n.idx])                          # everything outside c, as seen from its parent
            for s in n.children:
                if s is not c:
                    excl = [a * b for a, b in zip(excl, msg[s.idx])]
            tot = max(excl) or 1e-300
            excl = [a / tot for a in excl]
            d, o = _p_matrix(k, rate, c.length)
            out[c.idx] = _apply(k, d, o, excl)
            post = [a * b for a, b in zip(down[c.idx], out[c.idx])]
            zc = sum(post) or 1e-300
            posterior[c.idx] = [x / zc for x in post]
            # joint over (parent state i, child state j) on this branch
            J = [[excl[i] * (d if i == j else o) * down[c.idx][j] for j in range(k)] for i in range(k)]
            zj = sum(sum(r) for r in J) or 1e-300
            branch[c.idx] = [[x / zj for x in r] for r in J]
    return {"posterior": posterior, "branch": branch}


# ------------------------------------------------------------------ the whole analysis
def analyse(newick: str, traits: dict, min_tips: int = 5, permutations: int = 1000, seed: int = 1,
            min_posterior: float = 0.8) -> dict:
    """Run the full analysis on one tree. `traits` maps sample id -> place (or other category).

    Returns {'status', 'summary', 'transitions', 'nodes', 'caveats', 'pooled'}; 'status' explains any refusal."""
    try:
        root, nodes = parse_newick(newick)
    except ValueError as e:
        return {"status": f"the tree could not be read: {e}"}
    tips = [n for n in nodes if not n.children]
    tip_state, states, pooled = assign_states([n.name for n in tips], traits, min_tips)
    known = sum(1 for v in tip_state.values() if v)
    if known < 4:
        return {"status": f"only {known} tip(s) have a value for this trait: at least 4 are needed", "pooled": pooled}
    if len(states) < 2:
        return {"status": "all tips share one state (or every group was pooled): there is nothing to reconstruct", "pooled": pooled}
    rate, ll = fit_rate(nodes, tip_state, states)
    res = ancestral(nodes, tip_state, states, rate)
    assoc = association_test(nodes, tip_state, states, permutations, seed)
    k = len(states)
    post = res["posterior"]

    def top(idx):
        p = post[idx]
        j = max(range(k), key=p.__getitem__)
        return states[j], p[j]

    expected = [[0.0] * k for _ in range(k)]
    supported = [[0] * k for _ in range(k)]
    for n in nodes:
        if n.parent is None:
            continue
        J = res["branch"][n.idx]
        for i in range(k):
            for j in range(k):
                if i != j:
                    expected[i][j] += J[i][j]
        ps, pp = top(n.parent.idx)
        cs, cp = top(n.idx)
        if ps != cs and pp >= min_posterior and cp >= min_posterior:
            supported[states.index(ps)][states.index(cs)] += 1
    transitions = [{"from": states[i], "to": states[j], "expected_changes": round(expected[i][j], 3), "well_supported_branches": supported[i][j]}
                   for i in range(k) for j in range(k) if i != j and (expected[i][j] >= 0.01 or supported[i][j])]
    transitions.sort(key=lambda r: -r["expected_changes"])
    node_rows = []
    for n in nodes:
        if n.children:
            s, p = top(n.idx)
            node_rows.append({"node": f"node_{n.idx}", "support_label": n.name or "", "n_tips": len(_leaves_under(n)), "state": s,
                              "posterior": round(p, 4), "confident": "yes" if p >= min_posterior else "no"})
    root_state, root_p = top(nodes[0].idx)
    per_state = {s: sum(1 for v in tip_state.values() if v == s) for s in states}
    total_len = sum(n.length for n in nodes)
    summary = {
        "tips_total": len(tips), "tips_with_value": known, "states": ";".join(states), "tips_per_state": ";".join(f"{s}={c}" for s, c in per_state.items()),
        "pooled_into_other": ";".join(pooled), "tree_length": round(total_len, 6), "mk_rate_per_pair": round(rate, 6), "log_likelihood": round(ll, 3),
        "root_state": root_state, "root_posterior": round(root_p, 3), **assoc,
        "interpretation": _interpret(assoc, k, known),
    }
    return {"status": "ok", "summary": summary, "transitions": transitions, "nodes": node_rows, "caveats": CAVEATS, "pooled": pooled}


def _leaves_under(n) -> list:
    out, stack = [], [n]
    while stack:
        x = stack.pop()
        if x.children:
            stack.extend(x.children)
        else:
            out.append(x.name)
    return out


def _interpret(assoc: dict, k: int, known: int) -> str:
    p = assoc.get("p_clustering")
    if p == "" or p is None:
        return "no permutation test was run"
    if p <= 0.05:
        return ("sequences from the same place are closer on the tree than chance (p=%.3f): the places carry phylogenetic structure" % p)
    return ("no evidence that places cluster on the tree beyond chance (p=%.3f); with %d sequences this may also mean too few to tell" % (p, known))
