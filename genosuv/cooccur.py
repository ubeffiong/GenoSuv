"""Do two target-site changes travel together, or does the tree make them look as if they do?

Two markers carried by the same genomes is the finding that matters for drug targets, because packages of
substitutions are what change a phenotype when single sites do not. It is also the finding most easily
manufactured: genomes are related, so any two changes that arose once in the same lineage will be carried by
the same descendants, and a Fisher test on the genomes will call that an association with a very small
p-value. It is an association. It is just an association with shared ancestry, not with each other.

So the test here keeps Fisher's exact statistic — it is the right summary of a 2x2 — and replaces its null.
Rather than shuffling marker states among genomes as if the genomes were independent, the null shuffles them
*within clades*, so the reshuffled data keep the tree's own clustering and differ only in which particular
genomes carry what. A pair that stays associated under that null is associated beyond what descent explains.

Without a tree the module says so and reports the naive test alone, flagged, because quoting a tree-free
p-value as if it accounted for ancestry is the error this file exists to prevent.
"""
from __future__ import annotations

import random

MIN_CARRIERS = 5
DEFAULT_PERMUTATIONS = 999


MIN_GROUP = 5


def _tips_below(node, tips_by_name):
    names, stack = [], [node]
    while stack:
        cur = stack.pop()
        if cur.children:
            stack.extend(cur.children)
        elif cur.name and cur.name in tips_by_name:
            names.append(cur.name)
    return names


def _clades(root, nodes, tips_by_name: dict, min_group: int = MIN_GROUP) -> list:
    """Groups of tips to shuffle within: the deepest split whose groups are still big enough to shuffle.

    Depth is the whole question. Shuffling across the whole tree is the naive null wearing a hat; descending
    until every group is a single tip makes the permutation the identity and every p-value 1. So this
    descends while the next level would still leave every group with enough tips to permute, and stops.
    """
    level = [root]
    while True:
        nxt = []
        for node in level:
            nxt.extend(node.children or [node])
        if len(nxt) <= len(level):
            break
        sizes = [len(_tips_below(n, tips_by_name)) for n in nxt]
        if not sizes or min(s for s in sizes if s) < min_group:
            break
        level = nxt
    groups = [g for g in (_tips_below(n, tips_by_name) for n in level) if g]
    return groups


def table(states_a: dict, states_b: dict, samples) -> tuple:
    """The 2x2 of two markers over the samples where both could be read: (both, a_only, b_only, neither)."""
    both = a_only = b_only = neither = 0
    for s in samples:
        a, b = states_a.get(s), states_b.get(s)
        if a is None or b is None:
            continue
        if a and b:
            both += 1
        elif a:
            a_only += 1
        elif b:
            b_only += 1
        else:
            neither += 1
    return both, a_only, b_only, neither


def phi(both: int, a_only: int, b_only: int, neither: int) -> float | None:
    """The correlation of two binary variables: the effect size Fisher's p-value does not carry."""
    import math
    ra, rb = both + a_only, both + b_only
    n = both + a_only + b_only + neither
    den = ra * (n - ra) * rb * (n - rb)
    if n == 0 or den <= 0:
        return None
    return (both * neither - a_only * b_only) / math.sqrt(den)


def pair(states_a: dict, states_b: dict, samples, clades=None, permutations: int = DEFAULT_PERMUTATIONS,
         seed: int = 7) -> dict:
    """Test one pair, with a tree-aware null where a tree is available.

    `clades` are lists of sample names to shuffle within. Without them the permutation is over all samples,
    which is the naive null and is reported as such.
    """
    from .stats import fisher_exact

    both, a_only, b_only, neither = table(states_a, states_b, samples)
    n = both + a_only + b_only + neither
    carriers_a, carriers_b = both + a_only, both + b_only
    if n == 0 or carriers_a == 0 or carriers_b == 0:
        return {"status": "insufficient", "n": n, "carriers_a": carriers_a, "carriers_b": carriers_b,
                "need": "one of the markers was carried by nobody among the genomes that could read both"}
    naive = fisher_exact(both, a_only, b_only, neither)
    effect = phi(both, a_only, b_only, neither)

    readable = [s for s in samples if states_a.get(s) is not None and states_b.get(s) is not None]
    groups = [[s for s in g if s in set(readable)] for g in (clades or [])] or [list(readable)]
    groups = [g for g in groups if g]
    rng = random.Random(seed)
    observed = both
    at_least = 0
    for _ in range(permutations):
        shuffled = {}
        for group in groups:
            values = [states_b[s] for s in group]
            rng.shuffle(values)
            for s, v in zip(group, values):
                shuffled[s] = v
        count = sum(1 for s in readable if states_a.get(s) and shuffled.get(s))
        if count >= observed:
            at_least += 1
    p_perm = (1 + at_least) / (permutations + 1)
    return {"status": "ok", "n": n, "both": both, "a_only": a_only, "b_only": b_only, "neither": neither,
            "carriers_a": carriers_a, "carriers_b": carriers_b,
            "phi": (round(effect, 4) if effect is not None else None),
            "p_naive": round(naive["p"], 6), "odds_ratio": round(naive["odds_ratio"], 4),
            "p_permutation": round(p_perm, 6), "tree_aware": bool(clades),
            "permutations": permutations, "exploratory": True}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'states': {marker: {sample: bool or None}}, 'tree': newick text or None}."""
    from .modeling import bh

    params = params or {}
    states = inputs.get("states") or {}
    min_carriers = int(params.get("min_carriers", MIN_CARRIERS))
    samples = sorted({s for per in states.values() for s in per})
    clades = None
    tree_note = ""
    tree_text = inputs.get("tree")
    if tree_text:
        try:
            from .phylo import parse_newick
            root, nodes = parse_newick(tree_text)
            tips = {n.name: n for n in nodes if not n.children and n.name}
            clades = [[s for s in g if s in set(samples)]
                      for g in _clades(root, nodes, tips, min_group=int(params.get("min_group", MIN_GROUP)))]
            clades = [g for g in clades if g]
            if len(clades) < 2:
                clades, tree_note = None, "the tree resolved into fewer than two clades to shuffle within"
        except (ValueError, AttributeError) as e:
            clades, tree_note = None, f"the tree could not be read ({type(e).__name__})"
    else:
        tree_note = "no tree was supplied"

    usable = {m: per for m, per in states.items() if sum(1 for v in per.values() if v) >= min_carriers}
    names = sorted(usable)
    if len(names) < 2:
        return {"status": "insufficient", "markers": len(names), "needed": 2,
                "need": (f"a co-occurrence test needs at least two markers carried by {min_carriers} or more genomes; "
                         f"this run has {len(names)}."), "pairs": [], "exploratory": True}
    rows = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            got = pair(usable[a], usable[b], samples, clades=clades,
                       permutations=int(params.get("permutations", DEFAULT_PERMUTATIONS)),
                       seed=int(params.get("seed", 7)))
            if got["status"] != "ok":
                continue
            rows.append(dict(got, marker_a=a, marker_b=b))
    if not rows:
        return {"status": "insufficient", "markers": len(names), "needed": 2,
                "need": "no pair of markers could be read in the same genomes", "pairs": [], "exploratory": True}
    for key, field in (("p_permutation", "q_permutation"), ("p_naive", "q_naive")):
        for row, q in zip(rows, bh([r[key] for r in rows])):
            row[field] = q
    return {"status": "ok", "markers": len(names), "pairs": rows, "tree_aware": bool(clades),
            "clades": (len(clades) if clades else 0), "tree_note": tree_note, "exploratory": True}
