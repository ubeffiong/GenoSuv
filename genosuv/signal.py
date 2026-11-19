"""Is a marker clustered on the tree, or scattered across it?

The same carrier share can mean two opposite things. A change that arose once and spread leaves its carriers
sitting together on the tree; a change that keeps arising leaves them scattered among non-carriers. The
distinction decides what to do about it: one is a lineage to follow, the other is a site under pressure, and
the public-health response differs.

Fritz and Purvis's D is the standard summary. It counts the sum of state changes between sister clades, then
scales it against two simulated worlds: one where the states are shuffled at random across the tips, and one
where they arose by a Brownian threshold process. D near 1 means the marker is as scattered as random
labelling; D near 0 means as clumped as descent alone would produce; below 0 means more clumped even than
that, which usually means one clade and nothing else.

What makes this honest rather than decorative is reporting both null distributions. A D of 0.6 is not a
finding on its own — it is a finding when the random null says 1.0 and the test says it is nowhere near.
"""
from __future__ import annotations

import random

MIN_TIPS = 10
MIN_PER_STATE = 5
DEFAULT_SIMULATIONS = 1000


def _sister_sum(root, nodes, states: dict) -> float:
    """The sum of absolute differences in carrier proportion between sister clades, over the whole tree.

    Fritz-Purvis's statistic: each internal node contributes how far apart its children's carrier proportions
    are, so a tree where carriers sit together contributes little and one where they alternate contributes a
    great deal.
    """
    proportion = {}

    def walk(node):
        if not node.children:
            value = states.get(node.name)
            proportion[id(node)] = None if value is None else (1.0 if value else 0.0)
            return 0.0
        total = 0.0
        values = []
        for child in node.children:
            total += walk(child)
            values.append(proportion[id(child)])
        known = [v for v in values if v is not None]
        proportion[id(node)] = (sum(known) / len(known)) if known else None
        for i in range(len(values)):
            for j in range(i + 1, len(values)):
                if values[i] is not None and values[j] is not None:
                    total += abs(values[i] - values[j])
        return total

    return walk(root)


def _brownian_states(root, nodes, carriers: int, tips: list, rng: random.Random) -> dict:
    """States from a Brownian threshold process: a value drifts along each branch, and the top `carriers` carry.

    This is the clumped null — what the tree alone would produce if the trait were inherited and the threshold
    set to give the same number of carriers. Comparing against it is what separates "clustered" from
    "clustered no more than descent explains".
    """
    value = {}

    def walk(node, parent_value):
        length = max(0.0, float(getattr(node, "length", 0.0) or 0.0))
        here = parent_value + rng.gauss(0.0, (length ** 0.5) if length else 0.01)
        value[id(node)] = here
        for child in node.children:
            walk(child, here)

    walk(root, 0.0)
    scored = sorted(((value[id(t)], t.name) for t in tips), reverse=True)
    chosen = {name for _, name in scored[:carriers]}
    return {t.name: (t.name in chosen) for t in tips}


def d_statistic(tree_text: str, states: dict, simulations: int = DEFAULT_SIMULATIONS, seed: int = 11,
                min_tips: int = MIN_TIPS, min_per_state: int = MIN_PER_STATE) -> dict:
    """D for one binary marker, with both null distributions.

    `states` maps tip name to True (carrier), False (not) or None (could not be read).
    """
    from .phylo import parse_newick

    try:
        root, nodes = parse_newick(tree_text or "")
    except ValueError as e:
        return {"status": "not_assessed", "need": f"the tree could not be read ({e})", "exploratory": True}
    tips = [n for n in nodes if not n.children and n.name]
    known = {t.name: states[t.name] for t in tips if states.get(t.name) is not None}
    carriers = sum(1 for v in known.values() if v)
    others = len(known) - carriers
    if len(known) < min_tips or carriers < min_per_state or others < min_per_state:
        return {"status": "insufficient", "tips": len(known), "carriers": carriers, "others": others,
                "need": (f"a signal test needs at least {min_tips} tips that could be read, with {min_per_state} or "
                         f"more on each side; this marker has {len(known)} tip(s), {carriers} carrier(s) and "
                         f"{others} non-carrier(s)."), "exploratory": True}

    observed = _sister_sum(root, nodes, known)
    rng = random.Random(seed)
    tip_names = [t.name for t in tips if t.name in known]
    random_sums, brownian_sums = [], []
    for _ in range(simulations):
        values = [known[n] for n in tip_names]
        rng.shuffle(values)
        random_sums.append(_sister_sum(root, nodes, dict(zip(tip_names, values))))
        brownian_sums.append(_sister_sum(root, nodes, _brownian_states(root, nodes, carriers,
                                                                      [t for t in tips if t.name in known], rng)))
    mean_random = sum(random_sums) / len(random_sums)
    mean_brownian = sum(brownian_sums) / len(brownian_sums)
    spread = mean_random - mean_brownian
    d = (observed - mean_brownian) / spread if abs(spread) > 1e-12 else None
    p_random = (1 + sum(1 for v in random_sums if v <= observed)) / (simulations + 1)
    p_brownian = (1 + sum(1 for v in brownian_sums if v >= observed)) / (simulations + 1)
    return {"status": "ok", "tips": len(known), "carriers": carriers, "others": others,
            "observed": round(observed, 4), "mean_random": round(mean_random, 4),
            "mean_brownian": round(mean_brownian, 4),
            "d": (round(d, 4) if d is not None else None),
            "p_random": round(p_random, 4), "p_brownian": round(p_brownian, 4),
            "reading": _reading(d, p_random, p_brownian), "simulations": simulations, "exploratory": True}


def _reading(d, p_random, p_brownian) -> str:
    if d is None:
        return "the two null distributions did not separate, so D cannot be scaled"
    if p_random > 0.05:
        return ("as scattered across the tree as random labelling: consistent with the change arising more than once, "
                "and not with a single lineage carrying it")
    if p_brownian > 0.05:
        return ("clustered, but no more than descent alone would produce: consistent with the change having arisen "
                "once and been inherited")
    if d < 0:
        return ("more clustered than descent alone would produce, which usually means a single clade and little else; "
                "read it with the cluster, not as evidence of selection")
    return "clustered more than random labelling, and not fully explained by descent either"


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'tree': newick, 'markers': {marker: {tip: bool or None}}}."""
    params = params or {}
    rows = []
    for marker, states in sorted((inputs.get("markers") or {}).items()):
        got = d_statistic(inputs.get("tree") or "", states,
                          simulations=int(params.get("simulations", DEFAULT_SIMULATIONS)),
                          seed=int(params.get("seed", 11)),
                          min_tips=int(params.get("min_tips", MIN_TIPS)),
                          min_per_state=int(params.get("min_per_state", MIN_PER_STATE)))
        rows.append(dict(got, marker=marker))
    if not rows:
        return {"status": "insufficient", "need": "no marker was supplied", "rows": [], "exploratory": True}
    if not any(r["status"] == "ok" for r in rows):
        return {"status": "insufficient", "rows": rows, "exploratory": True,
                "need": next(r.get("need", "") for r in rows if r.get("need"))}
    return {"status": "ok", "rows": rows, "exploratory": True}
