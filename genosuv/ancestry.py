"""B1 - ancestral states and homoplasy: did a change arise once, or over and over?

Two genomes carrying the same change have two quite different stories behind them. Either the change arose
once in an ancestor and both inherited it, or it arose twice independently. The alignment cannot tell them
apart; the tree can, because inheritance leaves the carriers together on one branch and recurrence scatters
them.

The reconstruction is Fitch parsimony: the fewest changes along the branches of the given tree that explain
the tips. For one site that fewest number is the *steps*. Against it sit two references that make it readable:

* the *minimum* possible for that site, one fewer than the number of states present. A site whose steps equal
  its minimum arose once per state and was inherited; nothing else is needed to explain it.
* the *maximum*, the number of tips less the commonest state's count, which is what a site of that composition
  costs when the tree tells you nothing about it.

The consistency index is minimum over steps, the retention index is how far down from the maximum the tree
brought the site. Both are classical, and both are ratios of counts a reader can recompute by hand.

Steps alone would still mislead. A site with four states costs at least three steps however cleanly it was
inherited, and a near-constant site with one odd tip costs one step however it arose. So each site is also
compared against its own null: the same states shuffled across the tips many times, which says what that
composition costs on this tree when it carries no phylogenetic information at all. A site far below that
distribution is structured; a site inside it is not, whatever its raw step count.

What this is not. Steps are counted along the branches of ONE tree: a different topology gives a different
count, which is what `treesupport` is for. Parsimony under-counts changes when a site has changed many times
on the same branch, so these are minima and not estimates of the true number. A recurrent site is as often a
mapping or alignment artefact as a biological convergence - repeated indels, a primer-binding region, a
paralogous read - so the model names the pattern and leaves the cause to someone with the reads in front of
them. On a tree with multifurcations Fitch's rule is an upper bound rather than exact, which is reported
rather than hidden.
"""
from __future__ import annotations

import random

MIN_TIPS = 20
MIN_SITES = 1
MIN_STATE_COUNT = 2                 # a state carried by one tip alone is a singleton, not a pattern
DEFAULT_REPLICATES = 199
STRUCTURED_P = 0.05


def _postorder(root):
    """Nodes, children before parents, without recursion: an alignment's tree can be deeper than the stack."""
    out, stack = [], [root]
    while stack:
        node = stack.pop()
        out.append(node)
        stack.extend(node.children)
    out.reverse()
    return out


def steps(root, tip_states: dict) -> dict:
    """Fitch's down-pass: the fewest changes on this tree that explain these tips, and the state sets.

    Tips with no state take whatever their neighbours imply rather than inventing one, so a site called in
    half the genomes is scored on the half that was called.
    """
    sets: dict = {}
    count = 0
    exact = True
    for node in _postorder(root):
        if not node.children:
            state = tip_states.get(node.name)
            sets[node.idx] = {state} if state else set()
            continue
        got = [sets[k.idx] for k in node.children if sets[k.idx]]
        if len(node.children) > 2:
            exact = False                                          # Fitch is exact on binary trees only
        if not got:
            sets[node.idx] = set()
            continue
        if len(got) == 1:
            sets[node.idx] = set(got[0])
            continue
        inter = set.intersection(*got)
        if inter:
            sets[node.idx] = inter
        else:
            sets[node.idx] = set().union(*got)
            count += 1
    return {"steps": count, "sets": sets, "exact": exact}


def bounds(tip_states: dict) -> dict:
    """The fewest and the most steps a site of this composition can cost, independent of the tree."""
    present = [s for s in tip_states.values() if s]
    counts: dict = {}
    for s in present:
        counts[s] = counts.get(s, 0) + 1
    if not counts:
        return {"called": 0, "states": 0, "minimum": 0, "maximum": 0, "counts": {}}
    return {"called": len(present), "states": len(counts), "minimum": len(counts) - 1,
            "maximum": len(present) - max(counts.values()), "counts": dict(sorted(counts.items()))}


def site(root, tip_states: dict, replicates: int = DEFAULT_REPLICATES, seed: int = 3) -> dict:
    """One site: its steps, its consistency and retention indices, and its own shuffled null."""
    b = bounds(tip_states)
    if b["states"] < 2:
        return {"status": "constant", "called": b["called"], "states": b["states"], "steps": 0,
                "minimum": 0, "maximum": 0, "ci": None, "ri": None, "p": None, "extra": 0,
                "counts": b["counts"], "exact": True}
    got = steps(root, tip_states)
    s, m, g = got["steps"], b["minimum"], b["maximum"]
    ci = round(m / s, 4) if s else None
    ri = round((g - s) / (g - m), 4) if g > m else None
    names = [n for n, v in tip_states.items() if v]
    pool = [tip_states[n] for n in names]
    rng = random.Random(seed)
    at_most = 0
    for _ in range(replicates):
        rng.shuffle(pool)
        if steps(root, dict(zip(names, pool)))["steps"] <= s:
            at_most += 1
    return {"status": "ok", "called": b["called"], "states": b["states"], "steps": s, "minimum": m, "maximum": g,
            "ci": ci, "ri": ri, "extra": s - m, "p": round((1 + at_most) / (replicates + 1), 5),
            "counts": b["counts"], "exact": got["exact"]}


def homoplasy(root, columns: dict, replicates: int = DEFAULT_REPLICATES, seed: int = 3,
              min_state_count: int = MIN_STATE_COUNT) -> dict:
    """Every site in turn, with the whole-alignment indices computed over the sites that vary.

    A site whose minority state is carried by a single tip is left out: one tip costs one step on any tree,
    so it can be neither consistent nor homoplastic, and including it only drags the averages around.
    """
    rows, skipped = [], 0
    for name in sorted(columns):
        tip_states = columns[name]
        b = bounds(tip_states)
        if b["states"] < 2 or min(b["counts"].values()) < min_state_count:
            skipped += 1
            continue
        out = site(root, tip_states, replicates=replicates, seed=seed)
        out["site"] = name
        rows.append(out)
    if not rows:
        return {"status": "insufficient", "sites": 0, "skipped": skipped,
                "need": (f"no site has two states each carried by at least {min_state_count} genomes, so there is "
                         "nothing whose history the tree can settle"), "rows": [], "exploratory": True}
    total_steps = sum(r["steps"] for r in rows)
    total_min = sum(r["minimum"] for r in rows)
    total_max = sum(r["maximum"] for r in rows)
    return {"status": "ok", "sites": len(rows), "skipped": skipped, "rows": rows,
            "steps": total_steps, "minimum": total_min, "maximum": total_max,
            "ci": round(total_min / total_steps, 4) if total_steps else None,
            "ri": round((total_max - total_steps) / (total_max - total_min), 4) if total_max > total_min else None,
            "exact": all(r["exact"] for r in rows), "exploratory": True}


def recurrent(rows, structured_p: float = STRUCTURED_P) -> list:
    """Sites that cost more than their minimum, worst first, with what that extra means.

    The reading matters more than the count. A site above its minimum but still well below its shuffled null
    arose more than once *and* sits in structure; a site inside its null is not telling the tree anything, and
    calling it convergent would be reading a number that chance produces routinely.
    """
    out = []
    for r in rows:
        if r.get("status") != "ok" or r["extra"] <= 0:
            continue
        structured = r["p"] is not None and r["p"] <= structured_p
        out.append(dict(r, structured=structured,
                        reading=("arose more than once, and the carriers still sit together more than chance "
                                 "would place them" if structured else
                                 "costs no less than this many states cost on a tree that knows nothing about "
                                 "them, so the tree does not place its carriers together at all")))
    return sorted(out, key=lambda r: (-r["extra"], r["site"]))


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'newick': text, 'columns': {site: {tip: state}}}; params {'replicates', 'seed'}."""
    from . import phylo

    params = params or {}
    text = str(inputs.get("newick") or "").strip()
    columns = inputs.get("columns") or {}
    if not text:
        return {"status": "insufficient", "need": "needs a tree", "exploratory": True}
    try:
        root, nodes = phylo.parse_newick(text)
    except ValueError as e:
        return {"status": "insufficient", "need": f"the tree could not be read: {e}", "exploratory": True}
    tips = [n.name for n in nodes if not n.children and n.name]
    if len(tips) < int(params.get("min_tips", MIN_TIPS)):
        return {"status": "insufficient", "tips": len(tips), "needed": int(params.get("min_tips", MIN_TIPS)),
                "need": (f"a reconstruction needs at least {int(params.get('min_tips', MIN_TIPS))} tips to say "
                         f"anything about where a change arose; this tree has {len(tips)}."),
                "exploratory": True}
    known = set(tips)
    columns = {name: {t: v for t, v in col.items() if t in known and v} for name, col in columns.items()}
    got = homoplasy(root, columns,
                    replicates=int(params.get("replicates", DEFAULT_REPLICATES)),
                    seed=int(params.get("seed", 3)),
                    min_state_count=int(params.get("min_state_count", MIN_STATE_COUNT)))
    if got["status"] != "ok":
        return dict(got, tips=len(tips))
    got["tips"] = len(tips)
    got["recurrent"] = recurrent(got["rows"], float(params.get("structured_p", STRUCTURED_P)))
    got["arose_once"] = [r["site"] for r in got["rows"] if r["extra"] == 0]
    return got
