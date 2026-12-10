"""How many separate introductions into a place, and how much of what is seen there is local spread?

Phylogeography (`phylogeo`) says whether places cluster on a tree and between which places lineages move. This answers the surveillance
question that follows: for one focal place, how many times did the virus ENTER it, how large is each introduction's clade, and what share of
the focal place's sequences descend from an introduction that has already spread locally.

The place of every ancestor is reconstructed with `phylogeo`'s own model. An introduction is the first branch on a root-to-tip path where
the parent is (most probably) elsewhere and the child is (most probably) the focal place, both with posterior at least `min_posterior`.
Also reported is the model-weighted expected number of entries, which keeps the branches too uncertain to count; the two agree when the
reconstruction is clear and diverge when it is not.

  introductions             clades entering the focal place (>= 2 focal tips: local transmission followed; 1 tip: a singleton, no spread seen)
  exports                   focal-to-elsewhere branches, from the same reconstruction
  local share               focal tips that sit in an introduction clade with >= 2 focal tips, over all focal tips

What this does not do. The count depends on who was sampled: an unsampled lineage cannot be an introduction, and heavy sampling of the focal place
splits what was one introduction into several that look separate. Singletons are the least certain: a single tip is also what a sampling gap
looks like. The tree must be rooted and the place trait must have been recorded for most tips. For Lassa most human cases are separate
rodent-to-human spillovers, which this counts as introductions into the human case set, not into a place. Not validated on real data.
"""
from __future__ import annotations

from . import phylogeo as pg

CAVEATS = [
    "Counts depend on who was sampled: an unsampled lineage cannot appear, and dense sampling can split one introduction into several.",
    "A singleton is also what a sampling gap looks like.",
    "The tree must be rooted sensibly; the place of the root drives every deeper call.",
    "For zoonotic agents, an 'introduction' may be a separate spillover, not a movement between places.",
]


def analyse(newick: str, traits: dict, focal: str, min_tips: int = 5, min_posterior: float = 0.8) -> dict:
    try:
        root, nodes = pg.parse_newick(newick)
    except ValueError as e:
        return {"status": f"the tree could not be read: {e}"}
    tips = [n for n in nodes if not n.children]
    tip_state, states, pooled = pg.assign_states([n.name for n in tips], traits, min_tips)
    if focal not in states:
        return {"status": f"'{focal}' is not a place with at least {min_tips} sequences on this tree (places: {', '.join(states) or 'none'})"}
    if len(states) < 2 or sum(1 for v in tip_state.values() if v) < 4:
        return {"status": "at least 2 places and 4 tips with a place are needed"}
    rate, _ = pg.fit_rate(nodes, tip_state, states)
    res = pg.ancestral(nodes, tip_state, states, rate)
    k, f = len(states), states.index(focal)
    post, branch = res["posterior"], res["branch"]

    def top(i):
        p = post[i]
        j = max(range(k), key=p.__getitem__)
        return j, p[j]

    expected_in = sum(branch[n.idx][i][f] for n in nodes if n.parent is not None for i in range(k) if i != f)
    expected_out = sum(branch[n.idx][f][j] for n in nodes if n.parent is not None for j in range(k) if j != f)
    intros, unresolved, exports, focal_tips = [], [], 0, [n for n in tips if tip_state[n.name] == focal]
    stack = [root]
    while stack:
        n = stack.pop()
        for c in n.children:
            ps, pp = top(n.idx)
            cs, cp = top(c.idx)
            confident = pp >= min_posterior and cp >= min_posterior
            if cs == f and cp >= min_posterior and pp < min_posterior and post[n.idx][f] < min_posterior:
                leaves = pg._leaves_under(c)
                local = [t for t in leaves if tip_state.get(t) == focal]
                unresolved.append({"clade_root": f"node_{c.idx}" if c.children else c.name, "focal_tips": len(local), "all_tips": len(leaves)})
                continue                                                     # the parent's place is unresolved: where it came from is unknown
            if confident and ps != f and cs == f:
                leaves = [t for t in pg._leaves_under(c)]
                local = [t for t in leaves if tip_state.get(t) == focal]
                intros.append({"clade_root": f"node_{c.idx}" if c.children else c.name, "from_place": states[ps], "from_posterior": round(pp, 3),
                               "entry_posterior": round(cp, 3), "focal_tips": len(local), "all_tips": len(leaves),
                               "kind": "local spread seen" if len(local) >= 2 else "singleton", "tips": ";".join(local[:50])})
                continue                                                     # the first entry on this path; do not count re-entries inside it
            if confident and ps == f and cs != f:
                exports += 1
            stack.append(c)
    in_clades = sum(r["focal_tips"] for r in intros if r["focal_tips"] >= 2)
    covered = sum(r["focal_tips"] for r in intros) + sum(r["focal_tips"] for r in unresolved)
    n_foc = len(focal_tips)
    singles = sum(1 for r in intros if r["focal_tips"] < 2)
    summary = {"focal": focal, "focal_tips": n_foc, "tips_total": len(tips), "introductions": len(intros), "singletons": singles,
               "clades_with_local_spread": len(intros) - singles, "expected_entries": round(expected_in, 2), "expected_exits": round(expected_out, 2),
               "supported_exits": exports, "local_share": round(in_clades / n_foc, 3) if n_foc else "",
               "entries_from_unresolved_parent": len(unresolved), "focal_tips_in_unresolved_entries": sum(r["focal_tips"] for r in unresolved),
               "focal_tips_not_in_an_introduction": n_foc - covered,
               "largest_introduction": max((r["focal_tips"] for r in intros), default=0), "min_posterior": min_posterior}
    summary["reading"] = (f"{len(intros)} well-supported introduction(s) into {focal} ({singles} singleton(s)); "
                          f"{summary['local_share'] if summary['local_share'] != '' else 'n/a'} of {focal} sequences sit in a clade that has spread locally; "
                          f"model-weighted entries {summary['expected_entries']}.")
    if unresolved:
        summary["reading"] += (f" {len(unresolved)} further clade(s) are in {focal} but the place just above them is unresolved, so whether they entered "
                               f"from elsewhere cannot be said (usually a root with no clear place).")
    if n_foc - covered:
        summary["reading"] += f" {n_foc - covered} {focal} tip(s) have no confident entry and are not counted (reconstruction too uncertain)."
    intros.sort(key=lambda r: -r["focal_tips"])
    return {"status": "ok", "introductions": intros, "summary": summary, "caveats": CAVEATS, "pooled": pooled}
