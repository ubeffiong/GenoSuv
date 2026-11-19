"""B2 - tree-sample uncertainty: would the finding survive a different tree?

Every result read off a phylogeny is read off one estimate of the tree. The branching order it shows is
itself uncertain, and the places where it is least certain are exactly the shallow, short branches that
clusters and transmission claims are built on. A dashboard that draws one tree and reports what it shows is
reporting the uncertainty-free version of an uncertain thing.

This model takes a sample of trees - bootstrap replicates, or a posterior sample - and answers two questions.

**Which groupings survive?** A tree is, for this purpose, its set of splits: each internal branch divides the
tips into two sides, and that division is the claim. A split present in 95% of the sample is a grouping the
data support; one present in 40% is a grouping the reference tree happened to draw. Support is counted over
the sample's own splits, so it needs no branch labels and no assumptions about what the sample is.

**Does the number survive?** Any statistic that can be recomputed on a tree can be recomputed on every tree
in the sample, and the spread of those values is an interval for it that the single-tree answer does not
carry. `across` does exactly that, which is how the homoplasy counts in `ancestry` get an interval rather
than a figure.

What this is not. The spread describes disagreement among the trees in the sample, nothing else. Bootstrap
replicates and a posterior sample are not the same quantity and should not be read as if they were: the first
asks how the result moves if the alignment's sites are resampled, the second how it moves across the trees a
model finds credible. Neither covers being wrong about the model, the alignment, or which genomes were
sequenced. A split supported by every tree in a sample of trees built the same wrong way is still wrong, and
nothing here can see that.
"""
from __future__ import annotations

MIN_TREES = 10
MIN_TIPS = 8
WELL_SUPPORTED = 0.7                 # the conventional reading line, stated rather than hidden in a comparison
STRONG = 0.95


def splits(root, nodes) -> set:
    """The non-trivial splits of a tree, each as the smaller side of the division it makes.

    Representing a split by one of its two sides needs a rule for which side, or the same division counts
    twice and every grouping looks twice as common as it is. The smaller side is that rule, with ties broken
    alphabetically; it is also the side a reader would call the clade, so the result reads as a grouping
    rather than as everything else.
    """
    tips = sorted(n.name for n in nodes if not n.children and n.name)
    if len(tips) < 4:
        return set()
    every = set(tips)
    below: dict = {}
    order, stack = [], [root]
    while stack:
        node = stack.pop()
        order.append(node)
        stack.extend(node.children)
    for node in reversed(order):
        if not node.children:
            below[node.idx] = {node.name} if node.name else set()
        else:
            got = set()
            for kid in node.children:
                got |= below[kid.idx]
            below[node.idx] = got
    out = set()
    for node in nodes:
        side = below[node.idx]
        other = every - side
        if len(side) < 2 or len(other) < 2:
            continue                                               # a single tip, or everything but one, says nothing
        out.add(frozenset(min(side, other, key=lambda s_: (len(s_), sorted(s_)))))
    return out


def _read(text: str):
    from . import phylo
    return phylo.parse_newick(text)


def support(reference: str, sample, min_trees: int = MIN_TREES) -> dict:
    """How often each of the reference tree's splits appears in the sample of trees."""
    trees, unreadable = [], 0
    for text in sample:
        try:
            trees.append(_read(text))
        except ValueError:
            unreadable += 1
    if len(trees) < min_trees:
        return {"status": "insufficient", "trees": len(trees), "needed": min_trees, "unreadable": unreadable,
                "need": (f"support needs at least {min_trees} trees to count over; this run has "
                         f"{len(trees)} readable one(s)."), "rows": [], "exploratory": True}
    try:
        ref_root, ref_nodes = _read(reference)
    except ValueError as e:
        return {"status": "insufficient", "trees": len(trees), "unreadable": unreadable,
                "need": f"the reference tree could not be read: {e}", "rows": [], "exploratory": True}
    ref = splits(ref_root, ref_nodes)
    if not ref:
        return {"status": "insufficient", "trees": len(trees), "unreadable": unreadable,
                "need": "the reference tree has no grouping to support: it holds fewer than four tips, or none "
                        "of its branches divides the tips", "rows": [], "exploratory": True}
    seen: dict = {}
    for root, nodes in trees:
        for s in splits(root, nodes):
            seen[s] = seen.get(s, 0) + 1
    rows = []
    for s in ref:
        n = seen.get(s, 0)
        rows.append({"size": len(s), "tips": sorted(s), "trees": n, "support": round(n / len(trees), 4)})
    rows.sort(key=lambda r: (-r["support"], r["size"]))
    weak = [r for r in rows if r["support"] < WELL_SUPPORTED]
    return {"status": "ok", "trees": len(trees), "unreadable": unreadable, "rows": rows,
            "clades": len(rows), "weak": len(weak), "strong": sum(1 for r in rows if r["support"] >= STRONG),
            "median_support": sorted(r["support"] for r in rows)[len(rows) // 2],
            "reading": (f"{len(weak)} of {len(rows)} grouping(s) in this tree appear in fewer than "
                        f"{int(WELL_SUPPORTED * 100)}% of the sample, so anything read off them is the tree's "
                        "drawing rather than the data's"
                        if weak else
                        f"every grouping in this tree appears in at least {int(WELL_SUPPORTED * 100)}% of the "
                        "sample"),
            "exploratory": True}


def interval(values, level: float = 0.95) -> dict:
    """The middle of a set of recomputed values and the percentile range around it."""
    got = sorted(float(v) for v in values if v is not None)
    if not got:
        return {"status": "insufficient", "n": 0, "need": "no tree produced a value", "exploratory": True}
    tail = (1 - level) / 2

    def at(q):
        if len(got) == 1:
            return got[0]
        pos = q * (len(got) - 1)
        lo = int(pos)
        hi = min(lo + 1, len(got) - 1)
        return got[lo] + (got[hi] - got[lo]) * (pos - lo)

    return {"status": "ok", "n": len(got), "median": round(at(0.5), 6), "low": round(at(tail), 6),
            "high": round(at(1 - tail), 6), "level": level,
            "spread": round(at(1 - tail) - at(tail), 6), "exploratory": True}


def across(sample, statistic, level: float = 0.95, min_trees: int = MIN_TREES) -> dict:
    """Recompute `statistic(root, nodes)` on every tree in the sample and report the spread.

    A statistic that raises on one tree does not take the whole thing down: that tree is counted as a failure
    and the count is reported, because a number computed on nine of twenty trees is not the same number.
    """
    values, failed, unreadable = [], 0, 0
    for text in sample:
        try:
            root, nodes = _read(text)
        except ValueError:
            unreadable += 1
            continue
        try:
            values.append(statistic(root, nodes))
        except Exception:                                          # noqa: BLE001 - a failure is data, not a crash
            failed += 1
    if len(values) < min_trees:
        return {"status": "insufficient", "n": len(values), "needed": min_trees, "failed": failed,
                "unreadable": unreadable,
                "need": (f"a spread needs the statistic on at least {min_trees} trees; it could be computed on "
                         f"{len(values)}."), "exploratory": True}
    out = interval(values, level=level)
    out.update(failed=failed, unreadable=unreadable, trees=len(values))
    return out


def from_labels(root, nodes) -> dict:
    """Support already on the tree: the branch labels a tree step writes, read rather than recomputed.

    A tree built with ultrafast bootstrap or SH-aLRT carries the answer on its internal branches, and that
    answer came from the full substitution model rather than from anything that could be redone here. So
    where the labels are present they are used, and the resampling below is kept for the runs that have none.

    Labels may be a single number or two joined by a slash (SH-aLRT/UFBoot); the last is taken, since that is
    where the bootstrap sits. A percentage is read as a share.
    """
    below: dict = {}
    order, stack = [], [root]
    while stack:
        node = stack.pop()
        order.append(node)
        stack.extend(node.children)
    for node in reversed(order):
        below[node.idx] = ({node.name} if node.name else set()) if not node.children else             set().union(*(below[k.idx] for k in node.children))
    total = len(below[root.idx])
    rows, unlabelled = [], 0
    for node in nodes:
        if not node.children or node.parent is None:
            continue
        side = below[node.idx]
        if len(side) < 2 or total - len(side) < 2:
            continue
        text = str(node.name or "").strip().split("/")[-1]
        try:
            value = float(text)
        except ValueError:
            unlabelled += 1
            continue
        share = value / 100.0 if value > 1.0 else value
        rows.append({"size": len(side), "tips": sorted(side), "support": round(min(share, 1.0), 4)})
    if not rows:
        return {"status": "insufficient", "clades": 0, "unlabelled": unlabelled,
                "need": ("this tree carries no branch support values, so there is no tree sample behind it to "
                         "read"), "rows": [], "exploratory": True}
    rows.sort(key=lambda r: (-r["support"], r["size"]))
    weak = [r for r in rows if r["support"] < WELL_SUPPORTED]
    return {"status": "ok", "clades": len(rows), "unlabelled": unlabelled, "rows": rows, "weak": len(weak),
            "strong": sum(1 for r in rows if r["support"] >= STRONG),
            "median_support": sorted(r["support"] for r in rows)[len(rows) // 2],
            "source": "the tree step's own branch support",
            "reading": (f"{len(weak)} of {len(rows)} grouping(s) in this tree are supported below "
                        f"{int(WELL_SUPPORTED * 100)}%, so anything read off them is the tree's drawing rather "
                        "than the data's" if weak else
                        f"every grouping in this tree is supported at {int(WELL_SUPPORTED * 100)}% or above"),
            "exploratory": True}


MAX_BOOTSTRAP_TIPS = 300             # beyond this the quadratic distance matrix costs more than the answer is worth


def bootstrap_trees(sequences: dict, replicates: int = 100, seed: int = 13, max_tips: int = MAX_BOOTSTRAP_TIPS):
    """A sample of trees from the alignment itself, by resampling its columns.

    Where no sample of trees is on disk - and the usual tree step writes support values rather than the
    replicate trees it computed them from - one can still be built here: draw the alignment's columns with
    replacement, rebuild the tree, and repeat. Each replicate is a tree the same data could have produced,
    which is exactly the sample support is supposed to be counted over.

    The trees are neighbour-joining on Jukes-Cantor distances, which is not the tree step's model. That makes
    this a screen for how fragile a grouping is, not a re-estimate of the phylogeny, and the panel says so.
    """
    import random as _random

    from .evolution import jc_matrix, neighbor_joining

    ids = sorted(n for n, seq in sequences.items() if seq)
    if len(ids) < MIN_TIPS:
        return {"status": "insufficient", "tips": len(ids), "needed": MIN_TIPS,
                "need": (f"a tree sample needs at least {MIN_TIPS} genomes; this alignment has {len(ids)}."),
                "trees": [], "exploratory": True}
    if len(ids) > max_tips:
        return {"status": "insufficient", "tips": len(ids), "need": (
            f"{len(ids)} genomes is more than the {max_tips} this resampling can rebuild in reasonable time; "
            "use the tree step's own branch support instead"), "trees": [], "exploratory": True}
    width = min(len(sequences[i]) for i in ids)
    if width < MIN_TIPS:
        return {"status": "insufficient", "tips": len(ids), "need": (
            f"the alignment is {width} column(s) wide, which is too little to resample"), "trees": [],
            "exploratory": True}
    rng = _random.Random(seed)
    trees = []
    for _ in range(replicates):
        picks = [rng.randrange(width) for _ in range(width)]
        drawn = {i: "".join(sequences[i][j] for j in picks) for i in ids}
        order, D = jc_matrix(drawn, ids)
        trees.append(neighbor_joining(order, D).newick() + ";")
    reference_order, refD = jc_matrix({i: sequences[i][:width] for i in ids}, ids)
    return {"status": "ok", "tips": len(ids), "columns": width, "replicates": len(trees), "trees": trees,
            "reference": neighbor_joining(reference_order, refD).newick() + ";", "exploratory": True}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'reference': newick, 'sample': [newick, ...]}; params {'level', 'min_trees'}."""
    params = params or {}
    sample = list(inputs.get("sample") or [])
    reference = str(inputs.get("reference") or "").strip()
    min_trees = int(params.get("min_trees", MIN_TREES))
    if not reference or not sample:
        return {"status": "insufficient",
                "need": "needs one tree to read and a sample of trees to judge it against", "exploratory": True}
    got = support(reference, sample, min_trees=min_trees)
    out = {"status": got["status"], "support": got, "exploratory": True}
    if got["status"] == "ok":
        ref_root, ref_nodes = _read(reference)
        out["tips"] = len([n for n in ref_nodes if not n.children and n.name])
    else:
        out["need"] = got["need"]
    return out
