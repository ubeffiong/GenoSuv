"""B7 - where lineages were, and how fast they moved: phylogeography in continuous space.

Discrete phylogeography asks which named place an ancestor was in. That question has an answer only among
the places that were sampled, and it cannot say anything about distance. Treating position as a continuous
trait asks a different question: if a lineage's location drifts like a random walk along the tree, how far
does it get per unit of branch length, and is that further than the tree's own structure accounts for?

The reconstruction is the standard two-pass Brownian one. Going up the tree each internal node takes the
precision-weighted mean of its children, where precision is one over branch length plus whatever variance
the child already carried; going back down, each node is combined with what its parent knows. It is the
continuous analogue of the parsimony pass in `ancestry`, and it needs no sampler.

From the reconstructed positions come two numbers: the total great-circle distance travelled along the
branches over the total branch length - a speed - and the diffusion coefficient, which is the squared
distance per unit length per dimension and is what a random walk is actually parameterised by.

Neither means anything without a null, and the null here matters more than usual. A tree with any structure
at all will put related tips near each other in space if related tips came from the same place, so the
speed is compared against the speed obtained when the same coordinates are shuffled across the tips. Slower
than the shuffles means the tree carries geographic signal; inside them means it does not, whatever the
figure looks like.

What this is not. It is not BEAST's relaxed random walk: branch rates are not allowed to vary, there is no
posterior, and the interval reported comes from the shuffles rather than from a model of the data. Where
coordinates are place centroids - and in this project they usually are - every genome from one state sits at
one point, so a speed measured from them describes movement between administrative centres, not between
people. Sampled places drive the whole thing: a lineage cannot be reconstructed anywhere nobody sequenced.
And if the branch lengths are substitutions rather than years, the speed is distance per substitution, which
the result says rather than quietly calling it a velocity.
"""
from __future__ import annotations

import math
import random

MIN_TIPS = 20
MIN_PLACES = 3
DEFAULT_REPLICATES = 199
EARTH_KM = 6371.0088


def km(a, b) -> float:
    """Great-circle distance between two (lon, lat) points."""
    lon1, lat1 = math.radians(a[0]), math.radians(a[1])
    lon2, lat2 = math.radians(b[0]), math.radians(b[1])
    h = (math.sin((lat2 - lat1) / 2) ** 2
         + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2)
    return 2 * EARTH_KM * math.asin(min(1.0, math.sqrt(h)))


def _order(root):
    out, stack = [], [root]
    while stack:
        node = stack.pop()
        out.append(node)
        stack.extend(node.children)
    return out


def positions(root, nodes, coords: dict, min_length: float = 1e-9) -> dict:
    """Ancestral coordinates by the two-pass Brownian reconstruction.

    A tip with no coordinate carries no information rather than a guess: it contributes nothing to its
    parent, which is the continuous equivalent of the unknown tip in the parsimony pass.
    """
    order = _order(root)
    up: dict = {}                                                  # node -> (position, variance) from below
    for node in reversed(order):
        if not node.children:
            got = coords.get(node.name)
            up[node.idx] = (tuple(map(float, got)), 0.0) if got else None
            continue
        parts = []
        for kid in node.children:
            below = up.get(kid.idx)
            if below is None:
                continue
            parts.append((below[0], below[1] + max(kid.length or 0.0, min_length)))
        if not parts:
            up[node.idx] = None
            continue
        weight = sum(1.0 / v for _, v in parts)
        mean = tuple(sum(p[d] / v for p, v in parts) / weight for d in (0, 1))
        up[node.idx] = (mean, 1.0 / weight)

    out: dict = {}
    for node in order:                                             # parents before children
        below = up.get(node.idx)
        parent = out.get(node.parent.idx) if node.parent is not None else None
        if below is None and parent is None:
            continue
        if node.parent is None or parent is None:
            out[node.idx] = below[0]
            continue
        if below is None:
            out[node.idx] = parent                                 # nothing of its own: it sits where its parent is
            continue
        if not node.children:
            out[node.idx] = below[0]                               # a tip is where it was sampled, not smoothed
            continue
        length = max(node.length or 0.0, min_length)
        w_below, w_above = 1.0 / max(below[1], min_length), 1.0 / length
        out[node.idx] = tuple((below[0][d] * w_below + parent[d] * w_above) / (w_below + w_above)
                              for d in (0, 1))
    return out


def travelled(nodes, placed: dict) -> dict:
    """Distance along each branch, summed, with the branch length it was travelled over."""
    total_km = total_len = 0.0
    squared = 0.0
    counted = 0
    for node in nodes:
        if node.parent is None:
            continue
        a, b = placed.get(node.parent.idx), placed.get(node.idx)
        length = node.length or 0.0
        if a is None or b is None or length <= 0:
            continue
        d = km(a, b)
        total_km += d
        squared += d * d
        total_len += length
        counted += 1
    if not counted or total_len <= 0:
        return {"km": 0.0, "length": 0.0, "branches": 0, "speed": None, "diffusion": None}
    return {"km": round(total_km, 3), "length": round(total_len, 6), "branches": counted,
            "speed": round(total_km / total_len, 3),
            "diffusion": round(squared / (4 * total_len), 3)}


def measure(root, nodes, coords: dict, replicates: int = DEFAULT_REPLICATES, seed: int = 9,
            units: str = "substitutions") -> dict:
    """The speed along the tree, against the speed the same coordinates give when shuffled across the tips."""
    named = [n.name for n in nodes if not n.children and n.name]
    have = {n: coords[n] for n in named if coords.get(n)}
    if len(have) < MIN_TIPS:
        return {"status": "insufficient", "tips": len(have), "needed": MIN_TIPS,
                "need": (f"a reconstruction in space needs at least {MIN_TIPS} genomes with a position; "
                         f"{len(have)} have one."), "exploratory": True}
    distinct = {tuple(v) for v in have.values()}
    if len(distinct) < MIN_PLACES:
        return {"status": "insufficient", "tips": len(have), "places": len(distinct),
                "need": (f"the genomes sit at {len(distinct)} distinct position(s); at least {MIN_PLACES} are "
                         "needed before a distance along the tree means anything"), "exploratory": True}
    observed = travelled(nodes, positions(root, nodes, have))
    if observed["speed"] is None:
        return {"status": "insufficient", "tips": len(have),
                "need": "no branch carries both a length and a position at each end", "exploratory": True}
    rng = random.Random(seed)
    names = sorted(have)
    pool = [have[n] for n in names]
    slower = 0
    null = []
    for _ in range(replicates):
        rng.shuffle(pool)
        got = travelled(nodes, positions(root, nodes, dict(zip(names, pool))))
        if got["speed"] is None:
            continue
        null.append(got["speed"])
        if got["speed"] <= observed["speed"]:
            slower += 1
    if not null:
        return {"status": "insufficient", "tips": len(have),
                "need": "no shuffle produced a comparable tree", "exploratory": True}
    null.sort()
    return {"status": "ok", "tips": len(have), "places": len(distinct), "units": units,
            "speed": observed["speed"], "km": observed["km"], "length": observed["length"],
            "branches": observed["branches"], "diffusion": observed["diffusion"],
            "null_median": round(null[len(null) // 2], 3),
            "null_low": round(null[int(0.025 * (len(null) - 1))], 3),
            "p": round((1 + slower) / (len(null) + 1), 5), "replicates": len(null),
            "structured": observed["speed"] < null[int(0.05 * (len(null) - 1))],
            "reading": ("lineages move less far along the tree than the same positions shuffled across the "
                        "tips, so the tree carries geographic signal"
                        if observed["speed"] < null[int(0.05 * (len(null) - 1))] else
                        "lineages move as far along the tree as the same positions shuffled across the tips, "
                        "so the tree carries no geographic signal to read"),
            "exploratory": True}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'newick': text, 'coords': {tip: (lon, lat)}}; params {'replicates', 'seed', 'units'}."""
    from . import phylo

    params = params or {}
    text = str(inputs.get("newick") or "").strip()
    if not text:
        return {"status": "insufficient", "need": "needs a tree", "exploratory": True}
    try:
        root, nodes = phylo.parse_newick(text)
    except ValueError as e:
        return {"status": "insufficient", "need": f"the tree could not be read: {e}", "exploratory": True}
    coords = {k: tuple(v) for k, v in (inputs.get("coords") or {}).items() if v and len(v) == 2}
    got = measure(root, nodes, coords,
                  replicates=int(params.get("replicates", DEFAULT_REPLICATES)),
                  seed=int(params.get("seed", 9)),
                  units=str(params.get("units", "substitutions")))
    if got["status"] == "ok":
        got["root_position"] = positions(root, nodes, {k: v for k, v in coords.items()}).get(root.idx)
    return got
