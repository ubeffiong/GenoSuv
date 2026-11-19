"""B6 - how far apart are two segments' trees, and is that further than one history would put them?

A segmented genome can swap a whole segment between co-infecting lineages, and when it does, the segments
disagree about who is related to whom. The screen already in `evolution` measures that disagreement as a
Robinson-Foulds distance between the two segments' trees. A distance on its own cannot say whether the
disagreement is real: two trees built from two halves of the *same* segment also disagree, because each half
holds only half the evidence and neighbour joining resolves what it cannot see by guessing.

So this model measures the disagreement against that internal control.

* The **null** is the distance between trees built from two random halves of one segment's columns. Whatever
  that distance is, it was produced by one shared history and sampling noise alone.
* The **observed** distance is built the same way: a random half of one segment against a random half of the
  other. Half against half, so both rest on the same amount of evidence and the comparison is like for like.
  Comparing a full-alignment distance against a half-alignment null would make every pair of segments look
  concordant, which is the trap this design exists to avoid.

Then p is simply how often one history produced a distance as large as the one two segments produced.

What this is not. A pair of segments whose trees disagree more than one history explains is a candidate for
reassortment, and an assembly chimera, a mixed sample, a contaminated well or a mapping error produce the
same signal - the screens in `evolution` say so and this says so too. It is a measurement of topological
disagreement, not a count of reassortment events, and it cannot say which segment moved or when. Confirmation
needs the reads: a dedicated tool and a look at the coverage either side of the segment boundary.
"""
from __future__ import annotations

import random

MIN_TIPS = 10
MIN_COLUMNS = 40                     # under this, half an alignment resolves nothing and every tree is noise
DEFAULT_REPLICATES = 30
MAX_TIPS = 40                        # neighbour joining is cubic; beyond this a replicate costs more than the answer is worth
COLLAPSE_BELOW = 1e-4                # neighbour joining resolves near-identical tips arbitrarily; ignore that


def _tree(sequences: dict, ids: list):
    from .evolution import jc_matrix, neighbor_joining
    order, D = jc_matrix(sequences, ids)
    return neighbor_joining(order, D)


def _halves(width: int, rng) -> tuple:
    """Two disjoint halves of the columns, drawn afresh each replicate."""
    cols = list(range(width))
    rng.shuffle(cols)
    cut = width // 2
    return sorted(cols[:cut]), sorted(cols[cut:cut * 2])


def _subset(sequences: dict, ids: list, cols) -> dict:
    return {i: "".join(sequences[i][c] for c in cols) for i in ids}


def distance(tree_a, tree_b, min_branch: float = COLLAPSE_BELOW) -> float | None:
    """Normalised Robinson-Foulds between two trees, or None where they share too few tips."""
    from .evolution import rf_distance
    got = rf_distance(tree_a, tree_b, min_branch=min_branch)
    return got["normalised_rf"]


def _pairs_of_halves(seqs, ids, width, rng, replicates, other=None, other_width=None):
    """RF between a half of one alignment and a half of the same (or of another) alignment."""
    out = []
    for _ in range(replicates):
        left, right = _halves(width, rng)
        if other is None:
            a, b = _subset(seqs, ids, left), _subset(seqs, ids, right)
        else:
            o_left, _ = _halves(other_width, rng)
            a, b = _subset(seqs, ids, left), _subset(other, ids, o_left)
        got = distance(_tree(a, ids), _tree(b, ids))
        if got is not None:
            out.append(got)
    return out


def compare(segments: dict, replicates: int = DEFAULT_REPLICATES, seed: int = 17,
            min_tips: int = MIN_TIPS, max_tips: int = MAX_TIPS) -> dict:
    """Every pair of segments against the disagreement one segment produces with itself.

    `segments` maps a segment name to {genome: sequence}. Genomes are matched across segments by name, so a
    genome sequenced for one segment only contributes nothing rather than being counted as missing.
    """
    names = sorted(segments)
    if len(names) < 2:
        return {"status": "insufficient", "segments": len(names),
                "need": "a comparison needs two segments; this run has " + str(len(names)),
                "pairs": [], "exploratory": True}
    shared = None
    for n in names:
        got = {g for g, s in segments[n].items() if s}
        shared = got if shared is None else (shared & got)
    ids = sorted(shared or ())
    available = len(ids)
    if available > max_tips:
        # Neighbour joining is cubic, and the replicates multiply it. A fixed seed keeps the subsample the
        # same between runs, so the number does not move when nothing else did; the result says it was taken.
        ids = sorted(random.Random(seed).sample(ids, max_tips))
    if len(ids) < min_tips:
        return {"status": "insufficient", "tips": len(ids), "needed": min_tips,
                "need": (f"a comparison needs at least {min_tips} genomes sequenced for every segment; "
                         f"{len(ids)} are."), "pairs": [], "exploratory": True}
    widths = {n: min(len(segments[n][i]) for i in ids) for n in names}
    thin = [n for n in names if widths[n] < MIN_COLUMNS]
    if thin:
        return {"status": "insufficient", "tips": len(ids),
                "need": (f"segment(s) {', '.join(thin)} are under {MIN_COLUMNS} columns wide, so half of one "
                         "resolves nothing and the comparison would be measuring noise against noise"),
                "pairs": [], "exploratory": True}

    rng = random.Random(seed)
    null, by_segment = [], {}
    for n in names:
        got = _pairs_of_halves(segments[n], ids, widths[n], rng, replicates)
        by_segment[n] = got
        null += got
    if not null:
        return {"status": "insufficient", "tips": len(ids),
                "need": "no replicate produced a comparable pair of trees", "pairs": [], "exploratory": True}
    null_sorted = sorted(null)
    pairs = []
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            x, y = names[a], names[b]
            got = _pairs_of_halves(segments[x], ids, widths[x], rng, replicates,
                                   other=segments[y], other_width=widths[y])
            if not got:
                continue
            observed = sorted(got)[len(got) // 2]
            at_least = sum(1 for v in null_sorted if v >= observed)
            pairs.append({"segments": [x, y], "observed": round(observed, 4),
                          "null_median": round(null_sorted[len(null_sorted) // 2], 4),
                          "null_high": round(null_sorted[int(0.95 * (len(null_sorted) - 1))], 4),
                          "p": round((1 + at_least) / (len(null_sorted) + 1), 5),
                          "replicates": len(got),
                          "beyond": observed > null_sorted[int(0.95 * (len(null_sorted) - 1))]})
    pairs.sort(key=lambda r: (r["p"], -r["observed"]))
    return {"status": "ok", "tips": len(ids), "available": available, "segments": names, "widths": widths,
            "subsampled": available > len(ids),
            "null": {"n": len(null_sorted), "median": round(null_sorted[len(null_sorted) // 2], 4),
                     "high": round(null_sorted[int(0.95 * (len(null_sorted) - 1))], 4),
                     "by_segment": {n: (round(sorted(v)[len(v) // 2], 4) if v else None)
                                    for n, v in by_segment.items()}},
            "pairs": pairs, "exploratory": True}


def candidates(segments: dict, pair, factor: float = 10.0) -> list:
    """Which genomes sit in different company in the two segments: the per-genome side of the same question.

    This is `evolution.nn_discordance`, kept here so a pair the comparison flagged can be followed to the
    genomes behind it. A genome with no close relatives in either segment is uninformative rather than
    discordant, and is reported as such there.
    """
    from .evolution import nn_discordance
    x, y = pair
    return nn_discordance(segments.get(x) or {}, segments.get(y) or {}, factor=factor)


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'segments': {name: {genome: sequence}}}; params {'replicates', 'seed', 'min_tips'}."""
    params = params or {}
    segments = {n: {g: str(s or "").upper() for g, s in (cols or {}).items()}
                for n, cols in (inputs.get("segments") or {}).items()}
    got = compare(segments,
                  replicates=int(params.get("replicates", DEFAULT_REPLICATES)),
                  seed=int(params.get("seed", 17)),
                  min_tips=int(params.get("min_tips", MIN_TIPS)),
                  max_tips=int(params.get("max_tips", MAX_TIPS)))
    if got["status"] != "ok":
        return got
    flagged = [p for p in got["pairs"] if p["p"] <= float(params.get("alpha", 0.05))]
    got["flagged"] = flagged
    got["reading"] = (
        f"{len(flagged)} of {len(got['pairs'])} segment pair(s) disagree more than one shared history and "
        "sampling noise produced on this data"
        if flagged else
        "no segment pair disagrees more than one shared history and sampling noise produced on this data")
    return got
