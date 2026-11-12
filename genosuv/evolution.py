"""Evolutionary screens: NJ trees, S-vs-L topology discordance (reassortment screen), recombination screen.

These are SCREENS for prioritising samples. Reassortment/recombination calls need confirmation
(read-level inspection, dedicated tools such as RDP5/GARD) because assembly chimeras mimic both."""
from __future__ import annotations

import math


# ---------------------------------------------------------------- distances / trees
def jc_matrix(aln: dict, ids: list | None = None):
    """Jukes-Cantor distances with pairwise deletion of non-ACGT. Returns (ids, dict-of-dict).

    Computed with the shared NumPy distance module (about ten times faster than the
    interpreted loops this replaced, same numbers); the pure-Python path below stays as a
    fallback so the module still works without NumPy."""
    ids = list(ids or aln)
    try:
        from .distances import pdist
        ids, P, _ = pdist(aln, ids)
        D = {i: {} for i in ids}
        for a in range(len(ids)):
            D[ids[a]][ids[a]] = 0.0
            for b in range(a + 1, len(ids)):
                pd = float(P[a, b])
                pd = 0.75 if pd != pd else pd
                val = -0.75 * math.log(1 - 4 * pd / 3) if pd < 0.7499 else 5.0
                D[ids[a]][ids[b]] = D[ids[b]][ids[a]] = val
        return ids, D
    except ImportError:
        pass
    D = {i: {} for i in ids}
    for a in range(len(ids)):
        D[ids[a]][ids[a]] = 0.0
        for b in range(a + 1, len(ids)):
            d = c = 0
            for p, q in zip(aln[ids[a]], aln[ids[b]]):
                if p in "ACGT" and q in "ACGT":
                    c += 1
                    d += p != q
            pd = d / c if c else 0.75
            val = -0.75 * math.log(1 - 4 * pd / 3) if pd < 0.7499 else 5.0
            D[ids[a]][ids[b]] = D[ids[b]][ids[a]] = val
    return ids, D


class Node:
    __slots__ = ("name", "children", "length")

    def __init__(self, name=None, children=None, length=0.0):
        self.name, self.children, self.length = name, children or [], length

    def leaves(self):
        if not self.children:
            return [self.name]
        return [x for c in self.children for x in c.leaves()]

    def newick(self) -> str:
        if not self.children:
            return f"{_q(self.name)}:{self.length:.6f}"
        return "(" + ",".join(c.newick() for c in self.children) + f"):{self.length:.6f}"


def _q(name: str) -> str:
    return name.replace("|", "_").replace(" ", "_").replace(":", "_").replace(",", "_").replace("(", "_").replace(")", "_")


def neighbor_joining(ids: list, D: dict) -> Node:
    n = len(ids)
    if n == 1:
        return Node(ids[0])
    nodes = {i: Node(i) for i in ids}
    dist = {i: dict(D[i]) for i in ids}
    active = list(ids)
    counter = 0
    while len(active) > 3:
        r = len(active)
        tot = {i: sum(dist[i][j] for j in active if j != i) for i in active}
        best, pair = None, None
        for x in range(r):
            for y in range(x + 1, r):
                i, j = active[x], active[y]
                q = (r - 2) * dist[i][j] - tot[i] - tot[j]
                if best is None or q < best:
                    best, pair = q, (i, j)
        i, j = pair
        dij = dist[i][j]
        li = max(0.0, dij / 2 + (tot[i] - tot[j]) / (2 * (r - 2)))
        lj = max(0.0, dij - li)
        nodes[i].length, nodes[j].length = li, lj
        counter += 1
        u = f"__u{counter}"
        nodes[u] = Node(u, [nodes[i], nodes[j]])
        dist[u] = {}
        for k in active:
            if k in (i, j):
                continue
            dist[u][k] = dist[k][u] = max(0.0, (dist[i][k] + dist[j][k] - dij) / 2)
        active = [k for k in active if k not in (i, j)] + [u]
    if len(active) == 3:
        a, b, c = active
        dab, dac, dbc = dist[a][b], dist[a][c], dist[b][c]
        nodes[a].length, nodes[b].length, nodes[c].length = (max(0.0, (dab + dac - dbc) / 2),
                                                             max(0.0, (dab + dbc - dac) / 2),
                                                             max(0.0, (dac + dbc - dab) / 2))
        return Node(None, [nodes[a], nodes[b], nodes[c]])
    a, b = active
    nodes[a].length = nodes[b].length = dist[a][b] / 2
    return Node(None, [nodes[a], nodes[b]])


def splits(tree: Node, universe: set) -> set:
    """Non-trivial bipartitions restricted to `universe`, normalised to the side without the smallest leaf."""
    ref = min(universe)
    out = set()

    def walk(nd):
        if not nd.children:
            return {nd.name} & universe
        s = set()
        for c in nd.children:
            s |= walk(c)
        if nd.name is not None or True:
            side = frozenset(s)
            if 2 <= len(side) <= len(universe) - 2:
                out.add(frozenset(universe - side) if ref in side else side)
        return s

    walk(tree)
    return out


def collapse_short(node: Node, min_length: float) -> Node:
    """Collapse internal branches shorter than min_length into polytomies.

    Near-identical sequences are resolved arbitrarily by neighbour joining, so an RF distance
    between two such trees mostly counts coin flips. Collapsing unsupported-length branches
    first means the comparison reflects real structure."""
    for c in node.children:
        collapse_short(c, min_length)
    merged = []
    for c in node.children:
        if c.children and c.length < min_length:
            merged.extend(c.children)
        else:
            merged.append(c)
    node.children = merged
    return node


def rf_distance(t1: Node, t2: Node, min_branch: float = 0.0) -> dict:
    """Robinson-Foulds distance. With min_branch > 0, branches shorter than it are collapsed
    in both trees first, so arbitrary resolution of near-identical tips does not dominate."""
    if min_branch > 0:
        t1, t2 = collapse_short(t1, min_branch), collapse_short(t2, min_branch)
    shared = set(t1.leaves()) & set(t2.leaves())
    if len(shared) < 4:
        return {"shared": len(shared), "rf": None, "normalised_rf": None,
                "note": "fewer than 4 shared tips: no comparison is possible"}
    a, b = splits(t1, shared), splits(t2, shared)
    rf = len(a ^ b)
    denom = len(a) + len(b)
    return {"shared": len(shared), "rf": rf, "normalised_rf": round(rf / denom, 4) if denom else 0.0,
            "collapsed_below": min_branch,
            "note": "unrooted topology distance between two neighbour-joining trees; it is a screen, "
                    "not a test of reassortment"}


# ---------------------------------------------------------------- reassortment screen
def strip_seg(i: str) -> str:
    return i.split("|")[0]


def _neighbourhoods(D: dict, ids: list, factor: float, floor: float = 0.0005):
    """Neighbourhood of i = samples within tau of i, tau = factor x median nearest-neighbour distance.

    Using a distance scale (not a fixed k) avoids comparing arbitrary orderings inside tight clusters."""
    nn = sorted(min(D[i][j] for j in ids if j != i) for i in ids)
    tau = max(floor, factor * nn[len(nn) // 2])
    return {i: {j for j in ids if j != i and D[i][j] <= tau} for i in ids}, tau


def nn_discordance(aln_s: dict, aln_l: dict, factor: float = 10.0, flag_below: float = 0.2, min_neighbours: int = 2) -> list:
    """Per sample: Jaccard overlap of its close-relative sets in the S vs L distance matrices.

    Candidate reassortants have close relatives in S that are not close relatives in L. Samples with fewer than
    `min_neighbours` close relatives in either segment are reported as uninformative (e.g. singletons, recombinants)."""
    S = {strip_seg(i): s for i, s in aln_s.items()}
    L = {strip_seg(i): s for i, s in aln_l.items()}
    ids = sorted(set(S) & set(L))
    if len(ids) < 4:
        return []
    _, DS = jc_matrix(S, ids)
    _, DL = jc_matrix(L, ids)
    NS, tS = _neighbourhoods(DS, ids, factor)
    NL, tL = _neighbourhoods(DL, ids, factor)
    rows = []
    for i in ids:
        nS, nL = NS[i], NL[i]
        # Either side being too sparse makes the Jaccard overlap meaningless: with no close
        # relatives in S the overlap is 0 by construction, which previously came out as
        # "candidate_reassortant" for every sample whose S genome was poor or divergent.
        if len(nS) < min_neighbours or len(nL) < min_neighbours:
            flag, jac = "uninformative", ""
        else:
            jac = len(nS & nL) / len(nS | nL)
            flag = "candidate_reassortant" if jac < flag_below else "concordant"
        rows.append({"sample": i, "n_S_close": len(nS), "n_L_close": len(nL),
                     "jaccard_S_vs_L_close": round(jac, 3) if jac != "" else "",
                     "S_close": ",".join(sorted(nS))[:200], "L_close": ",".join(sorted(nL))[:200], "flag": flag,
                     "note": "screen only; confirm with independent S/L trees and read-level checks"})
    return rows


def tree_discordance(aln_s: dict, aln_l: dict, min_branch: float = 1e-4) -> dict:
    S = {strip_seg(i): s for i, s in aln_s.items()}
    L = {strip_seg(i): s for i, s in aln_l.items()}
    ids = sorted(set(S) & set(L))
    ts = neighbor_joining(*jc_matrix(S, ids))
    tl = neighbor_joining(*jc_matrix(L, ids))
    return rf_distance(ts, tl, min_branch)


# ---------------------------------------------------------------- recombination screen
def _window_diff(a: str, b: str, s: int, e: int) -> int:
    return sum(1 for p, q in zip(a[s:e], b[s:e]) if p in "ACGT" and q in "ACGT" and p != q)


def _pdist(a: str, b: str) -> float:
    d = c = 0
    for p, q in zip(a, b):
        if p in "ACGT" and q in "ACGT":
            c += 1
            d += p != q
    return d / c if c else 1.0


def recomb_scan(aln: dict, window: int = 300, step: int = 150, rep_threshold: float = 0.02,
                min_separation: float = 0.05, min_margin: int = 3, max_window_pdist: float = 0.08,
                permutations: int = 99, seed: int = 1, p_threshold: float = 0.05) -> list:
    """Window-wise nearest-relative switching.

    Sequences are grouped around greedy representatives (pdist <= rep_threshold). For each query the candidates are
    the other groups' representatives plus up to two members of its own group. Per window the nearest candidate is
    recorded when it beats the runner-up by >= min_margin differences and lies within max_window_pdist. A query is
    flagged when two supported windows pick candidates separated by >= min_separation across the full length."""
    ids = list(aln)
    reps: list = []
    group: dict = {}
    # Representatives are chosen in a deterministic order (most called bases first, then id)
    # rather than in file order, so the result does not depend on how the FASTA was written.
    for i in sorted(ids, key=lambda x: (-sum(1 for c in aln[x] if c in "ACGT"), x)):
        home = next((r for r in reps if _pdist(aln[i], aln[r]) <= rep_threshold), None)
        if home is None:
            reps.append(i)
            home = i
        group[i] = home
    members: dict = {}
    for i, r in group.items():
        members.setdefault(r, []).append(i)
    L = len(aln[ids[0]])
    starts = list(range(0, max(1, L - window + 1), step))
    sep_cache: dict = {}

    def sep(a, b):
        k = (a, b) if a < b else (b, a)
        if k not in sep_cache:
            sep_cache[k] = _pdist(aln[a], aln[b])
        return sep_cache[k]

    rows = []
    for q in ids:
        cand = [r for r in reps if r != group[q]] + [m for m in members[group[q]] if m != q][:2]
        if len(cand) < 2:
            continue
        calls = []
        for s in starts:
            e = min(s + window, L)
            ds = sorted((_window_diff(aln[q], aln[r], s, e), r) for r in cand)
            if ds[1][0] - ds[0][0] >= min_margin and ds[0][0] / (e - s) <= max_window_pdist:
                calls.append((s, ds[0][1]))
        flag, detail, parents = "no_evidence", "", []
        for x in range(len(calls)):
            for y in range(x + 1, len(calls)):
                if calls[x][1] != calls[y][1] and sep(calls[x][1], calls[y][1]) >= min_separation:
                    flag = "candidate_recombinant"
                    parents = [calls[x][1], calls[y][1]]
                    detail = f"window@{calls[x][0] + 1}->{calls[x][1]}; window@{calls[y][0] + 1}->{calls[y][1]}"
                    break
            if flag != "no_evidence":
                break
        pval, n_inf = "", 0
        if flag == "candidate_recombinant" and permutations:
            pval, n_inf = _mosaic_pvalue(aln, q, parents, permutations, seed)
            # A mosaic signal no stronger than reshuffled sites is not evidence of
            # recombination; reporting it as a candidate is the kind of authoritative-looking
            # but unsupported result this screen must not produce.
            if pval != "" and pval > p_threshold:
                flag = "candidate_not_supported"
        rows.append({"sample": q, "supported_windows": len(calls), "flag": flag, "evidence": detail,
                     "putative_parents": ",".join(parents),
                     "mosaic_p": pval, "informative_sites": n_inf,
                     "permutations": permutations if pval != "" else "",
                     "p_threshold": p_threshold if pval != "" else "",
                     "note": "screen only; mosaic_p permutes informative sites, so it tests whether the "
                             "parent support is LOCALISED, not whether recombination occurred; validate "
                             "with RDP5/GARD and read-level inspection (chimeric assemblies mimic "
                             "recombination)"})
    return rows


def _mosaic_statistic(d1: list, d2: list) -> tuple:
    """Maximum departure of the cumulative parent-support walk from a straight line.

    At each informative site (one putative parent matches the query, the other does not) the
    walk steps +1 towards parent A or -1 towards parent B. A real mosaic produces one long
    run towards A followed by one towards B, so the walk bulges away from the straight line
    joining its endpoints; scattered differences do not. Returns (statistic, n_informative,
    breakpoint_index) with the statistic scaled by sqrt(n) so it is comparable across
    sequence pairs. This is the cumulative-walk form of the classical maximum-chi-square
    recombination statistic."""
    import math
    steps = []
    for a, b in zip(d1, d2):
        if a != b:                               # informative: exactly one parent mismatches
            steps.append(1 if b and not a else -1)
    n = len(steps)
    if n < 20:
        return 0.0, n, 0
    total = sum(steps)
    run, best, at = 0, 0.0, 0
    for i, v in enumerate(steps, 1):
        run += v
        dev = abs(run - total * i / n)
        if dev > best:
            best, at = dev, i
    return best / math.sqrt(n), n, at


def _mosaic_pvalue(aln, q, parents, permutations: int, seed: int) -> tuple:
    """Permutation p-value for the mosaic statistic.

    The sites are shuffled, which keeps how often the query matches each parent but destroys
    where those matches sit. A true mosaic is far less likely under that null; a sequence
    that is merely equidistant from two clades is not, which is why the earlier
    "does a switch reappear" test had no power - under permutation an equidistant sequence
    keeps switching, so a genuine recombinant scored p = 1."""
    import random
    if len(parents) < 2:
        return "", 0
    p1, p2 = parents[0], parents[1]
    qs, s1, s2 = aln[q], aln[p1], aln[p2]
    d1, d2 = [], []
    for a, b, c in zip(qs, s1, s2):
        if a in "ACGT" and b in "ACGT" and c in "ACGT":
            d1.append(int(a != b))
            d2.append(int(a != c))
    obs, n, _ = _mosaic_statistic(d1, d2)
    if n < 20 or obs == 0.0:
        return "", n
    rnd = random.Random(seed)
    idx = list(range(len(d1)))
    hits = 0
    for _ in range(permutations):
        rnd.shuffle(idx)
        pd1 = [d1[j] for j in idx]
        pd2 = [d2[j] for j in idx]
        stat, _, _ = _mosaic_statistic(pd1, pd2)
        hits += stat >= obs
    return round((hits + 1) / (permutations + 1), 4), n
