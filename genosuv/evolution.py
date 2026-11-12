"""Evolutionary screens: NJ trees, S-vs-L topology discordance (reassortment screen), recombination screen.

These are SCREENS for prioritising samples. Reassortment/recombination calls need confirmation
(read-level inspection, dedicated tools such as RDP5/GARD) because assembly chimeras mimic both."""
from __future__ import annotations

import math


# ---------------------------------------------------------------- distances / trees
def jc_matrix(aln: dict, ids: list | None = None):
    """Jukes-Cantor distances with pairwise deletion of non-ACGT. Returns (ids, dict-of-dict)."""
    ids = ids or list(aln)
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


def rf_distance(t1: Node, t2: Node) -> dict:
    shared = set(t1.leaves()) & set(t2.leaves())
    if len(shared) < 4:
        return {"shared": len(shared), "rf": None, "normalised_rf": None}
    a, b = splits(t1, shared), splits(t2, shared)
    rf = len(a ^ b)
    denom = len(a) + len(b)
    return {"shared": len(shared), "rf": rf, "normalised_rf": round(rf / denom, 4) if denom else 0.0}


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
        if len(nS) < min_neighbours and len(nL) < min_neighbours:
            flag, jac = "uninformative", ""
        else:
            jac = len(nS & nL) / len(nS | nL)
            flag = "candidate_reassortant" if jac < flag_below else "concordant"
        rows.append({"sample": i, "n_S_close": len(nS), "n_L_close": len(nL),
                     "jaccard_S_vs_L_close": round(jac, 3) if jac != "" else "",
                     "S_close": ",".join(sorted(nS))[:200], "L_close": ",".join(sorted(nL))[:200], "flag": flag,
                     "note": "screen only; confirm with independent S/L trees and read-level checks"})
    return rows


def tree_discordance(aln_s: dict, aln_l: dict) -> dict:
    S = {strip_seg(i): s for i, s in aln_s.items()}
    L = {strip_seg(i): s for i, s in aln_l.items()}
    ids = sorted(set(S) & set(L))
    ts = neighbor_joining(*jc_matrix(S, ids))
    tl = neighbor_joining(*jc_matrix(L, ids))
    return rf_distance(ts, tl)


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
                min_separation: float = 0.05, min_margin: int = 3, max_window_pdist: float = 0.08) -> list:
    """Window-wise nearest-relative switching.

    Sequences are grouped around greedy representatives (pdist <= rep_threshold). For each query the candidates are
    the other groups' representatives plus up to two members of its own group. Per window the nearest candidate is
    recorded when it beats the runner-up by >= min_margin differences and lies within max_window_pdist. A query is
    flagged when two supported windows pick candidates separated by >= min_separation across the full length."""
    ids = list(aln)
    reps: list = []
    group: dict = {}
    for i in ids:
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
        flag, detail = "no_evidence", ""
        for x in range(len(calls)):
            for y in range(x + 1, len(calls)):
                if calls[x][1] != calls[y][1] and sep(calls[x][1], calls[y][1]) >= min_separation:
                    flag = "candidate_recombinant"
                    detail = f"window@{calls[x][0] + 1}->{calls[x][1]}; window@{calls[y][0] + 1}->{calls[y][1]}"
                    break
            if flag != "no_evidence":
                break
        rows.append({"sample": q, "supported_windows": len(calls), "flag": flag, "evidence": detail,
                     "note": "screen only; validate with RDP5/GARD and read-level inspection (chimeric assemblies mimic recombination)"})
    return rows
