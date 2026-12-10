"""Incremental placement of new sequences on an existing tree, by maximum parsimony on a FIXED topology.

What it does. Given a tree (Newick, with branch lengths), the alignment its tips came from, and new sequences aligned to the
same columns, each new sequence is attached to the existing tree where it adds the fewest substitutions. The tree is not rebuilt.
Per sequence the output gives the attachment point, the pendant branch length (number of substitutions between the new sequence
and the point it attaches to, and the same divided by the alignment length), the number of equally parsimonious attachment points,
the substitutions themselves (site:from>to) and flags.

How. A Fitch down-pass and up-pass give, for every edge, the set of states compatible with an optimal reconstruction at that edge
(for a polytomy the set is the states held by most children). A new sequence adds one substitution at each site where its state is
not in that set, and nothing where it is (N, gaps and IUPAC codes are compatible with the states they stand for and are never
mismatches). The attachment with the smallest total is chosen; ties are counted and reported, and one is chosen by a fixed rule
(attach at a polytomy before splitting an edge, then the lowest node number).

What it is NOT. It is parsimony-based, not likelihood-based, and it is not UShER (different data structure, no mutation-annotated
tree, no equivalence is claimed). The topology and the existing branch lengths are fixed: a new sequence never changes the relationship
among old ones, the attachment point on an edge is its midpoint (not estimated), and the new tip's branch length is the pendant
substitution count divided by the number of alignment columns, not a maximum-likelihood length. It does not replace a full tree
(for example IQ-TREE): the more of the tree that was built by placement, the further it drifts from the tree a full analysis would give.
A periodic full rebuild is still advised. `rebuild_pct` is that advisory: rebuild when more than this percentage of the tips were
placed incrementally. The default (20) is a rule of thumb, not a validated cutoff.

Order matters. Sequences are placed one at a time and each is added to the tree before the next, so a later sequence can attach to
an earlier one. A different order can give a different tree when sequences are close to each other. The order used is recorded in
the table and the summary. Ambiguous sites count against a sequence only through the flag `insufficient` (too many of them to place
it); that sequence is reported but not placed.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import phylo, seqio

DEFAULT_MAX_AMBIGUOUS = 0.2      # default fraction of non-ACGT sites above which a sequence is not placed (a default, not a validated cutoff)
DEFAULT_REBUILD_PCT = 20.0       # default advisory: rebuild when more than this percentage of tips were placed incrementally (rule of thumb)
ORDERS = ("input", "name", "informative")
METHOD = "maximum parsimony placement on a fixed topology (Fitch sets); not UShER, not maximum likelihood"
NOTE = ("Parsimony-based placement on a fixed topology. The existing tree is not changed, attachment is at the midpoint of an edge, "
        "and new branch lengths are substitutions divided by alignment length. A periodic full rebuild is still advised. "
        "Order matters: each sequence is added before the next.")

_BITS = {"A": 1, "C": 2, "G": 4, "T": 8}
_IUPAC = {"R": 5, "Y": 10, "K": 12, "M": 3, "S": 6, "W": 9, "B": 14, "D": 13, "H": 11, "V": 7}
_LUT = np.full(256, 15, dtype=np.uint8)          # anything else (N, -, ?, ., *) is missing = compatible with every state
for _c, _m in {**_BITS, **_IUPAC, "U": 8}.items():
    _LUT[ord(_c)] = _m
    _LUT[ord(_c.lower())] = _m
_SINGLE = np.zeros(16, dtype=bool)
_SINGLE[[1, 2, 4, 8]] = True
_LOW = np.array([""] + [("A" if m & 1 else "C" if m & 2 else "G" if m & 4 else "T") for m in range(1, 16)])   # first state of a set


def encode(seq: str) -> np.ndarray:
    """Sequence -> one bit set per site (A=1, C=2, G=4, T=8; partial IUPAC = union; N, gap and unknown = all four)."""
    return _LUT[np.frombuffer(seq.encode("latin-1", "replace"), dtype=np.uint8)]


def _counts(sets: np.ndarray) -> np.ndarray:
    """(k, L) bit sets -> (4, L) number of sets that contain each state."""
    return np.stack([((sets >> b) & 1).sum(axis=0, dtype=np.int16) for b in range(4)])


def _vote(cnt: np.ndarray) -> np.ndarray:
    """(4, L) counts -> bit set of the states held by the most members (Fitch union/intersection for two members)."""
    mx = cnt.max(axis=0)
    out = np.zeros(cnt.shape[1], dtype=np.uint8)
    for b in range(4):
        out |= (cnt[b] == mx).astype(np.uint8) << b
    return out


def _bitcount(m: np.ndarray) -> np.ndarray:
    return np.stack([((m >> b) & 1).astype(np.int16) for b in range(4)])


class _Tree:
    """Arrays over node ids. Ids 0..n-1 follow the parse order (parents before children); inserted nodes get the next ids."""

    def __init__(self, root, nodes, aln: dict, cap_extra: int, L: int):
        n = len(nodes)
        cap = n + cap_extra
        self.L, self.n0 = L, n
        self.parent = [-1] * n
        self.children = [[] for _ in range(n)]
        self.length = [0.0] * n
        self.label = [""] * n
        self.new = [False] * n               # True for a sequence placed in this run
        self.split = [""] * n                # for an inserted internal node: the sequence whose placement created it
        for nd in nodes:
            if nd.parent is not None:
                self.parent[nd.idx] = nd.parent.idx
            self.children[nd.idx] = [c.idx for c in nd.children]
            self.length[nd.idx] = nd.length
            self.label[nd.idx] = nd.name
        self.root = root.idx
        self.ntips = [0] * n
        self.D = np.zeros((cap, L), dtype=np.uint8)      # Fitch down-pass set
        self.U = np.full((cap, L), 15, dtype=np.uint8)   # set from everything outside the subtree, seen from the edge above the node
        self.E = np.zeros((cap, L), dtype=np.uint8)      # set at the edge above the node
        self.F = np.zeros((cap, L), dtype=np.uint8)      # set at the node itself, used to attach as a further child of a polytomy
        self.tips: list = []
        for i in range(n - 1, -1, -1):
            ch = self.children[i]
            if not ch:
                self.ntips[i] = 1
                self.tips.append(i)
                self.D[i] = encode(aln[self.label[i]])
            else:
                self.ntips[i] = sum(self.ntips[c] for c in ch)
                self.D[i] = _vote(_counts(self.D[ch]))
        self.tips.sort()
        self.E[self.root] = self.D[self.root]
        self.refresh(self.root, force=True)

    # ------------------------------------------------------------------ set maintenance
    def _new_id(self) -> int:
        self.parent.append(-1)
        self.children.append([])
        self.length.append(0.0)
        self.label.append("")
        self.new.append(False)
        self.split.append("")
        self.ntips.append(0)
        return len(self.parent) - 1

    def refresh(self, n: int, force: bool = False):
        """Recompute, from node n downward, the up-sets and edge sets of its children (stopping where nothing changes)."""
        stack = [n]
        while stack:
            u = stack.pop()
            ch = self.children[u]
            if not ch:
                continue
            tot = _counts(self.D[ch])
            if u != self.root:
                tot = tot + _bitcount(self.U[u])
            self.F[u] = _vote(tot)
            for c in ch:
                up = _vote(tot - _bitcount(self.D[c]))
                changed = not np.array_equal(up, self.U[c])
                self.U[c] = up
                a, b = up, self.D[c]
                both = a & b
                self.E[c] = np.where(both != 0, both, a | b)
                if changed or force:
                    stack.append(c)
        self.E[self.root] = self.D[self.root]

    def _redown(self, start: int, start_changed: bool):
        """Recompute D upward from `start` until it stops changing; return the nodes touched (top last)."""
        path, node = [], start
        while node != -1:
            old = self.D[node].copy()
            self.D[node] = _vote(_counts(self.D[self.children[node]]))
            path.append(node)
            if not ((start_changed and node == start) or not np.array_equal(old, self.D[node])):
                break
            node = self.parent[node]
        return path

    def _bump_tips(self, node: int, by: int = 1):
        while node != -1:
            self.ntips[node] += by
            node = self.parent[node]

    def _repair(self, path: list):
        for n in reversed(path):
            self.refresh(n)

    # ------------------------------------------------------------------ insertion
    def insert_edge(self, v: int, name: str, x: np.ndarray, pend_len: float, zero: bool) -> int:
        """Attach a new tip on the edge above v (a new internal node splits the edge)."""
        p, w, t = self.parent[v], self._new_id(), self._new_id()
        lv = self.length[v]
        self.D[w] = 0
        self.D[t] = x
        self.parent[t] = w
        self.label[t] = name
        self.new[t] = True
        self.ntips[t] = 1
        self.split[w] = name
        self.children[w] = [v, t]
        self.parent[v] = w
        self.parent[w] = p
        if p == -1:
            self.root = w
            self.length[w] = 0.0
            self.length[v] = 0.0
        else:
            self.children[p][self.children[p].index(v)] = w
            self.length[w], self.length[v] = (lv, 0.0) if zero else (lv / 2.0, lv / 2.0)
        self.length[t] = 0.0 if zero else pend_len
        self.ntips[w] = self.ntips[v] + 1
        if p != -1:
            self._bump_tips(p)
        self.tips.append(t)
        self.D[w] = _vote(_counts(self.D[[v, t]]))
        path = self._redown(w, True) if p != -1 else [w]
        if p == -1:
            self.U[w] = 15
        self._repair(path)
        return t

    def insert_node(self, u: int, name: str, x: np.ndarray, pend_len: float) -> int:
        """Attach a new tip as a further child of u (u is a polytomy)."""
        t = self._new_id()
        self.D[t] = x
        self.parent[t] = u
        self.label[t] = name
        self.new[t] = True
        self.ntips[t] = 1
        self.length[t] = pend_len
        self.children[u].append(t)
        self._bump_tips(u)
        self.tips.append(t)
        self._repair(self._redown(u, False))
        return t

    # ------------------------------------------------------------------ queries
    def node_id(self, v: int) -> str:
        if not self.children[v]:
            return self.label[v]
        return f"split_{self.split[v]}" if self.split[v] else f"node{v}"

    def tip_examples(self, v: int, k: int = 3) -> str:
        out, stack = [], [v]
        while stack and len(out) < k:
            u = stack.pop()
            if not self.children[u]:
                out.append(self.label[u])
            else:
                stack.extend(reversed(self.children[u]))
        n = self.ntips[v]
        return ";".join(out) + (f";+{n - len(out)} more" if n > len(out) else "")

    def candidates(self):
        """(edge ids, polytomy ids). With a binary root its two edges are one unrooted edge: only the first is offered."""
        m = len(self.parent)
        edges = [v for v in range(m) if v != self.root and self.parent[v] != -1]
        rc = self.children[self.root]
        if len(rc) == 2:
            edges.remove(rc[1])
        else:
            edges.append(self.root)
        polys = [u for u in range(m) if len(self.children[u]) >= 3]
        return edges, polys

    def newick(self) -> str:
        out, stack = [], [(self.root, 0)]
        while stack:
            u, state = stack.pop()
            ch = self.children[u]
            if state == 0 and ch:
                out.append("(")
                stack.append((u, 1))
                for i, c in enumerate(reversed(ch)):
                    stack.append((c, 0))
                    if i < len(ch) - 1:
                        stack.append((-1, 2))
                continue
            if u == -1:
                out.append(",")
                continue
            if ch:
                out.append(")")
            name = self.label[u]
            if name:
                out.append(_quote(name))
            if u != self.root:
                out.append(":" + format(self.length[u], ".10g"))
        return "".join(out) + ";"


def _quote(name: str) -> str:
    return "'" + name.replace("'", "''") + "'" if any(c in name for c in " ,():;[]'") else name


# ---------------------------------------------------------------------------------------------- placement
class PlacementResult:
    def __init__(self, rows, newick, summary):
        self.rows, self.newick, self.summary = rows, newick, summary


def _sites(positions: np.ndarray, frm: np.ndarray, to: np.ndarray) -> list:
    """1-based site:from>to; `from` is the first state (A<C<G<T) of the set at the attachment point, `to` the first state of the new base."""
    return [f"{int(p) + 1}:{_LOW[a]}>{_LOW[b]}" for p, a, b in zip(positions, frm, to)]


def place(tree_text: str, aln: dict, new: dict, max_ambiguous: float = DEFAULT_MAX_AMBIGUOUS, order: str = "input",
          rebuild_pct: float = DEFAULT_REBUILD_PCT, already_placed: int = 0) -> PlacementResult:
    """Place the sequences in `new` ({name: aligned sequence}) on the tree. See the module docstring for what this is and is not."""
    if order not in ORDERS:
        raise ValueError(f"order must be one of {', '.join(ORDERS)}")
    if not 0 <= max_ambiguous <= 1:
        raise ValueError("max_ambiguous is a fraction between 0 and 1")
    root, nodes = phylo.parse_newick(tree_text)
    tip_names = [n.name for n in nodes if not n.children]
    if len(tip_names) < 2:
        raise ValueError("the tree needs at least 2 tips")
    if len(set(tip_names)) != len(tip_names):
        raise ValueError("the tree has duplicate tip names")
    missing = [t for t in tip_names if t not in aln]
    if missing:
        raise ValueError(f"{len(missing)} tree tip(s) are not in the alignment, e.g. {', '.join(missing[:3])}")
    L = len(aln[tip_names[0]])
    if L == 0:
        raise ValueError("the alignment is empty")
    for t in tip_names:
        if len(aln[t]) != L:
            raise ValueError(f"alignment sequences differ in length ({t}: {len(aln[t])} vs {L}); this is not an alignment")
    tipset = set(tip_names)
    enc = {k: encode(s) for k, s in new.items()}
    rows: list = []
    todo: list = []
    for k, s in new.items():
        if len(s) != L:
            raise ValueError(f"new sequence {k} has {len(s)} columns; the tree's alignment has {L}. Align it to the same columns first")
        if k in tipset:
            rows.append(dict(sequence=k, status="not_placed", flags="name_in_tree"))
        else:
            todo.append(k)
    amb = {k: int((~_SINGLE[enc[k]]).sum()) for k in todo}
    if order == "name":
        todo.sort()
    elif order == "informative":
        todo.sort(key=lambda k: (amb[k], k))
    ok = [k for k in todo if amb[k] / L <= max_ambiguous]
    tr = _Tree(root, nodes, aln, 2 * len(ok), L)
    rank = 0
    done = {r["sequence"] for r in rows}
    for k in todo:
        x = enc[k]
        row = dict(order=None, sequence=k, n_ambiguous_sites=amb[k], frac_ambiguous=round(amb[k] / L, 4), flags="")
        if amb[k] / L > max_ambiguous:
            row.update(status="not_placed", flags="insufficient")
            rows.append(row)
            continue
        rank += 1
        row["order"] = rank
        edges, polys = tr.candidates()
        # sites where some candidate disagrees with x: only there can any cost arise
        rows_e = tr.E[edges]
        common = np.bitwise_and.reduce(rows_e, axis=0)
        if polys:
            common = common & np.bitwise_and.reduce(tr.F[polys], axis=0)
        act = np.nonzero((x & common) == 0)[0]
        xa = x[act]
        ce = ((rows_e[:, act] & xa) == 0).sum(axis=1) if len(act) else np.zeros(len(edges), dtype=int)
        cp = ((tr.F[polys][:, act] & xa) == 0).sum(axis=1) if polys and len(act) else np.zeros(len(polys), dtype=int)
        best = int(min(ce.min(), cp.min() if len(cp) else ce.min()))
        tied = [("node", polys[i]) for i in np.nonzero(cp == best)[0]] if len(cp) else []
        tied += [("root" if edges[i] == tr.root else "edge", edges[i]) for i in np.nonzero(ce == best)[0]]
        worse = [int(c) for c in list(ce) + list(cp) if c > best]
        margin = (min(worse) - best) if worse else None
        tied.sort(key=lambda t: ({"node": 0, "edge": 1, "root": 2}[t[0]], t[1]))
        flags = []
        # identical: compatible with a tip at every site, so it goes in as a zero-length sibling of that tip
        tipids = np.array(tr.tips)
        same = (tr.D[tipids] == x).all(axis=1) if amb[k] == 0 else np.zeros(len(tipids), dtype=bool)
        ident = [tr.node_id(int(t)) for t in tipids[same]]
        kind, at = tied[0]
        zero = False
        if ident:
            kind, at, zero = "edge", int(tipids[same][0]), True
            flags.append("identical")
            tied, margin = [("edge", int(t)) for t in tipids[same]], None
            row["identical_to"] = ";".join(ident[:3]) + (f";+{len(ident) - 3} more" if len(ident) > 3 else "")
        if kind == "node":
            rowset = tr.F[at]
        elif kind == "root":
            rowset = tr.D[at]
        else:
            rowset = tr.E[at]
        pos = np.nonzero((x & rowset) == 0)[0]
        if zero:
            pos = pos[:0]          # an identical sequence shares the tip's own mutations: nothing separates it from its sibling
        muts = _sites(pos, rowset[pos], x[pos])
        npend = len(pos)
        if tr.new[at] and kind == "edge":
            flags.append("under_new_sequence")
        row.update(
            status="placed", attach_kind=("polytomy" if kind == "node" else "root_edge" if kind == "root" else "edge"),
            attach_node=tr.node_id(at), attach_tips=tr.tip_examples(at), attach_n_tips=tr.ntips[at],
            pendant_subs=npend, pendant_length=format(npend / L, ".6g"), n_equal_placements=len(tied),
            support_margin="" if margin is None else margin,
            confidence=("low" if len(tied) > 1 and not zero else "high" if zero or (margin is not None and margin >= 2) else "medium"),
            mutations=",".join(muts), flags=";".join(flags),
            alternatives=";".join(tr.node_id(a) for _, a in tied[:5]) + (f";+{len(tied) - 5} more" if len(tied) > 5 else ""))
        if kind == "node":
            tr.insert_node(at, k, x, npend / L)
        elif kind == "root":
            tr.insert_edge(at, k, x, npend / L, False)
        else:
            tr.insert_edge(at, k, x, npend / L, zero)
        done.add(k)
        rows.append(row)
    rows.sort(key=lambda r: (r.get("order") is None, r.get("order") or 0))
    placed = [r for r in rows if r["status"] == "placed"]
    n_new_total = already_placed + len(placed)
    total_tips = len(tip_names) + len(placed)
    pct = 100.0 * n_new_total / total_tips if total_tips else 0.0
    conf = {c: sum(1 for r in placed if r["confidence"] == c) for c in ("high", "medium", "low")}
    summary = dict(
        method=METHOD, note=NOTE,
        settings=dict(max_ambiguous=max_ambiguous, order=order, rebuild_pct=rebuild_pct, rebuild_pct_is="a default rule of thumb, not a validated cutoff",
                      already_placed=already_placed, alignment_columns=L),
        order_used=[r["sequence"] for r in placed],
        counts=dict(tree_tips=len(tip_names), new_sequences=len(new), placed=len(placed),
                    not_placed=len(rows) - len(placed), insufficient=sum(1 for r in rows if "insufficient" in r["flags"]),
                    name_in_tree=sum(1 for r in rows if "name_in_tree" in r["flags"]),
                    identical=sum(1 for r in placed if "identical" in r["flags"]),
                    unique_placement=sum(1 for r in placed if r["n_equal_placements"] == 1),
                    tied_placement=sum(1 for r in placed if r["n_equal_placements"] > 1),
                    root_edge=sum(1 for r in placed if r["attach_kind"] == "root_edge"),
                    confidence=conf, tips_after=total_tips),
        advisory=dict(placed_incrementally_pct=round(pct, 2), rebuild_pct=rebuild_pct, rebuild_advised=bool(pct > rebuild_pct),
                      text=(f"{pct:.1f}% of the tips were placed incrementally, above the {rebuild_pct:g}% rule of thumb: rebuild the tree in full."
                            if pct > rebuild_pct else
                            f"{pct:.1f}% of the tips were placed incrementally (rule of thumb: rebuild above {rebuild_pct:g}%, a default, not a validated cutoff).")))
    return PlacementResult(rows, tr.newick(), summary)


COLUMNS = ["order", "sequence", "status", "attach_kind", "attach_node", "attach_n_tips", "attach_tips", "pendant_subs", "pendant_length",
           "n_equal_placements", "support_margin", "confidence", "alternatives", "mutations", "n_ambiguous_sites", "frac_ambiguous",
           "identical_to", "flags"]


def write_outputs(res: PlacementResult, outdir, prefix: str = "") -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    paths = dict(table=out / f"{prefix}placements.tsv", tree=out / f"{prefix}placed.nwk", summary=out / f"{prefix}placement_summary.json")
    with open(paths["table"], "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in res.rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in COLUMNS) + "\n")
    paths["tree"].write_text(res.newick + "\n", encoding="utf-8")
    paths["summary"].write_text(json.dumps(res.summary, indent=1), encoding="utf-8")
    return {k: str(v) for k, v in paths.items()}


def place_files(tree_path, aln_path, new_path, outdir, prefix: str = "", **kw) -> tuple:
    res = place(Path(tree_path).read_text(encoding="utf-8", errors="replace"), seqio.read_fasta(aln_path), seqio.read_fasta(new_path), **kw)
    return res, write_outputs(res, outdir, prefix)
