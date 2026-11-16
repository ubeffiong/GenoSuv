"""Tree- and distance-based analyses that need no external tool: temporal (clock) signal,
Mantel test for isolation by distance, onset-interval summaries for genetically close pairs,
and the input check that must pass before a BEAST analysis is worth running.

What these are NOT: none of them is a dated phylogeny, a phylogeographic model or a transmission
model. They answer the questions that decide whether those heavier analyses are justified:

* Is there temporal signal (does divergence from the root grow with sampling date)?
  Without it a BEAST/TreeTime rate and tMRCA come from the prior, not from the data.
* Is genetic distance associated with geographic distance?
* How far apart in time are the onsets of genetically close cases?
"""
from __future__ import annotations

import datetime as dt
import math
import random
import re

import numpy as np


# ---------------------------------------------------------------- dates
def decimal_year(s):
    """'2023-05-14' -> 2023.36; 'YYYY-MM' -> mid-month (flagged approximate); anything else -> None.

    Returns (year, approximate)."""
    s = (s or "").strip()
    m = re.fullmatch(r"(\d{4})-(\d{2})-(\d{2})", s)
    approx = False
    if m:
        try:
            d = dt.date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
        except ValueError:
            return None
    else:
        m = re.fullmatch(r"(\d{4})-(\d{2})", s)
        if not m:
            return None
        try:
            d = dt.date(int(m.group(1)), int(m.group(2)), 15)
        except ValueError:
            return None
        approx = True
    start, end = dt.date(d.year, 1, 1), dt.date(d.year + 1, 1, 1)
    return d.year + (d - start).days / (end - start).days, approx


# ---------------------------------------------------------------- Newick
class _Node:
    __slots__ = ("name", "length", "parent", "children", "idx")

    def __init__(self, parent=None):
        self.name, self.length, self.parent, self.children, self.idx = "", 0.0, parent, [], -1


def parse_newick(text: str):
    """Newick -> (root, nodes). Handles quoted names, [comments], internal labels (support values)
    and a missing branch length (0). Raises ValueError on malformed input."""
    s = re.sub(r"\[[^\]]*\]", "", text or "").strip()
    if not s.endswith(";"):
        s += ";"
    s = s[:-1].strip()
    if not s or s[0] != "(":
        raise ValueError("not a Newick tree with at least one clade")
    nodes: list = []

    def new(parent):
        n = _Node(parent)
        n.idx = len(nodes)
        nodes.append(n)
        if parent is not None:
            parent.children.append(n)
        return n

    i = 0

    def label_and_length(cur):
        nonlocal i
        if i < len(s) and s[i] == "'":
            j = s.index("'", i + 1)
            cur.name = s[i + 1:j]
            i = j + 1
        else:
            j = i
            while j < len(s) and s[j] not in "(),:;":
                j += 1
            cur.name = s[i:j].strip()
            i = j
        if i < len(s) and s[i] == ":":
            j = i + 1
            while j < len(s) and s[j] not in "(),;":
                j += 1
            try:
                cur.length = float(s[i + 1:j])
            except ValueError:
                raise ValueError(f"bad branch length {s[i + 1:j]!r}")
            i = j

    root = new(None)
    cur = new(root)
    i = 1
    while i < len(s):
        c = s[i]
        if c == "(":
            cur = new(cur)
            i += 1
        elif c == ",":
            cur = new(cur.parent)
            i += 1
        elif c == ")":
            cur = cur.parent
            if cur is None:
                raise ValueError("unbalanced parentheses")
            i += 1
            label_and_length(cur)
        else:
            label_and_length(cur)
    if cur is not root:
        raise ValueError("unbalanced parentheses")
    return root, nodes


# ---------------------------------------------------------------- root-to-tip regression
def _tip_distances(nodes, tips):
    """(N, T) patristic distance from every node to every tip, by BFS from each tip."""
    adj = [[] for _ in nodes]
    for n in nodes:
        if n.parent is not None:
            adj[n.idx].append((n.parent.idx, n.length))
            adj[n.parent.idx].append((n.idx, n.length))
    out = np.zeros((len(nodes), len(tips)))
    for t, tip in enumerate(tips):
        dist = {tip.idx: 0.0}
        stack = [tip.idx]
        while stack:
            u = stack.pop()
            for v, w in adj[u]:
                if v not in dist:
                    dist[v] = dist[u] + w
                    stack.append(v)
        for v, d in dist.items():
            out[v, t] = d
    return out


def _below(nodes, tips):
    """(N, T) boolean: tip t lies below node n in the tree as parsed."""
    b = np.zeros((len(nodes), len(tips)), bool)
    for t, tip in enumerate(tips):
        n = tip
        while n is not None:
            b[n.idx, t] = True
            n = n.parent
    return b


def _best_root(nodes, dnt, below, y, grid):
    """Best-fitting root (highest signed correlation of root-to-tip distance with date) over every
    branch and `grid` positions along it. Returns (r, node_idx, x, slope, intercept)."""
    yc = y - y.mean()
    ss_y = float((yc ** 2).sum())
    best = (-2.0, -1, 0.0, 0.0, 0.0)
    for n in nodes:
        if n.parent is None:
            continue
        L = n.length
        xs = np.linspace(0.0, L, grid) if L > 0 else np.zeros(1)
        D = np.where(below[n.idx][None, :], dnt[n.idx][None, :] + xs[:, None],
                     dnt[n.parent.idx][None, :] + (L - xs)[:, None])
        Dm = D - D.mean(axis=1, keepdims=True)
        sd = np.sqrt((Dm ** 2).sum(axis=1))
        cov = Dm @ yc
        with np.errstate(divide="ignore", invalid="ignore"):
            r = cov / (sd * math.sqrt(ss_y))
        r = np.where(np.isfinite(r), r, -2.0)
        j = int(np.argmax(r))
        if r[j] > best[0]:
            slope = float(cov[j] / ss_y)
            best = (float(r[j]), n.idx, float(xs[j]), slope, float(D[j].mean() - slope * y.mean()))
    return best


def clock_signal(tree_text: str, dates: dict, min_tips: int = 10, permutations: int = 200, grid: int = 9,
                 seed: int = 1, exclude=lambda name: False) -> dict:
    """Root-to-tip regression with a best-fitting root and a date-randomisation p-value.

    dates: tip name -> 'YYYY-MM-DD' / 'YYYY-MM'. Tips without a usable date, and tips for which
    `exclude(name)` is true (for example public references), are left out.

    Result keys: n_tips, date_span_years, r, r2, rate_subs_per_site_per_year, tmrca_year,
    p_randomisation, approx_dates, tips (per-tip table), verdict and caveats.

    The p-value re-optimises the root after every date shuffle, so it is not inflated by
    picking the best root on the real data. A rate and tMRCA from this regression are rough:
    they describe the pattern in a single ML tree, they are not a dated-tree estimate."""
    root, nodes = parse_newick(tree_text)
    leaves = [n for n in nodes if not n.children and n.name]
    rows, approx = [], 0
    for lf in leaves:
        if exclude(lf.name):
            continue
        d = decimal_year(dates.get(lf.name) or dates.get(lf.name.split("|")[0]))
        if d is None:
            continue
        rows.append((lf, d[0]))
        approx += int(d[1])
    res = {"n_tips_in_tree": len(leaves), "n_tips": len(rows), "approx_dates": approx}
    if len(rows) < min_tips:
        res.update(verdict="INSUFFICIENT_TIPS",
                   note=f"{len(rows)} tips with a usable date; at least {min_tips} are needed")
        return res
    y = np.array([d for _, d in rows])
    span = float(y.max() - y.min())
    res["date_span_years"] = round(span, 3)
    if span < 1e-6:
        res.update(verdict="NO_DATE_VARIATION", note="every tip has the same date")
        return res
    tips = [lf for lf, _ in rows]
    dnt = _tip_distances(nodes, tips)
    below = _below(nodes, tips)
    r, ni, x, slope, icpt = _best_root(nodes, dnt, below, y, grid)
    if ni < 0:
        res.update(verdict="NO_VARIATION", note="no branch length variation to regress")
        return res
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(permutations):
        rp = _best_root(nodes, dnt, below, rng.permutation(y), grid)[0]
        ge += int(rp >= r)
    p = (ge + 1) / (permutations + 1)
    node = nodes[ni]
    n = node
    L = node.length
    res.update(r=round(r, 4), r2=round(r * r, 4), rate_subs_per_site_per_year=slope,
               tmrca_year=(-icpt / slope) if slope > 0 else None, p_randomisation=round(p, 4),
               permutations=permutations, root_on_branch=node.name or f"internal_{node.idx}",
               root_position_fraction=round(x / L, 3) if L > 0 else 0.0)
    # per-tip table on the best root
    d_tip = np.where(below[ni], dnt[ni] + x, dnt[node.parent.idx] + (L - x))
    res["tips"] = [{"tip": lf.name, "date": round(float(yy), 4), "root_to_tip": round(float(dd), 8),
                    "residual": round(float(dd - (icpt + slope * yy)), 8)}
                   for lf, yy, dd in zip(tips, y, d_tip)]
    if r > 0 and p <= 0.05:
        res["verdict"] = "TEMPORAL_SIGNAL"
    elif r > 0:
        res["verdict"] = "WEAK_OR_NO_SIGNAL"
    else:
        res["verdict"] = "NO_SIGNAL"
    res["caveats"] = ("root-to-tip regression on a single maximum-likelihood tree: tips are not independent "
                      "(shared ancestry), so R2 describes the pattern and only the randomisation p-value "
                      "tests it; a rate or tMRCA from it is a rough guide, not a dated-tree estimate. "
                      "A short sampling window (here %.2f years) gives wide uncertainty whatever p is." % span)
    return res


# ---------------------------------------------------------------- Mantel
def _rank(a: np.ndarray) -> np.ndarray:
    """Average ranks (ties share the mean rank)."""
    order = np.argsort(a, kind="stable")
    ranks = np.empty(len(a), float)
    ranks[order] = np.arange(len(a))
    s = a[order]
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = (i + j) / 2.0
        i = j + 1
    return ranks


def _corr(a: np.ndarray, b: np.ndarray) -> float:
    a = a - a.mean()
    b = b - b.mean()
    den = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    return float((a * b).sum() / den) if den > 0 else float("nan")


def mantel(A: np.ndarray, B: np.ndarray, permutations: int = 999, method: str = "pearson", seed: int = 1) -> dict:
    """Mantel test between two symmetric distance matrices.

    Rows/columns of B are permuted together (labels permuted, not pairs), which is what keeps the
    test valid despite the pairs being non-independent. NaN entries (pairs that could not be
    compared) are dropped from each permutation's correlation. p_one_sided tests r >= observed
    (distance increasing with the second matrix, as isolation by distance predicts)."""
    A = np.asarray(A, float)
    B = np.asarray(B, float)
    n = A.shape[0]
    if A.shape != B.shape or A.shape[0] != A.shape[1]:
        raise ValueError("matrices must be square and the same size")
    if n < 4:
        return {"n": n, "r": float("nan"), "note": "at least 4 samples are needed"}
    iu = np.triu_indices(n, 1)

    def stat(Bp):
        a, b = A[iu], Bp[iu]
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() < 3:
            return float("nan"), int(ok.sum())
        a, b = a[ok], b[ok]
        if method == "spearman":
            a, b = _rank(a), _rank(b)
        return _corr(a, b), int(ok.sum())

    r, npairs = stat(B)
    rng = np.random.default_rng(seed)
    ge = le = 0
    for _ in range(permutations):
        perm = rng.permutation(n)
        rp, _ = stat(B[np.ix_(perm, perm)])
        if rp == rp:
            ge += int(rp >= r)
            le += int(rp <= r)
    return {"n": n, "pairs": npairs, "r": round(r, 4) if r == r else r, "method": method,
            "permutations": permutations,
            "p_one_sided": round((ge + 1) / (permutations + 1), 4),
            "p_two_sided": round(min(1.0, 2 * (min(ge, le) + 1) / (permutations + 1)), 4)}


def haversine_km(lat1, lon1, lat2, lon2) -> float:
    p = math.pi / 180
    a = (math.sin((lat2 - lat1) * p / 2) ** 2
         + math.cos(lat1 * p) * math.cos(lat2 * p) * math.sin((lon2 - lon1) * p / 2) ** 2)
    return 2 * 6371.0088 * math.asin(math.sqrt(a))


def geo_matrix(places: list, coords: dict | None = None) -> tuple:
    """(matrix, kind). With coordinates {place: (lat, lon)}: great-circle km. Without: 0 for the
    same place, 1 otherwise (a categorical 'same place?' matrix). Samples with an unknown place
    (or one missing from coords) get NaN against everyone, so they drop out of the test."""
    n = len(places)
    M = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(n):
            a, b = places[i], places[j]
            if not a or not b:
                continue
            if coords is not None:
                if a not in coords or b not in coords:
                    continue
                M[i, j] = haversine_km(*coords[a], *coords[b])
            else:
                M[i, j] = 0.0 if a == b else 1.0
    return M, ("great-circle km" if coords is not None else "same place (0) / different place (1)")


def date_matrix(dates: list) -> np.ndarray:
    """Absolute difference in decimal years; NaN where a date is missing."""
    v = [decimal_year(d)[0] if decimal_year(d) else float("nan") for d in dates]
    a = np.array(v, float)
    return np.abs(a[:, None] - a[None, :])


# ---------------------------------------------------------------- onset intervals of close pairs
def onset_intervals(pairs: list, meta_by_id: dict, max_snps: int) -> dict:
    """Days between the ONSET dates of genetically close pairs (usable pairs at <= max_snps).

    This is a descriptive summary, not a serial interval: the direction of any transmission is
    unknown (so the interval is absolute), genetic closeness does not imply a case-to-case link
    (Lassa cases frequently share a rodent source), and unobserved intermediate cases are
    invisible. Treat it as temporal clustering of similar genomes."""
    days = []
    for p in pairs:
        if not int(p.get("usable", 1)) or p["snps"] > max_snps:
            continue
        a = decimal_year((meta_by_id.get(p["a"]) or {}).get("onset_date", ""))
        b = decimal_year((meta_by_id.get(p["b"]) or {}).get("onset_date", ""))
        if a and b and not a[1] and not b[1]:
            days.append(abs(a[0] - b[0]) * 365.25)
    res = {"max_snps": max_snps, "pairs_with_onset": len(days)}
    if len(days) < 5:
        res["note"] = "fewer than 5 close pairs have both onset dates: no summary"
        return res
    d = sorted(days)

    def q(f):
        k = f * (len(d) - 1)
        lo, hi = int(math.floor(k)), int(math.ceil(k))
        return d[lo] + (d[hi] - d[lo]) * (k - lo)
    res.update(median_days=round(q(0.5), 1), q1_days=round(q(0.25), 1), q3_days=round(q(0.75), 1),
               max_days=round(d[-1], 1),
               pct_within_21_days=round(100 * sum(1 for x in d if x <= 21) / len(d), 1),
               pct_within_60_days=round(100 * sum(1 for x in d if x <= 60) / len(d), 1),
               caveat="absolute onset difference between genetically close pairs; not a serial interval "
                      "(direction unknown, common rodent source cannot be excluded)")
    return res


# ---------------------------------------------------------------- BEAST input gate
def beast_input(aln: dict, dates: dict, clock: dict | None, min_tips: int = 10, require_signal: bool = True) -> dict:
    """Prepare tip-dated input for BEAST and say whether the analysis is justified.

    Returns {'fasta': {label: seq}, 'traits': [...], 'warnings': [...], 'ready': bool}.
    Tip labels are '<id>|<YYYY-MM-DD>' (the form BEAST's date-from-name guesser reads); samples
    without a full calendar date are omitted - BEAST can sample uncertain dates, but only when
    the XML says so, and silently inventing a day would be worse than leaving the sample out."""
    fasta, traits, warnings, skipped = {}, [], [], 0
    for k, seq in aln.items():
        sid = k.split("|")[0]
        raw = dates.get(k) or dates.get(sid) or ""
        d = decimal_year(raw)
        if not d or d[1]:
            skipped += 1
            continue
        label = f"{sid}|{raw}"
        fasta[label] = seq
        traits.append({"label": label, "date": raw, "decimal_year": round(d[0], 4)})
    if skipped:
        warnings.append(f"{skipped} sequence(s) left out: no full calendar date (YYYY-MM-DD)")
    ready = True
    if len(fasta) < min_tips:
        warnings.append(f"only {len(fasta)} dated sequences (need at least {min_tips})")
        ready = False
    if clock is None:
        warnings.append("no clock-signal result supplied: run `genosuv clock-signal` first")
        if require_signal:
            ready = False
    elif clock.get("verdict") != "TEMPORAL_SIGNAL":
        warnings.append(f"temporal signal not supported ({clock.get('verdict')}): a BEAST rate and tMRCA would "
                        "come from the prior, not from these data")
        if require_signal:
            ready = False
    return {"fasta": fasta, "traits": traits, "warnings": warnings, "ready": ready}


# ---------------------------------------------------------------- places on a tree: parsimony
def fitch_states(root, nodes, tip_states: dict, prefer: str | None = None) -> dict:
    """Fitch parsimony over a discrete trait (a place) on an unrooted-but-stored-rooted tree.

    Returns {'states': {node index: the resolved state}, 'changes': n, 'root': the root's state,
    'transitions': Counter((from, to)) along the edges, 'introductions': {place: how many edges enter it}}.

    A change counted here is a change along a branch of ONE tree: the fewest the topology can be explained
    with. It is not a transmission event and not a measured migration rate. A tip whose state is unknown
    contributes nothing: it takes whatever its neighbours imply rather than inventing a place.

    `prefer` breaks ties the reconstruction cannot settle, which matters when the states are not symmetric:
    with carrier and non-carrier, preferring the non-carrier keeps it from quietly deciding that the ancestor
    already carried the change. Without it, ties fall alphabetically.
    """
    from collections import Counter as _Counter

    sets: dict = {}
    order = []

    def down(node):
        order.append(node)
        kids = [k for k in node.children]
        if not kids:
            st = tip_states.get(node.name)
            sets[node.idx] = {st} if st else set()
            return sets[node.idx]
        got = [down(k) for k in kids]
        useful = [g for g in got if g]
        if not useful:
            sets[node.idx] = set()
            return sets[node.idx]
        inter = set.intersection(*useful)
        sets[node.idx] = inter if inter else set().union(*useful)
        return sets[node.idx]

    down(root)
    states: dict = {}

    def up(node, parent_state=None):
        options = sets.get(node.idx) or (set() if parent_state is None else {parent_state})
        if parent_state is not None and parent_state in options:
            states[node.idx] = parent_state
        elif options:
            states[node.idx] = prefer if (prefer is not None and prefer in options) else sorted(options)[0]
        else:
            states[node.idx] = parent_state
        for kid in node.children:
            up(kid, states[node.idx])

    up(root)
    transitions = _Counter()
    changes = 0
    for node in nodes:
        if node.parent is None:
            continue
        a, b = states.get(node.parent.idx), states.get(node.idx)
        if a and b and a != b:
            changes += 1
            transitions[(a, b)] += 1
    introductions = _Counter()
    for (_, to), n in transitions.items():
        introductions[to] += n
    for place in {s for s in states.values() if s}:
        introductions.setdefault(place, 0)
    root_state = states.get(root.idx)
    if root_state:
        introductions[root_state] += 1                 # the place the tree starts in is itself one origin
    return {"states": states, "changes": changes, "root": root_state,
            "transitions": transitions, "introductions": dict(introductions)}


def fitch_subsample(root, nodes, tip_states: dict, per_place: int, replicates: int = 20, seed: int = 7, prefer: str | None = None) -> dict:
    """Repeat the parsimony reconstruction on subsamples balanced across places.

    Sampling effort drives every place-based result: a place that was sequenced more looks like a source.
    Here each replicate keeps at most `per_place` tips from each place, so every place enters with the same
    weight, and the result reports how often each transition and each root place survives that.
    """
    import random as _random
    from collections import Counter as _Counter

    rng = _random.Random(seed)
    by_place: dict = {}
    for name, state in tip_states.items():
        if state:
            by_place.setdefault(state, []).append(name)
    if len(by_place) < 2:
        return {"replicates": 0, "per_place": per_place, "transitions": {}, "roots": {}}
    seen_t, seen_r = _Counter(), _Counter()
    done = 0
    for _ in range(replicates):
        keep = set()
        for place, names in by_place.items():
            keep.update(rng.sample(names, min(per_place, len(names))))
        sub = {n: s for n, s in tip_states.items() if n in keep}
        if len({s for s in sub.values() if s}) < 2:
            continue
        got = fitch_states(root, nodes, sub, prefer=prefer)
        done += 1
        for pair in got["transitions"]:
            seen_t[pair] += 1
        if got["root"]:
            seen_r[got["root"]] += 1
    return {"replicates": done, "per_place": per_place,
            "transitions": {f"{a}→{b}": n / done for (a, b), n in seen_t.items()} if done else {},
            "roots": {p: n / done for p, n in seen_r.items()} if done else {}}
