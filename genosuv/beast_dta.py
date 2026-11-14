"""Discrete-trait analysis (DTA) on a place trait with BEAST 1.10: XML support, summary and honest framing.

What the analysis is: the place of each sample is treated as a character that evolves along the same (time-scaled) tree by an
asymmetric continuous-time Markov chain. BSSVS (Bayesian stochastic search variable selection) switches each of the K(K-1) rates
on or off with an indicator, so a route is "supported" only when the data need it. Markov jumps count the expected number of
place-to-place changes along the branches.

What it is NOT (and the outputs say so):
  * It infers where lineages WERE, conditional on the places that were SAMPLED. Places that were sampled more, or sampled at all,
    attract ancestral states and routes: sampling bias distorts every number here.
  * A Bayes factor describes support for including a rate under the BSSVS prior. It is not the strength of a transmission route and
    says nothing about the direction of spread beyond "the data favour a change from A to B on the tree".
  * No "discrete-trait versus panmictic null" Bayes factor is produced: that needs marginal-likelihood estimation (path or stepping
    stone sampling), which is not implemented. Use the permutation test of `genosuv phylogeo` for "do places cluster on the tree".

BSSVS Bayes factor. With p = posterior probability that the indicator is 1 (mean of the sampled indicator) and q = prior probability
that it is 1,
        BF = [p / (1 - p)] / [q / (1 - q)].
q comes from the prior used in the XML: the number of non-zero rates k has the density Poisson(k - (K - 1); mean ln 2) for each
CONFIGURATION of indicators (BEAST evaluates the Poisson prior on the sum of indicators for the one configuration it is in), and
configurations whose rate graph is not strongly connected are excluded. So P(config) is proportional to Pois(k - (K-1)) over the
strongly connected configurations and
        q = E[k] / (K (K - 1)) = sum_c P(c) k(c) / (K (K-1)),
which `bssvs_prior_inclusion` computes by enumerating the configurations (exact for K <= 5; for larger K the connectivity
restriction is ignored and q is an approximation, flagged in the notes). That BEAST also rejects non-strongly-connected
configurations was NOT verified in the BEAST source here; the prior-only check in tests/test_beast_dta.py (real BEAST, no data) compares the
sampled prior inclusion with this q, and the documented value is the one that matched.
"""
from __future__ import annotations

import csv
import itertools
import math
import re
from pathlib import Path

import numpy as np

from . import beast, phylogeo

CODE_RX = re.compile(r"[^A-Za-z0-9_]+")
TRAITS = ("none", "state", "region", "lga", "lineage")
POISSON_MEAN = math.log(2)
MAX_EXACT_K = 5


# ---------------------------------------------------------------- trait preparation
def dta_trait(tips: list, table_rows: list, column: str, min_tips: int = 5, bssvs: bool = True, jumps: bool = True) -> dict:
    """Build the trait description for build_xml(). Places with fewer tips than `min_tips` are pooled as 'Other' (as in phylogeo).

    Returns {ready, reason, states(codes), labels{code: place}, by_taxon{taxon: code or None}, pooled, bssvs, jumps}."""
    raw = {r.get("sample_id"): (r.get(column) or "") for r in table_rows if r.get("sample_id")}
    assigned, states, pooled = phylogeo.assign_states([t["taxon"] for t in tips], raw, min_tips)
    known = sum(1 for v in assigned.values() if v)
    out = {"ready": False, "reason": "", "pooled": pooled, "bssvs": bssvs, "jumps": jumps, "column": column}
    if known < 4:
        out["reason"] = f"only {known} sample(s) have a value for '{column}': at least 4 are needed"
        return out
    if len(states) < 2:
        out["reason"] = (f"fewer than two places have at least {min_tips} samples (after pooling the rest as 'Other'): there is nothing to reconstruct. "
                         f"Lower the minimum samples per place or use a coarser trait")
        return out
    codes, labels, used = {}, {}, set()
    for st in states:
        c = CODE_RX.sub("_", st).strip("_") or "X"
        while c in used:
            c += "_"
        used.add(c)
        codes[st], labels[c] = c, st
    out.update(ready=True, states=[codes[s] for s in states], labels=labels,
               by_taxon={k: (codes[v] if v else None) for k, v in assigned.items()})
    return out


# ---------------------------------------------------------------- BSSVS prior
def _strongly_connected(adj: np.ndarray) -> np.ndarray:
    """adj: (n_configs, K, K) bool. True where the digraph is strongly connected (reachability by repeated squaring)."""
    K = adj.shape[1]
    reach = adj | np.eye(K, dtype=bool)[None]
    for _ in range(max(1, math.ceil(math.log2(max(K, 2))))):
        reach = np.einsum("nij,njk->nik", reach.astype(np.uint8), reach.astype(np.uint8)) > 0
    return reach.all(axis=(1, 2))


def bssvs_prior_inclusion(K: int, mean: float = POISSON_MEAN) -> dict:
    """Prior probability q that one given indicator is 1, and the prior distribution of the number of non-zero rates (see module docstring)."""
    R = K * (K - 1)
    off = K - 1
    if K < 2:
        raise ValueError("need at least two places")
    if K <= MAX_EXACT_K:
        n = 1 << R
        idx = np.arange(n, dtype=np.int64)
        bits = ((idx[:, None] >> np.arange(R)) & 1).astype(bool)             # (n, R)
        adj = np.zeros((n, K, K), dtype=bool)
        pairs = [(i, j) for i in range(K) for j in range(K) if i != j]
        for b, (i, j) in enumerate(pairs):
            adj[:, i, j] = bits[:, b]
        ok = _strongly_connected(adj)
        k = bits.sum(axis=1)
        w = np.where(ok & (k >= off), np.exp(-mean + (k - off) * math.log(mean) - np.array([math.lgamma(x - off + 1) if x >= off else 0.0 for x in range(R + 1)])[k]), 0.0)
        w = w / w.sum()
        q = float((w * k).sum() / R)
        dist = {int(c): float(w[k == c].sum()) for c in range(R + 1) if (k == c).any() and w[k == c].sum() > 0}
        return {"q": q, "exact": True, "k_distribution": dist, "expected_k": q * R}
    ks = np.arange(off, R + 1)
    wk = np.array([math.exp(-mean + (c - off) * math.log(mean) - math.lgamma(c - off + 1)) * math.comb(R, int(c)) for c in ks])
    wk = wk / wk.sum()
    q = float((wk * ks).sum() / R)
    return {"q": q, "exact": False, "k_distribution": {int(c): float(x) for c, x in zip(ks, wk)}, "expected_k": q * R}


def bayes_factor(p: float, q: float, n: int) -> float:
    """BSSVS Bayes factor from the posterior inclusion probability p (clipped to [1/(2n), 1-1/(2n)] so 0 and 1 give a finite, honest bound)
    and the prior inclusion probability q."""
    e = 1.0 / (2.0 * max(n, 1))
    p = min(max(p, e), 1 - e)
    return (p / (1 - p)) / (q / (1 - q))


# ---------------------------------------------------------------- BEAST tree files
class _T:
    __slots__ = ("kids", "name", "length", "loc", "mask", "height")

    def __init__(self):
        self.kids, self.name, self.length, self.loc, self.mask, self.height = [], None, 0.0, None, 0, 0.0


def _parse_one(s: str, trans: dict, bit: dict):
    """Annotated Newick of one BEAST tree -> root node. Annotations are [&key=value,...]; only `location` is kept."""
    i, n = 0, len(s)
    root = _T()
    stack, cur = [], root
    while i < n:
        ch = s[i]
        if ch == "(":
            kid = _T()
            cur.kids.append(kid)
            stack.append(cur)
            cur = kid
            i += 1
        elif ch == ",":
            cur = stack[-1]
            kid = _T()
            cur.kids.append(kid)
            cur = kid
            i += 1
        elif ch == ")":
            cur = stack.pop()
            i += 1
        elif ch == "[":
            j = s.index("]", i)
            m = re.search(r'location="?([^",\]]+)"?', s[i:j + 1])
            if m:
                cur.loc = m.group(1)
            i = j + 1
        elif ch == ":":
            m = re.match(r":([0-9.eE+-]+)", s[i:])
            cur.length = float(m.group(1))
            i += m.end()
        elif ch == ";":
            break
        else:
            m = re.match(r"[^,()\[\]:;]+", s[i:])
            if not m:
                i += 1
                continue
            tok = m.group(0).strip()
            cur.name = trans.get(tok, tok)
            i += m.end()
    return root


def read_trees(path, tips: list, burnin: float = 0.1, max_trees: int = 1000):
    """Yield (root, tip_bit) for each posterior tree after burn-in (thinned to at most max_trees). tips: [{taxon, date}] in XML order (ids t1..tn)."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    trans = {}
    m = re.search(r"translate\s*(.*?);", text, re.S | re.I)
    if m:
        for a, b in re.findall(r"(\S+)\s+([^,\s;]+)\s*,?", m.group(1)):
            trans[a] = b
    idx = {f"t{i + 1}": i for i, t in enumerate(tips)}
    lines = [ln for ln in text.splitlines() if ln.lstrip().lower().startswith("tree ")]
    drop = int(len(lines) * burnin)
    lines = lines[drop:]
    if len(lines) > max_trees:
        sel = np.linspace(0, len(lines) - 1, max_trees).round().astype(int)
        lines = [lines[i] for i in sel]
    maxd = max(t["date"] for t in tips)
    tip_h = {f"t{i + 1}": maxd - t["date"] for i, t in enumerate(tips)}
    out = []
    for ln in lines:
        body = ln[re.search(r"\s=\s*", ln).end():]              # the first ' = ' (annotations before it contain '=' without spaces)
        body = re.sub(r"^\s*\[&[RU]\]\s*", "", body).strip()
        root = _parse_one(body, trans, idx)
        # masks, heights (mean over descendant tips of tip height + path length), post-order
        order, st = [], [root]
        while st:
            nd = st.pop()
            order.append(nd)
            st.extend(nd.kids)
        for nd in reversed(order):
            if not nd.kids:
                b = idx.get(nd.name)
                nd.mask = 1 << b if b is not None else 0
                nd.height = tip_h.get(nd.name, 0.0)
            else:
                nd.mask = 0
                hs = []
                for k in nd.kids:
                    nd.mask |= k.mask
                    hs.append(k.height + k.length)
                nd.height = float(np.mean(hs))
        out.append((root, order))
    return out, maxd


def _loc_probs(counts: dict, labels: dict) -> tuple:
    tot = sum(counts.values()) or 1
    items = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    top = items[0]
    s = ";".join(f"{labels.get(k, k)}:{v / tot:.3f}" for k, v in items)
    return labels.get(top[0], top[0]), top[1] / tot, s


# ---------------------------------------------------------------- summary
HIST_RX = re.compile(r"\{\s*\d+\s*,\s*[-0-9.eE+]+\s*,\s*([^,{}]+?)\s*,\s*([^,{}]+?)\s*\}")


def read_history(path, burnin: float = 0.1):
    """Per-sample counts of place-to-place jumps from BEAST's complete-history log -> list of {(from, to): n}."""
    rows = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#") or line.startswith("state"):
            continue
        parts = line.split("\t", 2)
        if len(parts) < 3:
            continue
        c = {}
        for a, b in HIST_RX.findall(parts[2]):
            c[(a, b)] = c.get((a, b), 0) + 1
        rows.append(c)
    return rows[int(len(rows) * burnin):]


ROUTE_COLS = ["from", "to", "jumps_mean", "jumps_lo", "jumps_hi", "inclusion_posterior", "bayes_factor", "supported"]
NODE_COLS = ["node", "kind", "age_mean", "age_lo", "age_hi", "location_top", "location_posterior", "location_probs"]
CLUSTER_COLS = ["cluster", "n_tips", "tmrca_mean", "tmrca_lo", "tmrca_hi", "monophyly_posterior", "n_trees"]
SUMMARY_COLS = ["status", "n_states", "n_tips", "bssvs", "chain_length", "ess_min", "ess_min_parameter", "converged", "notes"]

CAVEATS = [
    "Discrete-trait analysis describes where lineages were, CONDITIONAL on the places that were sampled. Places sampled more (or at all) attract ancestral states and routes: sampling bias distorts every number here.",
    "A BSSVS Bayes factor is support for including a rate under the prior used; it is not the strength of a transmission route and not evidence of the direction of spread.",
    "No 'discrete-trait versus panmictic null' Bayes factor is produced (it needs marginal-likelihood estimation, which is not implemented). Use the permutation test of `genosuv phylogeo` to ask whether places cluster on the tree.",
    "Chains with ESS below 200 for key parameters are not converged: do not interpret them. Default chain lengths are a starting point, not publication-grade.",
    "Places with few samples are pooled as 'Other'; a route to or from 'Other' says nothing about any single place.",
]


def summarise_dta(log_path, trees_path, history_path, tips: list, trait: dict, burnin: float = 0.1, min_bf: float = 3.0, min_post: float = 0.5,
                  clusters: dict | None = None, chain_length: int | None = None, max_trees: int = 1000) -> dict:
    """The four tables described in the module docstring. `clusters`: {cluster id: [taxon names]} (tip names as in the alignment)."""
    cols = beast.read_log(log_path)
    if not cols:
        return {"status": "failed", "notes": "the BEAST log is empty or unreadable"}
    n_all = len(next(iter(cols.values())))
    c = {k: v[int(n_all * burnin):] for k, v in cols.items()}
    n = len(next(iter(c.values())))
    states, labels = trait["states"], trait["labels"]
    K = len(states)
    if n < 10:
        return {"status": "failed", "notes": f"only {n} samples after burn-in"}
    notes = []
    ess_params = {k: beast.ess(c[k]) for k in ("posterior", "likelihood", "treeModel.rootHeight", "location.clock.rate", "location.nonZeroRates") if k in c}
    ind = {(a, b): c.get(f"location.indicators.{a}.{b}") for a in states for b in states if a != b}
    hist = read_history(history_path, burnin) if history_path and Path(history_path).exists() else []
    prior = bssvs_prior_inclusion(K) if trait["bssvs"] else None
    if prior and not prior["exact"]:
        notes.append(f"prior inclusion q={prior['q']:.4f} is an approximation for K={K} (connectivity restriction ignored)")
    routes = []
    for (a, b), v in ind.items():
        row = {"from": labels[a], "to": labels[b], "jumps_mean": "", "jumps_lo": "", "jumps_hi": "", "inclusion_posterior": "", "bayes_factor": "", "supported": ""}
        if hist:
            js = np.array([h.get((a, b), 0) for h in hist], float)
            lo, hi = beast.hpd(js)
            row.update(jumps_mean=f"{js.mean():.3f}", jumps_lo=f"{lo:.0f}", jumps_hi=f"{hi:.0f}")
        if v is not None:
            p = float(np.mean(v))
            if prior["q"] >= 1 - 1e-9:                     # two places: the chain needs both rates, so the prior includes them with certainty
                row.update(inclusion_posterior=f"{p:.4f}", bayes_factor="", supported="n/a")
                if "two places" not in " ".join(notes):
                    notes.append("with two places both rates are required by the model: no Bayes factor or support call is possible")
            else:
                bf = bayes_factor(p, prior["q"], len(v))
                row.update(inclusion_posterior=f"{p:.4f}", bayes_factor=f"{bf:.3f}", supported="yes" if (bf >= min_bf and p >= min_post) else "no")
        routes.append(row)
    routes.sort(key=lambda r: -(float(r["bayes_factor"]) if r["bayes_factor"] else 0))
    node_rows, cl_rows = [], []
    if trees_path and Path(trees_path).exists():
        trees, maxd = read_trees(trees_path, tips, burnin, max_trees)
        name_bit = {t["taxon"]: i for i, t in enumerate(tips)}
        if trees:
            ages = [maxd - r.height for r, _ in trees]
            lo, hi = beast.hpd(ages)
            cnt: dict = {}
            for r, _ in trees:
                if r.loc:
                    cnt[r.loc] = cnt.get(r.loc, 0) + 1
            if cnt:
                top, tp, ps = _loc_probs(cnt, labels)
                node_rows.append({"node": "root", "kind": "root", "age_mean": f"{np.mean(ages):.3f}", "age_lo": f"{lo:.3f}", "age_hi": f"{hi:.3f}",
                                  "location_top": top, "location_posterior": f"{tp:.3f}", "location_probs": ps})
            for cid, members in (clusters or {}).items():
                M = 0
                for m in members:
                    if m in name_bit:
                        M |= 1 << name_bit[m]
                nt = bin(M).count("1")
                if nt < 2:
                    continue
                ca, mono, lc = [], 0, {}
                for r, order in trees:
                    best = None
                    for nd in order:
                        if (nd.mask & M) == M and (best is None or bin(nd.mask).count("1") < bin(best.mask).count("1")):
                            best = nd
                    if best is None:
                        continue
                    ca.append(maxd - best.height)
                    mono += best.mask == M
                    if best.loc:
                        lc[best.loc] = lc.get(best.loc, 0) + 1
                if not ca:
                    continue
                lo, hi = beast.hpd(ca)
                cl_rows.append({"cluster": cid, "n_tips": nt, "tmrca_mean": f"{np.mean(ca):.3f}", "tmrca_lo": f"{lo:.3f}", "tmrca_hi": f"{hi:.3f}",
                                "monophyly_posterior": f"{mono / len(ca):.3f}", "n_trees": len(ca)})
                if lc:
                    top, tp, ps = _loc_probs(lc, labels)
                    node_rows.append({"node": cid, "kind": f"cluster:{cid}", "age_mean": f"{np.mean(ca):.3f}", "age_lo": f"{lo:.3f}", "age_hi": f"{hi:.3f}",
                                      "location_top": top, "location_posterior": f"{tp:.3f}", "location_probs": ps})
    else:
        notes.append("no .trees file: node locations and cluster TMRCAs not computed")
    if not hist:
        notes.append("no complete-history log: Markov jump counts not computed")
    if trait.get("pooled"):
        notes.append("pooled into 'Other': " + ";".join(trait["pooled"]))
    low = sorted(k for k, v in ess_params.items() if v < beast.ESS_MIN)
    emin_k = min(ess_params, key=ess_params.get) if ess_params else ""
    converged = not low
    notes.append("ESS >= 200 for key parameters" if converged else "NOT CONVERGED: ESS below 200 for " + ", ".join(low) + ": do not interpret")
    summary = {"status": "done" if converged else "done_not_converged", "n_states": K, "n_tips": sum(1 for v in trait["by_taxon"].values() if v),
               "bssvs": str(bool(trait["bssvs"])).lower(), "chain_length": chain_length or "", "ess_min": f"{ess_params[emin_k]:.1f}" if emin_k else "",
               "ess_min_parameter": emin_k, "converged": str(converged).lower(), "notes": " | ".join(notes)}
    return {"status": summary["status"], "summary": summary, "routes": routes, "nodes": node_rows, "clusters": cl_rows,
            "prior": prior, "converged": converged}


def load_clusters(path, segment: str = "") -> dict:
    """08_clusters/clusters_all.tsv (genome, cluster) -> {cluster: [tip names]} for this segment; singletons are left out."""
    out: dict = {}
    if not path or not Path(path).exists():
        return out
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="	"):
        g, cl = r.get("genome", ""), r.get("cluster", "")
        if not g or not cl or cl.endswith("singleton"):
            continue
        if segment and not g.endswith("|" + segment):
            continue
        out.setdefault(cl, []).append(g)
    return {k: v for k, v in out.items() if len(v) >= 2}


def _w(rows, cols, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def write_dta(res: dict, outdir, segment: str):
    """Fixed file names: <SEG>_dta_{routes,nodes,clusters,summary}.tsv and DTA_CAVEATS.txt."""
    outdir = Path(outdir)
    pre = f"{segment}_dta_" if segment else "dta_"
    if res.get("summary"):
        _w([res["summary"]], SUMMARY_COLS, outdir / f"{pre}summary.tsv")
        _w(res["routes"], ROUTE_COLS, outdir / f"{pre}routes.tsv")
        _w(res["nodes"], NODE_COLS, outdir / f"{pre}nodes.tsv")
        _w(res["clusters"], CLUSTER_COLS, outdir / f"{pre}clusters.tsv")
    else:
        _w([{"status": res.get("status", "failed"), "notes": res.get("notes", "")}], SUMMARY_COLS, outdir / f"{pre}summary.tsv")
    (outdir / "DTA_CAVEATS.txt").write_text("\n".join("- " + x for x in CAVEATS) + "\n", encoding="utf-8")
