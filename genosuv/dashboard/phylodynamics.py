"""Pack 'phylodynamics': phylogeography and transmission (workstream D) - when lineages were established, where they link, what the dated and
place-annotated trees can and cannot say about spillover versus person-to-person spread.

HYPOTHESIS-GENERATING ONLY. Every panel is computed from the results folder; a panel whose inputs are missing says what it needs (common.not_assessed).
Nothing here is a constant of one outbreak: places, clusters, years and counts come from the data or from settings.

What is deliberately NOT produced
  * a 'discrete-trait vs panmictic null' Bayes factor (needs marginal-likelihood estimation, which GenoSuv does not do): the permutation test of
    22_phylogeo is shown instead, and the caption says so;
  * a statement that routes 'match geographic corridors' (no external geography is an input);
  * 'recent introduction' language without the stated depth rule, or any share of cases attributed to person-to-person spread.

Inputs (all optional): 20_treetime, 22_phylo_signal, 22_phylogeo, 23_beast (skygrid + the discrete-trait files <SEG>_dta_*.tsv), 08_clusters, 24_transmission,
29_epi_models, 07_phylo, and the sample table.
"""
from __future__ import annotations

import math
import re
from collections import Counter, defaultdict

import numpy as np

from .. import distances, genomes, phylo, treetime
from ..seqio import read_fasta
from . import common as C
from . import lineage as L
from .common import insufficient, kpi, not_assessed, num, ok, pool_small, table_of

TITLE = "Phylogeography and transmission"
KIND = "phylodynamics"
EXPLORATORY = "Hypothesis-generating: describes the genomes that were sequenced; consistent with several transmission scenarios; not validated on real data."
RULES = [
    ("Consistent with, not caused by", "'Consistent with X' is defensible; 'caused by X' is not, given the sampling frame and the missing contact data. Nothing here attributes a case to a route, and no share of cases is attributed to person-to-person spread."),
    ("Dates need a clock", "A date from a tree is the model's own prior unless the sequences carry temporal signal. The clock-signal result is shown beside every date; where it is not established, treat the date as unsupported."),
    ("Places are the sampled places", "Ancestral places, routes and expected transitions describe where the SEQUENCED genomes were. A place that sequences more is favoured as a source. Direction is not the route of spread, and a Bayes factor on a route is support for a non-zero rate, not for a route."),
    ("No model-comparison Bayes factor", "The comparison of a place-structured model against a panmictic null needs marginal-likelihood estimation, which GenoSuv does not do. The permutation test of place against tree structure is shown instead."),
    ("Effective population size is not cases", "The skygrid gives effective population size times generation time. It follows genetic diversity, not infections; seasonal sampling effort confounds any season overlay."),
    ("Operational thresholds", "Depth classes, the 'close in time and sequence' rule and the evidence grades use settings that are operational defaults, not validated limits. State the values used in anything you report."),
    ("Small numbers are hidden", "Any place, cluster or period with fewer than k genomes is pooled or left out, and a total is never shown next to a hidden cell it would reveal."),
]
GRADE_LOCAL = "pattern consistent with local chains"
GRADE_INTRO = "pattern consistent with repeated independent introductions"
GRADE_MIXED = "mixed"
GRADE_NODATA = "insufficient data"


def _f(x, d=None):
    v = num(x)
    return v if v is not None else d


def _list_ints(s, lo=1, hi=12):
    out = []
    for t in str(s or "").split(","):
        t = t.strip()
        if t.isdigit() and lo <= int(t) <= hi:
            out.append(int(t))
    return sorted(set(out))


def _yes(v) -> bool:
    return str(v).strip().lower() in ("true", "yes", "1", "y")


# ================================================================= shared state
class _P(L._S):
    """Everything the panels share, computed lazily. Extends the lineage pack's state (rows, k, labels, trees, alignments)."""

    def __init__(self, R):
        super().__init__(R)
        p = R.params
        self.deep = _f(p.get("dashboard_depth_deep_years"), 10.0)
        self.shallow = _f(p.get("dashboard_depth_shallow_years"), 5.0)
        self.season = _list_ints(p.get("dashboard_season_months", "12,1,2,3")) or [12, 1, 2, 3]
        self.compare = str(p.get("dashboard_compare_years") or "").strip()
        self.h2h_days = _f(p.get("dashboard_h2h_max_days"), 21.0)
        self.h2h_snps = int(_f(p.get("cluster_snps"), 5) or 5)
        self.pl = lambda r: R.place_of(r)
        cnt = Counter(self.pl(r) for r in self.rows)
        # A place is named when at least k genomes come from it. (No total is shown next to a pooled place in this pack, so the plain rule is enough.)
        self.place_map = {pl: (pl if (n >= self.k and pl != "Unknown") else ("Unknown" if pl == "Unknown" else "Other")) for pl, n in cnt.items()}
        self.place_n = dict(cnt)
        self.place_cats = [pl for pl, n in sorted(cnt.items(), key=lambda t: (-t[1], t[0])) if n >= self.k and pl != "Unknown"][:7]
        self._dta, self._tt, self._clusters, self._pairs = {}, {}, {}, {}
        dec = [phylo.decimal_year(r.get("collection_date", "")) for r in self.rows]
        self.latest = max([d[0] for d in dec if d] or [None]) if any(dec) else None
        self.n_dated = sum(1 for d in dec if d)
        self.n_onset = sum(1 for r in self.rows if phylo.decimal_year(r.get("onset_date", "")))
        self.n_both = sum(1 for r in self.rows if phylo.decimal_year(r.get("onset_date", "")) and phylo.decimal_year(r.get("collection_date", "")))
        self.n_place = sum(1 for r in self.rows if self.pl(r) != "Unknown")
        self.segs = list(R.segments)

    # --- places and dates
    def place(self, sid):
        r = self.by_sample.get(sid)
        return self.place_map.get(self.pl(r), "Other") if r else None

    def date(self, sid, which="collection_date"):
        r = self.by_sample.get(sid)
        d = phylo.decimal_year((r or {}).get(which, ""))
        return d[0] if d else None

    # --- clusters (08_clusters/clusters_all.tsv: genome 'sid|SEG', cluster 'SEG_C001')
    def clusters(self, seg):
        if seg not in self._clusters:
            out = defaultdict(list)
            for r in self.R.tsv("08_clusters/clusters_all.tsv"):
                g, c = r.get("genome", ""), r.get("cluster", "")
                if g.endswith("|" + seg) and c and c.lower() != "singleton" and not genomes.is_reference_id(g):
                    sid = g.split("|")[0]
                    if sid in self.by_sample:
                        out[c].append(sid)
            self._clusters[seg] = {c: v for c, v in out.items() if len(v) >= 2}
        return self._clusters[seg]

    def primary(self):
        """The segment used for cluster-based panels: the first (profile order) that has clusters, else the first with a tree, else the first."""
        for s in self.segs:
            if self.clusters(s):
                return s
        for s in self.segs:
            if self.tree(s):
                return s
        return self.segs[0] if self.segs else ""

    def pairs(self, seg):
        if seg not in self._pairs:
            self._pairs[seg] = (self.R.tsv(f"08_clusters/cl_{seg}/pairwise_snps.tsv") or self.R.tsv("08_clusters/pairwise_snps.tsv"))
        return self._pairs[seg]

    # --- discrete-trait (BEAST DTA) files written by the BEAST step
    def dta(self, seg):
        if seg not in self._dta:
            d = {"summary": (self.R.tsv(f"23_beast/{seg}_dta_summary.tsv") or [{}])[0], "routes": self.R.tsv(f"23_beast/{seg}_dta_routes.tsv"),
                 "nodes": self.R.tsv(f"23_beast/{seg}_dta_nodes.tsv"), "clusters": self.R.tsv(f"23_beast/{seg}_dta_clusters.tsv")}
            d["status"] = str(d["summary"].get("status", "")).strip()
            d["converged"] = _yes(d["summary"].get("converged")) and d["status"] == "done"
            d["present"] = bool(d["summary"])
            self._dta[seg] = d
        return self._dta[seg]

    def any_dta(self):
        return [s for s in self.segs if self.dta(s)["present"]]

    # --- TreeTime dated tree
    def timetree(self, seg):
        if seg in self._tt:
            return self._tt[seg]
        out = None
        d = self.R.path(f"20_treetime/treetime_{seg}")
        for name in ("timetree.nexus", "timetree.nwk", "timetree.tre"):
            p = d / name
            if p.is_file() and p.stat().st_size:
                try:
                    out = self._load_timetree(p, d, seg)
                except (ValueError, OSError):
                    out = None
                break
        self._tt[seg] = out
        return out

    def _load_timetree(self, p, d, seg):
        txt = p.read_text(encoding="utf-8", errors="replace")
        m = re.search(r"tree\s+[^=\[]*=\s*(?:\[&[RU]\]\s*)?(.*?;)", txt, re.I | re.S)
        newick = (m.group(1) if m else txt).strip()
        root, nodes = phylo.parse_newick(newick)
        dates = {}
        dp = d / "dates.tsv"
        if dp.is_file():
            for r in treetime.parse_dates(dp):
                if r.get("numeric_date") is not None:
                    dates[r["node"]] = r
        rows = self.R.tsv("20_treetime/treetime_summary.tsv")
        root_year = None
        for r in rows:
            if (r.get("segment") or seg) == seg and r.get("analysis") == "TreeTime" and num(r.get("time_tree_root_year")) is not None:
                root_year = num(r["time_tree_root_year"])
        depth = {}
        for n in nodes:                                   # parse order: parents before children
            depth[n.idx] = (depth[n.parent.idx] + (n.length or 0.0)) if n.parent is not None else 0.0
        return {"nodes": nodes, "dates": dates, "root_year": root_year, "depth": depth}

    def node_date(self, tt, n):
        r = tt["dates"].get(n.name)
        if r:
            return r["numeric_date"], r.get("ci_low"), r.get("ci_high")
        if tt["root_year"] is not None:
            return tt["root_year"] + tt["depth"].get(n.idx, 0.0), None, None
        return None, None, None

    # --- gate: is a dated analysis justified for this segment?
    def gate(self, seg):
        js = self.R.read_json(f"22_phylo_signal/clock_{seg}/clock_signal.json")
        g = {"segment": seg, "has_clock": bool(js)}
        if js:
            g.update(verdict=js.get("verdict", ""), p=js.get("p_randomisation"), r2=js.get("r2"), n=js.get("n_tips"), span=js.get("date_span_years"),
                     ok=js.get("verdict") == "TEMPORAL_SIGNAL")
        else:
            g.update(verdict="", ok=False)
        ag = [r for r in self.R.tsv("20_treetime/treetime_summary.tsv") if (r.get("segment") or seg) == seg and r.get("analysis") == "agreement"]
        g["treetime_agreement"] = ag[0].get("status", "") if ag else ""
        bs = self.R.read_json(f"23_beast/beast_{seg}_summary.json") or {}
        g["beast_converged"] = bool(bs.get("converged")) if bs else None
        g["beast_verdict"] = bs.get("verdict", "") if bs else ""
        return g

    def depth_class(self, mean_year):
        if mean_year is None or self.latest is None:
            return None, None
        yb = max(0.0, self.latest - mean_year)
        cls = "deep" if yb > self.deep else ("shallow" if yb < self.shallow else "moderate")
        return round(yb, 1), cls


def _safe(fn, pid, title):
    def run(S):
        try:
            return fn(S)
        except Exception as e:                                                  # noqa: BLE001 - degrade, say why
            return not_assessed(pid, title, f"this panel could not be computed from the files found ({type(e).__name__}: {str(e)[:120]})")
    return run


def _years(m):
    return int(m[:4])


# ================================================================= tab 1: overview and phylogeny
def p_framing(S):
    n = len(S.rows)
    pl = len({S.pl(r) for r in S.rows} - {"Unknown"})
    bits = [f"This page describes the genomic structure observed in the sequencing data: {n} genomes, {S.n_dated} with a collection date, {S.n_onset} with an onset date, from {pl} {'LGAs' if S.R.geo_level == 'lga' else 'states'}.",
            "It is consistent with different transmission scenarios but does not attribute cases to routes. 'Consistent with X' is defensible; 'caused by X' is not, given the sampling frame and the missing contact data."]
    if S.n_onset < 0.8 * max(n, 1):
        bits.append(f"Only {S.n_onset} of {n} genomes have an onset date, so onset-based timing is correspondingly uncertain.")
    return ok("framing", "Framing", "", type="callout", paras=bits, flag="warn" if S.n_onset < 0.8 * max(n, 1) else "info",
              table=table_of(["Item", "Value"], [["Genomes", n], ["With a collection date", S.n_dated], ["With an onset date", S.n_onset], ["With a place", S.n_place]]))


def _ptree_payload(S, seg):
    """Nodes in the shared tree layout [parent, length, support, label, cluster, place, 0] plus dates, from the TreeTime tree if there is one, else the ML tree."""
    tt = S.timetree(seg)
    dated = tt is not None
    if dated:
        nodes_src = tt["nodes"]
    else:
        t = S.tree(seg)
        if not t:
            return None
        nodes_src = t[1]
    tips = [n for n in nodes_src if not n.children]
    if len(tips) > L.MAX_TREE_TIPS:
        return {"too_many": len(tips)}
    cl = {}
    for c, sids in S.clusters(seg).items():
        if len(sids) >= S.k:
            for s in sids:
                cl[s] = c
    ndate = {}
    if dated:
        for n in nodes_src:
            ndate[n.idx] = S.node_date(tt, n)[0]
        for n in nodes_src:                                   # tips at month resolution: a dated tree must not carry exact collection dates
            if not n.children and ndate[n.idx] is not None:
                ndate[n.idx] = round(ndate[n.idx] * 12) / 12
    arr, dts = [], []
    for n in nodes_src:
        sid = S.sample_of(n.name) if not n.children else ""
        isref = bool(not n.children and (sid not in S.by_sample or genomes.is_reference_id(n.name)))
        r = S.by_sample.get(sid) if not isref else None
        d = ndate.get(n.idx) if dated else None
        length = n.length or 0.0
        if dated and d is not None and n.parent is not None and ndate.get(n.parent.idx) is not None:
            length = max(0.0, d - ndate[n.parent.idx])
        pl = (S.place(sid) if r else None) if not n.children else None
        arr.append([n.parent.idx if n.parent is not None else -1, round(length, 2) if dated else round(length, 6), None,
                    (S.R.labels(sid) if r else (n.name.split("|")[0] if isref else None)) if not n.children else None,
                    (cl.get(sid, "") if r else None) if not n.children else None, pl, 1 if isref else 0])
        dts.append(None if d is None else round(d, 2))
    return {"nodes": arr, "dates": dts, "dated": dated, "n_tips": len(tips)}


def p_tree(S, shared):
    pid, title = "tree", "Phylogeny, with places and clusters"
    cap = ("Tips coloured by place. A dated tree (from TreeTime) is drawn on a calendar axis; without dating the ML tree is drawn in substitutions per site and nothing on it is a date. "
           "References are grey. Clusters with fewer than k genomes carry no label.")
    trees = {}
    for seg in S.segs:
        tp = _ptree_payload(S, seg)
        if tp:
            trees[seg] = tp
    shared["ptrees"] = {k: v for k, v in trees.items() if "nodes" in v}
    if not trees:
        return not_assessed(pid, title, "needs a tree: the tree step builds one per segment when at least 4 genomes passed QC (07_phylo); a dated tree needs the TreeTime step", "setting: run_treetime", cap)
    if all("too_many" in v for v in trees.values()):
        return insufficient(pid, title, max(v["too_many"] for v in trees.values()), L.MAX_TREE_TIPS, f"too many tips to draw legibly (limit {L.MAX_TREE_TIPS})", cap)
    rows = []
    for seg, v in trees.items():
        for nd, d in zip(v.get("nodes", []), v.get("dates", [])):
            if nd[3] is not None and not nd[6]:
                rows.append([seg, nd[3], nd[5] or "", nd[4] or "", f"{d:.2f}" if d is not None else ""])
    return ok(pid, title, cap, type="pd_ptree", segments=[s for s in trees if "nodes" in trees[s]], cats=S.place_cats,
              table=table_of(["Segment", "Tip", "Place", "Cluster", "Tip date (decimal year)"], rows),
              note="Dated panel: node positions are TreeTime's dates; read them only where the clock-signal result (tab 2) supports dating. Undated panel: x is substitutions per site.")


def p_sampling(S):
    pid, title = "sampling", "Sampling by place and year"
    cap = "Genomes per place per collection year. Uneven sampling affects rate estimates, skygrids and any place-based inference. Cells below k are not shown."
    cells = defaultdict(Counter)
    for r in S.rows:
        m = C.month_of(r.get("collection_date", ""))
        if m:
            cells[S.pl(r)][_years(m)] += 1
    if not cells:
        return not_assessed(pid, title, "needs collection dates in the sample table", "metadata: collection_date", cap)
    years = sorted({y for c in cells.values() for y in c})
    totals = {p: sum(c.values()) for p, c in cells.items()}
    kept, pooled, hidden = pool_small(totals, S.k)
    rows, M = [], []
    for p in sorted(kept, key=lambda x: -kept[x]):
        rows.append(p)
        M.append([(cells[p].get(y, 0) if cells[p].get(y, 0) >= S.k or cells[p].get(y, 0) == 0 else f"<{S.k}") for y in years])
    if pooled >= S.k:
        merged = Counter()
        for p in hidden:
            merged.update(cells[p])
        rows.append("Other places")
        M.append([(merged.get(y, 0) if merged.get(y, 0) >= S.k or merged.get(y, 0) == 0 else f"<{S.k}") for y in years])
    if not rows:
        return insufficient(pid, title, sum(totals.values()), S.k, f"every place has fewer than {S.k} dated genomes", cap)
    cols = [str(y) for y in years]
    return ok(pid, title, cap, type="matrix", rows=rows, cols=cols, cells=M, row_title="Place", col_title="Collection year", numeric=False,
              table=table_of(["Place"] + cols, [[r] + m for r, m in zip(rows, M)]), note=f"Places with fewer than {S.k} dated genomes are pooled. No row or column totals are shown.")


def p_onset(S):
    pid, title = "onset", "Onset-date availability"
    cap = "Share of genomes with a recorded onset date, overall and by place. Sparse onset dates make epidemic-curve reconstruction and onset-based timing uncertain."
    n = len(S.rows)
    if not n:
        return not_assessed(pid, title, "needs the sample table", "step: sample table", cap)
    by = defaultdict(lambda: [0, 0])
    for r in S.rows:
        by[S.pl(r)][0] += 1
        by[S.pl(r)][1] += 1 if phylo.decimal_year(r.get("onset_date", "")) else 0
    rows = [{"label": f"All genomes (n={n})", "value": round(100 * S.n_onset / n, 1), "n": n}]
    kept, pooled, hidden = pool_small({p: v[0] for p, v in by.items()}, S.k)
    for p in sorted(kept, key=lambda x: -kept[x]):
        if p == "Unknown":
            continue
        rows.append({"label": f"{p} (n={by[p][0]})", "value": round(100 * by[p][1] / by[p][0], 1), "n": by[p][0]})
    note = f"{S.n_onset} of {n} genomes have an onset date and {S.n_both} have both onset and collection dates." + (" Places with fewer than k genomes are left out." if pooled else "")
    return ok(pid, title, cap, type="barspct", rows=rows, threshold=80, table=table_of(["Group", "% with onset date", "Genomes"], [[r["label"], r["value"], r["n"]] for r in rows]), note=note)


# ================================================================= tab 2: dating, tMRCA and introductions
def p_gate(S):
    pid, title = "dating_gate", "Is a dated analysis justified?"
    cap = "The root-to-tip clock-signal test, TreeTime's cross-check and the BEAST convergence check, per segment. Every date below is read against this."
    segs = [S.gate(s) for s in S.segs]
    segs = [g for g in segs if g["has_clock"] or g["treetime_agreement"] or g["beast_converged"] is not None]
    if not segs:
        return not_assessed(pid, title, "needs the tree step with collection dates for at least 10 genomes (it writes 22_phylo_signal)", "step: tree and evolution", cap)
    out = []
    for g in segs:
        if g["ok"]:
            plain = "Temporal signal found in this tree: a dated analysis may be worth trying. Rates and dates are still estimates with wide uncertainty."
        elif g["has_clock"]:
            plain = "No temporal signal established: any date from these data is the model's prior, not a finding."
        else:
            plain = "The clock-signal test was not run for this segment."
        out.append({"segment": g["segment"], "verdict": (g["verdict"] or "not run").replace("_", " ").lower(), "ok": g["ok"], "p": g.get("p"), "r2": g.get("r2"), "n": g.get("n"), "span": g.get("span"),
                    "treetime": (g["treetime_agreement"] or "not run").replace("_", " ").lower(), "beast": ("converged" if g["beast_converged"] else "not converged" if g["beast_converged"] is not None else "not run"),
                    "plain": plain})
    return ok(pid, title, cap, type="pd_gate", segments=out,
              table=table_of(["Segment", "Clock-signal verdict", "Tips", "Randomisation p", "R2", "Date span (yr)", "TreeTime cross-check", "BEAST chain"],
                             [[g["segment"], g["verdict"], g["n"], g["p"], g["r2"], g["span"], g["treetime"], g["beast"]] for g in out]),
              note="The clock-signal test is a root-to-tip regression on one ML tree: tips share ancestry, so only the randomisation p-value tests it.")


def _clade_rows(S):
    """Per-cluster dating rows for the primary segment: BEAST posterior (preferred) or the TreeTime tree (point estimate, with TreeTime's interval if it ran with --confidence)."""
    seg = S.primary()
    rows = []
    cl = S.clusters(seg)
    dta = S.dta(seg)
    dta_by = {r.get("cluster"): r for r in dta["clusters"]} if dta["present"] else {}
    tt = S.timetree(seg)
    mrca = {}
    if tt is not None and cl:
        by_name = {n.name: n for n in tt["nodes"] if not n.children}
        for c, sids in cl.items():
            ns = [by_name[f"{s}|{seg}"] for s in sids if f"{s}|{seg}" in by_name]
            if len(ns) >= 2:
                mrca[c] = _mrca(ns)
    for c, sids in sorted(cl.items(), key=lambda t: (-len(t[1]), t[0])):
        row = {"cluster": c, "n": len(sids), "sids": sids, "segment": seg, "source": "", "mean": None, "lo": None, "hi": None, "mono_post": None, "n_trees": None}
        d = dta_by.get(c)
        if d and num(d.get("tmrca_mean")) is not None:
            row.update(source="BEAST posterior", mean=num(d["tmrca_mean"]), lo=num(d.get("tmrca_lo")), hi=num(d.get("tmrca_hi")), mono_post=num(d.get("monophyly_posterior")), n_trees=num(d.get("n_trees")))
        elif c in mrca and tt is not None:
            dd, lo, hi = S.node_date(tt, mrca[c])
            if dd is not None:
                row.update(source="TreeTime (single tree)", mean=dd, lo=lo, hi=hi)
        rows.append(row)
    return seg, rows


def _mrca(ns):
    """Most recent common ancestor node of tree nodes (parse_newick nodes with .parent)."""
    paths = []
    for n in ns:
        p, cur = [], n
        while cur is not None:
            p.append(cur)
            cur = cur.parent
        paths.append(p[::-1])
    k = 0
    while all(len(p) > k for p in paths) and len({id(p[k]) for p in paths}) == 1:
        k += 1
    return paths[0][k - 1]


def p_tmrca(S):
    pid, title = "tmrca", "tMRCA with intervals"
    cap = ("Most recent common ancestor date of each cluster (and of the whole tree where estimated), with its interval, and how many years before the most recent sample it falls. "
           "Depth classes use the settings below and are operational, not validated.")
    seg, crow = _clade_rows(S)
    rows = []
    roots = []
    for sg in S.segs:
        dta = S.dta(sg)
        for r in dta["nodes"]:
            if str(r.get("kind")) == "root" and num(r.get("age_mean")) is not None:
                roots.append((sg, "BEAST posterior", num(r["age_mean"]), num(r.get("age_lo")), num(r.get("age_hi"))))
        if not any(x[0] == sg for x in roots):
            bs = S.R.tsv(f"23_beast/beast_{sg}_summary.tsv")
            for r in bs:
                if r.get("parameter") == "tmrca_calendar_year" and num(r.get("mean")) is not None:
                    roots.append((sg, "BEAST skygrid run", num(r["mean"]), num(r.get("hpd95_lower")), num(r.get("hpd95_upper"))))
        if not any(x[0] == sg for x in roots):
            for r in S.R.tsv("20_treetime/treetime_summary.tsv"):
                if (r.get("segment") or sg) == sg and r.get("analysis") == "TreeTime" and num(r.get("time_tree_root_year")) is not None:
                    roots.append((sg, "TreeTime", num(r["time_tree_root_year"]), num(r.get("time_tree_root_ci_low")), num(r.get("time_tree_root_ci_high"))))
    for sg, src, m, lo, hi in roots:
        yb, cls = S.depth_class(m)
        rows.append({"label": f"Whole tree, {sg} segment", "kind": "root", "segment": sg, "source": src, "mean": m, "lo": lo, "hi": hi, "yb": yb, "cls": cls, "n": None, "gate": S.gate(sg).get("ok")})
    small = 0
    for r in crow:
        if r["mean"] is None:
            continue
        if r["n"] < S.k:
            small += 1
            continue
        yb, cls = S.depth_class(r["mean"])
        rows.append({"label": f"Cluster {r['cluster']}", "kind": "cluster", "segment": r["segment"], "source": r["source"], "mean": r["mean"], "lo": r["lo"], "hi": r["hi"], "yb": yb, "cls": cls, "n": r["n"], "gate": S.gate(r["segment"]).get("ok")})
    if not rows:
        return not_assessed(pid, title, "needs a dated tree: the TreeTime step (run_treetime) or the BEAST step (run_beast), with collection dates that span time and temporal signal", "setting: run_treetime or run_beast", cap)
    for r in rows:
        if r["lo"] is not None and r["hi"] is not None and not (r["lo"] <= r["mean"] <= r["hi"]):
            r["lo"], r["hi"] = min(r["lo"], r["mean"]), max(r["hi"], r["mean"])
    note = (f"Depth classes: deep = more than {S.deep:g} years before the latest sample, shallow = less than {S.shallow:g} years (settings dashboard_depth_deep_years and dashboard_depth_shallow_years). "
            "'No temporal signal' beside a row means the clock-signal test did not support dating for that segment: read the date as the model's prior. "
            "A single-tree TreeTime point has no uncertainty from tree topology; an interval is shown only when TreeTime or BEAST produced one."
            + (f" {small} cluster(s) with fewer than {S.k} genomes are not listed." if small else ""))
    return ok(pid, title, cap, type="pd_tmrca", rows=rows, latest=S.latest, deep=S.deep, shallow=S.shallow,
              table=table_of(["Item", "Source", "Date (decimal year)", "Lower", "Upper", "Years before latest sample", "Depth class", "Temporal signal supported"],
                             [[r["label"], r["source"], f"{r['mean']:.2f}", "" if r["lo"] is None else f"{r['lo']:.2f}", "" if r["hi"] is None else f"{r['hi']:.2f}",
                               "" if r["yb"] is None else r["yb"], r["cls"] or "", "yes" if r["gate"] else "no"] for r in rows]), note=note)


def _dominant_place(S, sids):
    cnt = Counter(S.place(s) for s in sids)
    cnt.pop(None, None)
    if not cnt:
        return None, 0.0
    p, n = cnt.most_common(1)[0]
    if p in ("Other", "Unknown") or cnt[p] < S.k:
        return None, 0.0
    return p, round(n / sum(cnt.values()), 2)


def p_timeline(S):
    pid, title = "timeline", "Introduction timeline by place"
    cap = "Where each cluster is concentrated and when its common ancestor lived. Sequential or simultaneous? A cluster is placed on a row only if one place holds at least half of it and at least k genomes."
    seg, crow = _clade_rows(S)
    pts = []
    for r in crow:
        if r["mean"] is None or r["n"] < S.k:
            continue
        pl, share = _dominant_place(S, r["sids"])
        if pl is None or share < 0.5:
            continue
        pts.append({"place": pl, "cluster": r["cluster"], "mean": r["mean"], "lo": r["lo"], "hi": r["hi"], "n": r["n"], "src": r["source"]})
    if not pts:
        return not_assessed(pid, title, f"needs dated clusters of at least {S.k} genomes concentrated in one place (TreeTime or BEAST dates, and the cluster step)", "setting: run_treetime or run_beast", cap)
    gate = S.gate(seg)
    return ok(pid, title, cap, type="pd_timeline", points=pts, places=sorted({p["place"] for p in pts}), cats=S.place_cats, segment=seg, gate_ok=bool(gate.get("ok")),
              table=table_of(["Place", "Cluster", "Genomes", "Date (decimal year)", "Lower", "Upper", "Source"],
                             [[p["place"], p["cluster"], p["n"], f"{p['mean']:.2f}", "" if p["lo"] is None else f"{p['lo']:.2f}", "" if p["hi"] is None else f"{p['hi']:.2f}", p["src"]] for p in pts]),
              note=("Dates are not supported by a temporal-signal test for this segment: read them as the model's prior. " if not gate.get("ok") else "") + "Clusters are SNP-distance groups, not necessarily transmission chains.")


def _mono_ml(S, seg, sids):
    t = S.tree(seg)
    if not t:
        return None
    root, nodes = t
    want = {f"{s}|{seg}" for s in sids}
    leaf = {}
    for n in reversed(nodes):                       # parse order is parents before children
        leaf[n.idx] = ({n.name} if not n.children else set().union(*(leaf[c.idx] for c in n.children)))
    return any(v == want for v in leaf.values())


def _cluster_table(S):
    seg, crow = _clade_rows(S)
    out = []
    for r in crow:
        pl, share = _dominant_place(S, r["sids"])
        lin = Counter(S.cat(S.by_sample[s]) for s in r["sids"] if s in S.by_sample)
        lin.pop("Unassigned", None)
        r2 = dict(r)
        r2["place"] = pl
        r2["place_share"] = share
        r2["lineage"] = lin.most_common(1)[0][0] if lin else ""
        r2["mono_ml"] = _mono_ml(S, seg, r["sids"])
        out.append(r2)
    return seg, out


def p_clades(S):
    pid, title = "clades", "Per-clade table"
    cap = "Each cluster of at least k genomes: size, concentration in one place, common-ancestor date, depth class, and the dominant " + S.cat_name.split(" (")[0].lower() + "."
    seg, rows = _cluster_table(S)
    if not rows:
        return not_assessed(pid, title, "needs clusters of two or more genomes (the cluster step writes 08_clusters)", "step: tree and clusters", cap)
    big = [r for r in rows if r["n"] >= S.k]
    small = len(rows) - len(big)
    if not big:
        return insufficient(pid, title, len(rows), 1, f"every cluster has fewer than {S.k} genomes", cap)
    gate = S.gate(seg)
    trs = []
    for r in big:
        yb, cls = S.depth_class(r["mean"]) if r["mean"] is not None else (None, None)
        trs.append([r["cluster"], r["n"], r["place"] or ("mixed" if r["place_share"] == 0 else ""), r["lineage"], "" if r["mean"] is None else f"{r['mean']:.2f}",
                    "" if r["lo"] is None else f"{r['lo']:.2f} to {r['hi']:.2f}", "" if yb is None else yb, cls or "", r["source"]])
    return ok(pid, title, cap, type="table", table=table_of(["Cluster", "Genomes", "Main place", S.cat_name.split(" (")[0], "Common ancestor (year)", "Interval", "Years before latest sample", "Depth class", "Source"], trs),
              note=(f"{small} cluster(s) with fewer than {S.k} genomes are not listed. " if small else "") + f"Segment {seg}. " + ("" if gate.get("ok") else "Temporal signal is not established for this segment: dates are the model's prior. ") +
              "Main place is shown only when it holds at least k genomes and at least half of the cluster.")


# ================================================================= tab 3: spatial structure
def p_perm(S):
    pid, title = "perm", "Do places structure the tree? (permutation test)"
    cap = ("Observed number of place changes on the tree against the number expected if places were shuffled over the tips. A model-comparison Bayes factor "
           "(place-structured model against a panmictic null) is NOT computed: it needs marginal-likelihood estimation, which GenoSuv does not do.")
    out = {}
    for sg in S.segs:
        sm = (S.R.tsv(f"22_phylogeo/{sg}_phylogeo_summary.tsv") or [None])[0]
        if not sm:
            continue
        st = (S.R.tsv(f"22_phylogeo/{sg}_phylogeo_status.tsv") or [{}])[0]
        out[sg] = {"observed": num(sm.get("observed_changes")), "null_mean": num(sm.get("null_mean")), "null_p5": num(sm.get("null_5th_percentile")), "p": num(sm.get("p_clustering")),
                   "permutations": num(sm.get("permutations")), "n_states": len([x for x in str(sm.get("states", "")).split(";") if x]), "tips": num(sm.get("tips_with_value")),
                   "interpretation": sm.get("interpretation", ""), "caveat": st.get("caveat", "")}
    if not out:
        return not_assessed(pid, title, "needs the phylogeography step (setting run_phylogeo), a tree with at least 4 genomes, and a place for each", "setting: run_phylogeo", cap)
    return ok(pid, title, cap, type="pd_perm", segments=out,
              table=table_of(["Segment", "Genomes with a place", "Places", "Observed changes", "Mean if shuffled", "5th percentile if shuffled", "p (places cluster)", "Shuffles"],
                             [[s, o["tips"], o["n_states"], o["observed"], o["null_mean"], o["null_p5"], o["p"], o["permutations"]] for s, o in out.items()]),
              note="Fewer changes than expected by chance means sequences from the same place sit closer on the tree than chance. It does not say how much, by what mechanism, or in which direction.")


def p_mantel(S):
    P = L.p_mantel(S)
    P["id"], P["title"] = "mantel", "Geographic against genetic distance (isolation by distance)"
    return P


def p_within_between(S):
    pid, title = "within_between", "Within- and between-place genetic distance"
    cap = "Mean genetic distance between genomes of the same place (outlined diagonal) and of each pair of places. A well-mixed population shows similar values everywhere."
    seg = S.primary()
    aln = {k_: v for k_, v in S.aln(seg).items() if S.sample_of(k_) in S.by_sample and not genomes.is_reference_id(k_)}
    if len(aln) < 5:
        return not_assessed(pid, title, f"needs the {seg} alignment of at least 5 study genomes (07_phylo)", "step: tree", cap)
    ids = sorted(aln)[:500]
    _, D, _ = distances.pdist(aln, ids)
    pl = [S.place(S.sample_of(i)) for i in ids]
    cnt = Counter(pl)
    places = sorted([p for p, n in cnt.items() if n >= S.k and p not in ("Other", "Unknown")], key=lambda p: -cnt[p])
    if len(places) < 2:
        return insufficient(pid, title, len(places), 2, f"fewer than two places have at least {S.k} genomes", cap)
    idx = {p: [i for i, q in enumerate(pl) if q == p] for p in places}
    M = []
    for a in places:
        row = []
        for b in places:
            sub = D[np.ix_(idx[a], idx[b])]
            if a == b:
                iu = np.triu_indices(len(idx[a]), 1)
                v = sub[iu]
            else:
                v = sub.ravel()
            v = v[np.isfinite(v)]
            row.append(round(float(v.mean()), 5) if len(v) else None)
        M.append(row)
    diag = [[i == j for j in range(len(places))] for i in range(len(places))]
    return ok(pid, title, cap, type="pd_matrix", dec=3, rows=places, cols=places, cells=M, diag=diag, numeric=True, row_title="Place", col_title="Place", segment=seg,
              table=table_of(["Place"] + places, [[p] + [("" if v is None else v) for v in M[i]] for i, p in enumerate(places)]),
              note=f"From the {seg} alignment (p-distance). Places with fewer than {S.k} genomes are left out; the first {min(500, len(aln))} genomes are used.")


def _probs(s):
    out = {}
    for part in str(s or "").split(";"):
        if ":" in part:
            a, b = part.rsplit(":", 1)
            v = num(b)
            if v is not None:
                out[a.strip()] = v
    return out


def _place_tree(S):
    """(segment, root, nodes, {tip name: place}) for the first segment whose tree carries at least two named places."""
    for seg in S.segs:
        t = S.tree(seg)
        if not t:
            continue
        root, nodes = t
        tips = {}
        for node in nodes:
            if node.children or not node.name:
                continue
            sid = S.sample_of(node.name)
            if genomes.is_reference_id(node.name) or sid not in S.by_sample:
                continue
            place = S.place(sid)
            if place and place not in ("Unknown", "Other"):
                tips[node.name] = place
        if len({v for v in tips.values()}) >= 2 and len(tips) >= max(S.k, 4):
            return seg, root, nodes, tips
    return None, None, None, {}


def p_dispersal(S):
    """B7: how far do lineages travel along the tree, and is that less than the places alone would give?"""
    from .. import dispersal as DSP
    from .. import spatial as SP
    pid, title = "pg_dispersal", "How far do lineages travel along the tree?"
    cap = ("Position treated as a continuous trait: each ancestor is reconstructed between its descendants, "
           "and the distance travelled along the branches is compared with the distance the same places give "
           "when shuffled across the genomes.")
    seg, root, nodes, tips = _place_tree(S)
    if not seg:
        return not_assessed(pid, title, "needs a tree whose genomes carry at least two named places "
                            "(the tree step and a state column in the metadata)", "step: tree and evolution", cap)
    centroids = {}
    for b in C.nigeria_boundaries():
        point = SP.centroid({"type": b["type"], "coordinates": b["coordinates"]})
        if point:
            centroids[b["name"]] = point
    if not centroids:
        return not_assessed(pid, title, "needs the bundled state boundaries to place each state on the map",
                            "bundled boundaries", cap)
    coords, unplaced = {}, set()
    for name, place in tips.items():
        point = centroids.get(C.canon_state(place) or place)
        if point:
            coords[name] = point
        else:
            unplaced.add(place)
    got = DSP.measure(root, nodes, coords,
                      replicates=int(S.R.params.get("dispersal_replicates", 199)),
                      units="substitutions")
    if got["status"] != "ok":
        return insufficient(pid, title, got.get("tips", 0), DSP.MIN_TIPS, got["need"], cap)
    if got["places"] < S.k and got["places"] < 3:
        return insufficient(pid, title, got["places"], 3, "too few distinct places to measure a distance", cap)
    rows = [["Genomes placed", got["tips"]],
            ["Distinct places", got["places"]],
            ["Distance along the branches (km)", got["km"]],
            ["Branch length it was travelled over", got["length"]],
            ["Distance per unit branch length (km)", got["speed"]],
            ["Same places shuffled, typical", got["null_median"]],
            ["Same places shuffled, 2.5th percentile", got["null_low"]],
            ["p", f"{got['p']:.3g}"]]
    note = (f"Over {got['tips']} genome(s) at {got['places']} distinct state centroid(s) on the {seg} tree, "
            f"lineages travel {got['speed']} km per unit of branch length. Shuffling the same places across "
            f"the genomes gives {got['null_median']} km, and {got['reading']} (p = {got['p']:.3g}, "
            f"{got['replicates']} shuffles). ")
    if unplaced:
        note += ("These places matched no state boundary and their genomes were left out: "
                 + ", ".join(sorted(unplaced)[:6]) + ("..." if len(unplaced) > 6 else "") + ". ")
    note += (f"The branch lengths on this tree are substitutions, not years, so this is distance per "
             "substitution and not a velocity; it cannot be read as kilometres per year. Every genome from "
             "one state sits at that state's centroid, so what is measured is movement between "
             "administrative centres, not between people. A lineage cannot be reconstructed anywhere nobody "
             "sequenced, so the sampled places bound the whole reconstruction. This is not a relaxed random "
             "walk: branch rates do not vary, there is no posterior, and the comparison shown comes from "
             "shuffling rather than from a model of the data. Exploratory.")
    return ok(pid, title, cap, type="table", segment=seg, speed=got["speed"], p=got["p"],
              structured=got["structured"],
              table=table_of(["What", "Value"], rows), note=note)


def p_introductions(S):
    """How many separate times each place appears on the tree: one arrival that spread, or arrivals again and again?"""
    pid, title = "pg_introductions", "How many separate arrivals does each place need?"
    cap = ("The fewest changes of place that explain the tree (parsimony), per place, beside the genomes sequenced there. "
           "Many genomes from few arrivals is consistent with local spread; roughly as many arrivals as genomes is consistent with repeated introduction.")
    seg, root, nodes, tips = _place_tree(S)
    if not seg:
        return not_assessed(pid, title, "needs a tree for a segment (the tree step) and a recorded place for at least two groups of k genomes", "step: alignment and tree", cap)
    got = phylo.fitch_states(root, nodes, tips)
    counts = Counter(tips.values())
    rows, tab = [], []
    for place, n in counts.most_common():
        if n < S.k:
            continue
        arrivals = got["introductions"].get(place, 0)
        rows.append({"label": place, "genomes": n, "arrivals": arrivals,
                     "per_arrival": round(n / arrivals, 2) if arrivals else None,
                     "is_root": place == got["root"]})
        tab.append([place, n, arrivals, round(n / arrivals, 2) if arrivals else "", "yes" if place == got["root"] else ""])
    if not rows:
        return insufficient(pid, title, len(counts), S.k, f"no place has at least k={S.k} genomes on the tree", cap)
    return ok(pid, title, cap, type="pg_intro", rows=rows, segment=seg, changes=got["changes"], root_place=got["root"],
              table=table_of(["Place", "Genomes on the tree", "Fewest arrivals", "Genomes per arrival", "Where the tree starts"], tab),
              note=f"Segment {seg}; {got['changes']} change(s) of place explain this tree, which is a minimum and not a count of events. "
                   "Reconstruction is conditional on the places that were sequenced: a place that sequenced more is favoured as a starting point, and a place that "
                   "sequenced nothing cannot appear at all. Nothing here says a case was infected by another case.")


def p_route_stability(S):
    """Would the same movements still show if every place had contributed the same number of genomes?"""
    pid, title = "pg_route_stability", "Do the movements survive even sampling?"
    cap = ("Each place is cut back to the same number of genomes, the reconstruction is repeated, and the share of repeats in which each movement "
           "(and each starting place) appears is reported. It is a check on sampling effort, not a measure of migration.")
    seg, root, nodes, tips = _place_tree(S)
    if not seg:
        return not_assessed(pid, title, "needs a tree for a segment and a recorded place for at least two groups of k genomes", "step: alignment and tree", cap)
    counts = Counter(tips.values())
    usable = {p: n for p, n in counts.items() if n >= S.k}
    if len(usable) < 2:
        return insufficient(pid, title, len(usable), 2, f"fewer than two places have k={S.k} genomes on the tree", cap)
    per_place = max(S.k, min(usable.values()))
    full = phylo.fitch_states(root, nodes, {n: p_ for n, p_ in tips.items() if p_ in usable})
    scan = phylo.fitch_subsample(root, nodes, {n: p_ for n, p_ in tips.items() if p_ in usable}, per_place=per_place, replicates=20)
    if not scan["replicates"]:
        return insufficient(pid, title, 0, 1, "no balanced subsample kept two places, so the check could not be run", cap)
    full_pairs = {f"{a}\u2192{b}": n for (a, b), n in full["transitions"].items()}
    rows, tab = [], []
    for route, share in sorted(scan["transitions"].items(), key=lambda kv: -kv[1]):
        rows.append({"label": route, "value": 100 * share, "n": scan["replicates"], "in_full": route in full_pairs})
        tab.append([route, full_pairs.get(route, 0), round(100 * share, 1), "yes" if route in full_pairs else "no"])
    roots = [[p_, round(100 * v, 1)] for p_, v in sorted(scan["roots"].items(), key=lambda kv: -kv[1])]
    if not rows:
        return insufficient(pid, title, 0, 1, "no movement between places survived any balanced subsample", cap)
    return ok(pid, title, cap, type="pg_stability", rows=rows, roots=roots, segment=seg, replicates=scan["replicates"], per_place=per_place,
              table=table_of(["Movement", "Changes in the full tree", "Share of balanced repeats (%)", "Also in the full tree"], tab),
              roots_table=table_of(["Starting place", "Share of balanced repeats (%)"], roots),
              note=f"{scan['replicates']} repeats, each keeping at most {per_place} genome(s) per place (segment {seg}). A movement that appears in nearly every repeat does not "
                   "depend on one place being sequenced more; one that appears rarely is a sampling artefact as much as a finding. A movement is a change of place along a "
                   "branch of one tree: it is not a transmission event and not a route between two people.")


def p_cluster_trend(S):
    """B8: is the cluster taking a larger share of what is sequenced, or did the sequencing stop?"""
    from .. import clusterdynamics as CDyn
    pid, title = "pg_cluster_trend", "Is a cluster taking a larger share, or did the sequencing stop?"
    cap = ("Each cluster's share of the genomes sequenced in the same quarter, fitted over time. Periods "
           "inside the collection-to-sequencing delay are set aside, because the most recent one is always "
           "incomplete.")
    seg, rows = _cluster_table(S)
    if not rows:
        return not_assessed(pid, title, "needs clusters of two or more genomes (the cluster step writes "
                            "08_clusters) and a tree", "step: tree and clusters", cap)
    dates = {}
    for sid, r in S.by_sample.items():
        value = str((r or {}).get("collection_date", "") or "").strip()
        if len(value) >= 7:
            dates[sid] = value
    if not dates:
        return not_assessed(pid, title, "needs a collection date for the sequenced genomes",
                            "sample metadata: collection_date", cap)
    clusters = {r["cluster"]: [s for s in r["sids"] if s in dates] for r in rows if r["n"] >= S.k}
    if not clusters:
        return insufficient(pid, title, len(rows), 1, f"every cluster has fewer than k={S.k} genomes", cap)
    delay = S.R.params.get("sequencing_delay_quarters")
    got = CDyn.run({"clusters": clusters, "dates": dates},
                   {"granularity": "quarter", "min_members": max(CDyn.MIN_MEMBERS, S.k),
                    "min_per_period": max(CDyn.MIN_PER_PERIOD, S.k),
                    "drop_last": (int(delay) if str(delay or "").strip().isdigit() else None)})
    if got["status"] != "ok":
        return insufficient(pid, title, len(clusters), 1, got["need"], cap)
    shown = [r for r in got["rows"] if r["members"] >= S.k and r.get("fitted")]
    if not shown:
        return insufficient(pid, title, len(got["rows"]), 1,
                            "no cluster of at least k genomes could be fitted over enough periods", cap)
    series = [{"label": r["cluster"], "value": r["slope"], "lo": r["low"], "hi": r["high"],
               "n": r["members"]} for r in shown]
    tab = [[r["cluster"], r["members"], len(r["periods"]), r["slope"], r["low"], r["high"],
            r["odds_per_period"], "no" if r["crosses_zero"] else "yes",
            r["activity"]["last_seen"] or "", r["activity"]["reading"]] for r in shown]
    note = (f"Fitted over {len(shown)} cluster(s) of at least k={S.k} genomes on the {seg} segment, as a share "
            f"of the genomes sequenced in the same quarter. {got['reading']}. ")
    note += (f"The last {got['dropped_periods']} quarter(s) are set aside as incomplete"
             + (", a number this run did not supply, so one quarter was assumed. "
                if got["delay_assumed"] else " using the delay this run was given. "))
    note += ("A cluster's raw size rises when sequencing rises, with no change in the cluster at all, which is "
             "why this is fitted on share rather than on count: a cluster can be taking a larger share while "
             "its count falls. A cluster here is a set of genomes within a SNP distance of one another, not a "
             "transmission chain, and a rising share is not a reproduction number or an incidence estimate - "
             "if the cluster's places began sequencing more, its share rises without one extra infection. "
             "Exploratory.")
    return ok(pid, title, cap, type="dotwhisker", rows=series, unit="change in log-odds of share per quarter",
              segment=seg, growing=got["growing"],
              table=table_of(["Cluster", "Genomes", "Quarters fitted", "Slope", "Low", "High",
                              "Odds per quarter", "Interval clears zero", "Last seen", "Activity"], tab),
              note=note)


def p_cluster_cards(S):
    """One evidence card per cluster: what is there, what it is consistent with, and what it cannot establish."""
    pid, title = "pg_cluster_cards", "Evidence for each group of close genomes"
    cap = "For every cluster of at least k genomes: its size, where and when it was sampled, how much onset information exists, and the fewest arrivals its places need."
    seg, rows = _cluster_table(S)
    if not rows:
        return not_assessed(pid, title, "needs clusters of two or more genomes (the cluster step) and a tree", "step: tree and clusters", cap)
    big = [r for r in rows if r["n"] >= S.k]
    if not big:
        return insufficient(pid, title, len(rows), 1, f"every cluster has fewer than k={S.k} genomes", cap)
    tseg, root, nodes, tips = _place_tree(S)
    arrivals = phylo.fitch_states(root, nodes, tips)["introductions"] if tseg else {}
    cards, tab = [], []
    for r in big:
        sids = r["sids"]
        dates = [S.date(s) for s in sids]
        dates = [d for d in dates if d is not None]
        onsets = sum(1 for s in sids if S.date(s, "onset_date") is not None)
        places = Counter(S.place(s) for s in sids if S.place(s))
        named = [p_ for p_, n in places.most_common() if n >= S.k] or ["mixed or small places"]
        span = round((max(dates) - min(dates)) * 12, 1) if len(dates) >= 2 else None
        mono = r.get("mono_ml")
        card = {"cluster": r["cluster"], "n": r["n"], "places": named,
                "onset_share": round(100 * onsets / r["n"], 0) if r["n"] else 0,
                "dated": len(dates), "span_months": span,
                "one_clade": None if mono is None else bool(mono),
                "arrivals": arrivals.get(named[0]) if named and named[0] in arrivals else None,
                "reading": (GRADE_LOCAL if (mono and span is not None and span <= 6 and len(named) == 1) else
                            GRADE_INTRO if mono is False else GRADE_MIXED)}
        cards.append(card)
        tab.append([r["cluster"], r["n"], ", ".join(named), card["dated"], span if span is not None else "",
                    f"{card['onset_share']:.0f}%", "" if card["one_clade"] is None else ("yes" if card["one_clade"] else "no"), card["reading"]])
    return ok(pid, title, cap, type="pg_cards", cards=cards, segment=seg,
              table=table_of(["Cluster", "Genomes", "Places", "With a collection date", "Months spanned", "With an onset date", "One clade in the tree", "Consistent with"], tab),
              note="Each card is a description of what was sequenced. None of it establishes that one case infected another: that needs field investigation, and for Lassa fever most "
                   "infections come from rodents rather than from another person. Clusters with fewer than k genomes are not listed, and a place inside a cluster is named only when "
                   f"k={S.k} of its genomes are there.")


def p_onset_sensitivity(S):
    """P7: every date-based statement, computed twice, so the reader can see what the missing onsets cost."""
    pid, title = "pg_onset_sensitivity", "Onset dates or collection dates: does the answer change?"
    cap = ("The same date-based summaries computed from onset dates and from collection dates, side by side, over the "
           "genomes that have each. Where they disagree, the missing onsets are doing the disagreeing.")
    coll = [(s_, S.date(s_)) for s_ in S.by_sample]
    coll = [(s_, d) for s_, d in coll if d is not None]
    onset = [(s_, S.date(s_, "onset_date")) for s_ in S.by_sample]
    onset = [(s_, d) for s_, d in onset if d is not None]
    if len(coll) < S.k:
        return not_assessed(pid, title, f"needs at least k={S.k} genomes with a collection date", "sample metadata", cap)
    if len(onset) < S.k:
        return not_assessed(pid, title, f"only {len(onset)} genome(s) carry an onset date, fewer than k={S.k}: there is nothing to compare the "
                            "collection-based view against. Record onset_date to fill this panel", "sample metadata", cap)

    def summarise(pairs):
        vals = sorted(d for _, d in pairs)
        n = len(vals)
        rng = np.random.default_rng(17)
        arr = np.asarray(vals, float)
        boots = np.median(rng.choice(arr, size=(400, n), replace=True), axis=1)
        lo, hi = np.percentile(boots, [2.5, 97.5])
        return {"n": n, "earliest": vals[0], "latest": vals[-1], "median": float(np.median(arr)),
                "lo": float(lo), "hi": float(hi), "span_months": round((vals[-1] - vals[0]) * 12, 1)}

    both = [s_ for s_, _ in onset if S.date(s_) is not None]
    rows, tab = [], []
    for label, pairs in (("Onset dates", onset), ("Collection dates", coll)):
        got = summarise(pairs)
        rows.append({"label": label, "value": got["median"], "lo": got["lo"], "hi": got["hi"], "n": got["n"]})
        tab.append([label, got["n"], round(got["earliest"], 2), round(got["latest"], 2), got["span_months"], round(got["median"], 3)])
    # The delay itself, where both dates exist: the quantity that makes the two views differ at all.
    delays = [(S.date(s_) - S.date(s_, "onset_date")) * 365.25 for s_ in both]
    delay_note = ""
    if len(delays) >= S.k:
        arr = np.asarray(delays, float)
        delay_note = (f" Where both dates exist ({len(delays)} genome(s)), collection follows onset by a median of "
                      f"{np.median(arr):.0f} day(s) (quartiles {np.percentile(arr, 25):.0f} to {np.percentile(arr, 75):.0f}).")
    covered = round(100 * len(onset) / len(S.by_sample), 0) if S.by_sample else 0
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="sampling date (decimal year)",
              table=table_of(["Dates used", "Genomes", "Earliest", "Latest", "Months spanned", "Median"], tab),
              coverage={"onset": len(onset), "collection": len(coll), "both": len(both), "share_with_onset": covered},
              note=f"{len(onset)} of {len(S.by_sample)} genome(s) carry an onset date ({covered:.0f}%), against {len(coll)} with a collection date. "
                   "Any time-scaled estimate on this page uses collection dates, because they are the more complete column; this panel is what that choice "
                   "costs. If the two medians sit far apart relative to their intervals, read every dated result on this page as describing when samples were "
                   "taken rather than when people fell ill." + delay_note +
                   " The genomes with an onset date are not a random subset of the rest, so this is a comparison of two views, not a correction of one.")


def _norm_place(x):
    """Place names compared case-blind, with a trailing 'State' dropped, so 'Bauchi' in the genomes meets 'Bauchi State' in the case file."""
    return re.sub(r"\s+state$", "", re.sub(r"\s+", " ", str(x or "").strip().casefold()))


def p_sampling_bias(S):
    """G5: are genomes spread across places the way reported cases are? Counts only; a place with 1 to k-1 genomes is left out of table and test."""
    from .. import seasonality as SN
    pid, title = "pg_sampling_bias", "Sequencing by place against reported cases"
    cap = ("Genomes per place against reported cases per place, and a chi-square test of whether the genomes are spread the way the cases are. "
           "A place with 1 to k-1 genomes is left out of the table and the test, so the test cannot give a withheld count back.")
    cc = C.case_counts(S.R)
    if not cc["found"]:
        return not_assessed(pid, title, (cc["problem"] or "needs a case-count file") + ": setting case_counts", "setting: case_counts", cap)
    if not cc["has_place"] or not cc["by_place"]:
        return not_assessed(pid, title, "the case-count file has no place column, so cases cannot be compared place by place: add one (setting case_counts)",
                            "setting: case_counts", cap)
    cases, label = {}, {}
    for place, months in cc["by_place"].items():
        key = _norm_place(place)
        cases[key] = cases.get(key, 0) + sum(months.values())
        label.setdefault(key, place)
    genomes = Counter(_norm_place(S.pl(r)) for r in S.rows if S.pl(r))
    outside = sum(n for key, n in genomes.items() if key not in cases)
    matched = [key for key in cases if cases[key] > 0]
    withheld = [key for key in matched if 0 < genomes.get(key, 0) < S.k]
    used = [key for key in matched if key not in withheld]
    if len(used) < 2:
        return insufficient(pid, title, len(used), 2, "fewer than two places have both reported cases and either no genomes or at least k genomes", cap)
    n_gen = sum(genomes.get(key, 0) for key in used)
    n_cas = sum(cases[key] for key in used)
    if n_gen < S.k:
        return insufficient(pid, title, n_gen, S.k, f"fewer than k={S.k} genomes fall in places that also appear in the case file", cap)
    exp = {key: n_gen * cases[key] / n_cas for key in used}
    chi2 = sum((genomes.get(key, 0) - e) ** 2 / e for key, e in exp.items() if e > 0)
    df = len(used) - 1
    p = SN._chi2_sf(chi2, df)
    rows = []
    for key in sorted(matched, key=lambda x: -cases[x]):
        g = genomes.get(key, 0)
        if key in withheld:
            rows.append([label[key], cases[key], round(100 * cases[key] / n_cas, 1), f"<{S.k}", "", "", ""])
        else:
            rows.append([label[key], cases[key], round(100 * cases[key] / n_cas, 1), g, round(100 * g / n_gen, 1),
                         round(100 * g / cases[key], 2), round(g / exp[key], 2) if exp[key] > 0 else ""])
    low = sum(1 for e in exp.values() if e < 5)
    over = [label[k_] for k_ in used if exp[k_] >= 5 and genomes.get(k_, 0) / exp[k_] >= 1.5]
    under = [label[k_] for k_ in used if exp[k_] >= 5 and genomes.get(k_, 0) / exp[k_] <= 0.5]
    if p < 0.05:
        reading = (f"The genomes are not spread across places the way reported cases are (chi-square {chi2:.1f} on {df} degree(s) of freedom, p = {p:.3g}). "
                   + (f"Places with at least 1.5 times their expected share: {', '.join(over)}. " if over else "")
                   + (f"Places with at most half their expected share: {', '.join(under)}. " if under else ""))
    else:
        reading = (f"No difference between the spread of genomes and of reported cases was found (chi-square {chi2:.1f} on {df} degree(s) of freedom, "
                   f"p = {p:.3g}). That is not evidence that they match: with few genomes the test has little power. ")
    note = (reading
            + (f"{low} place(s) have fewer than 5 expected genomes, so the chi-square p-value is approximate. " if low else "")
            + (f"{len(withheld)} place(s) with 1 to {S.k - 1} genome(s) are left out of the table and the test. " if withheld else "")
            + (f"{outside} genome(s) are in places that are not in the case file and are left out. " if outside >= S.k else
               ("Some genomes are in places that are not in the case file and are left out. " if outside else ""))
            + "This compares places only. It says nothing about age, sex, severity or time (see the sampling-coverage panel for time), or about who was "
              "chosen for sequencing within a place, and reported cases are themselves a biased count of infections.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Place", "Reported cases", "Share of cases (%)", "Genomes", "Share of genomes (%)", "Genomes per 100 cases", "Observed / expected"], rows),
              test={"chi2": round(chi2, 3), "df": df, "p": round(p, 6), "places": len(used), "genomes": n_gen, "cases": n_cas, "low_expected": low},
              note=note)


def p_ancestral(S):
    pid, title = "ancestral", "Ancestral location at the root and at clusters"
    cap = "Posterior probability of each place at the root and at the common ancestor of each cluster. A probability above 0.8 supports a specific origin; diffuse probabilities are uncertainty, not a finding."
    segs = [sg for sg in S.any_dta() if S.dta(sg)["nodes"]]
    if segs:
        sg = segs[0]
        dta = S.dta(sg)
        if not dta["converged"]:
            return not_assessed(pid, title, f"the BEAST discrete-trait chain is not converged ({dta['summary'].get('ess_min_parameter', 'ESS')} ESS {dta['summary'].get('ess_min', '?')} < 200): do not interpret; run a longer chain (setting beast_chain)", "setting: beast_chain", cap)
        rows = []
        small_places = {p for p, n in S.place_n.items() if n < S.k}
        for r in dta["nodes"]:
            kind = str(r.get("kind"))
            if kind.startswith("cluster:"):
                cid = kind.split(":", 1)[1]
                members = S.clusters(sg).get(cid, [])
                if len(members) < S.k:
                    continue
                label = f"Cluster {cid}"
            elif kind == "root":
                label = "Whole tree (root)"
            else:
                continue
            pr = _probs(r.get("location_probs")) or ({r.get("location_top"): num(r.get("location_posterior"))} if r.get("location_top") else {})
            merged = defaultdict(float)
            for p_, v in pr.items():
                merged["Other" if p_ in small_places or p_ in ("", "Unknown") else p_] += v
            if merged:
                rows.append({"group": label, "parts": {k_: round(v, 3) for k_, v in merged.items()}, "top": max(merged, key=merged.get), "age": num(r.get("age_mean"))})
        if rows:
            cats = [c for c in S.place_cats if any(c in r["parts"] for r in rows)] + (["Other"] if any("Other" in r["parts"] for r in rows) else [])
            return ok(pid, title, cap, type="pd_probbars", rows=rows, cats=cats, segment=sg,
                      table=table_of(["Node", "Most probable place", "Posterior"] + cats, [[r["group"], r["top"], r["parts"].get(r["top"])] + [r["parts"].get(c, 0) for c in cats] for r in rows]),
                      note="From the BEAST discrete-trait analysis. Places with fewer than k genomes are merged into 'Other'. Conditional on the sampled places: an over-sampled place is favoured.")
    for sg in S.segs:
        sm = (S.R.tsv(f"22_phylogeo/{sg}_phylogeo_summary.tsv") or [None])[0]
        if sm and sm.get("root_state"):
            rp = num(sm.get("root_posterior"))
            if sm["root_state"] not in ("", "Unknown") and S.place_n.get(sm["root_state"], 0) >= S.k:
                rows = [{"group": f"Whole tree (root), {sg} segment", "parts": {sm["root_state"]: rp}, "top": sm["root_state"], "age": None}]
                return ok(pid, title, cap, type="pd_probbars", rows=rows, cats=[sm["root_state"]], segment=sg,
                          table=table_of(["Node", "Most probable place", "Posterior"], [[rows[0]["group"], sm["root_state"], rp]]),
                          note="Root only, from the parsimony/Mk reconstruction of the phylogeography step. Cluster-level probabilities need the BEAST discrete-trait analysis (setting beast_trait).")
    return not_assessed(pid, title, "needs the BEAST discrete-trait analysis (setting run_beast with beast_trait=state) or the phylogeography step (run_phylogeo)", "setting: run_beast + beast_trait", cap)


# ================================================================= tab 4: directionality
def _route_rows(S, sg):
    dta = S.dta(sg)
    small = {p for p, n in S.place_n.items() if n < S.k}
    rows, dropped = [], 0
    for r in dta["routes"]:
        a, b = r.get("from", ""), r.get("to", "")
        if a in small or b in small or "Unknown" in (a, b):
            dropped += 1
            continue
        rows.append({"from": a, "to": b, "jumps": num(r.get("jumps_mean")), "lo": num(r.get("jumps_lo")), "hi": num(r.get("jumps_hi")), "inclusion": num(r.get("inclusion_posterior")),
                     "bf": num(r.get("bayes_factor")), "supported": str(r.get("supported", "")).strip().lower()})
    return rows, dropped


def p_routes(S):
    pid, title = "routes", "Supported routes (BSSVS Bayes factors)"
    cap = ("Ranked by Bayes factor for the rate between two places being non-zero under BSSVS, with expected Markov jumps. This is support for a rate, not for a route or a direction of spread; "
           "an over-sampled place is favoured as a source.")
    segs = [sg for sg in S.any_dta() if S.dta(sg)["routes"] or S.dta(sg)["status"]]
    if not segs:
        return not_assessed(pid, title, "needs the BEAST discrete-trait analysis (setting run_beast with beast_trait=state or region)", "setting: run_beast + beast_trait", cap)
    sg = segs[0]
    dta = S.dta(sg)
    if dta["status"] in ("not_run", "failed"):
        return not_assessed(pid, title, f"the discrete-trait analysis did not run: {dta['summary'].get('notes') or dta['status']}", "setting: beast_trait", cap)
    if not dta["converged"]:
        return not_assessed(pid, title, f"not converged: do not interpret ({dta['summary'].get('ess_min_parameter', 'a parameter')} ESS {dta['summary'].get('ess_min', '?')}, needs at least 200). Run a longer chain (setting beast_chain)", "setting: beast_chain", cap)
    rows, dropped = _route_rows(S, sg)
    if not rows:
        return insufficient(pid, title, 0, 1, f"no route between two places with at least {S.k} genomes", cap)
    rows.sort(key=lambda r: (-(r["bf"] if r["bf"] is not None else -1), -(r["jumps"] or 0)))
    return ok(pid, title, cap, type="pd_routes", rows=rows[:25], segment=sg, min_bf=_f(dta["summary"].get("min_bf"), 3.0),
              table=table_of(["From", "To", "Expected jumps", "Lower", "Upper", "Inclusion probability", "Bayes factor", "Supported (BF>=3, p>=0.5)"],
                             [[r["from"], r["to"], r["jumps"], r["lo"], r["hi"], r["inclusion"], r["bf"], r["supported"]] for r in rows]),
              note=f"Segment {sg}. Routes involving a place with fewer than {S.k} genomes ({dropped} route(s)) are left out. 'n/a' means the Bayes factor could not be computed (two places only).")


def p_jumps(S):
    pid, title = "jumps", "Markov-jump matrix"
    cap = "Expected number of place changes from the row place to the column place along the posterior trees. Asymmetry is a signal, not an established direction; the outlined cells are supported routes."
    segs = [sg for sg in S.any_dta() if S.dta(sg)["routes"]]
    if not segs:
        return not_assessed(pid, title, "needs the BEAST discrete-trait analysis with Markov jumps (settings beast_trait, beast_jumps)", "setting: run_beast + beast_trait", cap)
    sg = segs[0]
    if not S.dta(sg)["converged"]:
        return not_assessed(pid, title, "the discrete-trait chain is not converged: do not interpret", "setting: beast_chain", cap)
    rows, dropped = _route_rows(S, sg)
    places = sorted({r["from"] for r in rows} | {r["to"] for r in rows})
    if len(places) < 2:
        return insufficient(pid, title, len(places), 2, f"fewer than two places have at least {S.k} genomes", cap)
    idx = {p: i for i, p in enumerate(places)}
    M = [[None] * len(places) for _ in places]
    diag = [[False] * len(places) for _ in places]
    for r in rows:
        if r["jumps"] is not None:
            M[idx[r["from"]]][idx[r["to"]]] = round(r["jumps"], 2)
            diag[idx[r["from"]]][idx[r["to"]]] = r["supported"] == "yes"
    return ok(pid, title, cap, type="pd_matrix", dec=2, rows=places, cols=places, cells=M, diag=diag, numeric=True, row_title="From", col_title="To", segment=sg,
              table=table_of(["From \\ To"] + places, [[p] + [("" if v is None else v) for v in M[i]] for i, p in enumerate(places)]),
              note="Describes the sampled sequences; shared roads, markets or animal movement could produce the same pattern.")


def p_transitions(S):
    P = L.p_migration(S)
    P["id"], P["title"] = "transitions", "Expected place changes on the tree (parsimony reconstruction)"
    if P.get("status") == "ok" and P.get("type") == "matrix":
        P["type"], P["dec"] = "pd_matrix", 2
    return P


def p_external(S):
    return not_assessed("external", "Alignment with external geographic structure",
                        "needs external information on movement corridors (roads, markets, livestock or rodent movement), which is not an input of GenoSuv; no statement about plausibility is made",
                        "", "Do the supported routes follow plausible corridors? Descriptive only, and only with data this analysis does not have.")


# ================================================================= tab 5: demographic history
def _skygrid(S, sg):
    rows = S.R.tsv(f"23_beast/beast_{sg}_skygrid.tsv")
    out = []
    for r in rows:
        a, b = num(r.get("calendar_from")), num(r.get("calendar_to"))
        m, lo, hi = num(r.get("popsize_median")), num(r.get("popsize_hpd_lower")), num(r.get("popsize_hpd_upper"))
        if a is None or m is None:
            continue
        if b is None:                                            # the oldest epoch is open-ended: not drawn as a span
            continue
        out.append({"from": b, "to": a, "median": m, "lo": lo, "hi": hi})
    return sorted(out, key=lambda t: t["from"])


def p_skygrid(S):
    pid, title = "skygrid", "Skygrid: effective population size over time"
    cap = ("Posterior median (line) and 95% HPD (band) of effective population size times generation time, over calendar time. It is not the number of cases: it follows genetic diversity. "
           "Shaded months are the assumed season (setting dashboard_season_months). Seasonal sampling effort confounds any comparison with cases.")
    segs = [sg for sg in S.segs if S.R.exists(f"23_beast/beast_{sg}_skygrid.tsv") or S.R.exists(f"23_beast/beast_{sg}_summary.json")]
    if not segs:
        return not_assessed(pid, title, "needs the BEAST step (setting run_beast) with enough dated samples spanning time", "setting: run_beast", cap)
    out = {}
    for sg in segs:
        g = S.gate(sg)
        if g["beast_converged"] is not True:
            continue
        pts = _skygrid(S, sg)
        if len(pts) >= 3:
            out[sg] = {"epochs": pts, "gate_ok": bool(g.get("ok"))}
    if not out:
        why = next((S.gate(sg)["beast_verdict"] for sg in segs if S.gate(sg)["beast_verdict"]), "")
        return not_assessed(pid, title, ("not converged: do not interpret. " + why) if why else "the BEAST chain is not converged or wrote too few epochs: do not interpret; run a longer chain (setting beast_chain)", "setting: beast_chain", cap)
    cases = None
    cc = L._read_case_counts(S)
    if cc is not None:
        cm = Counter()
        for r in cc:
            m = C.month_of(r.get("date", ""))
            v = num(r.get("cases"))
            if m and v is not None:
                cm[m] += v
        if cm:
            cases = [[C.decimal_year(m), v] for m, v in sorted(cm.items())]
    rows = [[sg, f"{e['from']:.2f}", f"{e['to']:.2f}", e["median"], e["lo"], e["hi"]] for sg, o in out.items() for e in o["epochs"]]
    return ok(pid, title, cap, type="pd_skygrid", segments=out, season=S.season, cases=cases,
              table=table_of(["Segment", "From (year)", "To (year)", "Median", "HPD lower", "HPD upper"], rows),
              note="The oldest, open-ended epoch is not drawn. A band that widens back in time is the data running out, not a change. Reported cases (separate strip, own scale) appear only because a case-count file was supplied." if cases
              else "The oldest, open-ended epoch is not drawn. A band that widens back in time is the data running out, not a change. No case-count file was supplied, so no cases are overlaid.")


def p_ne_summary(S):
    pid, title = "ne_summary", "Population-size trend (descriptive)"
    cap = "First and last drawn epoch of the skygrid with their intervals. Descriptive: whether the intervals overlap is shown, not a trend verdict."
    rows = []
    for sg in S.segs:
        g = S.gate(sg)
        if g["beast_converged"] is not True:
            continue
        pts = _skygrid(S, sg)
        if len(pts) < 3:
            continue
        a, z = pts[0], pts[-1]
        overlap = not (a["hi"] is not None and z["lo"] is not None and (a["hi"] < z["lo"] or z["hi"] < a["lo"]))
        rows.append([sg, f"{a['from']:.1f} to {a['to']:.1f}", a["median"], f"{a['lo']:.3g} to {a['hi']:.3g}", f"{z['from']:.1f} to {z['to']:.1f}", z["median"], f"{z['lo']:.3g} to {z['hi']:.3g}",
                     "overlap" if overlap else "do not overlap"])
    if not rows:
        return not_assessed(pid, title, "needs a converged BEAST skygrid (setting run_beast; check the ESS flag)", "setting: run_beast", cap)
    return ok(pid, title, cap, type="table", table=table_of(["Segment", "First epoch", "Median", "95% HPD", "Last epoch", "Median", "95% HPD", "Intervals"], rows),
              note="No slope or trend is claimed: the skygrid's own smoothing links neighbouring epochs, and sampling effort changes over time.")


def p_season(S):
    pid, title = "season", "Season overlay (descriptive)"
    cap = "Mean of the skygrid median in epochs that fall in the assumed season against the others. Descriptive only; skygrid epochs are usually wider than a season."
    rows, why = [], ""
    for sg in S.segs:
        if S.gate(sg)["beast_converged"] is not True:
            continue
        pts = _skygrid(S, sg)
        if len(pts) < 3:
            continue
        width = float(np.median([p["to"] - p["from"] for p in pts]))
        if width > 0.3:
            why = f"the skygrid epochs are {width:.2f} years wide, wider than a season: a seasonal pattern cannot be resolved from them"
            continue
        ins, outs = [], []
        for p in pts:
            mid = (p["from"] + p["to"]) / 2
            month = int((mid % 1) * 12) + 1
            (ins if month in S.season else outs).append(p["median"])
        if len(ins) >= 2 and len(outs) >= 2:
            rows.append([sg, len(ins), round(float(np.mean(ins)), 3), len(outs), round(float(np.mean(outs)), 3)])
    if not rows:
        return not_assessed(pid, title, why or "needs a converged BEAST skygrid with epochs narrower than a season", "setting: run_beast", cap)
    return ok(pid, title, cap, type="table", table=table_of(["Segment", "Epochs in season", "Mean Ne in season", "Epochs outside", "Mean Ne outside"], rows),
              note="Seasonal sampling effort confounds this. Months in the assumed season: " + ", ".join(str(m) for m in S.season) + ".")


# ================================================================= tab 6: cluster structure
def p_cluster_struct(S):
    pid, title = "cluster_struct", "Cluster structure and monophyly"
    cap = ("Clusters are SNP-distance groups. Monophyly asks whether a cluster's genomes form one clade (one introduction followed by local spread) or several (consistent with repeated introductions). "
           "Posterior monophyly comes from BEAST when it ran; otherwise the single ML tree gives yes or no with no uncertainty.")
    seg, rows = _cluster_table(S)
    if not rows:
        return not_assessed(pid, title, "needs clusters of two or more genomes (the cluster step) and a tree", "step: tree and clusters", cap)
    big = [r for r in rows if r["n"] >= S.k]
    small = len(rows) - len(big)
    if not big:
        return insufficient(pid, title, len(rows), 1, f"every cluster has fewer than {S.k} genomes", cap)
    trs = []
    for r in big:
        ml = "" if r["mono_ml"] is None else ("yes" if r["mono_ml"] else "no")
        post = "" if r["mono_post"] is None else round(r["mono_post"], 3)
        tips_dated = sum(1 for s in r["sids"] if S.date(s) is not None)
        trs.append([r["cluster"], r["n"], r["place"] or "mixed", tips_dated, ml, post])
    return ok(pid, title, cap, type="table", table=table_of(["Cluster", "Genomes", "Main place", "With a collection date", "One clade in the ML tree (single tree)", "BEAST posterior monophyly"], trs),
              note=(f"{small} cluster(s) with fewer than {S.k} genomes are not listed. " if small else "") + f"Segment {seg}. A SNP cluster is near-identical by construction, so monophyly in one tree is the usual result: it is weak evidence about the number of introductions.")


def _fisher(a, b, c, d):
    """Two-sided Fisher exact p for [[a, b], [c, d]]."""
    n1, n2, k = a + b, c + d, a + c
    n = n1 + n2

    def pr(x):
        return math.comb(n1, x) * math.comb(n2, k - x) / math.comb(n, k)
    p0 = pr(a)
    lo, hi = max(0, k - n2), min(n1, k)
    return float(min(1.0, sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= p0 * (1 + 1e-9))))


def p_years(S):
    pid, title = "years", "Two calendar years compared"
    cap = ("Descriptive comparison of the places sampled and of how many genomes sit in clusters of two or more, in two calendar years. Not a test of change in transmission. "
           "Years are the setting dashboard_compare_years, else the earliest and latest years with enough genomes.")
    by_year = defaultdict(list)
    for r in S.rows:
        m = C.month_of(r.get("collection_date", ""))
        if m:
            by_year[_years(m)].append(r)
    ok_years = sorted(y for y, v in by_year.items() if len(v) >= 10)
    if len(ok_years) < 2:
        return insufficient(pid, title, len(ok_years), 2, "needs two calendar years with at least 10 dated genomes each", cap)
    if S.compare and re.fullmatch(r"\d{4},\d{4}", S.compare):
        ya, yb = (int(x) for x in S.compare.split(","))
        if ya not in by_year or yb not in by_year or len(by_year[ya]) < 10 or len(by_year[yb]) < 10:
            return insufficient(pid, title, min(len(by_year.get(ya, [])), len(by_year.get(yb, []))), 10, f"the chosen years {ya} and {yb} do not both have at least 10 dated genomes", cap)
    else:
        ya, yb = ok_years[0], ok_years[-1]
    seg = S.primary()
    in_cl = {s for c, v in S.clusters(seg).items() for s in v}
    comp = {}
    stats = []
    for y in (ya, yb):
        rows = by_year[y]
        comp[str(y)] = Counter(S.place_map.get(S.pl(r), "Other") for r in rows)
        n = len(rows)
        k_ = sum(1 for r in rows if r["sample_id"] in in_cl)
        stats.append((y, n, k_))
    rows_c, pooled = C.compose({g: dict(c) for g, c in comp.items()}, S.k, other_group="Other years", other_cat="Other")
    if len(rows_c) < 2:
        return insufficient(pid, title, len(rows_c), 2, f"a year has fewer than {S.k} genomes after pooling", cap)
    test = "not tested (each year needs at least 30 genomes and some clustered and some not)"
    pval = None
    (y1, n1, a1), (y2, n2, a2) = stats
    if min(n1, n2) >= 30 and 0 < a1 + a2 < n1 + n2:
        pval = round(_fisher(a1, n1 - a1, a2, n2 - a2), 4)
        test = f"Fisher exact test of the share in clusters of two or more: p = {pval} (n = {n1} and {n2})"
    cats = [c for c in S.place_cats if any(c in r["parts"] for r in rows_c)] + (["Other"] if any("Other" in r["parts"] for r in rows_c) else [])
    tab = [[str(y), n if n >= S.k else f"<{S.k}", k_ if k_ >= S.k or k_ == 0 else f"<{S.k}", round(100 * k_ / n, 1) if n >= S.k and k_ >= S.k else ""] for y, n, k_ in stats]
    return ok(pid, title, cap, type="pd_years", rows=rows_c, cats=cats, years=[str(ya), str(yb)], test=test, p=pval,
              table=table_of(["Year", "Genomes", f"Genomes in clusters of 2+ ({seg})", "% in clusters"], tab),
              note="Counts below k are shown as <k. Sampling differs between years, so a difference here is not a difference in transmission.")


# ================================================================= tab 7: spillover versus person-to-person
def _pairs_between(S, seg):
    out = []
    thr = S.h2h_snps
    for r in S.pairs(seg):
        if str(r.get("usable", "1")) in ("0", "False"):
            continue
        sn = num(r.get("snps"))
        if sn is None or sn > thr:
            continue
        a, b = str(r.get("a", "")).split("|")[0], str(r.get("b", "")).split("|")[0]
        if a not in S.by_sample or b not in S.by_sample or genomes.is_reference_id(r.get("a", "")) or genomes.is_reference_id(r.get("b", "")):
            continue
        oa, ob = S.date(a, "onset_date"), S.date(b, "onset_date")
        ca, cb = S.date(a), S.date(b)
        if oa is not None and ob is not None:
            d, basis = abs(oa - ob) * 365.25, "onset"
        elif ca is not None and cb is not None:
            d, basis = abs(ca - cb) * 365.25, "collection"
        else:
            continue
        out.append({"a": a, "b": b, "snps": sn, "days": d, "basis": basis})
    return out


def _grade(S, seg, row, pairs_by_sid):
    sids = row["sids"]
    n_dated = sum(1 for s in sids if S.date(s) is not None)
    close = sum(1 for p in pairs_by_sid.get(row["cluster"], []) if p["days"] <= S.h2h_days)
    why = []
    mono = None
    if row["mono_post"] is not None:
        mono = "yes" if row["mono_post"] >= 0.8 else "no" if row["mono_post"] < 0.5 else "unclear"
        why.append(f"BEAST monophyly {row['mono_post']:.2f}")
    elif row["mono_ml"] is not None:
        mono = "yes" if row["mono_ml"] else "no"
        why.append("one clade in the ML tree" if row["mono_ml"] else "not one clade in the ML tree")
    pl, share = _dominant_place(S, sids)
    why.append(f"{close} pair(s) within {S.h2h_snps} SNPs and {S.h2h_days:g} days")
    if n_dated < 3:
        return GRADE_NODATA, f"only {n_dated} genome(s) with a date", close, mono
    if mono == "yes" and close >= 1 and pl is not None and share >= 0.8:
        return GRADE_LOCAL, "; ".join(why + [f"{share:.0%} in one place"]), close, mono
    if mono == "no":
        return GRADE_INTRO, "; ".join(why), close, mono
    return GRADE_MIXED, "; ".join(why), close, mono


def p_evidence(S):
    pid, title = "evidence", "Evidence pattern per cluster and place"
    cap = ("Hypothesis-generating. Each cluster of at least k genomes gets a descriptive grade from stated rules: monophyly, pairs close in both sequence and time, and concentration in one place. "
           "A grade is never a verdict and never an estimate of how many cases were person-to-person.")
    seg, rows = _cluster_table(S)
    if not rows:
        return not_assessed(pid, title, "needs clusters of two or more genomes with collection dates (the cluster step, sample dates)", "step: tree and clusters", cap)
    pairs = _pairs_between(S, seg)
    cl_of = {}
    for c, sids in S.clusters(seg).items():
        for s in sids:
            cl_of[s] = c
    by_cluster = defaultdict(list)
    for p in pairs:
        if cl_of.get(p["a"]) and cl_of.get(p["a"]) == cl_of.get(p["b"]):
            by_cluster[cl_of[p["a"]]].append(p)
    big = [r for r in rows if r["n"] >= S.k]
    small = len(rows) - len(big)
    if not big:
        return insufficient(pid, title, len(rows), 1, f"every cluster has fewer than {S.k} genomes", cap)
    trs, per_place = [], defaultdict(lambda: Counter())
    for r in big:
        g, why, close, mono = _grade(S, seg, r, by_cluster)
        pl, share = _dominant_place(S, r["sids"])
        trs.append([r["cluster"], r["n"], pl or "mixed", g, why])
        per_place[pl or "mixed"][g] += 1
    in_cl = sum(1 for r in S.rows if r["sample_id"] in cl_of)
    tp = []
    kept, pooled, hidden = pool_small(dict(Counter(S.pl(r) for r in S.rows)), S.k)
    for p in sorted(kept, key=lambda x: -kept[x]):
        if p == "Unknown":
            continue
        n_p = kept[p]
        c_p = sum(1 for r in S.rows if S.pl(r) == p and r["sample_id"] in cl_of)
        gc = per_place.get(p, Counter())
        tp.append([p, n_p, round(100 * c_p / n_p, 1) if c_p >= S.k or c_p == 0 else "", sum(gc.values()), gc[GRADE_LOCAL], gc[GRADE_INTRO], gc[GRADE_MIXED], gc[GRADE_NODATA]])
    tr = S.R.tsv("24_transmission/transmission_summary.tsv")
    note = (f"{small} cluster(s) with fewer than {S.k} genomes are not graded individually. " if small else "") + (
        f"Segment {seg}. Rules: '{GRADE_LOCAL}' = one clade, at least one pair within {S.h2h_snps} SNPs and {S.h2h_days:g} days, and at least 80% in one place; "
        f"'{GRADE_INTRO}' = the cluster is not one clade; '{GRADE_NODATA}' = fewer than 3 dated genomes; otherwise '{GRADE_MIXED}'. Thresholds are operational defaults (settings dashboard_h2h_max_days, cluster_snps). "
        "Genetic closeness does not show a case-to-case link: Lassa cases often share a rodent source. No contact data are available, so serial intervals cannot be estimated."
        + (" A transmission-tree run is available (24_transmission): it is hypothesis-only and is not used in these grades." if tr else ""))
    return ok(pid, title, cap, type="pd_grades", clusters={"columns": ["Cluster", "Genomes", "Main place", "Pattern", "Why"], "rows": trs},
              places={"columns": ["Place", "Genomes", "% in clusters of 2+", "Clusters graded", "local chains", "repeated introductions", "mixed", "insufficient"], "rows": tp},
              table=table_of(["Cluster", "Genomes", "Main place", "Pattern", "Why"], trs), note=note)


def p_pairs(S):
    pid, title = "pairs", "Time between genetically close pairs"
    cap = (f"Pairs of genomes within {S.h2h_snps} SNPs of each other, by the days between their onset dates (collection dates where onset is missing). "
           "Not a serial interval: direction is unknown, a shared rodent source cannot be excluded, and unobserved intermediate cases are invisible.")
    seg = S.primary()
    pairs = _pairs_between(S, seg)
    if not pairs:
        return not_assessed(pid, title, "needs the cluster step (pairwise SNP distances in 08_clusters) and dates for both genomes of a pair", "step: tree and clusters", cap)
    if len(pairs) < 5:
        return insufficient(pid, title, len(pairs), 5, "too few close pairs with dates to describe", cap)
    edges = [(0, 7, "0 to 7 days"), (8, 14, "8 to 14"), (15, 21, "15 to 21"), (22, 42, "22 to 42"), (43, 90, "43 to 90"), (91, 10 ** 6, "over 90")]
    bins = []
    for lo, hi, lab in edges:
        n = sum(1 for p in pairs if lo <= int(round(p["days"])) <= hi)
        bins.append({"label": lab, "n": n if n >= S.k or n == 0 else None})
    ob = sum(1 for p in pairs if p["basis"] == "onset")
    sm = S.R.read_json(f"22_phylo_signal/onset_intervals_{seg}.json") or {}
    note = (f"{ob} pairs use onset dates and {len(pairs) - ob} use collection dates. Bins with fewer than {S.k} pairs show as <k. No total is shown." +
            (f" Onset-interval summary from the tree step: median {sm.get('median_days')} days (interquartile range {sm.get('q1_days')} to {sm.get('q3_days')})." if sm.get("median_days") is not None else ""))
    return ok(pid, title, cap, type="pd_pairs", bins=bins, threshold_days=S.h2h_days, snps=S.h2h_snps, segment=seg,
              table=table_of(["Days between dates", "Pairs"], [[b["label"], b["n"] if b["n"] is not None else f"<{S.k}"] for b in bins]), note=note)


def p_transmission(S):
    pid, title = "transmission", "Transmission-tree module (hypothesis only)"
    cap = "Output of the optional TransPhylo / outbreaker2 step, shown with its own caveats verbatim. Links are anonymised sample labels. Lassa is mostly rodent-to-human spillover; these methods assume person-to-person chains."
    d = S.R.path("24_transmission")
    if not d.is_dir() or not any(d.iterdir()):
        return not_assessed(pid, title, "the optional step 'Transmission trees' was not run for this run", "setting: run_transmission", cap)
    caveat = S.R.text("24_transmission/TRANSMISSION_CAVEATS.txt", 3000).strip()
    links = S.R.tsv("24_transmission/transmission_links.tsv")
    summ = S.R.tsv("24_transmission/transmission_summary.tsv")
    best = [r for r in links if r.get("best_for_infectee") == "yes" and (num(r.get("probability")) or 0) >= 0.5 and r.get("infector") != "unsampled"]
    lrows = [[r.get("segment", ""), r.get("method", ""), S.R.labels(r.get("infectee", "")), S.R.labels(r.get("infector", "")), round(num(r.get("probability")) or 0, 2)] for r in best[:20]]
    files = []
    if summ:
        cols = list(summ[0])[:7]
        files.append({"name": "transmission_summary.tsv", "columns": cols, "rows": [[r.get(c, "") for c in cols] for r in summ[:15]], "n_rows": len(summ)})
    if lrows:
        files.append({"name": f"best links with probability at least 0.5 (anonymised; {len(best)} in all)", "columns": ["Segment", "Method", "Infectee", "Infector", "Probability"], "rows": lrows, "n_rows": len(best)})
    if not caveat and not files:
        return not_assessed(pid, title, "the step wrote no result tables (see 24_transmission/)", "setting: run_transmission", cap)
    return ok(pid, title, cap, type="module", files=files, caveats=([{"name": "TRANSMISSION_CAVEATS.txt", "text": caveat}] if caveat else []),
              table=table_of(["Item", "Rows"], [[f["name"], f["n_rows"]] for f in files]))


def p_epi_models(S):
    P = L._module(S, "epi_models", "Case-count models (Rt, nowcast, signals, SEIR)", "29_epi_models", "run_epi_models", ["rt*.tsv", "anomal*.tsv", "nowcast*.tsv", "seir*.tsv"],
                  ["caveats*.txt", "*caveat*.txt"], "Transmission, reporting delay and unusual weeks. From the sample table these describe sequenced samples only, not incidence.", "Case-count models")
    return P


def p_beast_card(S):
    pid, title = "beast_card", "BEAST status and caveats"
    cap = "Status of the BEAST step per segment, and the discrete-trait caveats verbatim."
    st = S.R.tsv("23_beast/beast_status.tsv")
    cav = S.R.text("23_beast/DTA_CAVEATS.txt", 3000).strip()
    if not st and not cav:
        return not_assessed(pid, title, "the optional step 'BEAST skygrid' was not run for this run", "setting: run_beast", cap)
    files = []
    if st:
        cols = list(st[0])[:8]
        files.append({"name": "beast_status.tsv", "columns": cols, "rows": [[r.get(c, "") for c in cols] for r in st[:10]], "n_rows": len(st)})
    return ok(pid, title, cap, type="module", files=files, caveats=([{"name": "DTA_CAVEATS.txt", "text": cav}] if cav else []), table=table_of(["File", "Rows"], [[f["name"], f["n_rows"]] for f in files] or [["DTA_CAVEATS.txt", 1]]))


# ================================================================= tab 8: limitations
def p_missing(S):
    pid, title = "missing", "Missing-data summary"
    cap = "What this analysis had to work with, as live numbers. Contact-tracing data are never an input here, so serial-interval claims are not possible."
    n = len(S.rows)
    if not n:
        return not_assessed(pid, title, "needs the sample table", "step: sample table", cap)
    cl = S.clusters(S.primary())
    dta_done = [sg for sg in S.any_dta() if S.dta(sg)["status"].startswith("done")]
    rows = [["Genomes", n, ""],
            ["With a collection date", S.n_dated, f"{100 * S.n_dated / n:.0f}%"],
            ["With an onset date", S.n_onset, f"{100 * S.n_onset / n:.0f}%"],
            ["With both dates", S.n_both, f"{100 * S.n_both / n:.0f}%"],
            ["With a place", S.n_place, f"{100 * S.n_place / n:.0f}%"],
            ["Contact-tracing data", "not an input", "serial-interval claims are not possible"],
            ["Clusters of 2 or more genomes", len(cl), f"segment {S.primary()}"],
            ["Dated tree (TreeTime)", "yes" if any(S.timetree(sg) for sg in S.segs) else "no", ""],
            ["BEAST skygrid run", "yes" if any(S.R.exists(f"23_beast/beast_{sg}_summary.tsv") for sg in S.segs) else "no", ""],
            ["BEAST discrete-trait run", ("yes (" + ", ".join(dta_done) + ")") if dta_done else "no", ""],
            ["Reported case counts", "supplied" if L._read_case_counts(S) is not None else "not supplied", "needed for any cases overlay"]]
    return ok(pid, title, cap, type="table", table=table_of(["Item", "Value", "Note"], rows), note="Percentages are of all genomes in the sample table.")


def p_cancannot(S):
    pid, title = "cancannot", "What this analysis can and cannot say"
    n = len(S.rows)
    can = [f"Describe how {n} sequenced genomes are structured in time and place, and how many form clusters of near-identical genomes.",
           "Test whether sequences from the same place sit closer on the tree than chance (permutation test, tab 3).",
           "Give dates of common ancestors with intervals where the data carry temporal signal (tab 2), and say plainly where they do not.",
           "Show which place pairs have support for a non-zero rate under BSSVS when the discrete-trait chain has converged (tab 4).",
           "Describe clusters as consistent with local chains, with repeated introductions, or mixed, from stated rules (tab 7)."]
    cannot = [f"Attribute individual cases to spillover or to person-to-person spread: only {S.n_onset} of {n} genomes have onset dates and there are no contact data.",
              "Estimate a serial interval or the proportion of cases that were person-to-person.",
              "Say where infections happened or the route or direction of spread: places that sequence more are over-represented.",
              "Read effective population size as case numbers, or compare a season with cases without confounding by sampling effort.",
              "Compare a place-structured model with a panmictic null by Bayes factor (not computed)."]
    return ok(pid, title, "", type="pd_cancannot", can=can, cannot=cannot, table=table_of(["Can say", "Cannot say"], [[a, b] for a, b in zip(can, cannot)]))


# ================================================================= assembly
def _kpis(S):
    seg = S.primary()
    root = None
    for sg in S.segs:
        for r in S.dta(sg)["nodes"]:
            if str(r.get("kind")) == "root" and num(r.get("age_mean")) is not None and root is None:
                root = f"{num(r['age_mean']):.1f}"
    conv = [S.dta(sg)["converged"] for sg in S.any_dta()] + [S.gate(sg)["beast_converged"] for sg in S.segs if S.gate(sg)["beast_converged"] is not None]
    return {"n": len(S.rows), "dated": S.n_dated, "onset": S.n_onset, "places": len({S.pl(r) for r in S.rows} - {"Unknown"}), "clusters": sum(1 for v in S.clusters(seg).values()),
            "root": root, "conv": ("yes" if conv and all(conv) else "no" if conv else "no chain run")}


def build(R, **opts) -> dict:
    S = _P(R)
    shared: dict = {}
    funcs = [("framing", p_framing), ("tree", lambda s: p_tree(s, shared)), ("sampling", p_sampling), ("onset", p_onset),
             ("dating_gate", p_gate), ("tmrca", p_tmrca), ("timeline", p_timeline), ("clades", p_clades),
             ("perm", p_perm), ("mantel", p_mantel), ("within_between", p_within_between), ("ancestral", p_ancestral),
             ("pg_sampling_bias", p_sampling_bias), ("pg_introductions", p_introductions), ("pg_dispersal", p_dispersal), ("pg_route_stability", p_route_stability), ("pg_cluster_cards", p_cluster_cards), ("pg_cluster_trend", p_cluster_trend), ("pg_onset_sensitivity", p_onset_sensitivity),
             ("routes", p_routes), ("jumps", p_jumps), ("transitions", p_transitions), ("external", p_external),
             ("skygrid", p_skygrid), ("ne_summary", p_ne_summary), ("season", p_season),
             ("cluster_struct", p_cluster_struct), ("years", p_years),
             ("evidence", p_evidence), ("pairs", p_pairs), ("transmission", p_transmission), ("epi_models", p_epi_models),
             ("missing", p_missing), ("cancannot", p_cancannot), ("beast_card", p_beast_card)]
    panels = {}
    for pid, fn in funcs:
        panels[pid] = _safe(fn, pid, pid.replace("_", " ").capitalize())(S)
    k = _kpis(S)
    tabs = [
        {"id": "overview", "title": "1 · Overview & phylogeny", "kpis": [C.kpi("Genomes", k["n"]), C.kpi("Dated", k["dated"], "collection date"), C.kpi("With onset date", k["onset"], f"of {k['n']}")],
         "panels": ["framing", "tree", "sampling", "pg_sampling_bias", "onset"]},
        {"id": "dating", "title": "2 · tMRCA & introduction", "kpis": [C.kpi("Root date", k["root"] or "not estimated", "BEAST posterior mean (year)" if k["root"] else "")],
         "panels": ["dating_gate", "tmrca", "timeline", "clades"]},
        {"id": "spatial", "title": "3 · Spatial structure", "kpis": [C.kpi("Places", k["places"], "with samples")], "panels": ["perm", "mantel", "within_between", "ancestral", "pg_introductions", "pg_dispersal", "pg_route_stability"]},
        {"id": "direction", "title": "4 · Directionality", "kpis": [], "panels": ["routes", "jumps", "transitions", "external", "beast_card"]},
        {"id": "demography", "title": "5 · Demographic history", "kpis": [C.kpi("BEAST chains converged", k["conv"])], "panels": ["skygrid", "ne_summary", "season"]},
        {"id": "clusters", "title": "6 · Cluster structure", "kpis": [C.kpi("Clusters of 2+", k["clusters"], f"segment {S.primary()}")], "panels": ["cluster_struct", "pg_cluster_cards", "pg_cluster_trend", "years"]},
        {"id": "h2h", "title": "7 · Spillover vs person-to-person", "kpis": [], "panels": ["evidence", "pairs", "transmission", "epi_models", "pg_onset_sensitivity"]},
        {"id": "limits", "title": "8 · Limitations", "kpis": [], "panels": ["missing", "cancannot"]},
    ]
    pack = C.pack_payload(KIND, TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["cats"] = S.place_cats
    pack["strip"] = [C.kpi("Genomes", k["n"]), C.kpi("Dated", k["dated"]), C.kpi("With onset date", k["onset"]), C.kpi("Places", k["places"]), C.kpi("Clusters of 2+", k["clusters"]),
                     C.kpi("Root date", k["root"] or "not estimated"), C.kpi("BEAST converged", k["conv"])]
    pack["cat_name"] = "Place"
    pack["shared"] = shared
    pack["banner"] = EXPLORATORY
    return pack


PACK = {"kind": KIND, "build": build, "js": "pack_phylodynamics.js"}
