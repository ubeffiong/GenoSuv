"""Pack 'lineage': genomic characterisation and lineage (workstream A) - what was sequenced, how complete it is, which lineage or group each genome
falls in, how diverse and how structured in time and place the set is.

Every panel is computed from the results folder; a panel whose inputs are missing says what it needs (see common.not_assessed). Operational
thresholds (depth, completeness tiers) come from params_used.json and the pathogen profile and are captioned as operational defaults.
"""
from __future__ import annotations

import csv
import io
import re
from collections import Counter, defaultdict

import numpy as np

from .. import distances, genomes, phylo
from ..seqio import read_fasta
from . import common as C
from .common import (insufficient, kpi, mask, not_assessed, num, ok, pool_small, table_of)

TITLE = "Genomic characterisation and lineage"
RULES = [
    ("Segment separation", "Segments are never collapsed into one 'genome completeness' number: recovery differs by segment and carries different phylogenetic signal."),
    ("Lineage or group", "A designation is called a lineage only when the pathogen profile says the labels are curated (or Nextclade/CLASV made the call). Otherwise it is the nearest reference group in the panel, a clustering label that must not be reported as a lineage."),
    ("Screens, not tests", "Reassortment, recombination and divergence flags are screens. They point at genomes to inspect with independent trees and read-level checks."),
    ("Operational thresholds", "Depth, completeness tiers and divergence cut-offs are operational defaults of this pipeline, not validated limits. State the values used in anything you report."),
    ("Small numbers are hidden", "Any place, period or lineage group with fewer than k genomes is pooled and not shown separately; a total is never shown next to a hidden cell it would reveal."),
    ("Describes the sequences", "Time and place patterns describe the genomes that were sequenced. Places and weeks that sequence more are over-represented; this is not incidence, and not the route of spread."),
]
EXPLORATORY = "Exploratory: computed from this run's own files; not validated on real data unless a validation record says so."
MAX_TREE_TIPS = 700


class _S:
    """Shared, lazily computed inputs for the panels of this pack."""

    def __init__(self, R):
        self.R = R
        self.rows = R.table
        self.k = R.k
        self.lin_field, self.curated = R.lineage_field()
        self.cat_name = "Lineage" if self.curated else "Nearest-reference group (not a lineage)"
        self.by_sample = {r["sample_id"]: r for r in self.rows}
        self.min_depth = int(num(R.params.get("min_depth")) or 10)
        self._aln, self._trees, self._screen = {}, {}, None
        cnt = Counter(self.cat(r) for r in self.rows if self.cat(r) != "Unassigned")
        self.cats = [c for c, _ in cnt.most_common(7)]
        self.has_other_cats = len(cnt) > 7

    def cat(self, r) -> str:
        v = str(r.get(self.lin_field, "") or "").strip()
        return "Unassigned" if C.blank(v) else v

    def state(self, r) -> str:
        v = str(r.get("state", "") or "").strip()
        return "Unknown" if C.blank(v) else v

    def aln(self, seg):
        if seg not in self._aln:
            p = self.R.path(f"07_phylo/{seg}.aln.fasta")
            self._aln[seg] = read_fasta(str(p)) if p.is_file() and p.stat().st_size else {}
        return self._aln[seg]

    def tree(self, seg):
        if seg not in self._trees:
            t = None
            p = self.R.path(f"07_phylo/{seg}.treefile")
            if p.is_file() and p.stat().st_size:
                try:
                    t = phylo.parse_newick(p.read_text(encoding="utf-8"))
                except ValueError:
                    t = None
            self._trees[seg] = t
        return self._trees[seg]

    def screen(self):
        if self._screen is None:
            self._screen = self.R.tsv("05_genome_qc/lineage_screen.tsv")
        return self._screen

    def seg_comp(self, r, seg):
        return num(r.get(f"completeness_{seg}"))

    def sample_of(self, tip: str) -> str:
        return (tip or "").split("|")[0]


def _safe(fn, pid, title):
    """A panel that fails to compute is reported as not assessed with the reason; it never takes the dashboard down."""
    def run(S):
        try:
            return fn(S)
        except Exception as e:                                                  # noqa: BLE001 - degrade, say why
            return not_assessed(pid, title, f"this panel could not be computed from the files found ({type(e).__name__}: {str(e)[:120]})")
    return run


# ================================================================= tab 1: lineage and diversity
def p_lineage_by_place(S):
    pid, title = "lineage_by_place", f"{S.cat_name} by state"
    cap = f"Share of genomes in each {'lineage' if S.curated else 'reference group'}, by state. Click a row to open its detail."
    if not any(S.state(r) != "Unknown" for r in S.rows):
        return not_assessed(pid, title, "needs a state for each sample in the sample-information table (metadata column 'state')", "metadata", cap)
    by: dict = defaultdict(Counter)
    for r in S.rows:
        c = S.cat(r)
        if c != "Unassigned":
            by[S.state(r)][c] += 1
    if not by:
        return not_assessed(pid, title, "no genome has a lineage or group call yet (the genome QC step must call at least one genome)", "step: genome QC", cap)
    rows, hid = C.compose(by, S.k, "Other states")
    if not rows:
        return insufficient(pid, title, sum(sum(v.values()) for v in by.values()), S.k, f"every state has fewer than k={S.k} genomes", cap)
    cats = [c for c in S.cats if any(c in r["parts"] for r in rows)] + (["Other"] if any("Other" in r["parts"] for r in rows) else [])
    tab = table_of(["State", "Genomes"] + cats, [[r["group"], r["total"]] + [r["parts"].get(c, 0) for c in cats] for r in rows])
    return ok(pid, title, cap, type="stackpct", rows=rows, cats=cats, hidden=hid, drill=(S.R.geo_level == "lga"), table=tab,
              note=f"States with fewer than {S.k} genomes are pooled; categories below {S.k} inside a state are pooled as 'Other'.")


def p_tile_map(S):
    pid, title = "tile_map", "Geographic distribution"
    cap = ("Map: state boundaries from GRID3's Nigeria administrative level 1 layer. Each ring is placed at the state capital (not a sample location), sized by genomes, and shows category share. "
           "Tiles: one tile per state grouped by geopolitical zone, coloured by the most common category.")
    by: dict = defaultdict(Counter)
    for r in S.rows:
        c = S.cat(r)
        by[S.state(r)][c if c != "Unassigned" else "Unassigned"] += 1
    if not by or set(by) == {"Unknown"}:
        return not_assessed(pid, title, "needs a state for each sample in the sample-information table", "metadata", cap)
    rows, hid = C.compose(by, S.k, "Other states")
    shown = {r["group"]: r for r in rows if not r["pooled"]}
    pooled_names = {s for s in by if s not in shown and s != "Unknown"}
    known = {C.canon_state(s): s for s in by if C.canon_state(s)}
    nigerian = len(known) > 0

    def tile(name, raw=None):
        raw = raw or name
        geo = {"lat": C.CAPITALS[name][0], "lon": C.CAPITALS[name][1]} if name in C.CAPITALS else {}
        if raw in shown:
            r = shown[raw]
            top = max(r["parts"].items(), key=lambda t: t[1])
            dom = top[0] if top[1] / r["total"] >= 0.5 else "mixed"
            return {"name": name, "abbr": C.abbr(name), "state": "data", "n": r["total"], "dom": dom, "parts": r["parts"], **geo}
        if raw in pooled_names:
            return {"name": name, "abbr": C.abbr(name), "state": "pooled", **geo}
        return {"name": name, "abbr": C.abbr(name), "state": "none", **geo}

    zones = []
    if nigerian:
        for z, names in C.ZONES.items():
            zones.append({"zone": z, "tiles": [tile(n, known.get(n)) for n in names]})
        other = [s for s in by if not C.canon_state(s) and s != "Unknown"]
        if other or "Unknown" in by:
            zones.append({"zone": "Not matched to a state", "tiles": [tile(s) for s in sorted(other)] + ([tile("Unknown")] if "Unknown" in by else [])})
    else:
        names = sorted(by, key=lambda s: -sum(by[s].values()))
        zones.append({"zone": "Places", "tiles": [tile(s) for s in names]})
    flat = [t for z in zones for t in z["tiles"] if t["state"] != "none"]
    tab = table_of(["Place", "Zone", "Genomes", "Most common"], [[t["name"], z["zone"], t.get("n", "<k" if t["state"] == "pooled" else ""), t.get("dom", "")]
                                                               for z in zones for t in z["tiles"] if t["state"] != "none"])
    lga_data = {}
    if nigerian and S.R.geo_level == "lga":
        by_lga = defaultdict(lambda: defaultdict(Counter))
        for r in S.rows:
            state = C.canon_state(S.state(r))
            lga = str(r.get("lga", "") or "").strip()
            cat = S.cat(r)
            if state and lga and cat != "Unassigned":
                by_lga[state][lga][cat] += 1
        for state, by_name in by_lga.items():
            rows_, _ = C.compose(by_name, S.k, "Other LGAs")
            # Only identifiable LGA rows are mapped. Small LGAs remain visually undifferentiated.
            lga_data[state] = [r for r in rows_ if not r["pooled"] and r["group"] != "Other LGAs"]
    return ok(pid, title, cap, type="tiles", zones=zones, cats=S.cats, table=tab,
              boundaries=(C.nigeria_boundaries() if nigerian else None),
              lga_boundaries=(C.nigeria_lga_boundaries() if nigerian else None), lga_data=lga_data,
              lga_enabled=(S.R.geo_level == "lga"),
              boundary_source="GRID3 Nigeria Operational State and LGA Boundaries, 2020; eHealth Africa and Proxy Logics (CC BY 4.0).",
              note=f"Grey tiles hold fewer than {S.k} genomes or were pooled with one that does; their counts are not shown. State boundaries are contextual. Rings are at state capitals, not sample coordinates.")


def p_explore(S):
    """Drill-down explorer: group genomes by one dimension, colour by a second, open a group and split it by a third.
    Every cross-tabulation is pooled in Python with compose() (groups and cells below k), so the page never holds a count it must not show."""
    pid, title = "explore", "Explore: group, colour and drill down"
    cap = "Use Setup to choose how genomes are grouped and coloured; click a group to open it and split it by another dimension."
    mons = {r["sample_id"]: C.month_of(r.get("collection_date", "")) for r in S.rows}
    dated = [m for m in mons.values() if m]
    gran = "month" if dated and C.span_months(dated) <= 14 else "quarter"
    dims = [("cat", S.cat_name.split(" (")[0], lambda r: S.cat(r)),
            ("state", "State", lambda r: S.state(r))]
    if any(C.canon_state(S.state(r)) for r in S.rows):
        dims.append(("zone", "Geopolitical zone", lambda r: C.zone_of(C.canon_state(S.state(r)) or "") or "Unknown"))
    if dated:
        dims.append(("period", "Sampling " + gran, lambda r: C.period_of(mons[r["sample_id"]], gran) if mons[r["sample_id"]] else "Unknown"))
    vals = {d: {r["sample_id"]: fn(r) for r in S.rows} for d, _, fn in dims}
    useful = [d for d, _, _ in dims if len({v for v in vals[d].values() if v not in ("Unknown", "Unassigned")}) >= 1]
    dims = [t for t in dims if t[0] in useful]
    if len(dims) < 2 or len(S.rows) < S.k:
        return not_assessed(pid, title, "needs at least two of: a lineage or group call, a state, a collection date", "metadata", cap)
    ids = [r["sample_id"] for r in S.rows]

    def xtab(a, b, subset):
        by: dict = defaultdict(Counter)
        for i in subset:
            by[vals[a][i]][vals[b][i]] += 1
        rows, _ = C.compose(by, S.k, "Other (pooled)")
        return rows

    pairs, inner = {}, {}
    for a, _, _ in dims:
        for b, _, _ in dims:
            if a == b:
                continue
            pairs[f"{a}|{b}"] = xtab(a, b, ids)
            for r in pairs[f"{a}|{b}"]:
                if r["pooled"]:
                    continue
                sub = [i for i in ids if vals[a][i] == r["group"]]
                for c, _, _ in dims:
                    if c not in (a, b):
                        inner[f"{a}={r['group']}|{c}|{b}"] = xtab(c, b, sub)
    order = {d: [v for v, _ in Counter(vals[d].values()).most_common()] for d, _, _ in dims}
    if "period" in order:
        order["period"] = sorted(order["period"])
    first = pairs[f"{dims[1][0]}|{dims[0][0]}"]
    tab = table_of([dims[1][1], "Genomes"] + order[dims[0][0]][:8], [[r["group"], r["total"]] + [r["parts"].get(c, 0) for c in order[dims[0][0]][:8]] for r in first])
    return ok(pid, title, cap, type="explore", dims=[{"id": d, "label": l} for d, l, _ in dims], pairs=pairs, inner=inner, order=order,
              start={"group": dims[1][0], "color": dims[0][0], "split": dims[2][0] if len(dims) > 2 else None}, table=tab,
              note=f"Groups with fewer than {S.k} genomes are pooled as 'Other (pooled)'; inside a group, values below {S.k} are pooled as 'Other'. Counts are genomes sequenced, which follow sampling effort.")


def p_lineage_drill(S):
    pid, title = "lineage_drill", "Detail below the state"
    cap = "Composition by local government area (LGA) for the selected state."
    if S.R.geo_level != "lga":
        return not_assessed(pid, title, "LGA detail is off by default because small areas can identify people; it is shown only when 'Geographic detail in outputs' is set to LGA", "setting: geo_level = lga", cap)
    out: dict = {}
    for st in sorted({S.state(r) for r in S.rows}):
        by: dict = defaultdict(Counter)
        for r in S.rows:
            if S.state(r) == st and S.cat(r) != "Unassigned":
                lg = str(r.get("lga", "") or "").strip()
                by["Unknown" if C.blank(lg) else lg][S.cat(r)] += 1
        rows, _ = C.compose(by, S.k, "Other LGAs")
        if rows and sum(r["total"] for r in rows) >= S.k:
            out[st] = rows
    if not out:
        return insufficient(pid, title, 0, S.k, f"no state has at least {S.k} genomes with an LGA", cap)
    cats = S.cats + (["Other"] if S.has_other_cats else [])
    return ok(pid, title, cap, type="drill", states=out, cats=cats,
              table=table_of(["State", "LGA", "Genomes"] + cats, [[st, r["group"], r["total"]] + [r["parts"].get(c, 0) for c in cats] for st, rs in out.items() for r in rs]))


def p_temporal(S):
    pid, title = "temporal", f"Over time: {S.cat_name.lower()}"
    cap = "Proportions of each category per sampling period. Shows what was sequenced, which follows sampling effort; not incidence."
    mons = [(C.month_of(r.get("collection_date", "")), S.cat(r)) for r in S.rows]
    dated = [(m, c) for m, c in mons if m and c != "Unassigned"]
    if not dated:
        return not_assessed(pid, title, "needs collection dates for the samples (metadata column 'collection_date')", "metadata", cap)
    span = C.span_months([m for m, _ in dated])
    gran = "month" if span <= 14 else "quarter"
    by: dict = defaultdict(Counter)
    for m, c in dated:
        by[C.period_of(m, gran)][c] += 1
    periods = sorted(by)
    kept, pooled, hidden = pool_small({p: sum(by[p].values()) for p in periods}, S.k)
    shown = [p for p in periods if p in kept]
    if len(shown) < 3:
        return insufficient(pid, title, len(shown), 3, f"only {len(shown)} sampling period(s) hold at least {S.k} genomes", cap)
    rows = []
    for p in periods:
        if p in kept:
            r = C._row(p, by[p], S.k, "Other")
            rows.append({"label": p, "total": r["total"], "parts": r["parts"]})
        else:
            rows.append({"label": p, "hidden": True})
    cats = [c for c in S.cats if any(c in (r.get("parts") or {}) for r in rows)] + (["Other"] if any("Other" in (r.get("parts") or {}) for r in rows) else [])
    undated = len(S.rows) - len(dated)
    return ok(pid, title, cap, type="stackperiod", periods=rows, cats=cats, gran=gran,
              note=f"{gran.capitalize()}ly periods. Periods with fewer than {S.k} genomes are shown as gaps." + (f" {undated} sample(s) without a date or call are not in this chart." if undated else ""),
              table=table_of(["Period", "Genomes"] + cats, [[r["label"], r.get("total", "<k")] + [(r.get("parts") or {}).get(c, "") for c in cats] for r in rows]))


def p_diversity(S):
    pid, title = "diversity", "Diversity metrics"
    cap = "Nucleotide diversity (pi per site) and Tajima's D of the study genomes, per segment."
    segs = []
    for seg in S.R.segments:
        rows = S.R.tsv(f"15_evolution/diversity_{seg}/diversity_groups.tsv")
        if not rows:
            continue
        allr = next((r for r in rows if r.get("group") == "ALL"), None)
        groups = [{"group": r["group"], "n": int(num(r.get("n")) or 0), "pi": num(r.get("pi_per_site_complete_sites") or r.get("pi_per_site")), "tajima_d": num(r.get("tajima_d"))}
                  for r in rows if r.get("group") != "ALL" and (num(r.get("n")) or 0) >= S.k]
        segs.append({"seg": seg, "n": int(num(allr.get("n")) or 0) if allr else None, "pi": num((allr or {}).get("pi_per_site_complete_sites")),
                     "tajima_d": num((allr or {}).get("tajima_d")), "segregating": num((allr or {}).get("segregating_sites_complete")), "groups": groups})
    if not segs:
        return not_assessed(pid, title, "needs the 'Evolution & diversity' step, which needs an alignment of at least 4 genomes that passed QC", "step: tree and evolution", cap)
    tab = table_of(["Segment", "Group", "n", "pi per site", "Tajima's D"], [[s["seg"], "ALL", s["n"], s["pi"], s["tajima_d"]] for s in segs] +
                   [[s["seg"], g["group"], g["n"], g["pi"], g["tajima_d"]] for s in segs for g in s["groups"]])
    return ok(pid, title, cap, type="cards_div", segments=segs, table=tab,
              note="Tajima's D assumes a randomly mating population of constant size; with clustered outbreak sampling it mostly reflects the sampling. Groups with fewer than k genomes are not listed.")


def _tree_payload(S, seg, place_pool):
    t = S.tree(seg)
    if not t:
        return None
    root, nodes = t
    tips = [n for n in nodes if not n.children]
    iq = S.R.path(f"07_phylo/{seg}.iqtree")
    iq_text = iq.read_text(encoding="utf-8-sig", errors="replace") if iq.is_file() else ""
    def iq_value(pattern):
        m = re.search(pattern, iq_text, re.I | re.M)
        return m.group(1).strip() if m else None
    aln = S.aln(seg)
    support = [float(m.group(1)) for n in nodes if n.children and n.name and (m := re.match(r"\s*([\d.]+)", n.name))]
    branches = [max(0.0, float(n.length or 0)) for n in nodes if n.parent is not None]
    stats = {
        "model": iq_value(r"Best-fit model according to (?:BIC|AIC|AICc):\s*(.+)"),
        "log_likelihood": iq_value(r"Log-likelihood of the tree:\s*([-+\d.eE]+)"),
        "bic": iq_value(r"Bayesian information criterion \(BIC\) score:\s*([-+\d.eE]+)"),
        "aic": iq_value(r"Akaike information criterion \(AIC\) score:\s*([-+\d.eE]+)"),
        "informative_sites": iq_value(r"Number of parsimony-informative sites:\s*(\d+)"),
        "alignment_sites": len(next(iter(aln.values()))) if aln else None,
        "alignment_tips": len(aln) if aln else len(tips),
        "total_tree_length": round(sum(branches), 6),
        "internal_nodes": len(support),
        "support_mean": round(sum(support) / len(support), 1) if support else None,
        "support_ge_95": sum(x >= 95 for x in support) if support else None,
    }
    if len(tips) > MAX_TREE_TIPS:
        return {"too_many": len(tips), "stats": stats}
    arr = []
    for n in nodes:
        sid = S.sample_of(n.name) if not n.children else ""
        isref = bool(not n.children and (sid not in S.by_sample or genomes.is_reference_id(n.name)))
        r = S.by_sample.get(sid) if not isref else None
        sup = None
        if n.children and n.name:
            m = re.match(r"\s*([\d.]+)", n.name)
            sup = float(m.group(1)) if m else None
        completeness = num(r.get(f"completeness_{seg}")) if r else None
        mean_depth = num(r.get(f"mean_depth_{seg}")) if r else None
        group_call = S.cat(r) if r else None
        nextclade_call = str(r.get("nextclade_clade", "") or "").strip() if r else ""
        call_agreement = (str(group_call).strip().upper() == nextclade_call.upper()) if group_call and group_call != "Unassigned" and nextclade_call else None
        node_label = (n.name or "").strip() if n.children else None
        arr.append([n.parent.idx if n.parent is not None else -1, round(n.length, 7), sup,
                    (S.R.labels(sid) if r else (n.name.split("|")[0] if isref else None)) if not n.children else None,
                    (S.cat(r) if r else None) if not n.children else None,
                    (place_pool.get(S.state(r), "Other") if r else None) if not n.children else None, 1 if isref else 0,
                    completeness, mean_depth, node_label, nextclade_call or None, call_agreement])
    return {"nodes": arr, "n_tips": len(tips), "stats": stats}


def _place_pool(S):
    cnt = Counter(S.state(r) for r in S.rows)
    kept, pooled, hidden = pool_small(dict(cnt), S.k)
    return {p: (p if p in kept else "Other") for p in cnt}


def p_tree(S, shared):
    pid, title = "tree", "Phylogenetic placement"
    cap = "Explore each segment as a rotatable 3D phylogeny, a 2D tree, or a local relatedness graph. Search labels, colour by lineage or state, isolate groups and inspect IQ-TREE branch support plus available sequencing QC summaries."
    pool = _place_pool(S)
    trees = {}
    for seg in S.R.segments:
        tp = _tree_payload(S, seg, pool)
        if tp:
            trees[seg] = tp
    shared["trees"] = {k: v for k, v in trees.items() if "nodes" in v}
    if not trees:
        return not_assessed(pid, title, "needs a tree: the tree step builds one per segment when at least 4 genomes passed QC (see 07_phylo/tree_input_status.tsv)", "step: tree and evolution", cap)
    if all("too_many" in v for v in trees.values()):
        return insufficient(pid, title, max(v["too_many"] for v in trees.values()), MAX_TREE_TIPS, f"too many tips to draw legibly (limit {MAX_TREE_TIPS}); open the .treefile in a tree viewer", cap)
    rows = []
    for seg, v in trees.items():
        for nd in v.get("nodes", []):
            if nd[3] is not None:
                rows.append([seg, nd[3], nd[4] or "", nd[5] or "", "reference" if nd[6] else "study"])
    return ok(pid, title, cap, type="tree", segments=[s for s in trees if "nodes" in trees[s]], cats=S.cats, cat_name=S.cat_name,
              table=table_of(["Segment", "Tip", S.cat_name, "State", "Kind"], rows),
              stats={s: trees[s].get("stats", {}) for s in trees if "nodes" in trees[s]},
              note="IQ-TREE fit summaries, alignment size, branch support, and total tree length are shown when present in the run output. Tip details include sequencing completeness and mean depth when available. Genetic distance describes the submitted tree; it does not establish direct transmission or direction of spread. A tree of near-identical genomes has branches too short to resolve.")


def _screen_classes(S):
    out = []
    for r in S.screen():
        toks = [t for t in str(r.get("flag", "")).split(";") if t]
        out.append((r, toks))
    return out


def p_novelty(S):
    pid, title = "novelty", "Assignment confidence and novelty"
    cap = "How firmly each genome is placed on the reference panel (k-mer screen), and, when Nextclade was run, what its QC says."
    sc = S.screen()
    if not sc:
        return not_assessed(pid, title, "needs the genome QC step's lineage screen (05_genome_qc/lineage_screen.tsv)", "step: genome QC", cap)
    cnt: dict = defaultdict(lambda: Counter())
    for r, toks in _screen_classes(S):
        key = "ok" if toks in ([], ["ok"]) else None
        for t in ([key] if key else toks):
            cls = t.split(":")[0]
            cnt[cls][r.get("segment", "?")] += 1
    labels = {"ok": "Confidently placed", "divergent": "Divergent from every reference", "ambiguous_group": "Ambiguous between two groups", "not_called": "Not called (too incomplete)",
              "no_reference": "No reference for this segment", "uncurated_panel_labels": "Panel labels are not lineages"}
    segs = S.R.segments
    rows = [{"cls": c, "label": labels.get(c, c), "counts": {s: cnt[c][s] for s in segs}} for c in sorted(cnt, key=lambda c: (c != "ok", c))]
    nc = [S.by_sample[s].get("nextclade_qc", "") for s in S.by_sample]
    dual = any(not C.blank(x) for x in nc)
    ncq = Counter(x for x in nc if not C.blank(x))
    note = ("Nextclade was run: its QC status is listed below, next to the k-mer screen. They are two views, not one verdict." if dual else
            "Nextclade did not run for this run (needs a Nextclade dataset: settings nextclade_s / nextclade_l or nextclade_auto), so only the k-mer screen is shown. Divergence is therefore not cross-checked.")
    # Two tools, one joint state: a genome is a candidate for something new only where both views call it unusual.
    joint, joint_cols, joint_table = None, [], None
    if dual:
        worst: dict = {}
        for r, toks in _screen_classes(S):
            sid = S.sample_of(str(r.get("genome") or r.get("sample") or r.get("sample_id") or "").strip())
            if not sid:
                continue
            cls = "ok" if toks in ([], ["ok"]) else sorted(t.split(":")[0] for t in toks)[0]
            if worst.get(sid) in (None, "ok"):
                worst[sid] = cls
        grid: dict = defaultdict(Counter)
        for sid, cls in worst.items():
            q = str(S.by_sample.get(sid, {}).get("nextclade_qc", "") or "").strip() or "not run"
            grid[labels.get(cls, cls)][q] += 1
        joint_cols = sorted({q for row in grid.values() for q in row})
        joint = [{"label": label, "counts": [C.mask(grid[label][q], S.k) for q in joint_cols], "total": sum(grid[label].values())}
                 for label in sorted(grid)]
        joint_table = table_of(["Screen class"] + joint_cols, [[j["label"]] + list(j["counts"]) for j in joint])
    return ok(pid, title, cap, type="novelty", rows=rows, segments=segs, nextclade=dict(ncq) if dual else None, note=note,
              joint=joint, joint_cols=joint_cols, joint_table=joint_table,
              joint_note=("A genome is a candidate for something new only where both views say so: an unusual k-mer screen together with a Nextclade QC that is not good. "
                          "That is a candidate to look at, never a confirmed new lineage, and either tool on its own is not enough. A cell below k is masked."
                          if dual else ""),
              table=table_of(["Class"] + segs, [[r["label"]] + [r["counts"][s] for s in segs] for r in rows]))


def p_candidates(S):
    pid, title = "candidates", "Divergent candidates"
    cap = "Genomes the screen could not place confidently. Candidates for a closer look; not a claim that a new lineage exists."
    sc = S.screen()
    if not sc:
        return not_assessed(pid, title, "needs the genome QC step's lineage screen (05_genome_qc/lineage_screen.tsv)", "step: genome QC", cap)
    rows = []
    for r, toks in _screen_classes(S):
        cls = [t.split(":")[0] for t in toks]
        sid = S.sample_of(r.get("genome", ""))
        ncq = S.by_sample.get(sid, {}).get("nextclade_qc", "")
        if "divergent" in cls or "ambiguous_group" in cls or str(ncq).lower() in ("bad", "mediocre"):
            rows.append([S.R.labels(sid), r.get("segment", ""), num(r.get("containment")), num(r.get("margin")), ";".join(cls), "" if C.blank(ncq) else ncq])
    rows.sort(key=lambda x: (x[2] if x[2] is not None else 9, x[0]))
    return ok(pid, title, cap, type="table", empty_text="No genome was flagged as divergent or ambiguous.",
              table=table_of(["Genome", "Segment", "k-mer containment", "Margin to runner-up", "Flag", "Nextclade QC"], rows[:60]),
              note=("Showing the first 60 of %d." % len(rows) if len(rows) > 60 else "Containment is the share of the genome's k-mers found in its nearest reference; low containment with a small margin is what 'divergent' means here."))


def p_rarefaction(S):
    pid, title = "rarefaction", "Sampling effort: lineages and haplotypes recovered"
    cap = "Distinct categories and distinct sequences as genomes are added in random order (median and 5th to 95th percentile of 200 random orders). A plateau means effort found most of what is there."
    cats = [(S.cat(r)) for r in S.rows if S.cat(r) != "Unassigned"]
    if len(cats) < 10:
        return insufficient(pid, title, len(cats), 10, "needs at least 10 genomes with a call", cap)
    ids = [r["sample_id"] for r in S.rows if S.cat(r) != "Unassigned"]
    seg = S.R.segments[0]
    aln = S.aln(seg)
    hap = {}
    for k_, v in aln.items():
        sid = S.sample_of(k_)
        if sid in S.by_sample:
            hap[sid] = v
    rng = np.random.default_rng(1)
    catv = [S.cat(S.by_sample[i]) for i in ids]
    haplo = [hap.get(i) for i in ids]
    steps = sorted({int(round(x)) for x in np.linspace(1, len(ids), 50)})
    perms = 200
    lin = np.zeros((perms, len(steps)))
    hp = np.zeros((perms, len(steps))) if sum(h is not None for h in haplo) >= 10 else None
    for p in range(perms):
        order = rng.permutation(len(ids))
        seen, seenh, j = set(), set(), 0
        for pos, idx in enumerate(order, 1):
            seen.add(catv[idx])
            if hp is not None and haplo[idx] is not None:
                seenh.add(haplo[idx])
            while j < len(steps) and steps[j] == pos:
                lin[p, j] = len(seen)
                if hp is not None:
                    hp[p, j] = len(seenh)
                j += 1
    q = lambda a: [[round(float(v), 2) for v in np.percentile(a, pc, axis=0)] for pc in (5, 50, 95)]
    lo, md, hi = q(lin)
    out = {"x": steps, "lin": {"lo": lo, "mid": md, "hi": hi}}
    if hp is not None:
        l2, m2, h2 = q(hp)
        out["hap"] = {"lo": l2, "mid": m2, "hi": h2, "segment": seg}
    tab = table_of(["Genomes", "Categories (median)", "Categories 5th", "Categories 95th"] + (["Haplotypes (median)"] if hp is not None else []),
                   [[s, md[i], lo[i], hi[i]] + ([m2[i]] if hp is not None else []) for i, s in enumerate(steps)])
    return ok(pid, title, cap, type="rarefaction", data=out, cat_name=S.cat_name, table=tab,
              note="A haplotype here is a distinct aligned sequence (including its gaps and Ns), so it counts sequencing gaps as differences; it is a rough count." if hp is not None else "")


def p_pairdist(S):
    pid, title = "pairdist", "Pairwise genetic distance"
    cap = "Distribution of pairwise p-distances between the study genomes, per segment. A long right tail is a set of divergent genomes."
    out, stats = {}, {}
    for seg in S.R.segments:
        aln = {k_: v for k_, v in S.aln(seg).items() if S.sample_of(k_) in S.by_sample and not genomes.is_reference_id(k_)}
        if len(aln) < 5:
            continue
        ids = sorted(aln)
        if len(ids) > 500:
            rng = np.random.default_rng(1)
            ids = sorted(rng.choice(ids, 500, replace=False).tolist())
        _, D, _ = distances.pdist(aln, ids)
        v = D[np.triu_indices(len(ids), 1)]
        v = v[np.isfinite(v)]
        if len(v) < 10:
            continue
        hi = float(np.percentile(v, 99.9)) or float(v.max()) or 1.0
        counts, edges = np.histogram(np.clip(v, 0, hi), bins=40, range=(0, hi))
        out[seg] = {"edges": [round(float(e), 6) for e in edges], "counts": counts.tolist()}
        stats[seg] = {"n_genomes": len(ids), "pairs": int(len(v)), "median": round(float(np.median(v)), 5), "p95": round(float(np.percentile(v, 95)), 5), "max": round(float(v.max()), 5)}
    if not out:
        return not_assessed(pid, title, "needs an alignment of at least 5 study genomes (07_phylo/<segment>.aln.fasta)", "step: tree and evolution", cap)
    rows = [[seg, round((out[seg]["edges"][i] + out[seg]["edges"][i + 1]) / 2, 5), c] for seg in out for i, c in enumerate(out[seg]["counts"])]
    return ok(pid, title, cap, type="hist", data=out, stats=stats, table=table_of(["Segment", "Distance (bin centre)", "Pairs"], rows),
              note="p-distance counts differing sites among sites compared; gaps and Ns are not compared. At most 500 genomes per segment (a fixed random sample) are used.")


# ================================================================= tab 2: molecular evolution
def p_tangle(S, shared):
    pid, title = "tanglegram", "Segment trees side by side (reassortment screen)"
    cap = "The same genomes on each segment's tree, joined by a line. Red lines are genomes the S-versus-L neighbour screen flagged. A screen, not a test."
    segs = S.R.segments
    if len(segs) < 2:
        return not_assessed(pid, title, "this pathogen has one segment, so there is nothing to compare", "pathogen profile", cap)
    tr = shared.get("trees", {})
    if not all(s in tr for s in segs[:2]):
        return not_assessed(pid, title, "needs a tree for both segments (each needs at least 4 genomes that passed QC)", "step: tree and evolution", cap)
    rs = S.R.tsv("15_evolution/reassortment/reassortment_screen.tsv")
    flagged = sorted({S.R.labels(r["sample"]) for r in rs if str(r.get("flag", "")).lower() not in ("concordant", "")})
    td = S.R.read_json("15_evolution/reassortment/tree_discordance.json") or {}
    return ok(pid, title, cap, type="tangle", segments=segs[:2], flagged=flagged, screened=len(rs), rf=td.get("normalised_rf"), table=table_of(
        ["Genome", "Flag"], [[S.R.labels(r["sample"]), r.get("flag", "")] for r in rs if str(r.get("flag", "")).lower() not in ("concordant", "")]),
        note=(td.get("note") or "") + (" Normalised Robinson-Foulds distance between the two trees: %s." % td["normalised_rf"] if td.get("normalised_rf") is not None else "") +
        " Differences between the trees also arise from sampling noise and short branches.")


def _gpc(S):
    muts = S.R.tsv("10_gpc/gpc_mutations.tsv")
    return muts


def _groups_ge_k(S, muts_samples):
    cnt = Counter(S.cat(S.by_sample[s]) for s in muts_samples if s in S.by_sample and S.cat(S.by_sample[s]) != "Unassigned")
    return [c for c, n in cnt.most_common() if n >= S.k], cnt


def p_structure(S):
    """The gene's backbone, with each residue coloured by how often it varied here."""
    pid, title = "gpc_structure", "Gene of interest: variation on the structure"
    cap = ("The backbone of the supplied structure, one point per residue, coloured by the share of genomes carrying a "
           "substitution there. Rotate it by dragging. Positions are the gene's own numbering.")
    trace = S.R.tsv("10_gpc/structure/gpc_structure_trace.tsv") or S.R.tsv("10_gpc/gpc_structure_trace.tsv")
    status = (S.R.read_json("10_gpc/structure/gpc_structure_status.json")
              or S.R.read_json("10_gpc/gpc_structure_status.json") or {})
    if not trace:
        if not S.R.tsv("10_gpc/gpc_site_frequencies.tsv"):
            return not_assessed(pid, title, "needs the gene-of-interest step (setting ref_protein) and a structure file for that gene "
                                "(setting pdb_file: a PDB or mmCIF file)", "setting: pdb_file", cap)
        return not_assessed(pid, title, "the gene was analysed but no structure file was supplied, so there is nothing to draw it on "
                            "(setting pdb_file: a PDB or mmCIF file of this gene)", "setting: pdb_file", cap)
    points, shown = [], 0
    for r in trace:
        try:
            pos, res = int(r["pos"]), int(r["res"])
            x, y, z = float(r["x"]), float(r["y"]), float(r["z"])
        except (KeyError, TypeError, ValueError):
            continue
        f = num(r.get("f"))
        n = num(r.get("n"))
        if f:
            shown += 1
        points.append({"p": pos, "r": res, "a": str(r.get("name", "")), "x": x, "y": y, "z": z,
                       "f": round(f, 4) if f is not None else None, "n": int(n) if n is not None else None})
    if len(points) < 3:
        return insufficient(pid, title, len(points), 3, "the structure holds too few residues of this chain to draw", cap)
    varied = sorted((pt for pt in points if pt["f"]), key=lambda pt: -pt["f"])[:30]
    table = [[pt["p"], pt["r"], pt["a"], (pt["n"] if pt["n"] is not None else f"<{S.k}"), round(100 * pt["f"], 1)] for pt in varied]
    chain = str(status.get("chain", "")) or "?"
    unmatched = status.get("sites_unmatched") or []
    skipped = status.get("skipped_insertions") or []
    note = (f"Chain {chain} of {status.get('source', 'the supplied structure')}: {len(points)} residues, {shown} of them with a "
            f"substitution in these genomes. A count of genomes below k={S.k} is withheld; the share is kept, since a share names nobody. "
            "The structure is the one you supplied and is not evidence about these genomes: it says where a varying residue sits, not "
            "what the variation does.")
    if status.get("offset"):
        note += f" Residue numbers in the structure are {int(status['offset']):+d} from the gene's own numbering (setting pdb_offset)."
    if unmatched:
        note += (f" {len(unmatched)} varying position(s) have no residue in this chain and are not drawn: "
                 + ", ".join(str(u) for u in unmatched[:8]) + ("..." if len(unmatched) > 8 else "") + ".")
    if skipped:
        note += f" {len(skipped)} residue(s) carry an insertion code and were left out rather than renumbered."
    return ok(pid, title, cap, type="structure3d", points=points, chain=chain,
              table=table_of(["Position", "Structure residue", "Residue", "Genomes", "% of genomes"], table),
              note=note, samples=status.get("samples"))


def _first_tree_with_alignment(S):
    """The first segment that has both a readable tree and an alignment, with their shared genomes."""
    for seg in S.R.segments:
        tree = S.tree(seg)
        aln = S.aln(seg)
        if not tree or not aln:
            continue
        root, nodes = tree
        tips = {n.name for n in nodes if not n.children and n.name}
        shared = sorted(tips & set(aln))
        if len(shared) >= 8:
            return seg, root, nodes, {n: aln[n] for n in shared}
    return None


def p_recurrent(S):
    """B1: did this change arise once and get inherited, or arise over and over?"""
    from .. import ancestry as AC
    pid, title = "recurrent_sites", "Which changes arose once, and which arose again and again?"
    cap = ("Fitch parsimony on the segment tree: the fewest changes along its branches that explain the "
           "genomes, against the fewest any tree would need. A site costing more than its minimum arose more "
           "than once.")
    got = _first_tree_with_alignment(S)
    if not got:
        return not_assessed(pid, title, "needs a tree and its alignment for one segment (07_phylo/<segment>.treefile "
                            "and .aln.fasta)", "step: tree and evolution", cap)
    seg, root, nodes, aln = got
    width = min(len(v) for v in aln.values())
    columns, names = {}, sorted(aln)
    limit = int(S.R.params.get("homoplasy_sites", 120))
    for pos in range(width):
        col = {n: aln[n][pos] for n in names if aln[n][pos] in "ACGT"}
        counts: dict = {}
        for base in col.values():
            counts[base] = counts.get(base, 0) + 1
        if len(counts) < 2 or min(counts.values()) < S.k:
            continue                                               # a minority carried by fewer than k is withheld
        columns[str(pos + 1)] = col
    if not columns:
        return insufficient(pid, title, 0, 1,
                            f"no position has two bases each carried by at least k={S.k} genomes", cap)
    ordered = sorted(columns, key=lambda n: -min(
        sum(1 for v in columns[n].values() if v == b) for b in set(columns[n].values())))[:limit]
    out = AC.homoplasy(root, {n: columns[n] for n in ordered},
                       replicates=int(S.R.params.get("homoplasy_replicates", 99)), min_state_count=S.k)
    if out["status"] != "ok":
        return insufficient(pid, title, 0, 1, out["need"], cap)
    flagged = AC.recurrent(out["rows"])
    rows = [[r["site"], r["called"], r["steps"], r["minimum"], r["ci"], r["ri"],
             ("yes" if r["structured"] else "no"), f"{r['p']:.3g}"] for r in flagged[:40]]
    once = [r["site"] for r in out["rows"] if r["extra"] == 0]
    note = (f"Over {out['sites']} position(s) on the {seg} tree, the alignment needs {out['steps']} change(s) "
            f"where descent alone would need {out['minimum']}: a consistency index of {out['ci']}. "
            f"{len(once)} position(s) arose once and were inherited; {len(flagged)} cost more than that. ")
    if not out["exact"]:
        note += ("The tree has branches ending in more than two children, so these counts are upper bounds "
                 "rather than exact minima. ")
    note += ("A position that arose more than once is as often a mapping or alignment artefact as a biological "
             "convergence - a repeated indel, a primer-binding region, a paralogous read - so this names the "
             "pattern and leaves the cause to someone with the reads in front of them. Counts are minima: "
             "parsimony cannot see a change that was reversed on the same branch. Positions whose minority "
             f"base is carried by fewer than k={S.k} genomes are not shown. Exploratory.")
    return ok(pid, title, cap, type="table", segment=seg, consistency=out["ci"], retention=out["ri"],
              table=table_of(["Position", "Genomes called", "Changes needed", "Fewest possible",
                              "Consistency", "Retention", "Carriers still grouped", "p"], rows),
              note=note)


def p_tree_support(S):
    """B2: would the groupings this tree draws survive a different tree?"""
    from .. import treesupport as TU
    pid, title = "tree_support", "Which groupings would survive a different tree?"
    cap = ("Each internal branch divides the genomes into two, and that division is the claim. Here is how "
           "much of the evidence stands behind each one.")
    got = _first_tree_with_alignment(S)
    if not got:
        return not_assessed(pid, title, "needs a tree for one segment (07_phylo/<segment>.treefile)",
                            "step: tree and evolution", cap)
    seg, root, nodes, aln = got
    out = TU.from_labels(root, nodes)
    source = "the tree step's own branch support"
    if out["status"] != "ok":
        built = TU.bootstrap_trees(aln, replicates=int(S.R.params.get("tree_support_replicates", 30)),
                                   max_tips=int(S.R.params.get("tree_support_max_tips", 80)))
        if built["status"] != "ok":
            return insufficient(pid, title, built.get("tips", 0), TU.MIN_TIPS,
                                out["need"] + ", and " + built["need"], cap)
        out = TU.support(built["reference"], built["trees"], min_trees=10)
        source = (f"neighbour-joining trees rebuilt from {built['replicates']} resamplings of the "
                  f"{built['columns']} alignment columns, because this tree carries no support values")
        if out["status"] != "ok":
            return insufficient(pid, title, built["replicates"], 10, out["need"], cap)
    shown = [r for r in out["rows"] if r["size"] >= S.k]
    if not shown:
        return insufficient(pid, title, len(out["rows"]), 1,
                            f"no grouping on this tree holds at least k={S.k} genomes", cap)
    rows = [{"label": f"{r['size']} genomes: " + ", ".join(r["tips"][:3]) + ("..." if r["size"] > 3 else ""),
             "value": 100 * r["support"], "n": r["size"]} for r in shown[:30]]
    weak = [r for r in shown if r["support"] < TU.WELL_SUPPORTED]
    note = (f"Support comes from {source}. Of the {len(shown)} grouping(s) on the {seg} tree holding at least "
            f"k={S.k} genomes, {len(weak)} sit below {int(TU.WELL_SUPPORTED * 100)}% and "
            f"{sum(1 for r in shown if r['support'] >= TU.STRONG)} at {int(TU.STRONG * 100)}% or above. ")
    note += ("A grouping below that line is the tree's drawing rather than the data's, so a cluster, a date or "
             "a route read off it carries that fragility whether or not the figure shows it. Support says how "
             "stable a grouping is under resampling, not whether it is right: every tree here was built the "
             "same way, and a shared mistake is invisible to all of them. Groupings holding fewer than "
             f"k={S.k} genomes are not shown. Exploratory.")
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="% of the tree sample holding this grouping",
              segment=seg, weak=len(weak), median_support=out["median_support"],
              table=table_of(["Genomes in the grouping", "Support", "Members"],
                             [[r["size"], r["support"], ", ".join(r["tips"])] for r in shown[:30]]),
              note=note)


def p_gpc_sites(S):
    pid, title = "gpc_sites", "Gene of interest: substitution frequency by group"
    cap = "Share of genomes in each group carrying a substitution at the most variable positions of the gene of interest (reference numbering)."
    muts = _gpc(S)
    summ = S.R.tsv("10_gpc/gpc_summary.tsv")
    if not summ:
        return not_assessed(pid, title, "needs the gene-of-interest step (a reference protein: setting ref_protein, or 'Gene of interest' for pathogens whose profile has one)", "step: gene of interest", cap)
    samples = [r["sample"] for r in summ]
    groups, cnt = _groups_ge_k(S, samples)
    if not groups:
        return insufficient(pid, title, max(cnt.values()) if cnt else 0, S.k, f"no group has at least {S.k} genomes with a gene sequence", cap)
    by_pos: dict = defaultdict(lambda: Counter())
    ref = {}
    for m in muts:
        s = S.by_sample.get(m["sample"])
        if not s:
            continue
        g = S.cat(s)
        if g in groups:
            by_pos[int(m["pos"])][g] += 1
            ref[int(m["pos"])] = m.get("ref", "")
    if not by_pos:
        return ok(pid, title, cap, type="heat", rows=[], cols=groups, empty_text="No substitutions against the reference were found.", table=table_of(["Position"], []))
    tot = {p: sum(c.values()) for p, c in by_pos.items()}
    top = sorted(tot, key=lambda p: -tot[p])[:30]
    top.sort()
    gsize = {g: cnt[g] for g in groups}
    rows = [{"label": f"{ref.get(p, '')}{p}", "vals": [round(by_pos[p][g] / gsize[g], 3) for g in groups]} for p in top]
    return ok(pid, title, cap, type="heat", rows=rows, cols=groups, domain=[0, 1], unit="fraction of genomes", table=table_of(["Position"] + groups, [[r["label"]] + r["vals"] for r in rows]),
              note=f"Groups with fewer than {S.k} genomes are left out. Positions are from the reference protein, not a numbering from the literature.")


def _window_parts(window: str):
    parts = [x.strip() for x in str(window or "").replace("..", ":").split(":") if x.strip()]
    return parts if len(parts) == 2 and all(re.fullmatch(r"\d{4}-\d{2}", x) for x in parts) else None


def baseline_sets(S, start: str, end: str) -> dict:
    """Substitution keys seen inside / before the window, those seen after it (key -> samples), and the genome counts. Pure reading."""
    muts = _gpc(S)
    inside, after, before = set(), defaultdict(set), set()
    n_in = n_after = n_undated = 0
    seen_samples, in_ids = set(), set()
    for m in muts:
        sid = m.get("sample")
        row = S.by_sample.get(sid)
        if not row:
            continue
        month = C.month_of(row.get("collection_date", ""))
        key = f"{m.get('ref', '')}{m.get('pos', '')}{m.get('alt', '')}"
        if not month:
            if sid not in seen_samples:
                n_undated += 1
            seen_samples.add(sid)
            continue
        if sid not in seen_samples:
            seen_samples.add(sid)
            n_in += int(start <= month <= end)
            n_after += int(month > end)
            if start <= month <= end:
                in_ids.add(sid)
        if month < start:
            before.add(key)
        elif month <= end:
            inside.add(key)
        else:
            after[key].add(sid)
    return {"muts": bool(muts), "inside": inside, "before": before, "after": after, "n_in": n_in, "n_after": n_after, "n_undated": n_undated, "in_ids": in_ids}


def p_baseline(S):
    """Which substitutions are new since a stated baseline window, against a denominator that does not move."""
    from .. import baselinelock as BL
    pid, title = "gpc_baseline", "New since the baseline window"
    cap = ("Substitutions of the gene of interest seen after a stated baseline window but not inside it. Once the baseline is locked "
           "(`genosuv baseline-lock`), the comparison uses the locked set, so adding samples later cannot quietly move it.")
    window = str(S.R.params.get("baseline_window") or "").strip()
    lock = BL.read(S.R.res)
    if lock is not None and not BL.check(lock):
        return not_assessed(pid, title, "the baseline lock file has been altered (its own hash no longer matches): restore it or lock again with --force",
                            "file: provenance/baseline.json", cap)
    if lock is not None:
        start, end = lock["window"]["start"], lock["window"]["end"]
    elif not window:
        return not_assessed(pid, title, "needs a baseline window to compare against, as two months: for example 2021-01:2022-12 (setting: baseline_window)",
                            "setting: baseline_window", cap)
    else:
        parts = _window_parts(window)
        if not parts:
            return not_assessed(pid, title, f"the baseline window '{window[:30]}' is not two months in the form 2021-01:2022-12", "setting: baseline_window", cap)
        start, end = parts
    if not _gpc(S):
        return not_assessed(pid, title, "needs the gene-of-interest step (substitutions against a reference protein)", "step: gene of interest", cap)
    cur = baseline_sets(S, start, end)
    n_in, n_after, n_undated, after = cur["n_in"], cur["n_after"], cur["n_undated"], cur["after"]
    if lock is not None:
        known, n_in_shown = set(lock["known"]), int(lock["n_baseline"])
        drift = BL.ids_hash(cur["in_ids"]) != lock["baseline_ids_sha256"]
    else:
        known, n_in_shown, drift = cur["inside"] | cur["before"], n_in, False
    if n_in_shown < S.k:
        return insufficient(pid, title, n_in_shown, S.k, f"the baseline window {start} to {end} holds fewer than k={S.k} genomes with a gene sequence", cap)
    if n_after < S.k:
        return insufficient(pid, title, n_after, S.k, f"fewer than k={S.k} genomes were collected after {end}, so there is nothing to compare with the baseline", cap)
    novel = {k: v for k, v in after.items() if k not in known}
    rows = []
    hidden = 0
    for key, samples in sorted(novel.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if len(samples) < S.k:
            hidden += 1
            continue
        rows.append([key, len(samples), n_after, round(100 * len(samples) / n_after, 1)])
    stamp = (f"Baseline LOCKED {lock['locked_at'][:10]} (record {lock['sha256'][:10]}): {n_in_shown} genome(s) with a gene sequence. " if lock is not None
             else "Baseline NOT locked: it is recomputed from the settings on every build, so late samples dated inside the window would move it. "
                  "Freeze it with `genosuv baseline-lock RUN`. ")
    note = (stamp + f"Window {start} to {end}; compared with {n_after} genome(s) collected after it. "
            f"{len(known)} substitution(s) were already present in the baseline and are not listed. "
            + (f"{hidden} substitution(s) appear in fewer than k={S.k} genomes and are withheld. " if hidden else "")
            + (f"{n_undated} genome(s) have no collection date and are left out. " if n_undated else "")
            + (f"The samples dated inside the window are no longer the ones that were locked ({n_in} now, {n_in_shown} locked); the locked set is still used. " if drift else "")
            + "A substitution listed here is new to this data set, which is not the same as new to the virus: it may simply not have been sequenced before.")
    extra = {"baseline": {"start": start, "end": end, "n_baseline": n_in_shown, "n_after": n_after},
             "lock": {"locked": lock is not None, "drift": drift, "record": lock["sha256"][:10] if lock is not None else ""}}
    head = ["Substitution", "Genomes after the baseline", "Genomes compared", "Share %"]
    if not rows:
        return ok(pid, title, cap, type="table", table=table_of(head, []), empty_text="No substitution appears after the baseline window in enough genomes to show.", note=note, **extra)
    return ok(pid, title, cap, type="table", table=table_of(head, rows), bars=[3], note=note, **extra)


def _epitope_state(S):
    muts = _gpc(S)
    has_table = bool(str(S.R.params.get("epitopes") or "").strip()) or any(not C.blank(m.get("epitope")) for m in muts)
    return muts, has_table


def p_epitope_sites(S):
    pid, title = "epitope_sites", "Substitutions inside curated epitope sites"
    cap = "Share of genomes in each group with at least one substitution inside each curated epitope (positions from your epitope table)."
    muts, has = _epitope_state(S)
    if not S.R.tsv("10_gpc/gpc_summary.tsv") or not has:
        return not_assessed(pid, title, "needs the gene-of-interest step and a curated epitope table (setting epitopes); none is bundled because unverified epitope positions would mislead", "setting: epitopes", cap)
    samples = [r["sample"] for r in S.R.tsv("10_gpc/gpc_summary.tsv")]
    groups, cnt = _groups_ge_k(S, samples)
    if not groups:
        return insufficient(pid, title, max(cnt.values()) if cnt else 0, S.k, f"no group has at least {S.k} genomes", cap)
    hit: dict = defaultdict(lambda: defaultdict(set))
    for m in muts:
        for e in [x for x in str(m.get("epitope", "")).replace(",", ";").split(";") if x.strip()]:
            s = S.by_sample.get(m["sample"])
            if s and S.cat(s) in groups:
                hit[e.strip()][S.cat(s)].add(m["sample"])
    eps = sorted(hit)
    rows = [{"label": e, "vals": [round(len(hit[e][g]) / cnt[g], 3) for g in groups]} for e in eps]
    return ok(pid, title, cap, type="heat", rows=rows, cols=groups, domain=[0, 1], unit="fraction of genomes", empty_text="No substitution fell inside a curated epitope.",
              table=table_of(["Epitope"] + groups, [[r["label"]] + r["vals"] for r in rows]),
              note="A substitution inside an epitope is a lead for laboratory testing. It does not show escape, and an empty epitope table would make this panel empty for the wrong reason, which is why it is not drawn without one.")


def p_epitope_burden(S):
    pid, title = "epitope_burden", "Epitope burden per group"
    cap = "Mean number of substitutions inside curated epitope sites per genome, by group."
    muts, has = _epitope_state(S)
    summ = S.R.tsv("10_gpc/gpc_summary.tsv")
    if not summ or not has:
        return not_assessed(pid, title, "needs the gene-of-interest step and a curated epitope table (setting epitopes)", "setting: epitopes", cap)
    groups, cnt = _groups_ge_k(S, [r["sample"] for r in summ])
    if not groups:
        return insufficient(pid, title, max(cnt.values()) if cnt else 0, S.k, f"no group has at least {S.k} genomes", cap)
    per: dict = defaultdict(Counter)
    for m in muts:
        if not C.blank(m.get("epitope")):
            per[m["sample"]]["n"] += 1
    vals: dict = defaultdict(list)
    for r in summ:
        s = S.by_sample.get(r["sample"])
        if s and S.cat(s) in groups:
            vals[S.cat(s)].append(per[r["sample"]]["n"])
    rows = []
    for g in groups:
        mean, se = C.sd_se(vals[g])
        rows.append({"label": g, "n": len(vals[g]), "mean": round(mean, 3), "se": None if se is None else round(se, 3)})
    return ok(pid, title, cap, type="bars", rows=rows, unit="substitutions per genome", table=table_of(["Group", "Genomes", "Mean", "SE"], [[r["label"], r["n"], r["mean"], r["se"]] for r in rows]),
              note="More substitutions at epitope sites is a reason to look, not a measure of immune escape.")


def p_dnds(S):
    pid, title = "dnds", "dN/dS by region"
    cap = "Ratio of non-synonymous to synonymous change per region of the gene of interest. Below 1: purifying selection; above 1: diversifying."
    rows = S.R.tsv("21_gpc_selection/dnds.tsv")
    if not rows:
        return not_assessed(pid, title, "needs the selection step for the gene of interest (it needs at least 2 study sequences and runs after the gene-of-interest step)", "step: gene of interest", cap)
    out = []
    for r in rows:
        v = num(r.get("dn_ds"))
        out.append({"label": r.get("region", ""), "value": v, "note": r.get("note", ""), "pairs": num(r.get("pairs_used"))})
    if not any(o["value"] is not None for o in out):
        return insufficient(pid, title, 0, 1, "dN/dS could not be computed for any region: " + (out[0]["note"] if out else ""), cap)
    sites = S.R.tsv("21_gpc_selection/selection_summary.tsv")
    return ok(pid, title, cap, type="bars", rows=[{"label": o["label"], "mean": o["value"], "se": None, "n": o["pairs"]} for o in out if o["value"] is not None],
              ref=1.0, unit="dN/dS", table=table_of(["Region", "dN/dS", "Pairs", "Note"], [[o["label"], o["value"], o["pairs"], o["note"]] for o in out]),
              note="A ratio of means over pairs of closely related sequences: with few differences it is unstable. " + ("Site-level selection (HyPhy) is in 21_gpc_selection/." if sites else ""))


_NODE = re.compile(r"^(node|internal)[_ ]?\d*$", re.I)


def p_selection_tests(S):
    """Optional HyPhy BUSTED / aBSREL / RELAX / GARD results (genosuv/selection.py: summarise_tests), with the standing caveats."""
    pid, title = "selection_tests", "Formal selection tests and the recombination screen"
    cap = ("Gene-wide (BUSTED) and per-branch (aBSREL) tests for episodic selection on the gene of interest, a relaxation test (RELAX) when its output "
           "was supplied, and GARD's search for recombination breakpoints. Every result here is exploratory.")
    rows = S.R.tsv("21_gpc_selection/selection_tests.tsv")
    if not rows or all(r.get("test") == "none" for r in rows):
        return not_assessed(pid, title, "needs the HyPhy tests step (setting run_hyphy_tests); it is off by default and needs the gene-of-interest step", "setting: run_hyphy_tests", cap)
    lab = S.R.labels

    def name(v):
        v = str(v or "")
        if _NODE.match(v) or not v or " " in v:
            return v
        s = v.split("|")[0]
        return lab(s) if s in lab.map else "S???"           # a tip branch carries a sample ID: show the anonymous label

    shown = sorted(rows, key=lambda r: (r.get("test") != "GARD", r.get("test"), num(r.get("q_fdr")) if num(r.get("q_fdr")) is not None else (num(r.get("p")) if num(r.get("p")) is not None else 9)))
    gard = [r for r in rows if r.get("test") == "GARD"]
    withheld = sum(1 for r in rows if r.get("verdict") == "withheld_recombination")
    flags = {"episodic_diversifying_selection", "selection_relaxed", "selection_intensified"}
    hits = [r for r in rows if r.get("verdict") in flags]
    if not gard:
        gate = "GARD was not run, so recombination has not been checked and these p-values may be invalid."
    elif gard[0].get("status") != "ok":
        gate = "GARD did not give a result, so recombination has not been checked and these p-values may be invalid."
    elif gard[0].get("verdict") == "recombination_detected":
        gate = (f"GARD found recombination breakpoints: the selection tests assume one tree, so {withheld} verdict(s) are withheld "
                "until the alignment is split at the breakpoints and re-tested.")
    else:
        gate = "GARD found no breakpoints; that is not evidence that there is no recombination."
    n_br = sum(1 for r in rows if r.get("test") == "aBSREL" and r.get("status") == "ok")
    note = (gate + " Short outbreaks inflate omega, because most differences are young and not yet removed by selection, so a signal over a few weeks of spread is weak evidence of selection. "
            + (f"aBSREL tested {n_br} branches; the q-value is a Benjamini-Hochberg false-discovery adjustment across them, shown beside HyPhy's own corrected p. " if n_br else "")
            + f"{len(hits)} result(s) pass the threshold" + ("" if gard and gard[0].get("verdict") != "recombination_detected" else " before the recombination gate") + ". "
            "Exploratory: " + ", ".join(sorted({r["test"] for r in rows if r.get("exploratory") == "yes"})) + ".")
    table = table_of(["Test", "Scope", "Branch or set", "Statistic", "p", "q (FDR)", "HyPhy corrected p", "Verdict", "Status", "Exploratory"],
                     [[r.get("test"), r.get("scope"), name(r.get("name")), r.get("statistic"), r.get("p"), r.get("q_fdr"), r.get("p_hyphy_corrected"),
                       r.get("verdict"), r.get("status"), r.get("exploratory")] for r in shown[:40]])
    return ok(pid, title, cap, type="table", table=table, empty_text="No test result was written.", exploratory=sorted({r["test"] for r in rows}),
              recombination_gate=gate, note=note + (f" Showing the first 40 of {len(rows)} rows." if len(rows) > 40 else ""))


def p_reassortment(S):
    """B6: do two segments disagree about who is related to whom, more than one history would make them?"""
    from .. import reassortment as RE
    pid, title = "reassortment_strength", "Do the segments disagree more than one shared history would?"
    cap = ("Topological disagreement between each pair of segments, measured against the disagreement one "
           "segment produces with itself: half its columns against the other half, which is one history and "
           "sampling noise alone.")
    segs = S.R.segments
    if len(segs) < 2:
        return not_assessed(pid, title, "this pathogen has one segment", "pathogen profile", cap)
    alignments = {}
    for seg in segs:
        aln = S.aln(seg)
        if aln:
            alignments[seg] = {S.sample_of(name): seq for name, seq in aln.items() if seq}
    if len(alignments) < 2:
        return not_assessed(pid, title, "needs an alignment for at least two segments "
                            "(07_phylo/<segment>.aln.fasta)", "step: tree and evolution", cap)
    got = RE.run({"segments": alignments},
                 {"replicates": int(S.R.params.get("reassortment_replicates", 12)),
                  "max_tips": int(S.R.params.get("reassortment_max_tips", RE.MAX_TIPS))})
    if got["status"] != "ok":
        return insufficient(pid, title, got.get("tips", 0), RE.MIN_TIPS, got["need"], cap)
    if got["tips"] < S.k:
        return insufficient(pid, title, got["tips"], S.k,
                            f"fewer than k={S.k} genomes are sequenced for every segment", cap)
    rows, tab = [], []
    for pair in got["pairs"]:
        label = " vs ".join(pair["segments"])
        rows.append({"label": label, "value": 100 * pair["observed"], "ref": 100 * pair["null_high"],
                     "n": got["tips"]})
        tab.append([label, pair["observed"], pair["null_median"], pair["null_high"],
                    f"{pair['p']:.3g}", "yes" if pair["beyond"] else "no"])
    note = (f"Measured over {got['tips']} genome(s) sequenced for every segment. One segment compared with "
            f"itself disagrees by {got['null']['median']} on this data, and by {got['null']['high']} at the "
            f"95th percentile; that is what one shared history looks like here. {got['reading']}. ")
    if got.get("subsampled"):
        note += (f"{got['available']} genome(s) were available and {got['tips']} were drawn, with a fixed "
                 "seed so the number does not move between runs, because rebuilding the trees is cubic in "
                 "the number of genomes. ")
    note += ("Both sides of the comparison are built from half an alignment, so the disagreement and its "
             "baseline rest on the same amount of evidence; comparing a full alignment against a half-"
             "alignment baseline would make every pair look concordant. A pair beyond its baseline is a "
             "candidate for reassortment, and an assembly chimera, a mixed sample, a contaminated well or a "
             "mapping error produce the same signal. It is a measurement of disagreement, not a count of "
             "events, and it cannot say which segment moved or when; confirmation needs the reads. "
             "Exploratory.")
    return ok(pid, title, cap, type="dotwhisker", rows=rows,
              unit="% of branches the two segments' trees disagree on",
              table=table_of(["Segments", "Disagreement", "One history, typical", "One history, 95th",
                              "p", "Beyond one history"], tab),
              flagged=len(got["flagged"]), note=note)


def p_concord_matrix(S):
    pid, title = "segment_concordance", "Segment concordance matrix"
    cap = "Call on the first segment (rows) against the call on the second segment (columns). Off-diagonal cells are reassortment candidates; diagonal is concordant."
    segs = S.R.segments
    if len(segs) < 2:
        return not_assessed(pid, title, "this pathogen has one segment", "pathogen profile", cap)
    call = defaultdict(dict)
    for r in S.screen():
        v = (r.get("lineage") if S.curated else r.get("ref_group")) or ""
        if not C.blank(v):
            call[S.sample_of(r.get("genome", ""))][r.get("segment", "")] = v
    pairs = [(c[segs[0]], c[segs[1]]) for c in call.values() if segs[0] in c and segs[1] in c]
    if len(pairs) < max(10, S.k):
        return insufficient(pid, title, len(pairs), max(10, S.k), f"needs genomes called on both {segs[0]} and {segs[1]}", cap)
    cnt = Counter(pairs)
    rcats = [c for c, _ in Counter(a for a, _ in pairs).most_common()]
    ccats = [c for c, _ in Counter(b for _, b in pairs).most_common()]
    cells = [[mask(cnt[(a, b)], S.k) if cnt[(a, b)] else 0 for b in ccats] for a in rcats]
    conc = sum(n for (a, b), n in cnt.items() if a == b)
    return ok(pid, title, cap, type="matrix", rows=rcats, cols=ccats, cells=cells, row_title=f"{segs[0]} call", col_title=f"{segs[1]} call", diag=[[a == b for b in ccats] for a in rcats],
              concordant=f"{100 * conc / len(pairs):.1f}% of {len(pairs)} genomes", table=table_of([f"{segs[0]} \\ {segs[1]}"] + ccats, [[a] + cells[i] for i, a in enumerate(rcats)]),
              note=f"Cells with fewer than {S.k} genomes show '<{S.k}'. Totals per row and column are not shown, so a hidden cell cannot be recovered by subtraction.")


# ================================================================= tab 3: quality and operations
def _weak_seg(S):
    best, bv = None, 2.0
    for seg in S.R.segments:
        v = [x for x in (S.seg_comp(r, seg) for r in S.rows) if x is not None]
        if v and float(np.median(v)) < bv:
            best, bv = seg, float(np.median(v))
    return best


def p_completeness(S):
    pid, title = "completeness", "Per-sample sequence readiness"
    cap = "Research question: which individual samples produced a usable sequence for each segment, and where could sequencing or library preparation need review?"
    segs = S.R.segments
    if not S.rows:
        return not_assessed(pid, title, "needs the genome QC step (completeness per segment in the sample table)", "step: genome QC", cap)
    pf = float(getattr(S.R.profile, "pass_frac", 0.9) or 0.9)
    samples = []
    segment_partial = {seg: 0 for seg in segs}
    segment_not_assessed = {seg: 0 for seg in segs}
    completeness_values = {seg: [] for seg in segs}
    depth_values = {seg: [] for seg in segs}
    for r in S.rows:
        parts = {}
        completeness = []
        for seg in segs:
            frac = S.seg_comp(r, seg)
            depth = num(r.get(f"mean_depth_{seg}"))
            if frac is None or (frac >= pf and depth is None):
                state = "not assessed"
            elif frac < pf or depth < S.min_depth:
                state = "partial"
            else:
                state = "pass"
            if state == "partial":
                segment_partial[seg] += 1
            elif state == "not assessed":
                segment_not_assessed[seg] += 1
            if frac is not None:
                completeness.append(frac)
                completeness_values[seg].append(100 * frac)
            if depth is not None:
                depth_values[seg].append(depth)
            parts[seg] = {"completeness": None if frac is None else round(100 * frac, 1), "mean_depth": depth, "status": state}
        raw_status = str(r.get("genome_status", "") or "Not recorded").strip().upper()
        if raw_status in ("", "NOT RECORDED") and completeness:
            raw_status = "PASS" if all(v >= pf for v in completeness) else "PARTIAL"
        status_key = "pass" if raw_status == "PASS" else "partial" if raw_status in ("PARTIAL", "REGION_ONLY") else "fail" if raw_status in ("FAIL", "NO_GENOME") else "not assessed"
        reads, mapped = num(r.get("total_reads")), num(r.get("mapped_reads"))
        group_call = S.cat(r)
        nextclade_call = str(r.get("nextclade_clade", "") or "").strip()
        call_agreement = (str(group_call).strip().upper() == nextclade_call.upper()) if group_call != "Unassigned" and nextclade_call else None
        samples.append({"label": S.R.labels(r["sample_id"]), "status": raw_status, "status_key": status_key,
                        "reads": None if reads is None else int(reads),
                        "mapped_pct": None if not reads or mapped is None else round(100 * mapped / reads, 1),
                        "group_call": group_call, "nextclade_call": nextclade_call or None, "call_agreement": call_agreement,
                        "segments": parts, "weakest": min(completeness) if completeness else -1})
    samples.sort(key=lambda x: (x["weakest"], x["label"]))
    total = len(samples)
    shown = samples[:2000]
    counts = {k: sum(1 for x in samples if x["status_key"] == k) for k in ("pass", "partial", "fail", "not assessed")}
    call_summary = {"assessed": sum(1 for x in samples if x["call_agreement"] is not None),
                    "agree": sum(1 for x in samples if x["call_agreement"] is True),
                    "differ": sum(1 for x in samples if x["call_agreement"] is False)}
    seg_counts = {seg: sum(1 for x in samples if x["segments"][seg]["status"] == "pass") for seg in segs}
    median_completeness = {seg: round(float(np.median(v)), 1) if v else None for seg, v in completeness_values.items()}
    median_depth = {seg: round(float(np.median(v)), 1) if v else None for seg, v in depth_values.items()}
    cols = ["Sample", "Overall status", "Reads", "Mapped %", "Genome group", "Nextclade call", "Call agreement"]
    for seg in segs:
        cols.extend([f"{seg} completeness", f"{seg} mean depth", f"{seg} status"])
    body = []
    for x in shown:
        agreement = "not assessed" if x["call_agreement"] is None else "agree" if x["call_agreement"] else "labels differ"
        row = [x["label"], x["status"], x["reads"], x["mapped_pct"], x["group_call"], x["nextclade_call"], agreement]
        for seg in segs:
            v = x["segments"][seg]
            row.extend([v["completeness"], v["mean_depth"], v["status"]])
        body.append(row)
    status_cols = [1, 6] + [9 + 3 * i for i in range(len(segs))]
    answer = f"{total} samples are listed: {counts['pass']} marked PASS, {counts['partial']} PARTIAL, {counts['fail']} FAIL or NO_GENOME, and {counts['not assessed']} without an overall status."
    return ok(pid, title, cap, type="sampleqc", samples=shown, segments=segs, threshold=round(pf * 100, 1), min_depth=S.min_depth,
              summary={"total": total, "counts": counts, "segment_pass": seg_counts, "segment_partial": segment_partial,
                       "segment_not_assessed": segment_not_assessed, "median_completeness": median_completeness,
                       "median_depth": median_depth, "call_agreement": call_summary, "displayed": len(shown)},
              question="Which samples produced usable sequences for each segment, and which QC patterns merit laboratory review?",
              answer=answer,
              informs="Use low completeness, missing segment data, read yield and mapping percentage to prioritize a laboratory or sequencing-workflow review. Compare Ct and other sample context in the separate panels before attributing a cause.",
              limitation="Completeness cut-offs are operational profile settings. A weak sequence can reflect low viral material, specimen quality or laboratory processes; this view does not identify the cause. Samples are shown with anonymous labels unless the dashboard was explicitly configured to show IDs.",
              table=table_of(cols, body), table_status_cols=status_cols,
              note=(f"Showing the {len(shown)} lowest-completeness samples of {total}. " if len(shown) < total else "") + f"Per-segment pass requires both the profile completeness threshold ({pf:.0%}) and mean depth of at least {S.min_depth}x. These are operational settings, not validated clinical cut-offs.")


def _ct_for(S, seg, segs):
    col = {"S": "ct_gpc", "L": "ct_l"}.get(seg) if len(segs) > 1 else None
    cols = [col] if col else ["ct_gpc", "ct_l"]
    for c in cols:
        if any(num(r.get(c)) is not None for r in S.rows):
            return c
    return None


def _spearman(x, y):
    if len(x) < 5:
        return None
    rx, ry = (np.argsort(np.argsort(np.asarray(v))) for v in (x, y))
    return float(np.corrcoef(rx, ry)[0, 1]) if np.std(rx) and np.std(ry) else None


def _batch_of(S, row) -> str:
    """The sequencing run, platform or plate a sample came from, when the table records one. Never invented."""
    for col in ("sequencing_run", "run_id", "platform", "instrument", "plate", "batch", "sequencing_platform"):
        v = str(row.get(col, "") or "").strip()
        if v and not C.blank(v):
            return v[:24]
    return ""


def p_ct(S):
    pid, title = "ct_scatter", "Completeness against diagnostic Ct"
    cap = "Each dot is one genome: Ct value (a higher Ct means less virus) against the share of the segment called."
    segs = S.R.segments
    out, tab = {}, []
    for seg in segs:
        c = _ct_for(S, seg, segs)
        if not c:
            continue
        pts = [(num(r.get(c)), S.seg_comp(r, seg), r.get("genome_status", ""), _batch_of(S, r)) for r in S.rows]
        pts = [p for p in pts if p[0] is not None and p[1] is not None]
        if len(pts) >= 8:
            out[seg] = {"ct_col": c, "points": [[round(a, 2), round(b, 4), st, grp] for a, b, st, grp in pts],
                        "rho": _spearman([p[0] for p in pts], [p[1] for p in pts]), "n": len(pts)}
            tab += [[seg, c, a, round(b, 4), st, grp] for a, b, st, grp in pts]
    if not out:
        return not_assessed(pid, title, "needs Ct values (columns ct_gpc / ct_l in the sample-information table) for at least 8 genomes", "metadata", cap)
    counts = Counter(p[3] for seg in out.values() for p in seg["points"] if p[3])
    small = {b for b, n in counts.items() if n < S.k}
    if small:                                                      # a batch with fewer than k genomes is never shown on its own
        for seg in out.values():
            for p in seg["points"]:
                if p[3] in small:
                    p[3] = "Other"
    batches = sorted({p[3] for seg in out.values() for p in seg["points"] if p[3]})
    note = ("Spearman rho is a rank correlation over these genomes. Ct is assay-specific and not comparable across assays or laboratories. "
            + (f"Colour separates the sequencing batch each sample came from, so a batch effect is visible beside the Ct effect; batches with fewer than k={S.k} "
               "genomes are pooled as 'Other'." if batches else
               "No sequencing run, platform or plate column was found in the sample table (looked for: sequencing_run, run_id, platform, instrument, plate, batch), "
               "so a batch effect cannot be separated from the Ct effect here."))
    return ok(pid, title, cap, type="scatter", segments=out, batches=batches,
              table=table_of(["Segment", "Ct column", "Ct", "Completeness", "Status", "Batch"], tab), note=note)


def p_clock(S):
    pid, title = "temporal_signal", "Temporal signal: root-to-tip regression"
    cap = "Does genetic distance from the root grow with sampling date? This decides whether a dated (time-scaled) analysis is justified at all."
    out = {}
    for seg in S.R.segments:
        js = S.R.read_json(f"22_phylo_signal/clock_{seg}/clock_signal.json")
        tips = S.R.tsv(f"22_phylo_signal/clock_{seg}/clock_tips.tsv")
        if not js:
            continue
        pts = [[round(num(t["date"]) * 12) / 12, round(num(t["root_to_tip"]), 6)] for t in tips if num(t.get("date")) is not None and num(t.get("root_to_tip")) is not None]
        out[seg] = {"points": pts, "verdict": js.get("verdict", ""), "r": js.get("r"), "r2": js.get("r2"), "p": js.get("p_randomisation"), "rate": js.get("rate_subs_per_site_per_year"),
                    "span_years": js.get("date_span_years"), "n": js.get("n_tips"), "caveat": js.get("caveats", "")}
    if not out:
        return not_assessed(pid, title, "needs a tree with collection dates for at least 10 genomes (the 'Evolution & diversity' step writes this to 22_phylo_signal)", "step: tree and evolution", cap)
    def plain(o):
        v = o["verdict"]
        if v == "TEMPORAL_SIGNAL":
            return "Temporal signal found in this tree: a dated analysis may be worth trying. The rate is a rough guide, not an estimate."
        return "No dated analysis is justified by this tree (%s). Treat any dated estimate from these data as the model's prior, not as a finding." % (v.replace("_", " ").lower() or "no verdict")
    for o in out.values():
        o["plain"] = plain(o)
    rows = [[seg, o["verdict"], o["n"], o["r"], o["r2"], o["p"], o["rate"], o["span_years"]] for seg, o in out.items()]
    return ok(pid, title, cap, type="clock", segments=out, table=table_of(["Segment", "Verdict", "Tips", "r", "R2", "Randomisation p", "Rate (subs/site/yr)", "Date span (yr)"], rows),
              note="Dates are shown to the month. Tips share ancestry, so R2 describes the pattern; only the randomisation p-value tests it.")


def p_method(S):
    pid, title = "method_perf", "Completeness by run and sample factors"
    weak = _weak_seg(S)
    cap = f"Descriptive mean {weak or ''} completeness (with one standard error) across sequencing run, Ct band and available sample factors. Groups are not adjusted for one another."
    if not weak:
        return not_assessed(pid, title, "needs the genome QC step", "step: genome QC", cap)
    rows = [r for r in S.rows if S.seg_comp(r, weak) is not None]
    if len(rows) < 10:
        return insufficient(pid, title, len(rows), 10, "needs at least 10 genomes with a completeness value", cap)
    ctc = _ct_for(S, weak, S.R.segments)

    def ctb(r):
        v = num(r.get(ctc)) if ctc else None
        return None if v is None else ("Ct 25 or lower" if v <= 25 else "Ct 25 to 30" if v <= 30 else "Ct above 30")
    fields = [("Batch (sequencing run)", lambda r: r.get("sequencing_run", "")), ("Ct band", ctb), ("PCR result", lambda r: r.get("result", "")), ("Sex", lambda r: r.get("sex", ""))]
    charts, tab = [], []
    for name, fn in fields:
        g: dict = defaultdict(list)
        for r in rows:
            v = fn(r)
            if v is not None and not C.blank(v):
                g[str(v)].append(S.seg_comp(r, weak))
        if len(g) < 2:
            continue
        kept, pooled, hidden = pool_small({k_: len(v) for k_, v in g.items()}, S.k)
        out = []
        for lab in sorted(kept, key=lambda x: -kept[x]):
            m, se = C.sd_se(g[lab])
            out.append({"label": lab, "n": kept[lab], "mean": round(100 * m, 2), "se": None if se is None else round(100 * se, 2)})
        if pooled:
            vals = [x for h in hidden for x in g[h]]
            m, se = C.sd_se(vals)
            out.append({"label": "Other", "n": pooled, "mean": round(100 * m, 2), "se": None if se is None else round(100 * se, 2)})
        if len(out) >= 2:
            charts.append({"title": name, "rows": out})
            tab += [[name, o["label"], o["n"], o["mean"], o["se"]] for o in out]
    if not charts:
        return not_assessed(pid, title, "needs at least one grouping column (sequencing_run, Ct values, result or sex) with two or more groups of at least k genomes", "metadata", cap)
    return ok(pid, title, cap, type="barsgrid", charts=charts, unit=f"{weak} completeness, %", table=table_of(["Factor", "Group", "n", "Mean %", "SE %"], tab),
              note=f"Groups with fewer than {S.k} genomes are pooled as 'Other'. Differences between groups are not adjusted for each other (Ct and batch overlap).")


def p_depth(S):
    pid, title = "depth_profile", "Where along the genome positions are called"
    cap = f"Share of positions called (read depth at least {S.min_depth}x; lower-depth positions are N) in 50 bins along each segment: median and middle half of genomes."
    path = S.R.path("05_genome_qc/all_consensus.fasta")
    if not path.is_file() or path.stat().st_size == 0:
        return not_assessed(pid, title, "needs the consensus genomes (05_genome_qc/all_consensus.fasta)", "step: consensus", cap)
    seqs = read_fasta(str(path))
    out = {}
    for seg in S.R.segments:
        rows = []
        for k_, v in seqs.items():
            if not k_.endswith("|" + seg) or S.sample_of(k_) not in S.by_sample or len(v) < 100:
                continue
            a = np.frombuffer(v.upper().encode(), dtype=np.uint8)
            called = np.isin(a, np.frombuffer(b"ACGT", dtype=np.uint8)).astype(float)
            edges = np.linspace(0, len(a), 51).astype(int)
            rows.append([called[edges[i]:edges[i + 1]].mean() if edges[i + 1] > edges[i] else np.nan for i in range(50)])
        if len(rows) >= 3:
            m = np.array(rows)
            out[seg] = {"n": len(rows), "lo": [round(float(x), 3) for x in np.nanpercentile(m, 25, axis=0)], "mid": [round(float(x), 3) for x in np.nanpercentile(m, 50, axis=0)],
                        "hi": [round(float(x), 3) for x in np.nanpercentile(m, 75, axis=0)]}
    if not out:
        return insufficient(pid, title, 0, 3, "needs at least 3 consensus genomes for a segment", cap)
    tab = table_of(["Segment", "Bin", "25th", "Median", "75th"], [[s, i + 1, o["lo"][i], o["mid"][i], o["hi"][i]] for s, o in out.items() for i in range(50)])
    pass_frac = float(getattr(S.R.profile, "pass_frac", 0.9) or 0.9)
    return ok(pid, title, cap, type="profile", segments=out, pass_frac=pass_frac, table=tab,
              note="Computed from the consensus: a position is 'called' when it is A, C, G or T. It shows where dropout happens; it is not a read-depth plot. The dashed line is the pathogen profile's operational completeness threshold, not a validated cut-off.")


# ================================================================= tab 4: place and time
def p_growth(S):
    pid, title = "growth", "Category growth rates"
    cap = "Change in each category's share over time as the slope of a logistic regression (log-odds per year) with a 95% interval."
    mins = max(10, S.k)
    pts = [(C.month_of(r.get("collection_date", "")), S.cat(r)) for r in S.rows]
    pts = [(m, c) for m, c in pts if m and c != "Unassigned"]
    if len(pts) < 2 * mins:
        return insufficient(pid, title, len(pts), 2 * mins, "needs dated genomes with a call", cap)
    span = C.span_months([m for m, _ in pts])
    gran = "month" if span <= 14 else "quarter"
    per: dict = defaultdict(Counter)
    for m, c in pts:
        per[C.period_of(m, gran)][c] += 1
    periods = sorted(per)
    if len(periods) < 4:
        return insufficient(pid, title, len(periods), 4, "needs genomes from at least 4 sampling periods", cap)
    xs = [C.decimal_year(p + "-01" if gran == "month" else f"{p[:4]}-{(int(p[-1]) - 1) * 3 + 2:02d}") for p in periods]
    tot = np.array([sum(per[p].values()) for p in periods], float)
    rows, tab = [], []
    cnt = Counter(c for _, c in pts)
    for c, n in cnt.most_common(8):
        if n < mins or len(pts) - n < mins:
            continue
        kk = np.array([per[p][c] for p in periods], float)
        if (kk > 0).sum() < 3 and ((tot - kk) > 0).sum() < 3:
            continue
        f = C.logistic(xs, kk, tot)
        if f:
            rows.append({"label": c, "n": n, "slope": round(f["slope"], 3), "lo": round(f["lo"], 3), "hi": round(f["hi"], 3)})
            tab.append([c, n, round(f["slope"], 3), round(f["lo"], 3), round(f["hi"], 3)])
    if not rows:
        return insufficient(pid, title, len(cnt), 1, f"no category has at least {mins} genomes, a spread over at least 3 periods and at least {mins} genomes outside it", cap)
    return ok(pid, title, cap, type="forest", rows=rows, unit="log-odds per year", table=table_of(["Category", "Genomes", "Slope", "Lower", "Upper"], tab),
              note=f"Exploratory: a logistic fit of one category against all others over {gran}ly periods, needing at least {mins} genomes on each side. It measures change in what was sequenced, which follows sampling; "
                   "intervals ignore clustering of near-identical genomes and are too narrow when outbreaks drive the counts. Positive = share rising.")


def _read_case_counts(S):
    """The rows of the case-count file, or None. Kept for callers that want the file itself."""
    cc = C.case_counts(S.R)
    return cc["rows"] if cc["found"] and cc["rows"] else None


def p_advantage(S):
    """B11: are some lineages taking a larger share of what gets sequenced than others?"""
    from .. import growth as GM
    pid, title = "lineage_advantage", "Is any lineage taking a larger share over time?"
    cap = ("Each lineage's change in share against the most common one, per quarter, from a multinomial fit. "
           "A share of what was sequenced, which is not a share of infections.")
    field, curated = S.R.lineage_field()
    counts = {}
    for r in S.rows:
        month = C.month_of(r.get("collection_date", ""))
        lineage = str(r.get(field, "") or "").strip()
        if not month or not lineage:
            continue
        key = (C.period_of(month, "quarter"), lineage)
        counts[key] = counts.get(key, 0) + 1
    if not counts:
        return not_assessed(pid, title, "needs a collection date and a lineage or group call for the same genomes",
                            "sample metadata", cap)
    got = GM.run({"counts": counts}, {})
    if got["status"] != "ok":
        return insufficient(pid, title, got.get("lineages", 0), GM.MIN_LINEAGES, got["need"], cap)
    rows, tab = [], []
    for r in got["rows"]:
        if r["genomes"] < S.k:
            continue                                               # a lineage below k is not shown on its own
        rows.append({"label": r["lineage"], "value": r["slope"], "lo": r["low"], "hi": r["high"], "n": r["genomes"]})
        tab.append([r["lineage"], r["genomes"], r["slope"], r["low"], r["high"], r["odds_per_period"],
                    "no" if r["crosses_zero"] else "yes"])
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2, f"fewer than two lineages have at least k={S.k} genomes", cap)
    moving = sum(1 for r in got["rows"] if r["crosses_zero"] is False)
    note = (f"Measured over {got['periods']} quarter(s) against {got['reference']}, the most common "
            f"{'lineage' if curated else 'group'}. "
            + (f"{moving} of {len(got['rows'])} move at a rate whose interval clears zero; " if moving else
               "No lineage's share moves at a rate whose interval clears zero; ")
            + f"taken together the lineages differ in how their shares move with p = {got['lrt_p']:.3g}. ")
    if got["pooled_lineages"]:
        note += f"{len(got['pooled_lineages'])} lineage(s) had too few genomes to fit and were left out. "
    note += ("This is a share of what was sequenced. Sequencing follows where the laboratories are and which "
             "outbreaks drew attention, so a rising share can mean a lineage spread or that its places started "
             "sequencing more. Nothing here is a growth rate, a transmissibility estimate or a forecast. Exploratory.")
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="change in log-odds per quarter",
              table=table_of([("Lineage" if curated else "Group"), "Genomes", "Slope", "Low", "High",
                              "Odds per quarter", "Interval clears zero"], tab),
              reference=got["reference"], lrt_p=got["lrt_p"], note=note)


def p_forecast_skill(S):
    """C6: could a fit like the one above have called the quarters this run already holds?"""
    from .. import scoring as SK
    pid, title = "forecast_skill", "Could this kind of fit have called the quarters already in hand?"
    cap = ("The share fit, walked forward one quarter at a time over the quarters this run holds, scored "
           "against what happened and against two baselines that cost nothing: carrying the last quarter "
           "forward, and the average so far.")
    field, curated = S.R.lineage_field()
    per_quarter: dict = {}
    for r in S.rows:
        month = C.month_of(r.get("collection_date", ""))
        lineage = str(r.get(field, "") or "").strip()
        if not month:
            continue
        quarter = C.period_of(month, "quarter")
        got = per_quarter.setdefault(quarter, {"total": 0, "by": {}})
        got["total"] += 1
        if lineage:
            got["by"][lineage] = got["by"].get(lineage, 0) + 1
    quarters = [q for q in sorted(per_quarter) if per_quarter[q]["total"] >= S.k]
    if len(quarters) <= SK.MIN_HISTORY:
        return insufficient(pid, title, len(quarters), SK.MIN_HISTORY + 1,
                            f"fewer than {SK.MIN_HISTORY + 1} quarters hold at least k={S.k} genomes, and a "
                            "forecast cannot be scored on what it was fitted to", cap)
    totals: dict = {}
    for q in quarters:
        for lineage, n in per_quarter[q]["by"].items():
            totals[lineage] = totals.get(lineage, 0) + n
    if not totals:
        return not_assessed(pid, title, "needs a lineage or group call for the dated genomes",
                            "sample metadata", cap)
    target = max(totals, key=lambda k_: totals[k_])
    series = [(per_quarter[q]["by"].get(target, 0), per_quarter[q]["total"]) for q in quarters]
    got = SK.run({"series": series}, {})
    if got["status"] != "ok":
        return insufficient(pid, title, len(quarters), SK.MIN_HISTORY + 1, got["need"], cap)
    tab = []
    for row, quarter in zip(got["rows"], quarters[-len(got["rows"]):]):
        tab.append([quarter, row["trials"], row["observed"], row["forecast"]["model"],
                    row["forecast"]["persistence"], row["forecast"]["climatology"],
                    row["brier"]["model"], row["brier"]["persistence"], row["brier"]["climatology"]])
    mean = got["mean"]["brier"]
    note = (f"Scored on the share of {target}, the most common "
            f"{'lineage' if curated else 'group'}, over {got['scored']} quarter(s). "
            f"The fit's mean Brier score is {mean['model']}, against {mean['persistence']} for carrying the "
            f"last quarter forward and {mean['climatology']} for the average so far: {got['reading']}. ")
    if got["calibration"]["status"] == "ok" and got["calibration"]["largest_gap"] is not None:
        note += (f"Where the forecasts were grouped by size, the largest gap between what was predicted and "
                 f"what happened is {got['calibration']['largest_gap']}. ")
    note += ("A model that cannot beat carrying the last quarter forward has no claim on the next quarter, "
             "whatever its slope looks like, and that is printed here rather than left out. The scores rest "
             f"on {got['scored']} quarter(s), which is few: scoring well here does not mean the next quarter "
             "will be called. And the quantity forecast is a share of what was sequenced, so a "
             "well-calibrated forecast of it is a well-calibrated forecast of sequencing, not of an "
             f"epidemic. Quarters with fewer than k={S.k} genomes are left out. Exploratory.")
    return ok(pid, title, cap, type="table", target=target, beats=got["beats"], skill=got["skill"],
              table=table_of(["Quarter", "Genomes", "Observed share", "Fit", "Last quarter", "Average so far",
                              "Brier, fit", "Brier, last quarter", "Brier, average"], tab),
              note=note)


def p_nextclade_rules(S):
    """G12: the per-rule QC results Nextclade reports for each genome (missing data, mixed sites, private mutations, SNP clusters, frame shifts, stop codons)."""
    pid, title = "nextclade_rules", "Nextclade quality rules, rule by rule"
    cap = ("Nextclade grades each genome on several quality rules (good, mediocre or bad). Counts of genomes at each grade for every rule "
           "this run holds, so a failing overall grade can be traced to the rule behind it.")
    cols = sorted({k for r in S.by_sample.values() for k in r if k.startswith("nextclade_qc_") and not C.blank(r.get(k))})
    if not cols:
        return not_assessed(pid, title, "needs Nextclade to have run with its per-rule QC columns (settings nextclade_s / nextclade_l or nextclade_auto)",
                            "step: Nextclade typing", cap)
    names = {"missingdata": "Missing data", "mixedsites": "Mixed sites", "privatemutations": "Private mutations", "snpclusters": "Clustered SNPs",
             "frameshifts": "Frame shifts", "stopcodons": "Stop codons"}
    grades = ["good", "mediocre", "bad"]
    rows, tab = [], []
    for c in cols:
        key = c[len("nextclade_qc_"):]
        cnt = Counter(str(r.get(c)).strip().lower() for r in S.by_sample.values() if not C.blank(r.get(c)))
        n = sum(cnt.values())
        cells = {g: cnt.get(g, 0) for g in grades}
        shown = {g: mask(v, S.k) for g, v in cells.items()}
        # Complementary suppression: with one small cell hidden, the genomes graded in this row minus the visible cells would give it back,
        # so the smallest visible non-zero cell in the row is hidden as well.
        if any(isinstance(v, str) for v in shown.values()):
            vis = [(cells[g], g) for g in grades if not isinstance(shown[g], str) and cells[g] > 0]
            if vis:
                shown[min(vis)[1]] = f"<{S.k}"
        other = {g: v for g, v in cnt.items() if g not in grades}
        rows.append({"label": names.get(key, key), **{g: shown[g] for g in grades}})
        tab.append([names.get(key, key)] + [shown[g] for g in grades])
    return ok(pid, title, cap, type="table", empty_text="No rule results were recorded.",
              table=table_of(["Rule"] + [g.capitalize() for g in grades], tab),
              note=("Grades are Nextclade's own, set per dataset; they are quality flags on the sequence, not a statement about the virus. A mixed-site or "
                    "private-mutation flag can mean contamination, a co-infection or real divergence, and needs a look at the reads. A cell below k is masked, and "
                    "a second cell in the row may be masked with it so that it cannot be worked out by subtraction."))


def p_pipeline_comparison(S):
    """G9: GenoSuv against a reference pipeline's files, as concordance (neither side is truth)."""
    pid, title = "pipeline_comparison", "GenoSuv beside a reference pipeline"
    cap = ("Consensus identity, variant overlap, lineage agreement and runtime for the same samples, one row per measure, "
           "with every disagreement listed.")
    rows = S.R.tsv("21_benchmark/pipeline_comparison.tsv")
    if not rows:
        return not_assessed(pid, title, "needs the output files of a reference pipeline run on the same samples",
                            "the comparison step (genosuv compare-pipelines)", cap)
    tab = [[r.get("sample", ""), r.get("metric", ""), r.get("ours", ""), r.get("theirs", ""), r.get("value", ""), r.get("note", "")]
           for r in rows]
    n_dis = sum(1 for r in rows if (r.get("metric") or "").startswith(("disagreement_", "discordant_", "lineage_disagreement")))
    note = (f"{len(rows)} rows, {n_dis} of them individual disagreements. Neither pipeline is truth, so these are measures of how "
            "far the two agree, not of which is right. Every disagreement is listed rather than summarised; a position or variant "
            "that only one side reports needs a look at the reads. Runtimes come from whatever hardware each side used.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Sample", "Measure", "GenoSuv", "Reference", "Value", "Note"], tab), note=note)


def p_placement(S):
    """G17: sequences added to an existing tree by parsimony placement (counts by confidence, ties, pendant length and flags; no sequence ids)."""
    import json
    pid, title = "placement", "Late additions to the tree, tallied by how firmly they sit"
    cap = ("Sequences added to a tree that already existed, without rebuilding it. Counts of how many were placed with one best "
           "position, how many tied, and how far each sits from the tree.")
    rows = S.R.tsv("22_placement/placements.tsv")
    if not rows:
        return not_assessed(pid, title, "needs the placement step to have run on an existing tree (setting run_place with place_tree, place_alignment and place_new)",
                            "setting: run_place", cap)
    placed = [r for r in rows if r.get("status") == "placed"]

    def pend(r):
        try:
            n = int(float(r.get("pendant_subs") or 0))
        except ValueError:
            n = 0
        return "0" if n == 0 else "1 to 2" if n <= 2 else "3 to 5" if n <= 5 else "6 or more"
    groups = [
        ("Confidence", Counter((r.get("confidence") or "unknown") for r in placed)),
        ("Pendant substitutions", Counter(pend(r) for r in placed)),
        ("Outcome", Counter(("not placed: " + (r.get("flags") or "other")) if r.get("status") != "placed" else
                            ("placed, identical to a tip" if "identical" in (r.get("flags") or "") else "placed, other") for r in rows)),
    ]
    tab = []
    for name, cnt in groups:
        kept, pooled, hidden = pool_small(dict(cnt), S.k)
        for lab, n in sorted(kept.items(), key=lambda t: (-t[1], str(t[0]))):
            tab.append([name, lab, n])
        if hidden:
            tab.append([name, "Other (pooled)", mask(pooled, S.k)])
    adv = ""
    try:
        sm = json.loads(S.R.text("22_placement/placement_summary.json", 200000) or "{}")
        adv = (sm.get("advisory") or {}).get("text", "")
    except ValueError:
        adv = ""
    note = ("Placement is by maximum parsimony on the existing tree, whose shape is not changed; it is not a likelihood tree and does not replace "
            "rebuilding one. Sequences are added one at a time, so the order used can change where a close sequence lands. A tie means several "
            "positions add the same number of substitutions. " + (adv + " " if adv else "") +
            f"Groups with fewer than k={S.k} sequences are pooled, and no sequence names are shown. Exploratory.")
    return ok(pid, title, cap, type="table", table=table_of(["Measure", "Group", "Sequences"], tab), note=note)


def p_forecast_scores(S):
    """C6: how the monthly sample-count baselines scored on their own past (weighted interval score and interval coverage)."""
    pid, title = "forecast_scores", "Monthly projections, scored on their own past"
    cap = ("Each projection method walked forward one month at a time, its 50% and 90% ranges taken from its own earlier "
           "misses, then scored with the weighted interval score and by how often the ranges held the truth.")
    rows = S.R.tsv("19_forecast/forecast_scores.tsv")
    if not rows:
        return not_assessed(pid, title, "needs the forecast step to have run on dated genomes",
                            "the forecast step (genosuv forecast)", cap)
    scored = [r for r in rows if r.get("model") not in ("NONE", "", None)]
    if not scored:
        note = (rows[0].get("note") or "too few months to score").strip()
        return insufficient(pid, title, int(float(rows[0].get("months") or 0)), 12, note, cap)

    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    tab = [[r.get("group", ""), r["model"], r.get("horizon", ""), r.get("months", ""), r.get("n_scored", ""),
            r.get("wis", ""), r.get("coverage_50", ""), r.get("coverage_90", ""), r.get("relative_wis", "")] for r in scored]
    best = [r for r in scored if num(r.get("relative_wis")) is not None and r["model"] != "naive_last"]
    beats = [r for r in best if num(r["relative_wis"]) < 1.0]
    note = (f"{len(scored)} method-by-horizon scores over the months this run holds. A relative score below 1 means the method "
            "scored better than carrying the last month forward; above 1, worse. "
            f"{len(beats)} of {len(best)} other method-by-horizon scores beat that baseline. "
            "A 90% range should hold the truth about nine times in ten and a 50% range about half the time; a method whose ranges "
            "hold it far less often is overconfident, and a score built on a handful of backtests is itself uncertain. "
            "These are counts of what was sequenced, so a good score is a good projection of sequencing effort, not of the epidemic. "
            "Backtest only; not a forecast. Exploratory.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Group", "Method", "Months ahead", "Months of data", "Backtests scored", "Weighted interval score",
                              "50% range held", "90% range held", "Score vs last month"], tab),
              note=note)


def p_cases(S):
    pid, title = "cases_vs_seq", "Sampling coverage against reported cases"
    cap = "Genomes sequenced per period (bars) against reported cases (line), and the share of cases that were sequenced, with its 95% interval in the tooltip and the table."
    cc = C.case_counts(S.R)
    if not cc["found"] or not cc["by_period"]:
        return not_assessed(pid, title, (cc["problem"] or "needs a case-count file (CSV or TSV with columns date and cases)")
                            + ": setting case_counts. The sample table counts genomes, not cases",
                            "setting: case_counts", cap)
    cases = Counter(cc["by_period"])
    seq = Counter(C.month_of(r.get("collection_date", "")) for r in S.rows)
    seq.pop(None, None)
    if not seq:
        return insufficient(pid, title, 0, 3, "no sample has a readable collection date, so there is nothing to put over the case counts", cap)
    span = C.span_months(list(cases) + list(seq))
    gran = "month" if span <= 14 else "quarter"
    pc: Counter = Counter()
    ps: Counter = Counter()
    for m, v in cases.items():
        pc[C.period_of(m, gran)] += v
    for m, v in seq.items():
        ps[C.period_of(m, gran)] += v
    periods = sorted(set(pc) | set(ps))
    kept, pooled, hidden = pool_small({p: int(ps.get(p, 0)) for p in periods if ps.get(p)}, S.k)
    rows = []
    for per in periods:
        shown = per in kept
        n, d = ps.get(per, 0), pc.get(per)
        # A share needs both numbers. A period whose genome count is withheld shows no share either: the
        # share and the denominator together would give the withheld count straight back.
        lo, hi = C.wilson(n, d) if (shown and d) else (None, None)
        rows.append({"label": per, "seq": (n if shown else None), "cases": d,
                     "frac": (round(n / d, 3) if shown and d else None),
                     "lo": (round(lo, 3) if lo is not None else None), "hi": (round(hi, 3) if hi is not None else None)})
    covered = sum(ps[per] for per in kept)
    denom = sum(pc.get(per, 0) for per in kept)
    note = (f"Periods with fewer than {S.k} genomes show no bar and no share: with the case count beside it, a share would give the "
            "withheld genome count back. A low share sequenced means the genomes may not represent the cases.")
    if cc["unusable"]:
        note += f" {cc['unusable']} row(s) of the case file had no readable date or count and were left out."
    return ok(pid, title, cap, type="casesseq", rows=rows, gran=gran,
              table=table_of(["Period", "Genomes", "Cases", "Share sequenced", "Low", "High"],
                             [[r["label"], r["seq"] if r["seq"] is not None else f"<{S.k}", r["cases"], r["frac"], r["lo"], r["hi"]] for r in rows]),
              coverage={"genomes": covered, "cases": denom,
                        "share": (round(covered / denom, 4) if denom else None), "reported_total": cc["total"]},
              note=note)


def p_seasonal(S):
    """C7: do the counts rise and fall with the calendar, or is this the one epidemic in view?"""
    from .. import seasonality as SN
    pid, title = "seasonal_pattern", "Do the counts rise and fall with the calendar?"
    cap = ("A Poisson fit of counts per month carrying a trend and one annual wave, tested against the same "
           "fit without the wave. Seasonality is a claim that a pattern repeats, so it is not assessed on "
           "less than two years.")
    cc = C.case_counts(S.R)
    if cc["found"] and cc["by_period"]:
        series = {k: int(v) for k, v in cc["by_period"].items() if str(v).lstrip("-").isdigit()}
        source = "reported cases"
    else:
        series = {}
        for r in S.rows:
            month = C.month_of(r.get("collection_date", ""))
            if month:
                series[month] = series.get(month, 0) + 1
        source = "sequenced genomes"
    series = {k: v for k, v in series.items() if v >= 0}
    if not series:
        return not_assessed(pid, title, "needs a count per month: a case-count file (setting case_counts) or "
                            "collection dates on the genomes", "setting: case_counts", cap)
    got = SN.run({"series": series}, {})
    if got["status"] != "ok":
        return insufficient(pid, title, got.get("months", 0), SN.MIN_MONTHS, got["need"], cap)
    # The month-by-month counts are not repeated here: they are already on the coverage panel, and a
    # per-month table with small months suppressed invites the suppressed ones to be differenced out.
    tab = [["Months covered", got["months"]],
           ["Years covered", got["years"]],
           ["Observations in all", got["total"]],
           ["Trend, per month (log)", got["trend_per_month"]],
           ["Peak month of the fitted wave", got["peak_month"]],
           ["Peak to trough", got["peak_to_trough"]],
           ["p for the wave earning its place", f"{got['p']:.3g}"]]
    note = (f"Fitted to {source} over {got['months']} month(s), {got['years']} year(s): {got['reading']} "
            f"(p = {got['p']:.3g} on two degrees of freedom, against the same fit with a trend and no wave). ")
    if source == "sequenced genomes":
        note += ("These are counts of sequencing, not of disease: if the laboratory works less in some "
                 "months the fit sees a trough there and cannot tell it from the pathogen. A case-count "
                 "file (setting case_counts) gives the fit something closer to what was reported. ")
    note += ("A peak month estimated from the years in hand says where the peaks were, not where the next "
             "one will be; nothing here is a forecast. Two years is the floor rather than a comfortable "
             "amount: a wave fitted to two repeats is a wave fitted to two repeats. Exploratory.")
    return ok(pid, title, cap, type="table", source=source, seasonal=got["seasonal"],
              peak_month=got["peak_month"], p=got["p"],
              table=table_of(["What", "Value"], tab), note=note)


def p_cases_place(S):
    """The same denominator, by place: where sequencing is thin relative to the cases reported there."""
    pid, title = "cases_by_place", "Sampling coverage against reported cases, by place"
    cap = "Share of reported cases that produced a genome, by place, with Wilson 95% intervals. Places are matched to the case file by name."
    cc = C.case_counts(S.R)
    if not cc["found"]:
        return not_assessed(pid, title, (cc["problem"] or "needs a case-count file") + ": setting case_counts", "setting: case_counts", cap)
    if not cc["has_place"] or not cc["by_place"]:
        return not_assessed(pid, title, "the case-count file has no place column (place, state, lga, province, region or area), so cases cannot be "
                            "split by place", "setting: case_counts", cap)
    cases = {place: sum(months.values()) for place, months in cc["by_place"].items()}
    seq: Counter = Counter(S.R.place_of(r) for r in S.rows)
    seq.pop("Unknown", None)
    # Names are matched case- and space-insensitively; anything else would silently drop a place over a
    # trailing space, and a place that matches nothing is reported rather than dropped.
    norm = lambda v: " ".join(str(v).strip().lower().replace("-", " ").split())
    case_by_norm: dict = {}
    for place, n in cases.items():
        case_by_norm.setdefault(norm(place), [place, 0])[1] += n
    kept, pooled, hidden = pool_small(dict(seq), S.k)
    rows, unmatched = [], []
    for place, n in sorted(seq.items(), key=lambda kv: -kv[1]):
        hit = case_by_norm.get(norm(place))
        if hit is None:
            unmatched.append(place)
            continue
        if place not in kept:
            continue
        d = hit[1]
        lo, hi = C.wilson(n, d) if d else (None, None)
        rows.append({"label": place, "seq": n, "cases": d, "frac": (round(n / d, 3) if d else None),
                     "lo": (round(lo, 3) if lo is not None else None), "hi": (round(hi, 3) if hi is not None else None)})
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2, f"fewer than two places have at least k={S.k} genomes and a matching row in the case file", cap)
    note = (f"Places with fewer than {S.k} genomes are not shown. A place sequenced far below the others is a gap in coverage, not a quiet place: "
            "the case count is the denominator, so the share says how much of what was reported there was looked at.")
    if unmatched:
        note += (" No case row matched these places, so they are left out: " + ", ".join(sorted(unmatched)[:6])
                 + ("..." if len(unmatched) > 6 else "") + ".")
    if hidden:
        note += f" {len(hidden)} place(s) were pooled to keep every shown count at k={S.k} or more."
    return ok(pid, title, cap, type="dotwhisker",
              rows=[{"label": r["label"], "value": (r["frac"] or 0) * 100,
                     "lo": (r["lo"] * 100 if r["lo"] is not None else None),
                     "hi": (r["hi"] * 100 if r["hi"] is not None else None),
                     "n": r["seq"], "note": f"{r['seq']} of {r['cases']} reported"} for r in rows],
              unit="% of reported cases sequenced",
              table=table_of(["Place", "Genomes", "Reported cases", "Share sequenced", "Low", "High"],
                             [[r["label"], r["seq"], r["cases"], r["frac"], r["lo"], r["hi"]] for r in rows]),
              note=note)


def _place_geometry(places):
    """Canonical state polygons for the places a case file names, with the names it could not place."""
    polygons, unplaced = {}, []
    by_name = {b["name"]: b for b in C.nigeria_boundaries()}
    for place in places:
        state = C.canon_state(place)
        hit = by_name.get(state) if state else None
        if hit is None:
            unplaced.append(place)
            continue
        polygons[hit["name"]] = {"type": hit["type"], "coordinates": hit["coordinates"]}
    return polygons, sorted(set(unplaced))


def _place_cases(cc):
    """(canonical state, month) pairs from the case file, and the per-state totals behind them."""
    pairs, totals = [], {}
    for place, months in (cc.get("by_place") or {}).items():
        state = C.canon_state(place)
        if not state:
            continue
        for month, n in months.items():
            if not month or not n:
                continue
            pairs += [(state, month)] * int(n)
            totals[state] = totals.get(state, 0) + int(n)
    return pairs, totals


def p_case_clusters(S):
    """C1: is the darkest part of the map more than the map being uneven?"""
    from .. import spatial as SP
    pid, title = "case_clusters", "Is any run of places and weeks holding more cases than its margins imply?"
    cap = ("Kulldorff space-time permutation scan over reported cases by state and month. Each window is "
           "compared against a permutation null, so the best window is judged against the best window chance "
           "produces, not against a single test.")
    cc = C.case_counts(S.R)
    if not cc["found"]:
        return not_assessed(pid, title, (cc["problem"] or "needs a case-count file") + ": setting case_counts",
                            "setting: case_counts", cap)
    if not cc["has_place"] or not cc["by_place"]:
        return not_assessed(pid, title, "the case-count file has no place column, so cases cannot be put in space",
                            "setting: case_counts", cap)
    cases, totals = _place_cases(cc)
    polygons, unplaced = _place_geometry(cc["by_place"])
    if not polygons:
        return not_assessed(pid, title, "no place in the case file matched a state boundary, so no window can be "
                            "drawn", "setting: case_counts", cap)
    got = SP.scan([(a, p) for a, p in cases if a in polygons],
                  {n: c for n, c in ((n, SP.centroid(g)) for n, g in polygons.items()) if c},
                  replicates=int(S.R.params.get("spatial_replicates", 999)))
    if got["status"] != "ok":
        return insufficient(pid, title, got.get("cases", 0), SP.MIN_CASES, got["need"], cap)
    rows = []
    for cluster in got["clusters"]:
        if cluster["observed"] < S.k:
            continue                                               # a window below k is not shown on its own
        periods = cluster["periods"]
        rows.append([cluster["rank"], ", ".join(cluster["areas"]), f"{periods[0]} to {periods[-1]}",
                     cluster["observed"], round(cluster["expected"], 1),
                     round(cluster["observed"] / cluster["expected"], 2) if cluster["expected"] else None,
                     (f"{cluster['p']:.3g}" if cluster["p"] is not None else "not tested")])
    if not rows:
        return insufficient(pid, title, 0, 1, f"no window holds at least k={S.k} cases", cap)
    top = got["clusters"][0]
    note = (f"Scanned {got['cases']} reported case(s) across {got['areas']} state(s) and {got['periods']} month(s) "
            f"against {got['replicates']} permutations. The most unusual window held {top['observed']} case(s) "
            f"where its own margins imply {top['expected']:.1f}, p = {top['p']:.3g}. ")
    note += ("Only the first window is tested: the ones below it are reported as the next most unusual, without a "
             "p-value, because testing them against the same null would be testing what the first already used. "
             if len(rows) > 1 else "")
    if unplaced:
        note += ("These places matched no state boundary and were left out: " + ", ".join(unplaced[:6])
                 + ("..." if len(unplaced) > 6 else "") + ". ")
    note += ("A window is a set of places and consecutive months, not an outbreak. It can be a real rise, a place "
             "that started reporting, or a testing campaign; the scan cannot tell them apart. The counts are "
             "reported cases, not infections, and not the sequenced set. Exploratory.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Rank", "Places", "Months", "Cases", "Expected", "Observed / expected", "p"], rows),
              clusters=len(rows), note=note)


def p_place_structure(S):
    """C2: do neighbouring places behave alike, and what does a small count really say?"""
    from .. import spatial as SP
    pid, title = "place_structure", "Do neighbouring places report alike, and how much does a small count say?"
    cap = ("Moran's I against a permutation null over reported cases by state, with each state's own value "
           "pulled toward its neighbours in proportion to how little it carries.")
    cc = C.case_counts(S.R)
    if not cc["found"]:
        return not_assessed(pid, title, (cc["problem"] or "needs a case-count file") + ": setting case_counts",
                            "setting: case_counts", cap)
    if not cc["has_place"] or not cc["by_place"]:
        return not_assessed(pid, title, "the case-count file has no place column, so neighbours cannot be found",
                            "setting: case_counts", cap)
    _, totals = _place_cases(cc)
    polygons, unplaced = _place_geometry(cc["by_place"])
    counts = {n: v for n, v in totals.items() if n in polygons}
    if not counts:
        return not_assessed(pid, title, "no place in the case file matched a state boundary", "setting: case_counts", cap)
    neighbours = SP.adjacency(polygons)
    moran = SP.morans_i({n: float(v) for n, v in counts.items()}, neighbours,
                        replicates=int(S.R.params.get("spatial_replicates", 999)))
    smoothed = SP.smooth(counts, None, neighbours)
    if moran["status"] != "ok" and smoothed["status"] != "ok":
        return insufficient(pid, title, len(counts), SP.MIN_AREAS_FOR_MORAN, moran.get("need", ""), cap)
    shown = [r for r in smoothed["rows"] if r["cases"] >= S.k]
    rows = [{"label": r["area"], "value": r["cases"], "n": r["cases"],
             "note": f"neighbourhood-adjusted {r['smoothed']:.0f} on {r['neighbours']} neighbour(s)"}
            for r in sorted(shown, key=lambda r: -r["cases"])]
    tab = [[r["area"], r["cases"], round(r["smoothed"], 1), r["weight_on_own"], r["neighbours"]] for r in
           sorted(shown, key=lambda r: -r["cases"])]
    if moran["status"] == "ok":
        note = (f"Across {moran['areas']} state(s) Moran's I is {moran['i']:.2f} against {moran['expected']:.2f} "
                f"expected under no structure, p = {moran['p']:.3g} over {moran['replicates']} permutations: "
                f"{moran['reading']}. ")
    else:
        note = moran.get("need", "") + " "
    note += ("The adjusted column is each state's count pulled toward its neighbours by how little its own count "
             "carries; a state whose weight is near zero is being described by its neighbours rather than by "
             "itself, which is the point of showing both. ")
    if len(shown) < len(smoothed["rows"]):
        note += f"{len(smoothed['rows']) - len(shown)} state(s) hold fewer than k={S.k} cases and are not shown. "
    if unplaced:
        note += ("These places matched no state boundary and were left out: " + ", ".join(unplaced[:6])
                 + ("..." if len(unplaced) > 6 else "") + ". ")
    note += ("No population denominator is held, so these are counts, not rates: a large state reports more "
             "because more people live there, and neighbouring states can look alike because reporting systems "
             "are shared rather than because disease is. Neighbours are states sharing a boundary in the bundled "
             "layer. Exploratory.")
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="reported cases",
              table=table_of(["State", "Reported cases", "Neighbourhood-adjusted", "Weight on its own count",
                              "Neighbours"], tab),
              moran=(moran if moran["status"] == "ok" else None), note=note)


def p_migration(S):
    pid, title = "migration", "Movement between places on the tree (expected changes)"
    cap = "Expected number of place changes along the tree between each pair of states, from a discrete-trait reconstruction. Diagonal omitted."
    best = None
    for seg in S.R.segments:
        tr = S.R.tsv(f"22_phylogeo/{seg}_phylogeo_transitions.tsv")
        if tr:
            best = (seg, tr)
            break
    if not best:
        return not_assessed(pid, title, "needs the phylogeography step (setting run_phylogeo) and a tree with at least 4 genomes", "setting: run_phylogeo", cap)
    seg, tr = best
    summ = (S.R.tsv(f"22_phylogeo/{seg}_phylogeo_summary.tsv") or [{}])[0]
    tips = {}
    for part in str(summ.get("tips_per_state", "")).split(";"):
        if "=" in part:
            a, b = part.rsplit("=", 1)
            tips[a] = int(num(b) or 0)
    places = sorted({r["from"] for r in tr} | {r["to"] for r in tr})
    keep = [p for p in places if tips.get(p, S.k) >= S.k]
    if len(keep) < 2:
        return insufficient(pid, title, len(keep), 2, f"fewer than two places have at least {S.k} sequences", cap)
    idx = {p: i for i, p in enumerate(keep)}
    M = [[None] * len(keep) for _ in keep]
    for r in tr:
        if r["from"] in idx and r["to"] in idx and r["from"] != r["to"]:
            M[idx[r["from"]]][idx[r["to"]]] = round(num(r.get("expected_changes")) or 0, 2)
    st = (S.R.tsv(f"22_phylogeo/{seg}_phylogeo_status.tsv") or [{}])[0]
    return ok(pid, title, cap, type="matrix", rows=keep, cols=keep, cells=M, row_title="From", col_title="To", numeric=True, segment=seg,
              interpretation=summ.get("interpretation", ""), caveat=st.get("caveat", ""), table=table_of(["From \\ To"] + keep, [[p] + [v if v is not None else "" for v in M[i]] for i, p in enumerate(keep)]),
              note=f"From the {seg} tree. States with fewer than {S.k} sequences are left out. This describes the sampled sequences; an over-sampled state is favoured as the source, and direction is not the route of spread.")


def p_mantel(S):
    pid, title = "mantel", "Do genetically close genomes come from the same place?"
    cap = "Mean genetic distance between genomes from the same state against from different states, with the Mantel test of distance against place."
    out = {}
    for seg in S.R.segments:
        js = S.R.read_json(f"22_phylo_signal/mantel_{seg}.json")
        if not js:
            continue
        aln = {k_: v for k_, v in S.aln(seg).items() if S.sample_of(k_) in S.by_sample and not genomes.is_reference_id(k_)}
        within = between = None
        if len(aln) >= 5:
            ids = sorted(aln)[:500]
            _, D, _ = distances.pdist(aln, ids)
            pl = [S.state(S.by_sample[S.sample_of(i)]) for i in ids]
            same = np.array([[a == b and a != "Unknown" for b in pl] for a in pl])
            diff = np.array([[a != b and "Unknown" not in (a, b) for b in pl] for a in pl])
            iu = np.triu_indices(len(ids), 1)
            ok_ = np.isfinite(D)
            w, b_ = D[iu][same[iu] & ok_[iu]], D[iu][diff[iu] & ok_[iu]]
            within = round(float(w.mean()), 5) if len(w) else None
            between = round(float(b_.mean()), 5) if len(b_) else None
        out[seg] = {"r": js.get("r"), "p_one": js.get("p_one_sided"), "p_two": js.get("p_two_sided"), "n": js.get("n"), "pairs": js.get("pairs"), "method": js.get("method"),
                    "kind": js.get("distance_kind"), "within": within, "between": between, "caveat": js.get("caveat", "")}
    if not out:
        return not_assessed(pid, title, "needs the 'Evolution & diversity' step with places in the metadata (it writes 22_phylo_signal/mantel_<segment>.json)", "step: tree and evolution", cap)
    return ok(pid, title, cap, type="mantel", segments=out, table=table_of(["Segment", "r", "p (one-sided)", "Genomes", "Mean distance, same place", "Mean distance, different place"],
              [[s, o["r"], o["p_one"], o["n"], o["within"], o["between"]] for s, o in out.items()]), note="Association, not a process: clusters of near-identical genomes and sampling that follows cases can create or hide it.")


# ================================================================= tab 5: metadata and QC
def p_metadata(S):
    pid, title = "metadata_completeness", "Metadata completeness"
    cap = "Share of sequenced records with each field filled in. Fields below 80% are flagged."
    fields = [("age", "Age"), ("sex", "Sex"), ("state", "State"), ("lga", "LGA"), ("onset_date", "Onset date"), ("collection_date", "Collection date"), ("ct_gpc", "Ct (GPC)"), ("ct_l", "Ct (L)"),
              ("outcome", "Outcome"), ("result", "PCR result"), ("sequencing_date", "Sequencing date")]
    n = len(S.rows)
    if not n:
        return not_assessed(pid, title, "needs the sample table (step: summary)", "step: summary", cap)
    rows = []
    for col, lab in fields:
        if col not in S.rows[0]:
            continue
        filled = sum(1 for r in S.rows if not C.blank(r.get(col)))
        rows.append({"label": lab, "value": round(100 * filled / n, 1), "n": filled})
    return ok(pid, title, cap, type="barspct", rows=rows, threshold=80, table=table_of(["Field", "Filled %", "Records"], [[r["label"], r["value"], r["n"]] for r in rows]),
              note=f"Out of {n} records. Counted as missing: blank, NA, unknown.")


def _duration_seconds(value):
    """Parse Nextflow's human-readable duration field without assuming one display format."""
    if value is None:
        return None
    s = str(value).strip().lower()
    if not s:
        return None
    if re.fullmatch(r"\d+(?:\.\d+)?", s):
        return float(s)
    clock = re.fullmatch(r"(?:(\d+):)?(\d{1,2}):(\d{1,2})(?:\.(\d+))?", s)
    if clock:
        h, m, sec, frac = clock.groups()
        return (int(h or 0) * 3600) + (int(m) * 60) + int(sec) + (float("0." + frac) if frac else 0)
    units = {"d": 86400, "h": 3600, "m": 60, "s": 1, "ms": 0.001}
    found = re.findall(r"(\d+(?:\.\d+)?)\s*(ms|d|h|m|s)\b", s)
    return sum(float(n) * units[u] for n, u in found) if found else None


def _memory_mib(value):
    if value is None:
        return None
    m = re.search(r"(\d+(?:\.\d+)?)\s*(b|kb|kib|mb|mib|gb|gib|tb|tib)?\b", str(value).strip(), re.I)
    if not m:
        return None
    n, unit = float(m.group(1)), (m.group(2) or "b").lower()
    factor = {"b": 1, "kb": 1000, "kib": 1024, "mb": 1000**2, "mib": 1024**2,
              "gb": 1000**3, "gib": 1024**3, "tb": 1000**4, "tib": 1024**4}[unit]
    return n * factor / (1024**2)


def p_workflow(S):
    """Kept for the internal operations pack to call; it is not part of the public lineage page (one implementation of task statistics only)."""
    pid, title = "workflow_perf", "Workflow compute and task health"
    cap = "Which analysis stages were planned, and which Nextflow processes used the most compute or had failed tasks? Uses the recorded stage plan and task trace."
    plan = S.R.tsv("stage_plan.tsv")
    trace = S.R.tsv("pipeline_info/trace.txt")
    if not trace and not plan:
        return not_assessed(pid, title, "needs stage_plan.tsv or pipeline_info/trace.txt from the workflow run", "workflow metadata", cap)
    grouped = defaultdict(list)
    all_rows = []
    for r in trace:
        name = str(r.get("name", "") or "").strip()
        if not name:
            continue
        # Nextflow process names may append an input/sample label in parentheses; do not publish it.
        process = re.sub(r"\s+\([^()]*\)\s*$", "", name).strip() or "Other process"
        status = str(r.get("status", "unknown") or "unknown").strip().upper()
        duration = _duration_seconds(r.get("duration"))
        cpu = num(str(r.get("%cpu", "")).replace("%", ""))
        mem = _memory_mib(r.get("peak_rss"))
        attempt = num(r.get("attempt"))
        item = {"status": status, "duration": duration, "cpu": cpu, "memory": mem,
                "attempt": attempt}
        grouped[process].append(item)
        all_rows.append(item)
    def quant(values, q):
        return round(float(np.percentile(values, q)), 1) if values else None

    summary = Counter(r["status"] for r in all_rows)
    retry_recorded = any(x["attempt"] is not None for items in grouped.values() for x in items)
    processes = []
    for process, items in grouped.items():
        durations = [x["duration"] for x in items if x["duration"] is not None]
        cpus = [x["cpu"] for x in items if x["cpu"] is not None]
        mems = [x["memory"] for x in items if x["memory"] is not None]
        retries = sum(1 for x in items if x["attempt"] is not None and x["attempt"] > 1)
        failures = sum(1 for x in items if x["status"] in ("FAILED", "ERROR"))
        completed = sum(1 for x in items if x["status"] in ("COMPLETED", "CACHED"))
        processes.append({"process": process, "tasks": len(items), "completed": completed, "failed": failures,
                          "retries": retries if retry_recorded else None, "median_sec": quant(durations, 50), "p90_sec": quant(durations, 90),
                          "task_hours": round(sum(durations) / 3600, 3), "median_cpu_pct": quant(cpus, 50),
                          "max_rss_mib": round(max(mems), 1) if mems else None})
    processes.sort(key=lambda x: (-(x["p90_sec"] or 0), x["process"].lower()))
    rows = [[x["process"], x["tasks"], x["completed"], x["failed"], x["retries"], x["median_sec"], x["p90_sec"],
             x["task_hours"], x["median_cpu_pct"], x["max_rss_mib"]] for x in processes]
    total_dur = sum(x["duration"] for x in all_rows if x["duration"] is not None)
    stage_counts = Counter(str(r.get("state", "unknown") or "unknown").strip().lower() for r in plan)
    stage_rows = [[r.get("stage", ""), str(r.get("state", "unknown") or "unknown").strip().lower(), r.get("reason", "")]
                  for r in plan]
    task_summary = {"tasks": len(all_rows), "completed": summary.get("COMPLETED", 0), "cached": summary.get("CACHED", 0),
                    "failed": summary.get("FAILED", 0) + summary.get("ERROR", 0),
                    "other": sum(n for status, n in summary.items() if status not in ("COMPLETED", "CACHED", "FAILED", "ERROR")),
                    "task_hours": round(total_dur / 3600, 3), "retries": sum(x["retries"] or 0 for x in processes) if retry_recorded else None,
                    "retry_recorded": retry_recorded} if all_rows else {"tasks": None, "completed": None, "cached": None, "failed": None,
                    "other": None, "task_hours": None, "retries": None, "retry_recorded": False}
    return ok(pid, title, cap, type="pipeperf", processes=processes,
              summary=task_summary, stage_counts=dict(stage_counts), stage_total=len(plan),
              stage_table=table_of(["Workflow stage", "Plan status", "Reason"], stage_rows),
              table=table_of(["Process", "Tasks", "Completed or cached", "Failed", "Retries", "Median task seconds", "P90 task seconds", "Summed task hours", "Median CPU %", "Max peak RSS MiB"], rows),
              note="Task durations are summed across parallel tasks; summed task-hours are not the run's wall-clock duration. Process names are shown without sample/task labels. CPU, peak RSS and retry attempts appear only when Nextflow recorded them. Stage plan statuses are planned workflow configuration, not proof that every process completed.")


def p_tiers(S):
    pid, title = "quality_tiers", "Quality tier distribution"
    prof = S.R.profile
    pf, pa = float(getattr(prof, "pass_frac", 0.9) or 0.9), float(getattr(prof, "partial_frac", 0.7) or 0.7)
    cap = f"Genomes grouped by completeness per segment: tier 1 at least {pf:.0%}, tier 2 at least {pa:.0%}, tier 3 some sequence, tier 4 none. Operational cut-offs from the pathogen profile, not validated limits."
    segs = S.R.segments
    if not any(S.seg_comp(r, s) is not None for r in S.rows for s in segs):
        return not_assessed(pid, title, "needs the genome QC step", "step: genome QC", cap)
    labels = ["Tier 1", "Tier 2", "Tier 3", "Tier 4"]
    out = {s: Counter() for s in segs}
    for r in S.rows:
        for s in segs:
            v = S.seg_comp(r, s)
            v = 0.0 if v is None else v
            out[s]["Tier 1" if v >= pf else "Tier 2" if v >= pa else "Tier 3" if v > 0 else "Tier 4"] += 1
    return ok(pid, title, cap, type="tiers", labels=labels, segments=segs, counts={s: [out[s][t] for t in labels] for s in segs},
              table=table_of(["Segment"] + labels, [[s] + [out[s][t] for t in labels] for s in segs]), note="Tier 1 supports confident placement on a tree; tier 4 does not.")


def p_cross_tool(S):
    pid, title = "cross_tool", "Cross-tool lineage concordance"
    cap = "Agreement between Nextclade's clade and the k-mer screen's call, genome by genome."
    both = [(r.get("nextclade_clade", ""), S.cat(r)) for r in S.rows if not C.blank(r.get("nextclade_clade"))]
    if not both:
        return not_assessed(pid, title, "needs Nextclade calls: a Nextclade dataset for the pathogen (settings nextclade_s / nextclade_l, or nextclade_auto)", "setting: nextclade_auto", cap)
    if len(both) < max(10, S.k):
        return insufficient(pid, title, len(both), max(10, S.k), "needs genomes with both a Nextclade and a screen call", cap)
    cnt = Counter(both)
    a_cats = [c for c, _ in Counter(a for a, _ in both).most_common(10)]
    b_cats = [c for c, _ in Counter(b for _, b in both).most_common(10)]
    agree = sum(n for (a, b), n in cnt.items() if str(a).strip().upper() == str(b).strip().upper())
    cells = [[mask(cnt[(a, b)], S.k) if cnt[(a, b)] else 0 for b in b_cats] for a in a_cats]
    return ok(pid, title, cap, type="matrix", rows=a_cats, cols=b_cats, cells=cells, row_title="Nextclade clade", col_title="k-mer screen call", diag=[[str(a).strip().upper() == str(b).strip().upper() for b in b_cats] for a in a_cats],
              concordant=f"{100 * agree / len(both):.1f}% of {len(both)} genomes (exact label match)", table=table_of(["Nextclade \\ screen"] + b_cats, [[a] + cells[i] for i, a in enumerate(a_cats)]),
              note="Labels from two tools use different naming, so a mismatch can be a naming difference. Discordant calls need review by a person.")


def p_qc_fail(S):
    pid, title = "qc_fail", "Why genomes did not reach the completeness cut-off"
    cap = "Each genome that fell short is counted once under its first limiting reason: no usable reads, reads that did not map, low depth, or sequence recovered but incomplete."
    prof = S.R.profile
    pf = float(getattr(prof, "pass_frac", 0.9) or 0.9)
    segs = S.R.segments
    fails = []
    for r in S.rows:
        known = [c for c in (S.seg_comp(r, s) for s in segs) if c is not None]
        if not known or min(known) < pf:
            fails.append(r)
    if not any(S.seg_comp(r, s) is not None for r in S.rows for s in segs):
        return not_assessed(pid, title, "needs the genome QC step", "step: genome QC", cap)
    if not fails:
        return ok(pid, title, cap, type="barspct", rows=[], empty_text="Every genome reached the cut-off.", table=table_of(["Reason", "Genomes"], []))
    cnt: Counter = Counter()
    for r in fails:
        tr, mr = num(r.get("total_reads")), num(r.get("mapped_reads"))
        depth = num(r.get("mean_depth_total_region"))
        if tr is not None and tr < 1000:
            cnt["Fewer than 1,000 reads"] += 1
        elif tr and mr is not None and mr / tr < 0.01:
            cnt["Almost no reads mapped (under 1%)"] += 1
        elif depth is not None and depth < S.min_depth:
            cnt[f"Mean depth below {S.min_depth}x"] += 1
        elif tr and mr is not None and mr / tr < 0.2:
            cnt["Few reads mapped (under 20%)"] += 1
        else:
            cnt["Reads mapped but sequence is incomplete"] += 1
    rows = [{"label": k_, "value": v, "n": v} for k_, v in cnt.most_common()]
    return ok(pid, title, cap, type="barsn", rows=rows, table=table_of(["Reason", "Genomes"], [[r["label"], r["value"]] for r in rows]),
              note=f"{len(fails)} of {len(S.rows)} genomes fell short on at least one segment. Reasons are read from read counts and depth in the sample table; the limits (1,000 reads, 1%, 20%, {S.min_depth}x) are operational defaults.")


# ================================================================= optional-module cards
# columns of module tables that carry sample identity: shown as anonymous labels; lab IDs are never shown
_ID_COLS = {"sample", "sample_id", "id", "from", "to", "infector", "infectee", "source", "target", "case", "isolate", "contact", "pair_a", "pair_b", "sample_a", "sample_b", "a", "b"}
_DROP_COLS = {"lab_id", "lab", "epid_number", "case_id", "name", "patient", "phone"}


def _module(S, pid, title, folder, setting, tables, texts, cap, step):
    d = S.R.path(folder)
    if not d.is_dir() or not any(d.iterdir()):
        return not_assessed(pid, title, f"the optional step '{step}' was not run for this run", f"setting: {setting}", cap)
    files = []
    for pat in tables:
        for p in sorted(d.glob(pat))[:3]:
            rows = S.R.tsv(f"{folder}/{p.name}")
            if rows:
                cols = [c for c in rows[0] if c.lower() not in _DROP_COLS][:9]
                lab = S.R.labels
                # a module table may name samples (links, decisions, scans): show the anonymous label, never the ID (unless show_ids was chosen)
                cell = lambda c, v: (lab(v) if str(v) in lab.map else ("S???" if str(v).strip() else "")) if c.lower() in _ID_COLS else v
                files.append({"name": p.name, "columns": cols, "rows": [[cell(c, r.get(c, "")) for c in cols] for r in rows[:15]], "n_rows": len(rows)})
    cav = []
    for pat in texts:
        for p in sorted(d.glob(pat))[:3]:
            t = p.read_text(encoding="utf-8", errors="replace").strip()
            if t:
                cav.append({"name": p.name, "text": t[:2500]})
    if not files and not cav:
        return not_assessed(pid, title, f"the step '{step}' wrote no result tables (see {folder}/)", f"setting: {setting}", cap)
    return ok(pid, title, cap, type="module", files=files, caveats=cav, table=table_of(["File", "Rows"], [[f["name"], f["n_rows"]] for f in files]))


def p_mod_beast(S):
    return _module(S, "mod_beast", "BEAST skygrid (alternative to TreeTime)", "23_beast", "run_beast", ["*summary*.tsv", "*status*.tsv", "*skygrid*.tsv"], ["*caveat*.txt", "*CAVEAT*.txt", "*README*"],
                   "Dated tree and population-size history. Read the status first: the step refuses without enough dated samples and flags chains that have not converged.", "BEAST skygrid")


def p_mod_trans(S):
    return _module(S, "mod_transmission", "Transmission trees (hypothesis only)", "24_transmission", "run_transmission", ["*summary*.tsv", "*links*.tsv", "*status*.tsv"], ["*CAVEAT*.txt", "*caveat*.txt"],
                   "Who could have infected whom. Lassa is mostly rodent-to-human spillover; these methods assume person-to-person chains.", "Transmission trees")


def p_mod_denovo(S):
    return _module(S, "mod_denovo", "De novo assembly of divergent samples", "25_denovo", "run_denovo", ["*summary*.tsv", "*decision*.tsv"], ["*caveat*.txt", "*README*"],
                   "Genomes assembled without a reference for samples the reference route handled badly. Reported separately; never added to the trees above.", "De novo assembly")


def p_mod_epitope(S):
    return _module(S, "mod_epitopes", "Epitope and glycosylation prediction", "26_epitopes", "run_epitope", ["*summary*.tsv", "glyco*.tsv"], ["*caveat*.txt", "*CAVEAT*.txt"],
                   "Predicted binding and sequon changes around substitutions in the gene of interest. Predicted binding is not immunogenicity or escape.", "Epitope prediction")


def p_mod_epimodels(S):
    p = _module(S, "mod_epimodels", "Case-count models (Rt, nowcast, signals, SEIR)", "29_epi_models", "run_epi_models", ["rt*.tsv", "anomal*.tsv", "nowcast*.tsv", "seir*.tsv"], ["caveats*.txt", "*caveat*.txt"],
                "Transmission, reporting delay and unusual weeks. From the sample table these describe sequenced samples only, not incidence.", "Case-count models")
    if p.get("status") == "ok":                  # the Rt status comes from the validation record, never from a fixed phrase
        from .. import modelcheck
        p["caption"] = (p.get("caption") or "") + " " + modelcheck.label("rt_cori")
        p["validation"] = {"rt_cori": modelcheck.label("rt_cori")}
    return p


# ================================================================= assembly
def _kpis(S, shared):
    segs = S.R.segments
    n = len(S.rows)
    pf = float(getattr(S.R.profile, "pass_frac", 0.9) or 0.9)
    ks = []
    for s in segs:
        v = [x for x in (S.seg_comp(r, s) for r in S.rows) if x is not None]
        ks.append(kpi(f"{s} complete", f"{sum(1 for x in v if x >= pf)} of {n}", f"at least {pf:.0%} called" if v else "no data"))
    cats = Counter(S.cat(r) for r in S.rows if S.cat(r) != "Unassigned")
    mons = [m for m in (C.month_of(r.get("collection_date", "")) for r in S.rows) if m]
    clus = Counter(r.get("cluster", "") for r in S.rows if not C.blank(r.get("cluster")))
    states = {S.state(r) for r in S.rows} - {"Unknown"}
    return {"n": n, "per_seg": ks, "cats": len(cats), "states": len(states), "span": (f"{min(mons)} to {max(mons)}" if mons else ""), "clusters": sum(1 for v in clus.values() if v >= 2)}


def build(R, **opts) -> dict:
    S = _S(R)
    shared: dict = {}
    funcs = [
        ("lineage_by_place", p_lineage_by_place), ("tile_map", p_tile_map), ("explore", p_explore), ("lineage_drill", p_lineage_drill), ("temporal", p_temporal), ("diversity", p_diversity),
        ("tree", lambda s: p_tree(s, shared)), ("novelty", p_novelty), ("candidates", p_candidates), ("rarefaction", p_rarefaction), ("pairdist", p_pairdist),
        ("tanglegram", lambda s: p_tangle(s, shared)), ("gpc_sites", p_gpc_sites), ("recurrent_sites", p_recurrent), ("tree_support", p_tree_support), ("placement", p_placement), ("gpc_structure", p_structure), ("epitope_sites", p_epitope_sites), ("dnds", p_dnds), ("selection_tests", p_selection_tests), ("epitope_burden", p_epitope_burden),
        ("segment_concordance", p_concord_matrix), ("reassortment_strength", p_reassortment), ("mod_epitopes", p_mod_epitope), ("gpc_baseline", p_baseline),
        ("completeness", p_completeness), ("ct_scatter", p_ct), ("temporal_signal", p_clock), ("method_perf", p_method), ("depth_profile", p_depth), ("mod_denovo", p_mod_denovo),
        ("growth", p_growth), ("lineage_advantage", p_advantage), ("forecast_skill", p_forecast_skill), ("forecast_scores", p_forecast_scores), ("pipeline_comparison", p_pipeline_comparison), ("nextclade_rules", p_nextclade_rules), ("cases_vs_seq", p_cases), ("cases_by_place", p_cases_place), ("seasonal_pattern", p_seasonal), ("case_clusters", p_case_clusters), ("place_structure", p_place_structure), ("migration", p_migration), ("mantel", p_mantel), ("mod_beast", p_mod_beast), ("mod_transmission", p_mod_trans), ("mod_epimodels", p_mod_epimodels),
        ("metadata_completeness", p_metadata), ("quality_tiers", p_tiers), ("cross_tool", p_cross_tool), ("qc_fail", p_qc_fail),
    ]
    panels = {}
    for pid, fn in funcs:                         # the tree runs before the tanglegram (it fills `shared`)
        panels[pid] = _safe(fn, pid, pid.replace("_", " ").capitalize())(S)
    k = _kpis(S, shared)
    tabs = [
        {"id": "lineage", "title": "1 · Lineage & diversity",
         "question": "Which reference groups or curated lineages are represented in the sequenced set, and how well does the sample describe place and diversity?",
         "informs": "Shows where sampling is thin and which broad groups need stronger surveillance coverage.",
         "limit": "These are sequenced genomes, not a random sample of all cases; nearest-reference groups are not curated lineage calls.",
         "kpis": [C.kpi(S.cat_name.split(" (")[0] + "s" if S.curated else "Reference groups", k["cats"], "categories called"),
                                                                     C.kpi("States", k["states"], "with samples"), C.kpi("Sampling window", k["span"] or "not dated", "collection months")],
         "panels": ["lineage_by_place", "tile_map", "explore", "lineage_drill", "temporal", "diversity", "tree", "novelty", "candidates", "rarefaction", "pairdist"]},
        {"id": "molecular", "title": "2 · Molecular evolution",
         "question": "What can the available sequence comparisons say about relatedness and segment concordance, and where is the evidence too weak?",
         "informs": "Helps decide whether to strengthen sequencing, reference coverage or follow-up analysis before drawing conclusions.",
         "limit": "Tree and distance patterns describe the submitted genomes; they do not establish direct transmission or the cause of a pattern.",
         "kpis": [C.kpi("Clusters of 2 or more", k["clusters"], "SNP-distance clusters")],
         "panels": ["tanglegram", "tree_support", "placement", "recurrent_sites", "gpc_sites", "gpc_structure", "gpc_baseline", "epitope_sites", "dnds", "epitope_burden", "selection_tests", "segment_concordance", "reassortment_strength", "mod_epitopes"]},
        {"id": "quality", "title": "3 · Quality & operations",
         "question": "Which samples and sequencing stages are producing complete, analysable genomes for each segment?",
         "informs": "Prioritizes sample-level QC review and helps locate where laboratory workflow improvements may have the greatest yield.",
         "limit": "Operational thresholds are not clinical cut-offs, and incomplete sequence alone does not identify the reason.",
         "kpis": k["per_seg"], "panels": ["completeness", "ct_scatter", "temporal_signal", "method_perf", "depth_profile", "mod_denovo"]},
        {"id": "spatiotemporal", "title": "4 · Place & time",
         "question": "How does the set of sequenced genomes vary across collection periods and locations?",
         "informs": "Highlights gaps in surveillance coverage and differences in the sampled set that may warrant additional sequencing.",
         "limit": "Counts describe sampling effort; they are not incidence estimates or routes of spread.",
         "kpis": [C.kpi("Sampling window", k["span"] or "not dated")],
         "panels": ["growth", "lineage_advantage", "forecast_skill", "forecast_scores", "cases_vs_seq", "cases_by_place", "seasonal_pattern", "case_clusters", "place_structure", "migration", "mantel", "mod_beast", "mod_transmission", "mod_epimodels"]},
        {"id": "metadata", "title": "5 · Metadata & QC",
         "question": "Which missing fields, QC failures or tool disagreements limit interpretation of this run?",
         "informs": "Makes data gaps and failed checks visible before results are compared or shared.",
         "limit": "A missing value means unavailable, not negative; pooled and withheld values must remain unknown.",
         "kpis": [], "panels": ["metadata_completeness", "quality_tiers", "cross_tool", "nextclade_rules", "pipeline_comparison", "qc_fail"]},
    ]
    pack = C.pack_payload("lineage", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["cats"] = S.cats
    pack["strip"] = [C.kpi("Samples sequenced", k["n"])] + [C.kpi(x["l"], x["v"]) for x in k["per_seg"]] + [C.kpi("Categories called", k["cats"]), C.kpi("States", k["states"]), C.kpi("Sampling window", k["span"] or "not dated")]
    pack["cat_name"] = S.cat_name
    pack["curated"] = S.curated
    pack["shared"] = shared
    pack["kpis"] = {"n": k["n"], "states": k["states"], "cats": k["cats"], "span": k["span"]}
    return pack
