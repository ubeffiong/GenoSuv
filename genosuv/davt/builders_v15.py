"""Schema 1.5.0 builders: laboratory performance, lineage dating, introductions, the genome-level tree and One Health samples.

Same rules as builders.py: a table is built only when its inputs exist (the reason is recorded in `c.skipped`), small cells are pooled or withheld
(never sent as zero), dates stay at month level, and nothing here carries a name, an EPID number or a lab number. The tree uses opaque tip ids; the
mapping from a tip id to a case is the `TreeTipId` column of the RESTRICTED GenomicCaseResults, never a public column.
"""
from __future__ import annotations

import re
import statistics
from collections import Counter, defaultdict

from ..dashboard import common as D
from .. import phylo, phylogeo, importation, transmission, treetime
from . import builders as B

_row, _withheld_row = B._row, B._withheld_row
USABLE = B.STATUS_PASS + B.STATUS_PARTIAL
HUMAN = {"", "human", "homo sapiens", "patient", "person", "man", "woman", "child", "unknown", "na", "n/a"}


def is_human(r) -> bool:
    return str(r.get("host_species", "") or "").strip().lower() in HUMAN


def host_group(v) -> str:
    """Genus or group, generalised from the species written on the sheet ('Mastomys natalensis' -> 'Mastomys')."""
    t = re.split(r"[\s_/,;(]+", str(v or "").strip())
    g = t[0].capitalize() if t and t[0] else "Other host"
    return g if len(g) > 2 else "Other host"


def _hidden(x, n, k) -> bool:
    """A count whose own value or whose complement (n - x) is between 1 and k-1 must not be shown."""
    return (0 < x < k) or (0 < n - x < k)


def _months_between(a, b):
    try:
        return (int(b[:4]) - int(a[:4])) * 12 + int(b[5:7]) - int(a[5:7])
    except (TypeError, ValueError):
        return None


def _month_of_year(x):
    """Decimal calendar year (2021.37) -> 'YYYY-MM'."""
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    y = int(x)
    return f"{y:04d}-{min(12, int((x - y) * 12) + 1):02d}"


def _opaque(value) -> str | None:
    import hashlib
    v = str(value or "").strip()
    return "H" + hashlib.sha256(v.lower().encode("utf-8")).hexdigest()[:10] if v else None


# ---------------------------------------------------------------- 1. laboratory performance
def lab_performance(c):
    seq = [r for r in c.sequenced() if c.month(r)]
    if not any(str(r.get("sequencing_lab", "")).strip() for r in seq):
        return c.skip("GenomicLabPerformance", "the sample table has no sequencing laboratory column (ask the laboratory to add 'Sequencing lab' to the sheet)")
    data: dict = defaultdict(lambda: defaultdict(list))
    for r in seq:
        data[c.month(r)][str(r.get("sequencing_lab", "")).strip() or "Not stated"].append(r)
    rows = []
    for period in sorted(data):
        comp, _ = D.compose({lab: {"n": len(rs)} for lab, rs in data[period].items()}, c.k, other_group="Other laboratories")
        kept = {g["group"] for g in comp if not g["pooled"]}
        shown = 0
        for g in comp:
            shown += g["total"]
            members = [g["group"]] if not g["pooled"] else [lab for lab in data[period] if lab not in kept]
            rs = [r for lab in members for r in data[period][lab]]
            n = len(rs)
            usable = sum(1 for r in rs if str(r.get("genome_status", "")).upper() in USABLE)
            hide = _hidden(usable, n, c.k)
            turn = [t for t in (_months_between(c.month(r), D.month_of(r.get("sequencing_date", ""))) for r in rs) if t is not None and 0 <= t <= 24]
            ct = [x for x in (D.num(r.get("ct_gpc")) for r in rs) if x is not None]
            rows.append(_row(Period=period, Lab=g["group"], NResults=n, NUsable=None if hide else usable, NFail=None if hide else n - usable,
                             MedianTurnaroundMonths=int(round(statistics.median(turn))) if len(turn) >= c.k else None,
                             MedianCtGpc=round(statistics.median(ct), 1) if len(ct) >= c.k else None,
                             Suppressed=hide, Pooled=bool(g["pooled"]),
                             Caveat="Usable and failed counts withheld: one of them was between 1 and k-1." if hide else None))
            if g["pooled"]:
                c.pooled("GenomicLabPerformance")
            if hide:
                c.withheld("GenomicLabPerformance")
        if sum(len(v) for v in data[period].values()) - shown > 0:
            rows.append(_withheld_row(Period=period, Lab="Withheld", NResults=None, NUsable=None, NFail=None, MedianTurnaroundMonths=None, MedianCtGpc=None, Pooled=False,
                                      Caveat="A small remainder for this month was withheld."))
            c.withheld("GenomicLabPerformance")
    return rows


# ---------------------------------------------------------------- tree helpers
def _read_tree(c, seg):
    """(root, nodes, source) for the segment's maximum-likelihood tree, or None."""
    p = c.R.path(f"07_phylo/{seg}.treefile")
    if not p.is_file() or not p.stat().st_size:
        return None
    try:
        root, nodes = phylo.parse_newick(p.read_text(encoding="utf-8", errors="replace"))
    except ValueError:
        return None
    return root, nodes


def _tip_ids(c) -> dict:
    """sample id -> opaque tip id (T + the run's anonymous label number). Never the sample id, even when the run shows ids elsewhere."""
    labs = c.R.labels
    return {s: "T" + m[1:] for s, m in labs.map.items()}


def _tree_tables(c):
    """(node rows, info rows, {sample: tip id} of tips listed) for every segment with a readable tree. Cached on the context."""
    if getattr(c, "_v15_tree", None) is not None:
        return c._v15_tree
    by_sample = {str(r["sample_id"]): r for r in c.sequenced()}
    ids = _tip_ids(c)
    nodes_out, info, listed = [], [], {}
    p = c.R.params
    method = ("MAFFT " + str(p.get("mafft_mode") or "(default mode)") + "; IQ-TREE " + str(p.get("iqtree_model") or "(model not recorded)")
              + ", ultrafast bootstrap " + str(p.get("iqtree_bootstrap") or "(not recorded)") + "; references are not shown")
    for seg in c.R.segments:
        got = _read_tree(c, seg)
        if not got:
            continue
        root, nodes = got
        tip_sample = {n.idx: phylogeo.tip_label(n.name) for n in nodes if not n.children}

        def keep(n):
            """A pruned copy: sample tips only (references dropped); single-child chains merged, branch lengths added."""
            if not n.children:
                s = tip_sample[n.idx]
                return {"tip": s, "len": n.length or 0.0, "kids": []} if s in by_sample else None
            kids = [k for k in (keep(ch) for ch in n.children) if k]
            if not kids:
                return None
            if len(kids) == 1:
                kids[0]["len"] += n.length or 0.0
                return kids[0]
            return {"tip": None, "len": n.length or 0.0, "kids": kids}
        tree = keep(root)
        if not tree:
            continue
        tips = []

        def collect(t):
            if t["tip"]:
                tips.append(t["tip"])
            for k in t["kids"]:
                collect(k)
        collect(tree)
        if len(tips) < c.k:
            c.skip("GenomicTreeNodes", f"segment {seg}: only {len(tips)} sample genomes on the tree (fewer than k)")
            continue
        place = {s: c.place(by_sample[s]) for s in tips}
        n_place = Counter(place.values())
        n_pm = Counter((place[s], c.month(by_sample[s])) for s in tips)
        small = {pl for pl, n in n_place.items() if n < c.k}

        counter = [0]
        rows_seg = []

        def emit(t, parent):
            counter[0] += 1
            nid = f"N{counter[0]:05d}" if not t["tip"] else ids.get(t["tip"], f"N{counter[0]:05d}")
            kids_all = t["kids"]
            kept = [k for k in kids_all if not (k["tip"] and place[k["tip"]] in small)]
            coll = sum(1 for k in kids_all if k["tip"] and place[k["tip"]] in small)
            row = {"Segment": seg, "LabelIsLineage": bool(c.curated), "NodeId": nid, "ParentId": parent, "BranchLength": round(t["len"], 8) if parent else None, "IsTip": bool(t["tip"]),
                   "Label": None, "Place": None, "Month": None, "TipsBelow": 1, "NCollapsedTips": coll if (coll == 0 or coll >= c.k) else None}
            rows_seg.append(row)
            if t["tip"]:
                r = by_sample[t["tip"]]
                lab = r.get(c.label_field)
                row["Label"] = None if D.blank(lab) else str(lab)
                row["Place"] = place[t["tip"]]
                m = c.month(r)
                if m and n_pm[(place[t["tip"]], m)] >= c.k:
                    row["Month"] = m
                else:
                    row["Suppressed"] = True
                    row["Caveat"] = "Month withheld: fewer than k genomes from this place and month."
                    shown_months_list.append(1)
                listed[t["tip"]] = nid
                return 1
            below = 0
            for k in kept:
                below += emit(k, nid)
            row["TipsBelow"] = below
            return below
        shown_months_list: list = []
        emit(tree, None)
        for r in rows_seg:
            r.setdefault("Suppressed", False)
            r.setdefault("Pooled", False)
            r.setdefault("Caveat", None)
        n_coll = sum(1 for s in tips if place[s] in small)
        nodes_out.extend(rows_seg)
        info.append({"Segment": seg, "Method": method, "BranchUnit": "substitutions per site", "NTips": len(tips), "NTipsShown": len(tips) - n_coll,
                     "NCollapsedTips": n_coll if (n_coll == 0 or n_coll >= c.k) else None, "MonthsWithheld": len(shown_months_list), "Caveat": "Describes the sampled genomes only. Closeness on a tree is not a transmission link."})
        if n_coll:
            c.withheld("GenomicTreeNodes", n_coll)
        if shown_months_list:
            c.withheld("GenomicTreeNodes", len(shown_months_list))
    c._v15_tree = (nodes_out, info, listed)
    return c._v15_tree


def tree_nodes(c):
    rows = _tree_tables(c)[0]
    return rows or c.skip("GenomicTreeNodes", "no tree (07_phylo/<segment>.treefile) with at least k sample genomes")


def tree_info(c):
    rows = _tree_tables(c)[1]
    return rows or c.skip("GenomicTreeInfo", "no tree to describe")


def tree_tip_ids(c) -> dict:
    """{sample id: tip id} of the tips listed in the public tree: the TreeTipId of the restricted case table."""
    try:
        return _tree_tables(c)[2]
    except Exception:
        return {}


# ---------------------------------------------------------------- 2. lineage dating and introductions
def _timetree(c, seg):
    d = c.R.path(f"20_treetime/treetime_{seg}")
    for name in ("timetree.nexus", "timetree.nwk", "timetree.tre"):
        p = d / name
        if p.is_file() and p.stat().st_size:
            try:
                root, nodes = phylo.parse_newick(transmission.nexus_to_newick(p.read_text(encoding="utf-8", errors="replace")))
            except ValueError:
                return None
            dates = {}
            dp = d / "dates.tsv"
            if dp.is_file():
                for r in treetime.parse_dates(dp):
                    if r.get("numeric_date") is not None:
                        dates[r["node"]] = r
            return root, nodes, dates
    return None


def _lca(nodes_of_label):
    """The deepest node that has all of these tree nodes below it."""
    def path(n):
        out = []
        while n is not None:
            out.append(n)
            n = n.parent
        return out[::-1]
    paths = [path(n) for n in nodes_of_label]
    anc = None
    for i in range(min(len(p) for p in paths)):
        if all(p[i] is paths[0][i] for p in paths):
            anc = paths[0][i]
        else:
            break
    return anc


def lineage_tmrca(c):
    rows = []
    by_sample = {str(r["sample_id"]): r for r in c.sequenced()}
    summ = c.R.tsv("20_treetime/treetime_summary.tsv")
    for seg in c.R.segments:
        got = _timetree(c, seg)
        if not got:
            continue
        root, nodes, dates = got
        srow = next((r for r in summ if (r.get("segment") or seg) == seg and r.get("analysis") == "TreeTime"), {})
        rate = D.num(srow.get("rate_subs_per_site_per_year"))
        root_year = D.num(srow.get("time_tree_root_year"))
        sig = c.R.read_json(f"22_phylo_signal/clock_{seg}/clock_signal.json")
        signal = (sig.get("verdict") == "TEMPORAL_SIGNAL") if sig else None
        depth = {}
        for n in nodes:
            depth[n.idx] = (depth[n.parent.idx] + (n.length or 0.0)) if n.parent is not None else 0.0
        has_ci = any(r.get("ci_low") is not None for r in dates.values())
        method = ("TreeTime time-scaled tree from the " + seg + " maximum-likelihood tree; clock rate "
                  + ("estimated by TreeTime from the tip dates (not fixed)" if rate is not None else "not recorded")
                  + ("; 95% interval from TreeTime confidence estimates" if has_ci else "; point estimate only (TreeTime was not run with confidence intervals)"))
        labs: dict = defaultdict(list)
        for n in nodes:
            if not n.children:
                s = phylogeo.tip_label(n.name)
                r = by_sample.get(s)
                if r is not None and not D.blank(r.get(c.label_field)):
                    labs[str(r.get(c.label_field))].append(n)
        for lab, tips in sorted(labs.items()):
            if len(tips) < c.k:
                c.withheld("GenomicLineageTmrca")
                continue
            anc = _lca(tips)
            if anc is None:
                continue
            dr = dates.get(anc.name)
            est = lo = hi = None
            if dr:
                est, lo, hi = dr["numeric_date"], dr.get("ci_low"), dr.get("ci_high")
            elif root_year is not None:
                est = root_year + depth.get(anc.idx, 0.0)
            if est is None:
                continue
            rows.append(_row(Segment=seg, LabelIsLineage=bool(c.curated), Label=lab, NGenomes=len(tips), TmrcaMonth=_month_of_year(est),
                             TmrcaLo95Month=_month_of_year(lo) if lo is not None else None, TmrcaHi95Month=_month_of_year(hi) if hi is not None else None,
                             ClockRate=rate, Method=method, TemporalSignal=signal,
                             Caveat=("No temporal signal: do not interpret these dates. " if signal is False else "") + "The ancestor of the sampled genomes, later than the lineage's true origin."))
    return rows or c.skip("GenomicLineageTmrca", "no dated tree (20_treetime; switch on --run_treetime) with a lineage of at least k genomes")


def introductions_by_lineage(c):
    by_sample = {str(r["sample_id"]): r for r in c.sequenced()}
    traits = {s: c.place(r) for s, r in by_sample.items()}
    rows = []
    for seg in c.R.segments:
        newick, src = None, None
        got = c.R.path(f"20_treetime/treetime_{seg}")
        for name in ("timetree.nexus", "timetree.nwk", "timetree.tre"):
            p = got / name
            if p.is_file() and p.stat().st_size:
                newick, src = transmission.nexus_to_newick(p.read_text(encoding="utf-8", errors="replace")), "the dated tree (rooted by TreeTime)"
                break
        if newick is None:
            p = c.R.path(f"07_phylo/{seg}.treefile")
            if p.is_file() and p.stat().st_size:
                newick, src = p.read_text(encoding="utf-8", errors="replace"), "the maximum-likelihood tree (rooting not checked)"
        if newick is None:
            continue
        try:
            root, nodes = phylo.parse_newick(newick)
        except ValueError:
            continue
        names = [n.name for n in nodes if not n.children]
        tip_state, states, _pooled = phylogeo.assign_states(names, traits, c.k)
        counts = Counter(v for v in tip_state.values() if v)
        agg: dict = defaultdict(lambda: [0, 0])
        for focal in states:
            if focal == phylogeo.POOLED or counts.get(focal, 0) < c.k:
                continue
            res = importation.analyse(newick, traits, focal, min_tips=c.k, min_posterior=0.8)
            if res.get("status") != "ok":
                continue
            for it in res["introductions"]:
                labs = Counter(str(by_sample[phylogeo.tip_label(s)].get(c.label_field)) for s in it["tips"].split(";")
                               if phylogeo.tip_label(s) in by_sample and not D.blank(by_sample[phylogeo.tip_label(s)].get(c.label_field)))
                if not labs:
                    continue
                lab = labs.most_common(1)[0][0]
                frm = "Other places" if it["from_place"] == phylogeo.POOLED else it["from_place"]
                a = agg[(lab, frm, focal)]
                a[0] += 1
                a[1] += 1 if it["kind"] == "singleton" else 0
        method = "Ancestral place reconstruction (equal-rates Mk, Fitch-style pooling of small places) on " + str(src) + "; an introduction needs posterior at least 0.8 on both ends of a branch"
        by_target: dict = defaultdict(list)
        for (lab, frm, to), (n, sg) in agg.items():
            by_target[(lab, to)].append([frm, n, sg])
        for (lab, to), items in sorted(by_target.items()):
            shown = [i for i in items if i[1] >= c.k]
            hidden = [i for i in items if i[1] < c.k]
            hid_sum = sum(i[1] for i in hidden)
            while hidden and 0 < hid_sum < c.k and shown:        # complementary suppression: the total minus the shown rows must not leave 1 to k-1
                i = min(shown, key=lambda x: x[1])
                shown.remove(i)
                hidden.append(i)
                hid_sum += i[1]
            tot, tot_sg = sum(i[1] for i in items), sum(i[2] for i in items)
            for frm, n, sg in sorted(shown):
                hide_sg = _hidden(sg, n, c.k)
                rows.append(_row(Segment=seg, LabelIsLineage=bool(c.curated), Label=lab, FromPlace=frm, ToPlace=to, NIntroductions=n, NSingletons=None if hide_sg else sg,
                                 Method=method, MinPosterior=0.8, Suppressed=hide_sg,
                                 Caveat="Depends on who was sampled; a singleton is also what a sampling gap looks like."))
            if hidden:
                c.withheld("GenomicLineageIntroductions", len(hidden))
            ok_total = not hidden or hid_sum >= c.k
            if ok_total:
                hide_sg = _hidden(tot_sg, tot, c.k)
                if len(items) > 1 or hidden:
                    rows.append(_row(Segment=seg, LabelIsLineage=bool(c.curated), Label=lab, FromPlace="All places", ToPlace=to, NIntroductions=tot,
                                     NSingletons=None if hide_sg else tot_sg, Method=method, MinPosterior=0.8, Suppressed=hide_sg or bool(hidden),
                                     Caveat="All origins together; origins with fewer than k introductions are not listed separately."))
            else:
                rows.append(_withheld_row(Segment=seg, LabelIsLineage=bool(c.curated), Label=lab, FromPlace="All places", ToPlace=to, NIntroductions=None, NSingletons=None,
                                          Method=method, MinPosterior=0.8, Caveat="Withheld: the introductions are too few to show."))
    return rows or c.skip("GenomicIntroductionsByLineage", "no tree with at least two places of k genomes (07_phylo or 20_treetime)")


# ---------------------------------------------------------------- 4. One Health samples
def _fold_hosts(totals: dict, k: int) -> dict:
    """{host group: label to publish}. A host group with fewer than k samples is not named: small groups share 'Other host groups' when together they reach k,
    otherwise they are dropped (None) and counted in the withheld remainder."""
    small = [h for h, n in totals.items() if n < k]
    pooled = sum(totals[h] for h in small)
    out = {h: h for h in totals if h not in small}
    for h in small:
        out[h] = "Other host groups" if pooled >= k else None
    return out


def _nonhuman(c):
    return [r for r in c.R.table if not is_human(r) and str(r.get("host_species", "")).strip()]


def one_health_samples(c):
    rs = [r for r in _nonhuman(c) if c.month(r)]
    if not rs:
        return c.skip("GenomicOneHealthSamples", "no non-human samples (host_species column) with a collection month")
    data: dict = defaultdict(lambda: defaultdict(list))
    per_month: dict = defaultdict(Counter)
    for r in rs:
        per_month[c.month(r)][host_group(r.get("host_species"))] += 1
    fold = {m: _fold_hosts(t, c.k) for m, t in per_month.items()}
    dropped: Counter = Counter()
    for r in rs:
        h = fold[c.month(r)][host_group(r.get("host_species"))]
        if h is None:
            dropped[c.month(r)] += 1
        else:
            data[(c.month(r), h)][c.place(r)].append(r)
    rows = []
    for (period, host), by_place in sorted(data.items()):
        comp, _ = D.compose({p: {"n": len(v)} for p, v in by_place.items()}, c.k)
        kept = {g["group"] for g in comp if not g["pooled"]}
        for g in comp:
            members = [g["group"]] if not g["pooled"] else [p for p in by_place if p not in kept]
            sub = [r for p in members for r in by_place[p]]
            n = len(sub)
            pos = sum(1 for r in sub if str(r.get("result", "")).upper() == "POSITIVE")
            sq = sum(1 for r in sub if str(r.get("genome_status", "")).upper() in USABLE)
            hp, hs = _hidden(pos, n, c.k), _hidden(sq, n, c.k)
            rows.append(_row(Period=period, Place=g["group"], HostGroup=host, NTested=n, NPositive=None if hp else pos, NSequenced=None if hs else sq,
                             Suppressed=hp or hs, Pooled=bool(g["pooled"]),
                             Caveat="Trapping effort and site choice drive these counts." + (" A positive or sequenced count was withheld." if hp or hs else "")))
            if g["pooled"]:
                c.pooled("GenomicOneHealthSamples")
            if hp or hs:
                c.withheld("GenomicOneHealthSamples")
        shown = sum(g["total"] for g in comp)
        if sum(len(v) for v in by_place.values()) - shown > 0:
            rows.append(_withheld_row(Period=period, Place="Withheld", HostGroup=host, NTested=None, NPositive=None, NSequenced=None, Pooled=False,
                                      Caveat="A small remainder for this month and host group was withheld."))
            c.withheld("GenomicOneHealthSamples")
    for period, n in sorted(dropped.items()):
        rows.append(_withheld_row(Period=period, Place="Withheld", HostGroup="Withheld", NTested=None, NPositive=None, NSequenced=None, Pooled=False,
                                  Caveat="Host groups with too few samples this month were withheld."))
        c.withheld("GenomicOneHealthSamples")
    return rows


def one_health_lineage(c):
    rs = [r for r in _nonhuman(c) if str(r.get("genome_status", "")).upper() in USABLE and not D.blank(r.get(c.label_field))]
    if not rs:
        return c.skip("GenomicOneHealthLineage", "no sequenced non-human samples with a lineage label")
    data: dict = defaultdict(lambda: defaultdict(Counter))
    fold = _fold_hosts(Counter(host_group(r.get("host_species")) for r in rs), c.k)
    dropped = 0
    for r in rs:
        h = fold[host_group(r.get("host_species"))]
        if h is None:
            dropped += 1
        else:
            data[h][c.place(r)][str(r.get(c.label_field))] += 1
    rows = []
    for host, by_place in sorted(data.items()):
        comp, _ = D.compose({p: dict(cnt) for p, cnt in by_place.items()}, c.k)
        for g in comp:
            for lab, n in sorted(g["parts"].items(), key=lambda t: (-t[1], t[0])):
                pooled = bool(g["pooled"]) or lab == "Other"
                rows.append(_row(Place=g["group"], HostGroup=host, LabelIsLineage=bool(c.curated), Label=lab, NGenomes=n, Pooled=pooled,
                                 Caveat="Describes what was sequenced, not all positive animals."))
                if pooled:
                    c.pooled("GenomicOneHealthLineage")
        shown = sum(g["total"] for g in comp)
        total = sum(sum(v.values()) for v in by_place.values())
        if total - shown > 0:
            rows.append(_withheld_row(Place="Withheld", HostGroup=host, LabelIsLineage=bool(c.curated), Label="Withheld", NGenomes=None, Pooled=False,
                                      Caveat="A small remainder for this host group was withheld."))
            c.withheld("GenomicOneHealthLineage")
    if dropped:
        rows.append(_withheld_row(Place="Withheld", HostGroup="Withheld", LabelIsLineage=bool(c.curated), Label="Withheld", NGenomes=None, Pooled=False,
                                  Caveat="Host groups with too few genomes were withheld."))
        c.withheld("GenomicOneHealthLineage")
    return rows


# ---------------------------------------------------------------- 5. schema 1.6.0: coverage track
def _bin_depths(path) -> dict:
    """{reference: {bin start (0-based): (mean depth, bin end)}} from one genome's 100 bp window file (mosdepth regions)."""
    import gzip
    out: dict = defaultdict(dict)
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                f = line.strip().split(chr(9))
                if len(f) >= 4:
                    d = D.num(f[3])
                    if d is not None:
                        out[f[0]][int(f[1])] = (d, int(f[2]))
    except (OSError, ValueError, EOFError):
        return {}
    return out


def coverage_track(c):
    folder = c.R.path("04_consensus")
    files = sorted(folder.glob("*.coverage_windows.bed.gz")) if folder and folder.is_dir() else []
    if not files:
        return c.skip("GenomicCoverageTrack", "no 04_consensus/<sample>.coverage_windows.bed.gz (written by the mapping step of this version of the pipeline)")
    ids = {r["sample_id"] for r in c.sequenced() if r.get("sample_id")}
    per: dict = defaultdict(dict)                          # segment -> {reference: {sample: {bin: depth}}}
    for f in files:
        sid = f.name[: -len(".coverage_windows.bed.gz")]
        if sid not in ids:
            continue
        for ref, bins in _bin_depths(f).items():
            parts = ref.split("|")
            seg = parts[2].strip().upper() if len(parts) >= 3 else ""
            if seg and bins:
                per[seg].setdefault(ref, {})[sid] = bins
    rows = []
    for seg in sorted(per):
        ref = max(per[seg], key=lambda r: (len(per[seg][r]), r))
        genomes = per[seg][ref]
        n = len(genomes)
        if n < c.k:
            c.skip("GenomicCoverageTrack", f"segment {seg}: fewer than k genomes on one reference")
            continue
        starts = sorted({b for g in genomes.values() for b in g})
        for b in starts:
            got = [g[b] for g in genomes.values() if b in g]
            vals = [x[0] for x in got]
            if len(vals) < c.k:
                continue
            cov = sum(1 for v in vals if v >= 10)
            hide = _hidden(cov, len(vals), c.k)
            end = max(x[1] for x in got)
            rows.append(_row(Segment=seg, Reference=ref, BinStart=b + 1, BinEnd=end, NGenomes=n, NCovered10x=None if hide else cov,
                             MedianDepth=round(statistics.median(vals), 1), CoveredDepth=10, Suppressed=False, Pooled=False,
                             Caveat="Covered count withheld: it or its complement was 1 to k-1." if hide else None))
            if hide:
                c.withheld("GenomicCoverageTrack")
    return rows or c.skip("GenomicCoverageTrack", "no segment with at least k genomes mapped to one reference")


# ---------------------------------------------------------------- 6. schema 1.8.0: disease map and place validation
def disease_map(c):
    from . import diseases
    rows = diseases.rows(str(c.R.params.get("pathogen") or "lassa"))
    return rows or c.skip("GenomicDiseaseMap", "DAVT's disease list is not installed (data/davt/davt_diseases.tsv; run tools/extract_davt_reference.py)")


def geo_validation(c):
    from .. import geoval
    if not geoval.reference():
        return c.skip("GenomicGeoValidation", "the SORMAS place lists are not installed (data/geo/ng_admin.tsv; run tools/extract_davt_reference.py)")
    n, cnt = geoval.counts(c.all_rows)
    if n < c.k:
        return c.skip("GenomicGeoValidation", "fewer than k Nigerian rows")
    rows = []
    for f in geoval.FIELDS:
        vals = {"exact": cnt[f]["exact"], "fuzzy": cnt[f]["fuzzy"], "unknown": cnt[f]["unknown"], "missing": cnt[f]["missing"]}
        hidden = B._hide(vals, c.k)
        rows.append(_row(Field=f, NChecked=n, NExact=None if "exact" in hidden else vals["exact"], NFuzzy=None if "fuzzy" in hidden else vals["fuzzy"],
                         NUnknown=None if "unknown" in hidden else vals["unknown"], NMissing=None if "missing" in hidden else vals["missing"], Suppressed=bool(hidden),
                         Caveat="Small counts withheld." if hidden else None))
        if hidden:
            c.withheld("GenomicGeoValidation")
    return rows


BUILDERS = [("GenomicLabPerformance", lab_performance), ("GenomicLineageTmrca", lineage_tmrca), ("GenomicIntroductionsByLineage", introductions_by_lineage),
            ("GenomicTreeInfo", tree_info), ("GenomicTreeNodes", tree_nodes), ("GenomicOneHealthSamples", one_health_samples), ("GenomicOneHealthLineage", one_health_lineage), ("GenomicCoverageTrack", coverage_track),
            ("GenomicDiseaseMap", disease_map), ("GenomicGeoValidation", geo_validation)]
