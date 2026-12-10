"""Pack 'evolution': intrahost diversity, reassortment and recombination (workstream F), as a dashboard.

Everything is computed from the results folder; nothing is drawn that was not written by the pipeline:

* 16_isnv/isnv_calls.tsv, isnv_summary.tsv      genosuv.isnv (every candidate call with its status and the FIRST filter that rejected it)
* 11_summary/mapstats_all.tsv                   mean depth and breadth per reference (the best reference of a segment stands for the segment)
* 15_evolution/recomb_<SEG>.tsv                 genosuv.evolution.recomb_scan (a screen)
* 15_evolution/reassortment/*                   genosuv.evolution.nn_discordance / tree_discordance (a screen)
* 07_phylo trees and alignments                 for the tanglegram (the lineage pack's panels are reused, not rewritten)
* 11_summary/sample_table.tsv, params_used.json  Ct, outcome, state; the iSNV thresholds the run used

Decisions that shape this pack (also shown under 'Reading rules'):
* The analysis set is the samples whose mean depth reaches the iSNV depth setting in EVERY segment. Mean depth is a proxy: the caller applies the
  depth rule per site, and the panel says so. The thresholds are the run's settings, not constants of the page, and are 'operational, not validated'.
* iSNV counts mix biology with capture bias, RT-PCR and sequencing error, and with depth. No panel claims within-host evolution or mixed infection.
* Reassortment and recombination are SCREENS. A hit is 'screen hit, not confirmed'. No sample is called a reassortant or a recombinant here, because
  this pipeline writes no read-level evidence; the Validation tab says so and reads an optional lab file (15_evolution/read_validation.tsv) if one exists.
* Outcome and Ct panels are descriptive only (no tests); groups below k are pooled; screen hits are NOT joined to clinical data (a handful of rows would
  identify people).
"""
from __future__ import annotations

import re
from collections import Counter, defaultdict

import numpy as np

from . import common as C
from . import lineage
from .common import insufficient, kpi, mask, not_assessed, num, ok, pool_small, table_of

TITLE = "Intrahost diversity, reassortment and recombination"
EXPLORATORY = "Exploratory: screens and counts from this run's own files; not validated on real data unless a validation record says so."
RULES = [
    ("iSNV counts are not within-host evolution", "A minority variant can be real intrahost diversity, a mixed infection, a capture or amplification bias, an RT or PCR error, or a sequencing error. Counts also rise with depth. Nothing here concludes which."),
    ("Depth gate and thresholds are the run's settings", "The depth, frequency and base-quality limits come from the settings the run used (shown on the Limitations tab). They are operational defaults, not validated cut-offs. Mean depth stands in for the per-site rule the caller applies."),
    ("Reassortment and recombination are screens", "A hit means the screen's rule fired. Chimeric assemblies, mixed infections, index hopping and contamination give the same signal. Nothing is called a reassortant or a recombinant until reads confirm it."),
    ("Both segments or nothing", "Samples enter the iSNV and reassortment analysis only when every segment reached the depth setting. Samples left out are counted, and compared with those kept, on the Depth gate tab."),
    ("Descriptive only", "Outcome and Ct panels show counts and medians with small groups pooled (k). There are no tests. Deaths and survivors among sequenced patients reflect who was referred, tested and sequenced. Screen hits are not joined to clinical data."),
    ("Anonymous rows", "Sample rows use anonymous labels (the key is a separate restricted file). No dates, ages, sexes or places are attached to any single sample."),
]

# the order the iSNV caller tests its filters; a rejected call carries the FIRST that failed
CASCADE = ["primer_site", "low_depth", "low_alt_reads", "low_frequency", "major_allele(consensus-level)", "strand_bias", "not_replicated"]
CASCADE_TEXT = {"primer_site": "inside an amplicon primer site", "low_depth": "depth below the setting", "low_alt_reads": "fewer than 5 reads carry the variant",
                "low_frequency": "frequency below the setting", "major_allele(consensus-level)": "the variant is the majority allele (not minor)",
                "strand_bias": "reads on one strand only (Fisher p < 0.001)",
                "not_replicated": "seen in one replicate library but not confirmed in its repeat", "PASS": "kept as an iSNV"}


def _spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None

    def rank(v):
        o = np.argsort(v, kind="mergesort")
        r = np.empty(len(v))
        r[o] = np.arange(len(v), dtype=float)
        for u in np.unique(v):
            m = v == u
            if m.sum() > 1:
                r[m] = r[m].mean()
        return r
    return float(np.corrcoef(rank(x), rank(y))[0, 1])


def _quant(v, q):
    return float(np.percentile(np.asarray(v, float), q))


class _E:
    """Shared inputs for the panels of this pack."""

    def __init__(self, R, **opts):
        self.R, self.k = R, R.k
        self.opts = opts
        self.rows = R.table
        self.by_id = {r["sample_id"]: r for r in self.rows}
        self.segs = list(R.segments)
        P = R.params
        self.min_depth = int(num(P.get("isnv_min_depth")) or 100)
        self.min_af = float(num(P.get("isnv_min_af")) or 0.03)
        self.min_bq = int(num(P.get("isnv_min_baseq")) or 20)
        self.seg_len = {s["id"]: int(s.get("expected_length") or 0) for s in R.profile.segments}
        # iSNV tables
        self.calls_all = R.tsv("16_isnv/isnv_calls.tsv")
        self.summary = {r["sample"]: r for r in R.tsv("16_isnv/isnv_summary.tsv") if r.get("sample")}
        self.calls = [r for r in self.calls_all if r.get("status") in ("PASS", "FILTERED")]
        for r in self.calls:
            r["_seg"] = self.seg_of(r.get("chrom", ""))
        self.have_isnv = bool(self.calls_all or self.summary)
        # depth per sample and segment
        self.depth, self.b100 = self._mapstats()
        self.have_depth = bool(self.depth)
        self.lin_field, self.curated = R.lineage_field()
        self._L = None

    # ---- helpers
    def seg_of(self, chrom: str):
        t = str(chrom).split("|")[-1]
        return t if t in self.segs else None

    def sid_of(self, name: str) -> str:
        return str(name or "").split("|")[0]

    def label(self, sid: str) -> str:
        return self.R.labels(sid) if sid in self.by_id else "S???"

    def party(self, name: str) -> str:
        """A putative parent from the recombination screen: a study sample -> anonymous label; a reference -> its public accession."""
        sid = self.sid_of(name)
        return self.label(sid) if sid in self.by_id else "ref " + sid

    def _mapstats(self):
        depth, b100 = defaultdict(dict), defaultdict(dict)
        for r in self.R.tsv("11_summary/mapstats_all.tsv"):
            sid = r.get("sample", "")
            if sid not in self.by_id:
                continue
            for col, v in r.items():
                m = re.match(r"^mean_depth_(.+)$", col)
                if m and not col.endswith("_region"):
                    seg = self.seg_of(m.group(1))
                    x = num(v)
                    if seg and x is not None:
                        depth[sid][seg] = max(depth[sid].get(seg, 0.0), x)
                m = re.match(r"^breadth_100X_(.+)$", col)
                if m:
                    seg = self.seg_of(m.group(1))
                    x = num(v)
                    if seg and x is not None:
                        b100[sid][seg] = max(b100[sid].get(seg, 0.0), x)
        return depth, b100

    # ---- the depth gate
    def passing_segs(self, sid):
        d = self.depth.get(sid)
        if not d:
            return None
        return [s for s in self.segs if d.get(s, 0.0) >= self.min_depth]

    @property
    def gated(self) -> list:
        return [sid for sid in self.by_id if (self.passing_segs(sid) is not None and len(self.passing_segs(sid)) == len(self.segs))]

    @property
    def analysis(self) -> list:
        """Gated samples that also have an iSNV table."""
        return [s for s in self.gated if s in self.summary]

    def burden(self, sid, seg=None) -> int:
        if seg is None:
            return int(num(self.summary.get(sid, {}).get("n_isnv")) or 0)
        return sum(1 for r in self._calls_of(sid) if r["status"] == "PASS" and r["_seg"] == seg)

    def _calls_of(self, sid):
        if not hasattr(self, "_by_sample"):
            self._by_sample = defaultdict(list)
            for r in self.calls:
                self._by_sample[r["sample"]].append(r)
        return self._by_sample.get(sid, [])

    def lin(self):
        if self._L is None:
            self._L = lineage._S(self.R)
        return self._L


def _safe(fn, pid, title):
    def run(S):
        try:
            return fn(S)
        except Exception as e:                                                          # noqa: BLE001 - degrade, say why
            return not_assessed(pid, title, f"this panel could not be computed from the files found ({type(e).__name__}: {str(e)[:120]})")
    return run


NEED_DEPTH = "11_summary/mapstats_all.tsv (mean depth per segment; written by the mapping step)"
NEED_ISNV = "the within-host variants step (16_isnv/isnv_calls.tsv), which needs mapped reads: it does not run for FASTA input"


# ================================================================= tab 1: depth gate
def p_depth(S):
    pid, title = "depth_gate", "Depth of each segment, per sample"
    cap = f"Mean depth per segment (best reference of the segment). The dashed lines are the iSNV depth setting ({S.min_depth}x). Samples above both lines enter the analysis."
    if not S.have_depth:
        return not_assessed(pid, title, "needs " + NEED_DEPTH, "step: mapping", cap)
    pts = []
    for sid in S.by_id:
        d = S.depth.get(sid)
        if d:
            pts.append({"label": S.label(sid), "d": {s: round(d.get(s, 0.0), 1) for s in S.segs}, "pass": sid in S.gated})
    if len(pts) < 3:
        return insufficient(pid, title, len(pts), 3, cap=cap)
    pts.sort(key=lambda p: p["label"])
    return ok(pid, title, cap, type="ev_depth", segs=S.segs, threshold=S.min_depth, points=pts,
              table=table_of(["Sample", *[f"Mean depth {s}" for s in S.segs], "In analysis"], [[p["label"], *[p["d"][s] for s in S.segs], "yes" if p["pass"] else "no"] for p in pts]),
              note="Mean depth is a proxy: the iSNV caller applies the depth rule at each site, so a sample with a high mean can still have shallow regions.")


def p_gate_breakdown(S):
    pid, title = "gate_breakdown", "How many samples pass the depth gate"
    cap = f"Samples by the segments that reach {S.min_depth}x mean depth. Lab-operational counts (not pooled)."
    if not S.have_depth:
        return not_assessed(pid, title, "needs " + NEED_DEPTH, "step: mapping", cap)
    c = Counter()
    for sid in S.by_id:
        ps = S.passing_segs(sid)
        if ps is None:
            c["No mapping data"] += 1
        elif len(ps) == len(S.segs):
            c["All segments reach the depth"] += 1
        elif not ps:
            c["No segment reaches the depth"] += 1
        else:
            c["Only " + " + ".join(ps)] += 1
    order = ["All segments reach the depth", *sorted(k for k in c if k.startswith("Only")), "No segment reaches the depth", "No mapping data"]
    rows = [{"label": k, "value": c[k], "n": c[k]} for k in order if c.get(k)]
    return ok(pid, title, cap, type="ev_bars", rows=rows, table=table_of(["Group", "Samples"], [[r["label"], r["value"]] for r in rows]))


def p_gate_bias(S):
    pid, title = "gate_bias", "Is the exclusion biased?"
    cap = "Samples kept in the analysis against samples left out, by viral load (Ct), place and lineage. Descriptive: no test. Groups below k are pooled."
    if not S.have_depth:
        return not_assessed(pid, title, "needs " + NEED_DEPTH, "step: mapping", cap)
    kept = set(S.gated)
    pool = [sid for sid in S.by_id if sid not in kept and S.passing_segs(sid) is not None]
    if not kept or not pool:
        return insufficient(pid, title, min(len(kept), len(pool)), 1, "needs samples both kept and left out by the depth gate", cap)
    rows = []
    for field in ("ct_gpc", "ct_l"):
        got = {"Kept": [num(S.by_id[s].get(field)) for s in kept], "Left out": [num(S.by_id[s].get(field)) for s in pool]}
        got = {g: [x for x in v if x is not None] for g, v in got.items()}
        if any(got.values()):
            lab = "Ct " + ("GPC" if field == "ct_gpc" else "L")
            for g, v in got.items():
                if len(v) >= S.k:
                    rows.append([lab, g, len(v), round(float(np.median(v)), 1), f"interquartile range {_quant(v, 25):.1f} to {_quant(v, 75):.1f}"])
                elif v:
                    rows.append([lab, g, f"<{S.k}", "", "too few to summarise"])
    cat = S.lin()
    for name, fn in (("State", lambda r: cat.state(r)), (cat.cat_name.split(" (")[0], lambda r: cat.cat(r))):
        by = defaultdict(lambda: {"Kept": 0, "Left out": 0})
        for s in kept:
            by[fn(S.by_id[s])]["Kept"] += 1
        for s in pool:
            by[fn(S.by_id[s])]["Left out"] += 1
        comp, _ = C.compose(dict(by), S.k)
        for r in comp:
            p = r["parts"]
            rows.append([name, r["group"], r["total"] if r.get("pooled") or not p.get("Other") else "", "", f"kept {p.get('Kept', 0)}, left out {p.get('Left out', 0)}" + (f", pooled {p['Other']} (each group below {S.k})" if p.get("Other") else "")])
    return ok(pid, title, cap, type="table", table=table_of(["Attribute", "Group", "Samples", "Median Ct", "Detail"], rows),
              note="Ct rows give n, median and interquartile range; place and lineage rows give counts. If left-out samples have a higher Ct, the analysis describes the better-sequenced, higher-load samples only.")


# ================================================================= tab 2: iSNV burden
def _need_isnv(S, pid, title, cap):
    if not S.have_isnv:
        return not_assessed(pid, title, "needs " + NEED_ISNV, "step: within-host variants", cap)
    if not S.have_depth:
        return not_assessed(pid, title, "needs " + NEED_DEPTH + " to decide which samples are deep enough", "step: mapping", cap)
    return None


BANDS = [(0, 0, "0"), (1, 1, "1"), (2, 3, "2 to 3"), (4, 7, "4 to 7"), (8, 15, "8 to 15"), (16, 10 ** 9, "16 or more")]


def p_burden(S):
    pid, title = "isnv_burden", "iSNV burden per sample"
    cap = f"Passing minor variants per sample, for samples in the analysis (all segments at least {S.min_depth}x). Bands holding fewer than k samples are pooled."
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = S.analysis
    if len(A) < max(5, S.k):
        return insufficient(pid, title, len(A), max(5, S.k), "samples that reach the depth in every segment and have an iSNV table", cap)
    cnt = Counter()
    for s in A:
        b = S.burden(s)
        cnt[next(l for lo, hi, l in BANDS if lo <= b <= hi)] += 1
    kept, pooled, hidden = pool_small(dict(cnt), S.k)
    rows = [{"label": l, "value": kept[l], "n": kept[l]} for _, _, l in BANDS if l in kept]
    if pooled:
        rows.append({"label": f"Other bands (each below {S.k}, pooled)", "value": pooled, "n": pooled})
    allb = [S.burden(s) for s in A]
    return ok(pid, title, cap, type="ev_bars", rows=rows, unit="samples", empty_text="Nothing to show.",
              table=table_of(["Passing iSNVs per sample", "Samples"], [[r["label"], r["value"]] for r in rows]),
              note=f"Median {np.median(allb):.0f}, interquartile range {_quant(allb, 25):.0f} to {_quant(allb, 75):.0f}, most {max(allb)} (n = {len(A)}). Counts rise with depth and with capture or amplification bias; they are not a measure of within-host evolution.")


def p_spectrum(S):
    pid, title = "isnv_spectrum", "Frequency spectrum of passing iSNVs"
    cap = f"How common the minor allele is within a sample, per segment, for passing calls from samples in the analysis (limit: at least {S.min_af:.0%}). Bins carried by fewer than k samples are not drawn."
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = set(S.analysis)
    pas = [r for r in S.calls if r["status"] == "PASS" and r["sample"] in A and r["_seg"] and num(r.get("alt_freq")) is not None]
    if len(pas) < 10:
        return insufficient(pid, title, len(pas), 10, "passing iSNV calls from samples in the analysis", cap)
    lo, hi, nb = S.min_af, 0.5, 12
    edges = np.linspace(lo, hi, nb + 1)
    cells = {s: [[0, set()] for _ in range(nb)] for s in S.segs}
    for r in pas:
        f = num(r["alt_freq"])
        i = min(nb - 1, max(0, int(np.searchsorted(edges, f, side="right") - 1)))
        cells[r["_seg"]][i][0] += 1
        cells[r["_seg"]][i][1].add(r["sample"])
    bins = []
    for i in range(nb):
        bins.append({"lo": round(float(edges[i]), 4), "hi": round(float(edges[i + 1]), 4),
                     "n": {s: (cells[s][i][0] if len(cells[s][i][1]) >= S.k else 0) for s in S.segs}})
    rows = [[f"{b['lo']:.3f} to {b['hi']:.3f}", *[b["n"][s] for s in S.segs]] for b in bins]
    return ok(pid, title, cap, type="ev_spectrum", segs=S.segs, bins=bins, n=len(pas), table=table_of(["Minor allele frequency", *[f"{s} calls" for s in S.segs]], rows),
              note="A spectrum piled up at the lowest frequencies is what error and bias look like; real minor variants also sit there. The caller used rarely emits alleles at 3 to 10 %, so the low end is probably under-counted.")


def p_cascade(S):
    pid, title = "isnv_cascade", "Where candidate calls were rejected"
    cap = "Every candidate minor-allele call the caller considered, by the FIRST filter that rejected it (the caller tests them in this order). All samples, not only those in the analysis."
    if not S.have_isnv:
        return not_assessed(pid, title, "needs " + NEED_ISNV, "step: within-host variants", cap)
    if not S.calls:
        return insufficient(pid, title, 0, 1, "candidate calls in 16_isnv/isnv_calls.tsv", cap)
    c = Counter("PASS" if r["status"] == "PASS" else (r.get("reason") or "other") for r in S.calls)
    order = [*CASCADE, *sorted(k for k in c if k not in CASCADE and k != "PASS"), "PASS"]
    rows = [{"label": CASCADE_TEXT.get(k, k), "value": c[k], "n": c[k]} for k in order if c.get(k)]
    ref = sum(1 for r in S.calls if r["status"] == "PASS" and r.get("reason") == "reference_supporting_minor_allele")
    return ok(pid, title, cap, type="ev_bars", rows=rows, table=table_of(["Outcome of the filter chain", "Calls"], [[r["label"], r["value"]] for r in rows]),
              note=f"{c.get('PASS', 0):,} of {sum(c.values()):,} candidate calls were kept ({ref:,} of them minor alleles that carry the reference base). A call rejected for depth might also have failed later filters; those were not tested.")


def p_segments(S):
    pid, title = "isnv_segments", "iSNVs per segment"
    cap = "Passing iSNVs per sample per kilobase of the segment, for samples in the analysis. Segments are never merged."
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = S.analysis
    if len(A) < max(5, S.k):
        return insufficient(pid, title, len(A), max(5, S.k), "samples in the analysis", cap)
    rows, tab = [], []
    for seg in S.segs:
        n = sum(S.burden(s, seg) for s in A)
        kb = (S.seg_len.get(seg) or 0) / 1000
        dens = n / (len(A) * kb) if kb else None
        who = sum(1 for s in A if S.burden(s, seg) > 0)
        rows.append({"label": f"{seg} segment", "value": round(dens, 3) if dens is not None else None, "n": n})
        tab.append([seg, n, who if who >= S.k or who == 0 else f"<{S.k}", round(dens, 3) if dens is not None else ""])
    return ok(pid, title, cap, type="ev_bars", rows=[r for r in rows if r["value"] is not None], unit="iSNVs per sample per kb",
              table=table_of(["Segment", "Passing iSNVs", "Samples with at least one", "Per sample per kb"], tab),
              note="Segment length is the profile's expected length. Differences between segments reflect depth, capture efficiency and the gene content as much as biology.")


def p_density(S):
    pid, title = "isnv_density", "Where along the genome the iSNVs fall"
    cap = "Passing iSNVs in 40 bins along each segment (coordinates of the reference each sample was mapped to; approximate across references). Bins carried by fewer than k samples are left empty."
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = set(S.analysis)
    series = {}
    for seg in S.segs:
        pas = [r for r in S.calls if r["status"] == "PASS" and r["sample"] in A and r["_seg"] == seg and num(r.get("pos"))]
        if not pas:
            continue
        L = S.seg_len.get(seg) or int(max(num(r["pos"]) for r in pas))
        nb = 40
        w = L / nb
        cells = [[0, set()] for _ in range(nb)]
        for r in pas:
            i = min(nb - 1, int((num(r["pos"]) - 1) // w))
            cells[i][0] += 1
            cells[i][1].add(r["sample"])
        series[seg] = {"length": L, "bins": [{"x0": int(i * w) + 1, "x1": int((i + 1) * w), "n": c[0] if len(c[1]) >= S.k else 0, "hidden": 0 < len(c[1]) < S.k} for i, c in enumerate(cells)]}
    if not series:
        return insufficient(pid, title, 0, 1, "passing iSNV calls from samples in the analysis", cap)
    rows = [[seg, b["x0"], b["x1"], b["n"]] for seg, v in series.items() for b in v["bins"]]
    return ok(pid, title, cap, type="ev_density", series=series, table=table_of(["Segment", "From", "To", "Passing iSNVs"], rows),
              note="A bin with many iSNVs from many samples can be a difficult region (low complexity, probe or primer sites, mapping ambiguity) as easily as a site under selection.")


def p_capture(S):
    pid, title = "isnv_capture", "Does burden follow depth? (capture and detection bias)"
    cap = "Passing iSNVs against mean depth, one point per sample and segment, for samples in the analysis. If burden climbs with depth the count is partly detection power."
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = S.analysis
    if len(A) < max(10, S.k):
        return insufficient(pid, title, len(A), max(10, S.k), "samples in the analysis", cap)
    pts, rho = [], {}
    for seg in S.segs:
        xs = [S.depth[s][seg] for s in A]
        ys = [S.burden(s, seg) for s in A]
        pts += [{"label": S.label(s), "seg": seg, "x": round(x, 1), "y": y} for s, x, y in zip(A, xs, ys)]
        rho[seg] = _spearman(xs, ys)
    pts.sort(key=lambda p: (p["seg"], p["label"]))
    return ok(pid, title, cap, type="ev_scatter", segs=S.segs, points=pts, rho={k: (round(v, 2) if v is not None else None) for k, v in rho.items()},
              table=table_of(["Sample", "Segment", "Mean depth", "Passing iSNVs"], [[p["label"], p["seg"], p["x"], p["y"]] for p in pts]),
              note="Spearman rank correlation per segment is shown on the chart (n = %d). A positive value fits detection power or capture bias; it does not show real diversity differs." % len(A))


def p_load_diversity(S):
    """Q35: is within-host diversity higher where the laboratory found more virus, once depth is held still?

    Burden rises with depth because deeper reads find more. Comparing Ct bands without holding depth still
    therefore measures sequencing effort as much as biology, which is exactly the trap the capture panel warns
    about. So the comparison is made inside depth bins and only reported where a bin holds both bands.
    """
    pid, title = "isnv_load", "Is within-host diversity higher when there was more virus?"
    cap = ("Passing iSNVs per sample by the Ct the laboratory measured, compared only within bins of similar "
           "sequencing depth. Depth is held still because deeper reads find more variants whatever the biology.")
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = S.analysis
    rows = {r["sample_id"]: r for r in S.R.table}
    bands = ((0, 25, "Ct under 25"), (25, 30, "Ct 25 to 29"), (30, 100, "Ct 30 and above"))

    def band_of(sample):
        r = rows.get(sample, {})
        ct = C.num(r.get("ct_l"))
        if ct is None:
            ct = C.num(r.get("ct_gpc"))
        if ct is None or ct >= 40:
            return None
        return next((lab for lo, hi, lab in bands if lo <= ct < hi), None)

    points = []
    for seg in S.segs:
        for sample in A:
            band = band_of(sample)
            depth = S.depth.get(sample, {}).get(seg)
            if band is None or depth is None:
                continue
            points.append({"seg": seg, "band": band, "depth": float(depth), "burden": S.burden(sample, seg)})
    if len(points) < max(2 * S.k, 10):
        return not_assessed(pid, title, "needs a Ct value, a mean depth and an iSNV count for the same samples "
                            "(columns ct_gpc / ct_l in the sample table)", "sample metadata", cap)

    # Depth bins are quartiles of the observed depths, so the bins exist in this run rather than being invented.
    depths = sorted(p_["depth"] for p_ in points)
    cuts = [depths[int(len(depths) * f)] for f in (0.25, 0.5, 0.75)]

    def depth_bin(v):
        for i, c in enumerate(cuts):
            if v < c:
                return i
        return len(cuts)

    labels = [f"depth under {cuts[0]:.0f}x", f"depth {cuts[0]:.0f} to {cuts[1]:.0f}x",
              f"depth {cuts[1]:.0f} to {cuts[2]:.0f}x", f"depth {cuts[2]:.0f}x and above"]
    cells, tab, shown = {}, [], 0
    for i, dlabel in enumerate(labels):
        for _, _, blabel in bands:
            vals = [p_["burden"] for p_ in points if depth_bin(p_["depth"]) == i and p_["band"] == blabel]
            if len(vals) < S.k:
                continue
            arr = np.asarray(vals, float)
            cells[(dlabel, blabel)] = float(np.median(arr))
            tab.append([dlabel, blabel, len(vals), round(float(np.median(arr)), 1),
                        round(float(np.percentile(arr, 25)), 1), round(float(np.percentile(arr, 75)), 1)])
            shown += 1
    usable_bins = [d for d in labels if sum(1 for (dd, _) in cells if dd == d) >= 2]
    if not usable_bins:
        return insufficient(pid, title, shown, 2, f"no depth bin holds at least k={S.k} samples in two different Ct bands, so Ct cannot be "
                            "compared with depth held still", cap)
    grid = [[cells.get((d, b)) for _, _, b in bands] for d in labels]
    # Within each usable bin, does burden rise as Ct falls? Report the direction, counted, not a p-value.
    rising = 0
    for d in usable_bins:
        got = [cells.get((d, b)) for _, _, b in bands]
        pair = [v for v in got if v is not None]
        if len(pair) >= 2 and pair[0] > pair[-1]:
            rising += 1
    return ok(pid, title, cap, type="matrix", rows=labels, cols=[b for _, _, b in bands], cells=grid,
              row_title="Sequencing depth", col_title="Ct band", numeric=True,
              table=table_of(["Depth bin", "Ct band", "Samples", "Median iSNVs", "Lower quartile", "Upper quartile"], tab),
              note=f"{len(usable_bins)} depth bin(s) hold two or more Ct bands and can be read across; in {rising} of them the median burden is higher at "
                   "the lower Ct. Reading down a column mixes depth back in, which is what this panel exists to avoid. Even within a bin, a lower Ct means more "
                   "target material and so better odds of seeing a minority allele, so a difference here is still partly detection and not only biology. Cells "
                   f"with fewer than k={S.k} samples are not shown.")


def p_noise_floor(S):
    """A3 and A4: the floor the controls could justify, and which samples look like two infections.

    The two halves need different inputs, and only one of them is available from what this pipeline writes.
    The error model needs per-base observations from control libraries - every base looked at, including the
    overwhelming majority with no non-reference read. The variant table holds only the sites the caller
    nominated, so a rate computed from it is the average frequency of called variants, not a background error
    rate: on a synthetic run it comes out near 50%, which is the arithmetic working correctly on the wrong
    input. So the floor is reported only when a per-base control table exists, and the convention stands
    otherwise, with the reason given.

    The mixture half needs only the called spectrum per sample, which the variant table does hold.
    """
    pid, title = "isnv_floor", "Is a minority variant above this laboratory's own noise?"
    cap = ("Whether the controls can justify a floor other than the 3% convention, and which samples carry a "
           "minority spectrum that looks like two populations rather than one.")
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    from .. import isnvmodel

    calls = S.R.tsv("16_isnv/isnv_calls.tsv")
    per_base = S.R.tsv("16_isnv/isnv_control_bases.tsv")           # per-base control observations, if ever written
    by_sample = {}
    for row in calls:
        sample = str(row.get("sample", "") or "")
        if sample:
            by_sample.setdefault(sample, []).append(row)
    if not by_sample:
        return insufficient(pid, title, 0, 1, "no sample has a within-host variant table to read", cap)
    neighbours = {s: [o for o in by_sample if o != s] for s in by_sample}
    got = isnvmodel.run({"controls": per_base, "samples": by_sample, "neighbours": neighbours}, {})
    model = got["error_model"]

    class_rows = [[cls, st["alt_reads"], f"{st['bases']:,}", round(100 * st["rate"], 4), round(100 * st["upper99"], 4)]
                  for cls, st in sorted((model.get("classes") or {}).items())]
    flagged = [s for s in got["samples"] if s["flag"]]
    sample_rows = []
    for s_ in flagged:
        mix = s_["mixture"]
        sample_rows.append([s_["flag"], s_["sites"], s_["above_background"],
                            (round(100 * mix["minor_fraction"], 1) if mix.get("minor_fraction") else ""),
                            s_["contamination"]["shared"], s_["contamination"]["share"]])
    if 0 < len(flagged) < S.k:
        sample_rows = []                                           # which samples look mixed is not a public fact

    if model["status"] == "ok":
        note = (f"{model['controls']} control librar(ies) carrying {model['bases']:,} base(s) give a background rate "
                f"highest for {model['worst_class']}, justifying a floor of {100 * model['floor']:.2f}%, "
                + ("above the 3% convention. " if model["source"] == "controls" else
                   "below the 3% convention, so the convention stands: a measured floor may raise the bar, not lower it. "))
    else:
        note = ("The floor stays at the 3% convention. A measured floor needs per-base observations from control "
                "libraries - every base looked at, not only the sites the caller nominated - and this pipeline does "
                "not write them: 16_isnv/isnv_control_bases.tsv is absent. Computing a rate from the called sites "
                "instead would average the frequencies of called variants and call that noise. ")
    note += (f"{len(flagged)} of {len(by_sample)} sample(s) carry a spectrum worth a second look"
             + (f", fewer than k={S.k}, so they are not listed. " if 0 < len(flagged) < S.k else ". ")
             + "A second population is claimed only when it sits well above the noise band, since a weak one cannot "
             "be told from ordinary within-host diversity. A sample sharing most of its minority alleles with a "
             "neighbour is reported as possible contamination instead, that being the cheaper explanation to check. "
             "Nothing is excluded here: the panel flags, and says what to look at. Exploratory.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Substitution", "Non-reference reads", "Bases looked at", "Background %", "Upper 99%"],
                             class_rows),
              samples=table_of(["What it looks like", "Minority sites", "Above the floor", "Minor fraction %",
                                "Alleles shared with a neighbour", "Share of its own"], sample_rows),
              floor=round(model["floor"], 5), source=model["source"], flagged=len(flagged),
              measured=bool(model["status"] == "ok"), note=note)


NEED_LINK = "the minority-variant linkage step (18_haplotype/haplotype_links.tsv), which needs mapped reads and the within-host variants step"
LINK_CLASSES = {"alt_allele+alt_allele": "Both variants differ from the reference",
                "alt_allele+reference_supporting": "One differs from the reference, one carries the reference base",
                "reference_supporting+reference_supporting": "Both carry the reference base"}
LINK_CALLS = [("linked", "Linked"), ("exclusive", "Exclusive"), ("unresolved", "Unresolved"), ("untestable", "Untestable")]


def p_linkage(S):
    pid, title = "isnv_linkage", "Do minority variants share reads?"
    cap = ("Pairs of minority variants that the same read or read pair covers, counted as linked (the minority alleles sit on the same reads), exclusive (they never do), "
           "unresolved or untestable (too few spanning reads). Counts only; classes carried by fewer than k samples are pooled and small cells are withheld.")
    if not S.R.exists("18_haplotype/haplotype_links.tsv"):
        return not_assessed(pid, title, "needs " + NEED_LINK, "setting: run_haplotype_link", cap)
    rows = S.R.tsv("18_haplotype/haplotype_links.tsv")
    if not rows:
        return insufficient(pid, title, 0, 1, "variant pairs in 18_haplotype/haplotype_links.tsv", cap)
    samples = {r.get("sample", "") for r in rows}
    if len(samples) < S.k:
        return insufficient(pid, title, len(samples), S.k, "samples with a linkage table (a smaller number could identify a person)", cap)
    by_cls = defaultdict(Counter)
    who = defaultdict(set)
    for r in rows:
        c = r.get("pair_class") or "other"
        by_cls[c][r.get("call") or "untestable"] += 1
        who[c].add(r.get("sample", ""))
    kept, pooled_n, hidden = pool_small({c: len(v) for c, v in who.items()}, S.k)
    groups = {c: by_cls[c] for c in kept}
    if hidden:
        pool = Counter()
        for c in hidden:
            pool.update(by_cls[c])
        groups["Other classes (each below k samples, pooled)"] = pool
    trows, brows = [], []
    for c, cnt in groups.items():
        lab = LINK_CLASSES.get(c, c)
        trows.append([lab, *[mask(cnt.get(k, 0), S.k) for k, _ in LINK_CALLS]])
        for k, nm in LINK_CALLS:
            v = cnt.get(k, 0)
            if v >= S.k:
                brows.append({"label": f"{lab}: {nm.lower()}", "value": v, "n": v})
    st = S.R.read_json("18_haplotype/haplotype_status.json") or {}
    two = int((st.get("hint_counts") or {}).get("two_haplotype_pattern", 0)) if st.get("merged") else         int((st.get("mixed_infection_hint") or {}).get("status") == "two_haplotype_pattern")
    two_txt = ("none" if not two else f"fewer than {S.k}" if two < S.k else str(two))
    return ok(pid, title, cap, type="ev_bars", rows=brows, unit="pairs", empty_text="Every cell is below k and is withheld.",
              table=table_of(["Variant class", *[nm for _, nm in LINK_CALLS]], trows),
              note=f"{len(samples)} samples; samples whose linked minority alleles split into two mutually exclusive sets (a pattern consistent with two co-circulating haplotypes, a hypothesis and not a call): {two_txt}. "
                   "Linkage is read from reads within one fragment, so it cannot reach variants far apart. Checked on simulated reads only.")


# ================================================================= tab 3: reassortment
def _reassort_rows(S):
    return S.R.tsv("15_evolution/reassortment/reassortment_screen.tsv")


def p_reassort_flags(S):
    pid, title = "reassort_flags", "Segment screen: result per sample"
    cap = "Each sample's close relatives on the first segment against its close relatives on the second (neighbour screen). Counts of samples by screen result (genomic result, not pooled)."
    if len(S.segs) < 2:
        return not_assessed(pid, title, "this pathogen has one segment, so there is nothing to compare", "pathogen profile", cap)
    rs = _reassort_rows(S)
    if not rs:
        return not_assessed(pid, title, "needs both segment alignments with at least 4 shared genomes (the Evolution step writes 15_evolution/reassortment/)", "step: tree and evolution", cap)
    c = Counter(str(r.get("flag", "")) or "unknown" for r in rs)
    names = {"concordant": "concordant", "candidate_reassortant": "screen hit (not confirmed)", "uninformative": "uninformative (too few close relatives)"}
    rows = [{"label": names.get(k, k), "value": v, "n": v} for k, v in sorted(c.items(), key=lambda t: -t[1])]
    td = S.R.read_json("15_evolution/reassortment/tree_discordance.json") or {}
    return ok(pid, title, cap, type="ev_bars", rows=rows, table=table_of(["Screen result", "Samples"], [[r["label"], r["value"]] for r in rows]),
              note="Normalised Robinson-Foulds distance between the two segment trees: %s. " % (td.get("normalised_rf") if td.get("normalised_rf") is not None else "not computed")
              + "Uninformative samples have too few close relatives for the overlap to mean anything.")


def p_reassort_table(S):
    pid, title = "reassort_hits", "Reassortment screen hits"
    cap = "Samples whose close relatives differ between segments. Screen hits only: nothing here confirms reassortment."
    if len(S.segs) < 2:
        return not_assessed(pid, title, "this pathogen has one segment", "pathogen profile", cap)
    rs = _reassort_rows(S)
    if not rs:
        return not_assessed(pid, title, "needs the reassortment screen (15_evolution/reassortment/reassortment_screen.tsv)", "step: tree and evolution", cap)
    hits = [r for r in rs if r.get("flag") == "candidate_reassortant"]
    rows = [[S.label(S.sid_of(r["sample"])), int(num(r.get("n_S_close")) or 0), int(num(r.get("n_L_close")) or 0), num(r.get("jaccard_S_vs_L_close")), "screen hit, not confirmed"]
            for r in sorted(hits, key=lambda r: (num(r.get("jaccard_S_vs_L_close")) or 0))]
    if not rows:
        return ok(pid, title, cap, type="table", table=table_of(["Sample", "Close relatives (first segment)", "Close relatives (second segment)", "Overlap (Jaccard)", "Status"], []),
                  empty_text="No sample met the screen's rule.", note="No hit is not evidence of no reassortment: the screen needs close relatives in the data.")
    return ok(pid, title, cap, type="table", table=table_of(["Sample", f"Close relatives {S.segs[0]}", f"Close relatives {S.segs[1]}", "Overlap (Jaccard)", "Status"], rows),
              note="Lists of relatives are not shown (they would name other samples). Confirm by independent trees and by reads.")


# ================================================================= tab 4: recombination
def _recomb(S):
    out = {}
    for seg in S.segs:
        rows = S.R.tsv(f"15_evolution/recomb_{seg}.tsv")
        if rows:
            out[seg] = [r for r in rows if S.sid_of(r.get("sample", "")) in S.by_id]
    return out


FLAGS = {"no_evidence": "no evidence", "candidate_recombinant": "screen hit (supported, not confirmed)", "candidate_not_supported": "pattern not supported by the permutation test"}


def p_recomb_flags(S):
    pid, title = "recomb_flags", "Recombination screen: result per sample"
    cap = "Window-wise nearest-relative switching per segment, with a permutation check of the mosaic pattern. Counts of samples by screen result."
    rc = _recomb(S)
    if not rc:
        return not_assessed(pid, title, "needs the recombination screen (15_evolution/recomb_<segment>.tsv) from an alignment of study genomes", "step: tree and evolution", cap)
    rows = []
    for seg, rr in rc.items():
        c = Counter(r.get("flag", "") for r in rr)
        for k in ("candidate_recombinant", "candidate_not_supported", "no_evidence"):
            if c.get(k):
                rows.append({"label": f"{seg}: {FLAGS[k]}", "value": c[k], "n": c[k]})
    return ok(pid, title, cap, type="ev_bars", rows=rows, table=table_of(["Segment and result", "Samples"], [[r["label"], r["value"]] for r in rows]),
              note="The permutation p-value tests whether support for the two parents is localised along the genome, not whether recombination happened. Chimeric assemblies and mixed infections look the same.")


def _parse_windows(S, evidence):
    out = []
    for m in re.finditer(r"window@(\d+)->([^;]+)", str(evidence or "")):
        out.append((int(m.group(1)), S.party(m.group(2).strip())))
    return out


def p_recomb_table(S):
    pid, title = "recomb_table", "Recombination screen hits"
    cap = "Samples with two supported windows that pick different, well-separated relatives. Screen hits only."
    rc = _recomb(S)
    if not rc:
        return not_assessed(pid, title, "needs the recombination screen (15_evolution/recomb_<segment>.tsv)", "step: tree and evolution", cap)
    rows = []
    for seg, rr in rc.items():
        for r in rr:
            if r.get("flag") in ("candidate_recombinant", "candidate_not_supported"):
                w = _parse_windows(S, r.get("evidence"))
                rows.append([seg, S.label(S.sid_of(r["sample"])), int(num(r.get("supported_windows")) or 0), FLAGS[r["flag"]], num(r.get("mosaic_p")), int(num(r.get("informative_sites")) or 0),
                             "; ".join(f"from position {p} to {who}" for p, who in w)])
    rows.sort(key=lambda t: (t[0], t[4] if t[4] is not None else 9))
    return ok(pid, title, cap, type="table", table=table_of(["Segment", "Sample", "Supported windows", "Result", "Mosaic p", "Informative sites", "Windows pick (start position and relative)"], rows),
              empty_text="No sample met the screen's rule.",
              note="Breakpoints lie somewhere between the two supported windows: the screen reports window starts, not breakpoints. Relatives that are study samples are anonymous labels; references show their accession.")


def p_recomb_map(S):
    pid, title = "recomb_map", "Where the supported windows fall"
    cap = "For each hit, the start of each supported window along the alignment, coloured by the relative it picked. Window length and step are the screen's parameters and are not recorded in the file, so only starts are drawn."
    rc = _recomb(S)
    if not rc:
        return not_assessed(pid, title, "needs the recombination screen (15_evolution/recomb_<segment>.tsv)", "step: tree and evolution", cap)
    rows, parents = [], []
    for seg, rr in rc.items():
        L = len(next(iter(S.lin().aln(seg).values()), "")) or None
        for r in rr:
            if r.get("flag") != "candidate_recombinant":
                continue
            w = _parse_windows(S, r.get("evidence"))
            if not w:
                continue
            for _, who in w:
                if who not in parents:
                    parents.append(who)
            rows.append({"label": f"{seg} {S.label(S.sid_of(r['sample']))}", "length": L or max(p for p, _ in w) + 300, "marks": [{"pos": p, "who": who} for p, who in w]})
    if not rows:
        return insufficient(pid, title, 0, 1, "samples the screen flagged as supported hits", cap)
    rows = rows[:24]
    return ok(pid, title, cap, type="ev_winmap", rows=rows, parents=parents[:8], table=table_of(["Hit", "Window start", "Relative picked"], [[r["label"], m["pos"], m["who"]] for r in rows for m in r["marks"]]),
              note="Only supported hits are drawn (at most 24). Not a breakpoint estimate.")


# ================================================================= tab 5: read-level validation
def _validation(S):
    rows = S.R.tsv("15_evolution/read_validation.tsv")
    out = {}
    for r in rows:
        sid = r.get("sample_id") or r.get("sample") or ""
        ev = (r.get("event") or "").strip().lower()
        v = (r.get("verdict") or "").strip().lower()
        if sid in S.by_id and ev in ("reassortment", "recombination") and v in ("supported", "not_supported", "inconclusive"):
            out[(sid, ev)] = (v, (r.get("method") or "")[:60])
    return out, bool(rows)


def _hits(S):
    h = []
    for r in _reassort_rows(S):
        if r.get("flag") == "candidate_reassortant":
            h.append((S.sid_of(r["sample"]), "reassortment", ""))
    for seg, rr in _recomb(S).items():
        for r in rr:
            if r.get("flag") == "candidate_recombinant":
                h.append((S.sid_of(r["sample"]), "recombination", seg))
    merged: dict = {}                                    # one hit per sample and event; a verdict covers all its segments
    for sid, ev, seg in h:
        merged.setdefault((sid, ev), []).append(seg)
    return [(sid, ev, "+".join(x for x in segs if x)) for (sid, ev), segs in merged.items()]


def p_val_status(S):
    pid, title = "val_status", "Read-level validation of screen hits"
    cap = "Screen hits and what is known about them. A hit counts as confirmed only when a laboratory validation record says so."
    hits = _hits(S)
    if not _reassort_rows(S) and not _recomb(S):
        return not_assessed(pid, title, "needs the reassortment or recombination screens (15_evolution)", "step: tree and evolution", cap)
    val, have_file = _validation(S)
    c = Counter()
    for sid, ev, _ in hits:
        c[val.get((sid, ev), ("not validated", ""))[0]] += 1
    order = ["supported", "not_supported", "inconclusive", "not validated"]
    names = {"supported": "supported by reads", "not_supported": "not supported by reads", "inconclusive": "inconclusive", "not validated": "not validated (no read-level record)"}
    rows = [{"label": names[k], "value": c[k], "n": c[k]} for k in order if c.get(k)]
    if not rows:
        rows = [{"label": "no screen hits", "value": 0, "n": 0}]
    return ok(pid, title, cap, type="ev_bars", rows=rows, table=table_of(["Status", "Screen hits"], [[r["label"], r["value"]] for r in rows]),
              note=("A validation file was found (15_evolution/read_validation.tsv)." if have_file else
                    "No validation record exists: this pipeline writes no read-level evidence, so every hit is 'screen hit, not confirmed'. To record the lab's checks, add 15_evolution/read_validation.tsv with columns sample_id, event (reassortment or recombination), verdict (supported, not_supported or inconclusive) and method."))


def p_val_detail(S):
    pid, title = "val_detail", "Screen hits with their validation status"
    cap = "Every screen hit, anonymous. No clinical data are attached."
    hits = _hits(S)
    if not _reassort_rows(S) and not _recomb(S):
        return not_assessed(pid, title, "needs the reassortment or recombination screens (15_evolution)", "step: tree and evolution", cap)
    val, _ = _validation(S)
    rows = [[S.label(sid), ev, seg, *(val.get((sid, ev), ("not validated", ""))), ] for sid, ev, seg in sorted(hits, key=lambda t: (t[1], S.label(t[0])))]
    return ok(pid, title, cap, type="table", table=table_of(["Sample", "Event screened", "Segment", "Validation", "Method recorded"], rows), empty_text="No screen hits.")


def p_val_howto(S):
    pid, title = "val_howto", "How to check a screen hit"
    cap = "What a laboratory should run before calling anything a reassortant or a recombinant. GenoSuv does not do these checks."
    h = len(_hits(S))
    blocks = [
        {"h": "Reassortment (segments from different parents)", "items": [
            "Map the sample's reads back to its own S and L consensus and to the nearest relatives of each segment; the discordance must be carried by reads of this sample, not by one poor assembly.",
            "Rule out a mixed infection and sample or index mix-up: check minor-allele patterns on both segments and the index-hopping rate of the run.",
            "Rebuild each segment tree with support values and compare topology at supported nodes only.",
        ]},
        {"h": "Recombination (mosaic within a segment)", "items": [
            "Inspect read pairs that span the putative breakpoint: pairs and soft-clips should show both parents on the same reads, not only in the consensus.",
            "Re-run a dedicated method (RDP5 or GARD) on the alignment and compare breakpoints.",
            "Re-assemble the region de novo and check that one contig carries both parents' variants.",
        ]},
        {"h": "Before reporting", "items": [f"This run has {h} screen hit(s) awaiting such a check. Record each check in 15_evolution/read_validation.tsv so the dashboard can show it."]},
    ]
    return ok(pid, title, cap, type="ev_text", blocks=blocks)


# ================================================================= tab 6: clinical correlates (descriptive)
def _outcome_of(r) -> str:
    v = str(r.get("outcome", "") or "").strip()
    return "Unknown" if C.blank(v) else v.capitalize()


def p_clin_outcome(S):
    pid, title = "clin_outcome", "iSNV burden by outcome"
    cap = "Median and interquartile range of passing iSNVs per sample, by recorded outcome, for samples in the analysis. Descriptive: no test. Groups below k are pooled."
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = S.analysis
    if len(A) < max(10, S.k):
        return insufficient(pid, title, len(A), max(10, S.k), "samples in the analysis", cap)
    by = defaultdict(list)
    for s in A:
        by[_outcome_of(S.by_id[s])].append(S.burden(s))
    kept, pooled, _ = pool_small({g: len(v) for g, v in by.items()}, S.k)
    rows = [[g, n, round(float(np.median(by[g])), 1), f"{_quant(by[g], 25):.0f} to {_quant(by[g], 75):.0f}"] for g, n in sorted(kept.items(), key=lambda t: -t[1])]
    if pooled:
        rows.append([f"Other outcomes (each below {S.k}, pooled)", pooled, "", ""])
    riba = Counter(str(S.summary[s].get("ribavirin_exposed", "unknown")) for s in A)
    return ok(pid, title, cap, type="table", table=table_of(["Outcome", "Samples", "Median iSNVs", "Interquartile range"], rows),
              note="Outcomes among sequenced patients reflect who was referred, tested and sequenced; nothing here is adjusted. Ribavirin exposure (which can itself raise diversity) is recorded as yes for %s of %d samples." % (mask(riba.get("yes", 0), S.k) if riba.get("yes") else 0, len(A)))


def p_clin_ct(S):
    pid, title = "clin_ct", "iSNV burden by viral load (Ct)"
    cap = "Samples in the analysis grouped by Ct quartile: median passing iSNVs per band. Higher Ct means lower viral load. Descriptive; bands below k are pooled."
    na = _need_isnv(S, pid, title, cap)
    if na:
        return na
    A = S.analysis
    field = next((f for f in ("ct_gpc", "ct_l") if sum(1 for s in A if num(S.by_id[s].get(f)) is not None) >= max(12, 4 * S.k)), None)
    if not field:
        return insufficient(pid, title, sum(1 for s in A if num(S.by_id[s].get("ct_gpc")) is not None), max(12, 4 * S.k), "samples in the analysis with a Ct value", cap)
    pts = [(num(S.by_id[s].get(field)), S.burden(s)) for s in A if num(S.by_id[s].get(field)) is not None]
    cuts = np.percentile([p[0] for p in pts], [25, 50, 75])
    band = lambda ct: int(np.searchsorted(cuts, ct, side="right"))                      # noqa: E731
    by = defaultdict(list)
    for ct, b in pts:
        by[band(ct)].append(b)
    names = [f"Ct up to {cuts[0]:.1f}", f"Ct {cuts[0]:.1f} to {cuts[1]:.1f}", f"Ct {cuts[1]:.1f} to {cuts[2]:.1f}", f"Ct above {cuts[2]:.1f}"]
    kept, pooled, hidden = pool_small({i: len(v) for i, v in by.items()}, S.k)
    rows = [[names[i], n, round(float(np.median(by[i])), 1)] for i, n in sorted(kept.items())]
    if pooled:
        rows.append([f"Other bands (pooled, below {S.k})", pooled, ""])
    rho = _spearman([p[0] for p in pts], [p[1] for p in pts])
    return ok(pid, title, cap, type="table", table=table_of(["Viral-load band", "Samples", "Median iSNVs"], rows),
              note=f"Ct field: {'GPC' if field == 'ct_gpc' else 'L'}. Spearman rank correlation of Ct with burden: {rho:.2f} (n = {len(pts)}). Ct and depth move together (a higher Ct usually means fewer reads), so this mostly restates the depth effect shown on the iSNV tab.")


def p_clin_context(S):
    pid, title = "clin_context", "Clinical context of screen hits"
    cap = "Deliberately not shown."
    n = len(_hits(S))
    blocks = [{"h": "Why there is no table of hits by outcome, age or place", "items": [
        f"This run has {n} screen hit(s). With so few rows, any clinical attribute would identify a person, and the hits are unconfirmed.",
        "If a hit is confirmed by reads, the laboratory can describe it with the restricted key (dashboard_id_map.tsv) under its own approvals.",
    ]}]
    return ok(pid, title, cap, type="ev_text", blocks=blocks)


# ================================================================= tab 7: limitations
def p_loss(S):
    pid, title = "loss_accounting", "Sample-loss accounting"
    cap = "How many samples remain at each step before the iSNV analysis. Lab-operational counts (not pooled)."
    if not S.rows:
        return not_assessed(pid, title, "needs the sample table (11_summary/sample_table.tsv)", "step: summary", cap)
    tot = len(S.rows)
    withd = sum(1 for s in S.by_id if S.depth.get(s))
    one = sum(1 for s in S.by_id if S.passing_segs(s))
    allg = len(S.gated)
    tab = sum(1 for s in S.gated if s in S.summary)
    anyv = sum(1 for s in S.analysis if S.burden(s) > 0)
    steps = [("Samples sequenced", tot), ("With mapping depth", withd), (f"At least {S.min_depth}x in one segment", one), (f"At least {S.min_depth}x in every segment", allg),
             ("... and an iSNV table", tab), ("... and at least one passing iSNV", anyv)]
    return ok(pid, title, cap, type="ev_bars", rows=[{"label": l, "value": v, "n": v} for l, v in steps], table=table_of(["Step", "Samples"], [[l, v] for l, v in steps]),
              note="Samples without mapping depth had no usable reads, were not mapped, or the mapping statistics were not written.")


def p_stringency(S):
    pid, title = "filter_stringency", "Filter settings used"
    cap = "The limits this run applied to every candidate call. Operational defaults, not validated cut-offs."
    P = S.R.params
    items = [["Minimum depth at the site", f"{S.min_depth}x" + ("" if "isnv_min_depth" in P else " (default; params_used.json had no value)")],
             ["Minimum minor allele frequency", f"{S.min_af:.1%}" + ("" if "isnv_min_af" in P else " (default)")],
             ["Minimum base quality counted", str(S.min_bq) + ("" if "isnv_min_baseq" in P else " (default)")],
             ["Fewest reads carrying the variant", "5 (fixed in the code)"], ["Strand bias", "rejected when Fisher p < 0.001 on forward versus reverse reads (fixed in the code)"],
             ["Majority alleles", "alleles at 50 % or more are consensus differences, not minor variants (fixed in the code)"],
             ["Caller", "bcftools call -mv -A: a consensus caller that rarely reports alleles at 3 to 10 %, so recall at low frequency is unvalidated"]]
    return ok(pid, title, cap, type="ev_kv", items=items, table=table_of(["Setting", "Value used"], items),
              note="The shipped defaults are 100x, 3 % and base quality 20. Counts at lower limits are mostly noise (the module's own warning).")


def p_can(S):
    pid, title = "can_say", "What this analysis can and cannot say"
    cap = "Numbers are this run's own."
    n, g, a = len(S.rows), len(S.gated), len(S.analysis)
    hits = len(_hits(S))
    blocks = [
        {"h": "It can say", "items": [
            f"{g} of {n} samples reached {S.min_depth}x in every segment, and which kinds of sample were left out.",
            "How many minor-variant calls survived each filter, and how burden relates to depth.",
            f"Which samples the reassortment and recombination screens flagged ({hits} so far), as leads for confirmation.",
        ]},
        {"h": "It cannot say", "items": [
            "That any minor variant is real within-host diversity, or that a patient had a mixed infection.",
            "That any sample is a reassortant or a recombinant: no read-level evidence is produced by this pipeline.",
            "Anything about samples below the depth gate, or about low-frequency variants the caller does not report.",
            f"Whether burden relates to outcome or viral load beyond description (analysis set: {a} samples; no tests).",
        ]},
    ]
    return ok(pid, title, cap, type="ev_text", blocks=blocks)


def p_followup(S):
    pid, title = "followup", "Suggested follow-up"
    cap = "Suggestions only; the laboratory decides."
    nl = len([s for s in S.by_id if S.passing_segs(s) is not None and s not in S.gated])
    blocks = [{"h": "If you need within-host results", "items": [
        f"{nl} sequenced samples fall short of {S.min_depth}x in at least one segment: deeper sequencing or re-capture would add them.",
        "Sequence replicates of the same extract: variants seen in both are far less likely to be errors.",
        "Use an amplicon or hybrid-capture protocol with unique molecular identifiers if minor variants are the main aim.",
    ]}, {"h": "For screen hits", "items": ["Run the checks on the Validation tab and record the result in 15_evolution/read_validation.tsv."]}]
    return ok(pid, title, cap, type="ev_text", blocks=blocks)


# ================================================================= assembly
def _kpis(S, funcs_status):
    n = len(S.rows)
    hits = len(_hits(S))
    val, _ = _validation(S)
    confirmed = sum(1 for (sid, ev), (v, _) in val.items() if v == "supported")
    passed = sum(1 for r in S.calls if r["status"] == "PASS")
    ks = {"samples": kpi("Samples sequenced", n),
          "gate": kpi(f"At {S.min_depth}x in every segment", f"{len(S.gated)} of {n}" if S.have_depth else "n/a", "depth gate" if S.have_depth else "no mapping depth"),
          "isnv": kpi("Passing iSNVs", f"{passed:,}" if S.have_isnv else "n/a", "all samples" if S.have_isnv else "no iSNV table"),
          "hits": kpi("Screen hits", hits, "not confirmed"),
          "val": kpi("Confirmed by reads", confirmed, "from the validation file" if val else "no validation record")}
    return ks


def build(R, **opts) -> dict:
    S = _E(R, **opts)
    shared: dict = {}
    L = S.lin()

    def tree(_s):
        return lineage.p_tree(L, shared)

    funcs = [("depth_gate", p_depth), ("gate_breakdown", p_gate_breakdown), ("gate_bias", p_gate_bias),
             ("isnv_burden", p_burden), ("isnv_spectrum", p_spectrum), ("isnv_cascade", p_cascade), ("isnv_segments", p_segments), ("isnv_density", p_density), ("isnv_capture", p_capture), ("isnv_load", p_load_diversity), ("isnv_floor", p_noise_floor), ("isnv_linkage", p_linkage),
             ("_tree", tree), ("tanglegram", lambda s: lineage.p_tangle(L, shared)), ("segment_concordance", lambda s: lineage.p_concord_matrix(L)),
             ("reassort_flags", p_reassort_flags), ("reassort_hits", p_reassort_table),
             ("recomb_flags", p_recomb_flags), ("recomb_table", p_recomb_table), ("recomb_map", p_recomb_map),
             ("val_status", p_val_status), ("val_detail", p_val_detail), ("val_howto", p_val_howto),
             ("clin_outcome", p_clin_outcome), ("clin_ct", p_clin_ct), ("clin_context", p_clin_context),
             ("loss_accounting", p_loss), ("filter_stringency", p_stringency), ("can_say", p_can), ("followup", p_followup)]
    panels = {}
    for pid, fn in funcs:
        panels[pid] = _safe(fn, pid, pid.replace("_", " ").capitalize())(S)
    panels.pop("_tree", None)
    ks = _kpis(S, panels)
    tabs = [
        {"id": "gate", "title": "1 · Depth gate", "kpis": [ks["samples"], ks["gate"]], "panels": ["depth_gate", "gate_breakdown", "gate_bias"]},
        {"id": "isnv", "title": "2 · iSNV burden", "kpis": [ks["isnv"]], "panels": ["isnv_burden", "isnv_spectrum", "isnv_cascade", "isnv_segments", "isnv_density", "isnv_capture", "isnv_load", "isnv_floor", "isnv_linkage"]},
        {"id": "reassort", "title": "3 · Reassortment", "kpis": [ks["hits"]], "panels": ["tanglegram", "segment_concordance", "reassort_flags", "reassort_hits"]},
        {"id": "recomb", "title": "4 · Recombination", "kpis": [], "panels": ["recomb_flags", "recomb_map", "recomb_table"]},
        {"id": "validation", "title": "5 · Read-level validation", "kpis": [ks["val"]], "panels": ["val_status", "val_detail", "val_howto"]},
        {"id": "clinical", "title": "6 · Clinical correlates", "kpis": [], "panels": ["clin_outcome", "clin_ct", "clin_context"]},
        {"id": "limits", "title": "7 · Limitations", "kpis": [], "panels": ["loss_accounting", "filter_stringency", "can_say", "followup"]},
    ]
    pack = C.pack_payload("evolution", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["strip"] = [ks[k] for k in ("samples", "gate", "isnv", "hits", "val")]
    pack["cats"] = L.cats
    pack["cat_name"] = L.cat_name
    pack["curated"] = L.curated
    pack["shared"] = shared
    pack["kpis"] = {"n": len(S.rows), "gated": len(S.gated), "hits": len(_hits(S))}
    pack["exploratory"] = EXPLORATORY
    return pack


# the framework finds this module through dashboard.OPTIONAL_PACK_MODULES and registers the pack
PACK = {"kind": "evolution", "build": build, "js": "pack_evolution.js"}
