"""Reference-anchored coverage and relatedness (public tier).

Three questions this pack exists to answer, which no other page answers honestly:

1. **At each reference position, which genomes genuinely cover it?** Everything else on every dashboard rests
   on this. A position a genome never read is not agreement with the reference: it is nothing.
2. **Does the PCR result predict what sequencing recovered?** The laboratory already measured how much virus
   was there; comparing that with recovery separates a sequencing problem from a sample problem.
3. **How closely are genomes related, over the positions they actually share?** A SNP distance computed across
   masked positions is an artefact, so a pair without enough shared callable sequence is refused rather than
   called close.

Nothing here claims transmission. Two genomes being identical is consistent with many stories, including the
same source, a shared chain, and chance; the panels say so.
"""
from __future__ import annotations

from collections import Counter, defaultdict

import numpy as np

from .. import genomes, posmap
from . import common as C
from .common import insufficient, not_assessed, ok, table_of

TITLE = "Coverage truth and relatedness"
MIN_GENOMES = 3
CT_BANDS = ((0, 25, "under 25"), (25, 30, "25 to 29"), (30, 35, "30 to 34"), (35, 100, "35 and above"))
USABLE = 0.9

RULES = [
    ("An unread position is not agreement", "Every count here is over positions a genome actually called. A masked, ambiguous or missing position is "
     "excluded from both sides of a comparison: it is never a match and never a difference."),
    ("Distances are descriptive", "A SNP distance says how two sequences differ. It does not show who infected whom, and it cannot by itself establish an "
     "outbreak, a source or a chain of transmission."),
    ("Recovery is not biology", "How much of a genome was recovered depends on the specimen, the protocol and the run as much as on the virus. Read these "
     "panels as laboratory evidence first."),
    ("Small groups are pooled", "Places, periods and clusters below the small-cell limit are pooled, so a withheld cell is not zero."),
]


def _wilson(pos, total):
    if not total:
        return None, None
    z, p = 1.96, pos / total
    den = 1 + z * z / total
    mid = (p + z * z / (2 * total)) / den
    half = z * ((p * (1 - p) / total + z * z / (4 * total * total)) ** .5) / den
    return max(0.0, mid - half), min(1.0, mid + half)


def _ct_band(value):
    v = C.num(value)
    if v is None or v >= 40:
        return None
    for lo, hi, label in CT_BANDS:
        if lo <= v < hi:
            return label
    return None


class _S:
    """Genomes, their per-position evidence, and the sample table rows that go with them."""

    def __init__(self, R):
        self.R = R
        self.k = R.k
        self.rows = R.table
        self.by_sample = {r["sample_id"]: r for r in self.rows}
        self.summary = R.tsv("31_posmap/posmap_summary.tsv")
        self.site_matrix_rows = R.tsv("31_posmap/posmap_site_matrix.tsv")
        self.pairs = R.tsv("31_posmap/posmap_neighbours.tsv")
        self.ready = R.genome_ready()
        self._seqs = None
        self._tracks = None

    def _load(self):
        """Read the alignments once: the sequences the comparisons need, and the evidence track per genome.

        The position-map step writes the same tracks to the run folder, and this pack used to stop here when
        it found them, which left the relatedness panels with nothing to compare. The step's own aggregates
        are the source for the coverage counts; the sequences still have to be read to compare genomes.
        """
        if self._tracks is not None:
            return
        self._seqs, self._tracks = {}, {}
        from ..seqio import read_fasta
        refs = {}
        for path in self.R.glob("07_phylo/*.aln.fasta"):
            seg = path.name.split(".")[0]
            seqs = read_fasta(str(path))
            if len(seqs) < 2:
                continue
            names = list(seqs)
            ref_name = next((n for n in names if genomes.is_reference_id(n)), names[0])
            refs[seg] = seqs[ref_name]
            per = {}
            for name, seq in seqs.items():
                if name == ref_name:
                    continue                                       # the reference is the frame, not a genome being compared
                per[name.split("|")[0]] = seq
            self._seqs[seg] = per
            self._tracks[seg] = posmap.classify(refs[seg], per)

    @property
    def tracks(self) -> dict:
        self._load()
        return self._tracks or {}

    @property
    def seqs(self) -> dict:
        self._load()
        return self._seqs or {}

    def segment_rows(self):
        """[(segment, tracks, sequences)] for every segment with enough genomes to say anything."""
        return [(seg, t, self.seqs.get(seg, {})) for seg, t in self.tracks.items() if len(t) >= MIN_GENOMES]

    def pair_matrix(self, seg):
        """The pairwise comparison for one segment, computed once and shared by every panel that needs it."""
        if not hasattr(self, "_matrix"):
            self._matrix = {}
        if seg not in self._matrix:
            self._matrix[seg] = posmap.pair_matrix(self.tracks.get(seg, {}), self.seqs.get(seg, {}))
        return self._matrix[seg]

    def recovered(self, sample) -> float | None:
        """The largest share of any segment this sample called."""
        best = None
        for seg in self.R.segments:
            v = C.num(self.by_sample.get(sample, {}).get(f"completeness_{seg}"))
            if v is not None:
                best = v if best is None else max(best, v)
        if best is None:
            for seg, tracks in self.tracks.items():
                t = tracks.get(sample)
                if t:
                    rows = posmap.summarise({sample: t})
                    best = rows[0]["called_share"] if best is None else max(best, rows[0]["called_share"])
        return best


def p_coverage(S):
    pid, title = "al_coverage", "Which positions the genomes could actually read"
    cap = "For each stretch of the reference, how many genomes called it, and how many masked it or stopped before it."
    segs = S.segment_rows()
    if not segs:
        return not_assessed(pid, title, "needs an alignment per segment from the tree step, or the position-map step", "step: alignment and tree", cap)
    charts, tab = [], []
    for seg, tracks, _ in segs:
        bins = posmap.site_matrix(tracks, bin_size=max(10, (max(t["length"] for t in tracks.values()) // 120) or 10))
        n = len(tracks)
        rows = [{"start": b["start"], "end": b["end"], "called": round(b["called"] / max(1, n * b["positions"]), 4),
                 "masked": round(b["masked"] / max(1, n * b["positions"]), 4),
                 "absent": round(b["absent"] / max(1, n * b["positions"]), 4)} for b in bins]
        charts.append({"segment": seg, "genomes": n, "bins": rows})
        worst = min(rows, key=lambda r: r["called"]) if rows else None
        if worst:
            tab.append([seg, n, f"{worst['start']}-{worst['end']}", round(100 * worst["called"], 1),
                        round(100 * float(np.mean([r['called'] for r in rows])), 1)])
    return ok(pid, title, cap, type="covtrack", charts=charts,
              table=table_of(["Segment", "Genomes", "Least readable stretch", "Called there %", "Called on average %"], tab),
              note="A position counts as read only where a genome called a base. Masked means covered but not called; absent means the genome stops there. "
                   "Neither is agreement with the reference, and both are excluded from every comparison on this page.")


def p_usable(S):
    pid, title = "al_usable", "How many genomes are usable, and where the rest are lost"
    cap = "The same samples counted at each step, with the reason they drop out."
    rows = S.rows
    if not rows:
        return not_assessed(pid, title, "needs the sample table from the summary step", "step: sample summary", cap)
    recovered = {r["sample_id"]: S.recovered(r["sample_id"]) for r in rows}
    measured = [s for s, v in recovered.items() if v is not None]
    half = [s for s in measured if recovered[s] >= 0.5]
    usable = [s for s in measured if recovered[s] >= USABLE]
    reasons = Counter()
    for s, v in recovered.items():
        if v is None:
            reasons["no genome measured at all"] += 1
        elif v < 0.5:
            reasons["less than half the genome called"] += 1
        elif v < USABLE:
            reasons[f"called less than {USABLE:.0%} of the genome"] += 1
    steps = [{"label": "Samples", "n": len(rows)}, {"label": "A genome was measured", "n": len(measured)},
             {"label": "At least half called", "n": len(half)}, {"label": f"At least {USABLE:.0%} called (usable)", "n": len(usable)}]
    return ok(pid, title, cap, type="funnel", steps=steps, reasons=[{"label": k, "n": v} for k, v in reasons.most_common()],
              table=table_of(["Step", "Samples", "Lost here"], [[s["label"], s["n"], "" if i == 0 else steps[i - 1]["n"] - s["n"]] for i, s in enumerate(steps)]),
              note="Usable is an operational threshold for this run, not a validated cut-off. A sample counted here once is counted at the first step it fails.")


def p_ct_recovery(S):
    pid, title = "al_ct_recovery", "Does the PCR result predict what sequencing recovered?"
    cap = "Share of samples reaching a usable genome, by the Ct the laboratory measured. Binned, with Wilson 95% intervals; no sample appears as a point."
    pairs = []
    for r in S.rows:
        ct = C.num(r.get("ct_l"))
        if ct is None:
            ct = C.num(r.get("ct_gpc"))
        band = _ct_band(ct)
        rec = S.recovered(r["sample_id"])
        if band and rec is not None:
            pairs.append((band, rec))
    if len(pairs) < max(2 * S.k, 10):
        return not_assessed(pid, title, "needs a Ct value and a measured genome for the same samples", "sample metadata", cap)
    rows, tab = [], []
    for _, _, label in CT_BANDS:
        got = [rec for b, rec in pairs if b == label]
        if len(got) < S.k:
            continue
        hits = sum(1 for v in got if v >= USABLE)
        lo, hi = _wilson(hits, len(got))
        value = 100 * hits / len(got)
        # The interval always contains the estimate: floating point must not make a 100% share sit above its own bound.
        rows.append({"label": "Ct " + label, "value": value, "lo": min(100 * lo, value), "hi": max(100 * hi, value), "n": len(got)})
        tab.append(["Ct " + label, len(got), hits, round(100 * hits / len(got), 1), f"{100 * lo:.1f} to {100 * hi:.1f}"])
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2, f"fewer than two Ct bands hold at least k={S.k} samples", cap)
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit=f"% reaching a usable genome ({USABLE:.0%} called)",
              table=table_of(["Ct band", "Samples", "Usable genomes", "Share %", "95% interval"], tab),
              note="Ct is a laboratory measure of how much target was detected: a lower Ct means more virus. If recovery does not fall as Ct rises, the losses "
                   "are coming from the library or the run rather than from the amount of virus in the sample.")


def p_result_vs_usable(S):
    pid, title = "al_result_usable", "PCR result against a usable genome"
    cap = "How the recorded PCR result lines up with whether sequencing produced a usable genome."
    cells = Counter()
    for r in S.rows:
        result = str(r.get("result", "")).strip().upper()
        if result not in ("POSITIVE", "NEGATIVE"):
            continue
        rec = S.recovered(r["sample_id"])
        cells[(result, "usable" if (rec is not None and rec >= USABLE) else "not usable")] += 1
    if sum(cells.values()) < max(2 * S.k, 10):
        return not_assessed(pid, title, "needs a recorded PCR result and a measured genome for the same samples", "sample metadata", cap)
    rows = []
    for result in ("POSITIVE", "NEGATIVE"):
        total = cells[(result, "usable")] + cells[(result, "not usable")]
        if total < S.k:
            continue
        hits = cells[(result, "usable")]
        if hits and (hits < S.k or total - hits < S.k):
            rows.append([result.title(), total, f"<{S.k}", "", ""])
            continue
        lo, hi = _wilson(hits, total)
        rows.append([result.title(), total, hits, round(100 * hits / total, 1), f"{100 * lo:.1f} to {100 * hi:.1f}"])
    if not rows:
        return insufficient(pid, title, sum(cells.values()), 2 * S.k, "neither result group is large enough to show without a small cell", cap)
    return ok(pid, title, cap, type="table", table=table_of(["PCR result", "Samples", "Usable genomes", "Share %", "95% interval"], rows),
              note="A positive sample with no usable genome is a laboratory question, not a contradiction: the two assays measure different things and the "
                   "sequencing library can fail for its own reasons. A negative sample with a usable genome needs the sample's identity checked.")


def p_neighbours(S):
    pid, title = "al_neighbours", "How close is each genome to its nearest comparable relative?"
    cap = "Differences to the nearest genome, counted only over positions both genomes called. Pairs without enough shared sequence are not compared."
    segs = S.segment_rows()
    if not segs:
        return not_assessed(pid, title, "needs an alignment per segment from the tree step", "step: alignment and tree", cap)
    charts, tab, refused = [], [], 0
    for seg, tracks, seqs in segs:
        rows = posmap.neighbours(tracks, seqs, matrix=S.pair_matrix(seg))
        got = [r["nearest_differences"] for r in rows if r["nearest_differences"] is not None]
        refused += sum(1 for r in rows if r["nearest_differences"] is None)
        if len(got) < S.k:
            continue
        counts = Counter(got)
        bins = [{"label": str(v), "value": n} for v, n in sorted(counts.items())]
        charts.append({"segment": seg, "bins": bins, "n": len(got)})
        tab.append([seg, len(got), min(got), int(np.median(got)), max(got),
                    sum(1 for v in got if v == 0) if sum(1 for v in got if v == 0) >= S.k or sum(1 for v in got if v == 0) == 0 else f"<{S.k}"])
    if not charts:
        return insufficient(pid, title, 0, S.k, f"fewer than k={S.k} genomes have a comparable neighbour", cap)
    return ok(pid, title, cap, type="nndist", charts=charts,
              table=table_of(["Segment", "Genomes compared", "Closest", "Median", "Furthest", "With an identical neighbour"], tab),
              note=f"{refused} genome(s) had no comparable neighbour: too little sequence called in common. Identical genomes are consistent with a shared source, "
                   "with a chain of infections and with chance; this panel cannot tell those apart.")


def p_clusters(S):
    pid, title = "al_clusters", "How many groups form, and how much that depends on the threshold"
    cap = "Groups of genomes within a chosen number of differences, at several thresholds, with both linkage rules."
    segs = S.segment_rows()
    if not segs:
        return not_assessed(pid, title, "needs an alignment per segment from the tree step", "step: alignment and tree", cap)
    thresholds = [0, 1, 2, 5, 10]
    series, tab = [], []
    for seg, tracks, seqs in segs:
        if len(tracks) < max(S.k, MIN_GENOMES):
            continue
        for linkage in ("single", "complete"):
            points = []
            for t in thresholds:
                groups = posmap.clusters(tracks, seqs, threshold=t, linkage=linkage, matrix=S.pair_matrix(seg))
                big = [g for g in groups if len(g) >= 2]
                sizes = Counter(len(g) for g in big)
                # The size distribution is what the drill-down shows: counts of groups per size, with a size
                # whose group count is below k pooled, so no small set of people can be picked out.
                shown = [{"size": size, "groups": n} for size, n in sorted(sizes.items())]
                pooled = sum(x["groups"] for x in shown if x["groups"] < S.k and x["size"] >= S.k)
                dist = [x for x in shown if not (x["groups"] < S.k and x["size"] >= S.k)]
                points.append({"threshold": t, "groups": len(big), "largest": max((len(g) for g in big), default=0),
                               "singletons": sum(1 for g in groups if len(g) == 1),
                               "sizes": dist, "pooled_groups": pooled,
                               "in_groups": sum(len(g) for g in big)})
            series.append({"segment": seg, "linkage": linkage, "points": points})
            for p in points:
                tab.append([seg, linkage, p["threshold"], p["groups"], p["largest"] if p["largest"] >= S.k else (f"<{S.k}" if p["largest"] else 0), p["singletons"]])
    if not series:
        return insufficient(pid, title, 0, max(S.k, MIN_GENOMES), "too few comparable genomes to group", cap)
    return ok(pid, title, cap, type="clusterscan", series=series, thresholds=thresholds, start={"threshold": 2, "linkage": "single"},
              table=table_of(["Segment", "Linkage", "Threshold (differences)", "Groups of 2 or more", "Largest group", "Singletons"], tab),
              note="Single linkage joins genomes through intermediates, so it answers 'could these be connected'; complete linkage needs every pair inside a group "
                   "to be within the threshold, so it answers 'are these all alike'. If the number of groups moves sharply with the threshold, no single threshold "
                   "should be quoted. Group sizes below the small-cell limit are withheld.")


def p_withinbetween(S):
    pid, title = "al_within_between", "Are genomes from the same place more alike?"
    cap = "Median difference between genomes from the same state and between genomes from different states, over shared callable positions."
    segs = S.segment_rows()
    if not segs:
        return not_assessed(pid, title, "needs an alignment per segment from the tree step", "step: alignment and tree", cap)
    rows, tab = [], []
    for seg, tracks, seqs in segs:
        within, between = [], []
        m = S.pair_matrix(seg)
        names = m["names"]
        places = [str(S.by_sample.get(n, {}).get("state", "") or "").strip() for n in names]
        for i in range(len(names)):
            if not places[i]:
                continue
            for j in range(i + 1, len(names)):
                if not places[j] or not m["ok"][i][j]:
                    continue
                (within if places[i] == places[j] else between).append(int(m["diffs"][i][j]))
        if len(within) < S.k or len(between) < S.k:
            continue
        rng = np.random.default_rng(11)
        for label, vals in (("Same state", within), ("Different states", between)):
            arr = np.asarray(vals, float)
            boots = np.median(rng.choice(arr, size=(400, len(arr)), replace=True), axis=1)
            lo, hi = np.percentile(boots, [2.5, 97.5])
            rows.append({"label": f"{seg}: {label}", "value": float(np.median(arr)), "lo": float(lo), "hi": float(hi), "n": len(vals)})
            tab.append([seg, label, len(vals), round(float(np.median(arr)), 1), round(float(lo), 1), round(float(hi), 1)])
    if not rows:
        return insufficient(pid, title, 0, S.k, f"fewer than k={S.k} comparable pairs within or between places", cap)
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="differences between a pair of genomes",
              table=table_of(["Segment", "Pairs", "Comparisons", "Median differences", "Low", "High"], tab),
              note="Pairs, not genomes: one genome appears in many pairs, so these intervals are indicative. Sampling is uneven between places, which moves both "
                   "medians; this is a description of the sequenced set, not a measure of spread.")


def p_diversity(S):
    pid, title = "al_diversity", "Where along the genome do the genomes differ?"
    cap = "Per stretch of the reference, the share of readable genomes that differ from it."
    segs = S.segment_rows()
    if not segs:
        return not_assessed(pid, title, "needs an alignment per segment from the tree step", "step: alignment and tree", cap)
    charts, tab = [], []
    for seg, tracks, _ in segs:
        bins = posmap.site_matrix(tracks, bin_size=max(10, (max(t["length"] for t in tracks.values()) // 120) or 10))
        rows = [{"start": b["start"], "end": b["end"],
                 "value": round(b["called_alt"] / b["called"], 4) if b["called"] else None,
                 "called": b["called"]} for b in bins]
        charts.append({"segment": seg, "bins": rows})
        hot = sorted([r for r in rows if r["value"] is not None], key=lambda r: -r["value"])[:3]
        for r in hot:
            tab.append([seg, f"{r['start']}-{r['end']}", round(100 * r["value"], 2), r["called"]])
    if not tab:
        return insufficient(pid, title, 0, 1, "no stretch of the reference has readable genomes to compare", cap)
    return ok(pid, title, cap, type="covtrack", charts=[{"segment": c["segment"], "genomes": 0, "bins": [{"start": b["start"], "end": b["end"], "called": b["value"] or 0, "masked": 0, "absent": 0} for b in c["bins"]]} for c in charts],
              table=table_of(["Segment", "Most variable stretch", "Genomes differing %", "Readings there"], tab),
              note="The share is over genomes that called the position, so a poorly covered stretch is missing rather than conserved. Variation here is description, "
                   "not evidence of selection.")


def p_limits(S):
    pid, title = "al_limits", "What these comparisons cannot say"
    rows = [
        ["Transmission", "Genetic closeness is consistent with a shared source, a chain of infections and chance alike. Nothing here distinguishes them.",
         "Pair with field investigation before describing a link."],
        ["Outbreaks", "A group of similar genomes is a group of similar genomes. Calling it an outbreak needs case data this page does not hold.",
         "Compare with the case register and the investigation."],
        ["Thresholds", "Cluster membership moves with the threshold and with the linkage rule; both are shown for that reason.",
         "Quote the threshold with any cluster count, or quote the sensitivity curve."],
        ["Coverage", "Unread positions are excluded, so a poorly covered genome looks neither close nor far: it is refused instead.",
         "Read the number of comparable genomes beside any distance."],
        ["Reference choice", "Distances and variation are measured against one reference; a different reference moves which positions look unusual.",
         "Keep the reference fixed when comparing runs."],
    ]
    return ok(pid, title, "The limits of a reference-anchored comparison, stated beside its numbers.", type="table",
              table=table_of(["What", "Why", "What to do instead"], rows),
              note="These limits do not weaken with more genomes: more sequencing narrows intervals, it does not turn a distance into a transmission link.")


def _guard(fn, pid, title):
    def run(S):
        try:
            return fn(S)
        except Exception as e:                                     # noqa: BLE001 - a panel that cannot be computed says so
            return not_assessed(pid, title, f"the inputs could not be read ({type(e).__name__})", "step: alignment and tree")
    return run


def build(R, **opts) -> dict:
    S = _S(R)
    panels = {}
    for pid, title, fn in (("al_coverage", "Which positions the genomes could actually read", p_coverage),
                           ("al_usable", "How many genomes are usable, and where the rest are lost", p_usable),
                           ("al_ct_recovery", "Does the PCR result predict what sequencing recovered?", p_ct_recovery),
                           ("al_result_usable", "PCR result against a usable genome", p_result_vs_usable),
                           ("al_neighbours", "How close is each genome to its nearest comparable relative?", p_neighbours),
                           ("al_clusters", "How many groups form, and how much that depends on the threshold", p_clusters),
                           ("al_within_between", "Are genomes from the same place more alike?", p_withinbetween),
                           ("al_diversity", "Where along the genome do the genomes differ?", p_diversity),
                           ("al_limits", "What these comparisons cannot say", p_limits)):
        panels[pid] = _guard(fn, pid, title)(S)
    genomes = sum(len(t) for t in S.tracks.values())
    tabs = [
        {"id": "coverage", "title": "1 · Coverage truth",
         "question": "At each position of the reference, which genomes can actually speak to it, and where are they lost?",
         "informs": "Shows whether a conserved-looking stretch is really conserved or simply unread, and where sequencing needs work.",
         "limit": "Masked and missing positions are excluded everywhere on this page; they are never counted as agreement with the reference.",
         "kpis": [C.kpi("Genomes with a track", genomes), C.kpi("Usable genomes", S.ready["ready"], f"at least {USABLE:.0%} called")],
         "panels": ["al_coverage", "al_usable", "al_diversity"]},
        {"id": "pcr", "title": "2 · PCR against sequencing",
         "question": "Does the laboratory's PCR result predict what sequencing recovered, and where do the two disagree?",
         "informs": "Separates a sample problem from a sequencing problem, and points at identity checks when the two disagree.",
         "limit": "Ct depends on specimen and assay as well as on the amount of virus; these are associations in the sequenced set.",
         "kpis": [], "panels": ["al_ct_recovery", "al_result_usable"]},
        {"id": "relatedness", "title": "3 · Relatedness",
         "question": "How closely are these genomes related over the positions they share, and how stable are the groups that form?",
         "informs": "Can inform which genomes to look at together; it cannot establish a transmission link.",
         "limit": "Distances are computed only over positions both genomes called, and pairs without enough shared sequence are refused.",
         "kpis": [], "panels": ["al_neighbours", "al_clusters", "al_within_between", "al_limits"]},
    ]
    pack = C.pack_payload("alignment", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["tier"] = "public"
    pack["strip"] = [C.kpi("Genomes with a track", genomes), C.kpi("Usable genomes", S.ready["ready"]),
                     C.kpi("Segments", len(S.tracks)), C.kpi("Samples", len(S.rows))]
    return pack


PACK = {"kind": "alignment", "build": build, "js": "pack_alignment.js"}
