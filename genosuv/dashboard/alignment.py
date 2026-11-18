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
    """A 95% interval for a share. One implementation, in common, so every pack agrees."""
    return C.wilson(pos, total)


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
        self._refs = None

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
        refs = self._refs = {}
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

    def reference_for(self, seg):
        """The reference sequence this segment's tracks were classified against, or '' when there is none."""
        self._load()
        return (self._refs or {}).get(seg, "")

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


def _run_labels(S) -> dict:
    """sample -> 'Run 1..n'. A sequencing run name can identify a laboratory's work and a date; the number
    carries everything these panels need, which is only that two samples were on the same run."""
    order, labels = [], {}
    for r in S.rows:
        run = str(r.get("sequencing_run", "") or r.get("sequencing_platform", "") or "").strip()
        if run and run not in order:
            order.append(run)
    numbers = {name: f"Run {i}" for i, name in enumerate(sorted(order), start=1)}
    for r in S.rows:
        run = str(r.get("sequencing_run", "") or r.get("sequencing_platform", "") or "").strip()
        if run:
            labels[r["sample_id"]] = numbers[run]
    return labels


def p_discordant(S):
    """Q12: the laboratory said there was plenty of virus, and sequencing still did not read it."""
    pid, title = "al_discordant", "Plenty of virus by PCR, little genome recovered"
    cap = ("Samples whose Ct says the target was abundant but whose genome was poorly recovered, counted by what the "
           "evidence map says went wrong. A laboratory question, not a contradiction.")
    gate_ct, gate_rec = 30.0, USABLE
    reasons = Counter()
    eligible = 0
    for r in S.rows:
        ct = C.num(r.get("ct_l"))
        if ct is None:
            ct = C.num(r.get("ct_gpc"))
        if ct is None or ct >= gate_ct:
            continue
        eligible += 1
        rec = S.recovered(r["sample_id"])
        if rec is not None and rec >= gate_rec:
            continue
        sample = r["sample_id"]
        # The evidence classes say which kind of loss it was; without a track, only that there is no genome.
        track = next((t[sample] for t in S.tracks.values() if sample in t), None)
        if track is None:
            reasons["no genome was produced at all"] += 1
            continue
        row = posmap.summarise({sample: track})[0]
        if row["absent"] > row["masked"] and (row["truncated_5prime"] or row["truncated_3prime"]):
            reasons["the genome stops short at one or both ends"] += 1
        elif row["masked"] >= row["length"] * 0.2:
            reasons["long unread stretches inside the genome"] += 1
        elif row["ambiguous"] >= row["length"] * 0.05:
            reasons["too many ambiguous positions"] += 1
        else:
            reasons["partly read, with no single dominant reason"] += 1
    if eligible < max(2 * S.k, 10):
        return not_assessed(pid, title, f"needs a Ct value and a measured genome for the same samples, with at least {max(2 * S.k, 10)} "
                            f"samples under Ct {gate_ct:.0f}", "sample metadata", cap)
    total = sum(reasons.values())
    if not total:
        return ok(pid, title, cap, type="bars", rows=[], unit="samples",
                  table=table_of(["Why the genome was poor", "Samples"], []),
                  note=f"None of the {eligible} sample(s) under Ct {gate_ct:.0f} failed to reach a usable genome. Where the laboratory found plenty "
                       "of target, sequencing read it.")
    kept, pooled, hidden = C.pool_small(dict(reasons), S.k)
    rows = [[lab, n] for lab, n in sorted(kept.items(), key=lambda kv: -kv[1])]
    if pooled:
        rows.append(["Other reasons, pooled", pooled])
    return ok(pid, title, cap, type="bars", rows=[{"label": r[0], "mean": r[1], "se": None, "n": r[1]} for r in rows], unit="samples",
              table=table_of(["Why the genome was poor", "Samples"], rows),
              note=f"{total} of {eligible} sample(s) under Ct {gate_ct:.0f} did not reach {gate_rec:.0%} of the genome. The reason comes from the evidence map, "
                   f"not from a guess: a genome that stops short is a different problem from one full of holes. Reasons carried by fewer than k={S.k} samples are "
                   "pooled. A high Ct is not needed to explain a poor genome; this panel is about the cases where it cannot.")


def p_segments(S):
    """Q14: each segment against its own assay, and which segments were recovered alone."""
    pid, title = "al_segments", "Do the two PCR targets and the two segments agree?"
    cap = "For each segment, the share of samples that recovered it, by the Ct of the assay that targets it; and how often one segment came without the other."
    assay_of = {"S": "ct_gpc", "L": "ct_l"}
    segs = [s for s in S.R.segments if s in assay_of]
    if len(segs) < 2:
        return not_assessed(pid, title, "needs a pathogen with two segments, each with its own Ct column (ct_gpc for S, ct_l for L)",
                            "sample metadata", cap)
    rows, tab = [], []
    for seg in segs:
        pairs = []
        for r in S.rows:
            band = _ct_band(C.num(r.get(assay_of[seg])))
            got = C.num(r.get(f"completeness_{seg}"))
            if band and got is not None:
                pairs.append((band, got))
        for _, _, label in CT_BANDS:
            got = [v for b, v in pairs if b == label]
            if len(got) < S.k:
                continue
            hits = sum(1 for v in got if v >= USABLE)
            lo, hi = _wilson(hits, len(got))
            value = 100 * hits / len(got)
            rows.append({"label": f"{seg}, Ct {label}", "value": value, "lo": min(100 * lo, value), "hi": max(100 * hi, value), "n": len(got)})
            tab.append([seg, f"Ct {label}", len(got), hits, round(value, 1), f"{100 * lo:.1f} to {100 * hi:.1f}"])
    # One segment without the other: the count that says the two assays and the two libraries disagree.
    only = Counter()
    for r in S.rows:
        have = {seg: (C.num(r.get(f"completeness_{seg}")) or 0) >= USABLE for seg in segs}
        if all(have.values()):
            only["both segments"] += 1
        elif any(have.values()):
            only[", ".join(seg for seg in segs if have[seg]) + " only"] += 1
        else:
            only["neither segment"] += 1
    if not rows:
        return insufficient(pid, title, 0, S.k, f"no segment has a Ct band holding at least k={S.k} samples", cap)
    pair_rows = [[lab, (n if n >= S.k or n == 0 else f"<{S.k}")] for lab, n in sorted(only.items(), key=lambda kv: -kv[1])]
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit=f"% recovering that segment ({USABLE:.0%} called)",
              table=table_of(["Segment", "Ct band", "Samples", "Recovered", "Share %", "95% interval"], tab),
              pairs=table_of(["Segments recovered", "Samples"], pair_rows),
              note="Each segment is read against the Ct of the assay that targets it, so the comparison is like for like. If one segment recovers far better at "
                   "the same Ct, the difference is in the library or the capture, not in how much virus the laboratory found. Segment counts below k are withheld.")


def p_batch(S):
    """Q23 and Q17: is recovery a property of the run or of the time, and do near-identical genomes share a run?"""
    pid, title = "al_batch", "Is recovery a run effect or a time effect?"
    cap = ("Share of samples reaching a usable genome, by sequencing run and by quarter, with Wilson intervals. Runs are "
           "numbered, never named.")
    labels = _run_labels(S)
    by_run, by_period = defaultdict(list), defaultdict(list)
    for r in S.rows:
        rec = S.recovered(r["sample_id"])
        if rec is None:
            continue
        usable = rec >= USABLE
        if r["sample_id"] in labels:
            by_run[labels[r["sample_id"]]].append(usable)
        month = C.month_of(r.get("collection_date") or r.get("sequencing_date"))
        if month:
            by_period[C.period_of(month, "quarter")].append(usable)
    rows, tab = [], []
    for group, store, kind in (("run", by_run, "Run"), ("period", by_period, "Quarter")):
        for label in sorted(store):
            vals = store[label]
            if len(vals) < S.k:
                continue
            hits = sum(1 for v in vals if v)
            lo, hi = _wilson(hits, len(vals))
            value = 100 * hits / len(vals)
            rows.append({"label": label, "value": value, "lo": min(100 * lo, value), "hi": max(100 * hi, value), "n": len(vals), "group": kind})
            tab.append([kind, label, len(vals), hits, round(value, 1), f"{100 * lo:.1f} to {100 * hi:.1f}"])
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2, f"fewer than two runs or quarters hold at least k={S.k} samples with a measured genome", cap)

    # Q17: do near-identical genomes share a sequencing run more often than chance? A contamination question,
    # answered as one number with a permutation p, never as a list of samples or plates.
    assort = None
    if labels:
        for seg, tracks, seqs in S.segment_rows():
            m = S.pair_matrix(seg)
            names = m["names"]
            idx = [i for i, n in enumerate(names) if n in labels]
            close = [(i, j) for a, i in enumerate(idx) for j in idx[a + 1:] if m["ok"][i][j] and m["diffs"][i][j] <= 1]
            if len(close) < S.k:
                continue
            same = sum(1 for i, j in close if labels[names[i]] == labels[names[j]])
            rng = np.random.default_rng(7)
            pool = [labels[names[i]] for i in idx]
            null = []
            for _ in range(500):
                shuffled = list(rng.permutation(pool))
                pos = {names[i]: shuffled[a] for a, i in enumerate(idx)}
                null.append(sum(1 for i, j in close if pos[names[i]] == pos[names[j]]))
            pval = (1 + sum(1 for v in null if v >= same)) / (len(null) + 1)
            assort = {"segment": seg, "pairs": len(close), "same_run": same,
                      "expected": round(float(np.mean(null)), 1), "p": round(float(pval), 4)}
            break
    note = (f"Runs are numbered in name order, so no laboratory or date appears. A run or quarter with fewer than k={S.k} samples is not shown. "
            "A difference between runs is a laboratory question; a difference between quarters can be either the laboratory or the specimens.")
    if assort:
        note += (f" Of {assort['pairs']} near-identical pair(s) on segment {assort['segment']}, {assort['same_run']} were on the same run against "
                 f"{assort['expected']} expected by chance (permutation p = {assort['p']}). More than expected is a reason to check for carry-over "
                 "between wells; it is not evidence of contamination on its own.")
    else:
        note += " There were too few near-identical pairs to ask whether they share a run."
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit=f"% reaching a usable genome ({USABLE:.0%} called)",
              table=table_of(["Grouping", "Group", "Samples", "Usable genomes", "Share %", "95% interval"], tab),
              assortativity=assort, note=note)


def p_mixed(S):
    """Q22: positions the consensus called as a change, where reads still support the reference."""
    pid, title = "al_mixed", "Where the consensus call is not the whole story"
    cap = ("Positions called as a difference from the reference where a minority of reads still support the reference, "
           "from the within-host variant step. Counted per genome, never listed per position.")
    calls = S.R.tsv("16_isnv/isnv_calls.tsv")
    if not calls:
        return not_assessed(pid, title, "needs the within-host variant step (16_isnv/isnv_calls.tsv), which is what records the reads behind a call",
                            "step: within-host variants", cap)
    per_sample = Counter()
    seen = set()
    for row in calls:
        sample = str(row.get("sample", "") or "")
        if not sample:
            continue
        seen.add(sample)
        if str(row.get("status", "")).upper() != "PASS":
            continue
        if str(row.get("reason", "")) == "reference_supporting_minor_allele":
            per_sample[sample] += 1
    if len(seen) < S.k:
        return insufficient(pid, title, len(seen), S.k, f"fewer than k={S.k} genomes have a within-host variant table", cap)
    bands = [("None", 0, 1), ("1 to 4", 1, 5), ("5 to 19", 5, 20), ("20 or more", 20, 10 ** 9)]
    counts = Counter()
    for sample in seen:
        n = per_sample.get(sample, 0)
        counts[next(lab for lab, lo, hi in bands if lo <= n < hi)] += 1
    kept, pooled, hidden = C.pool_small(dict(counts), S.k)
    rows = [[lab, kept[lab]] for lab, _, _ in bands if lab in kept]
    if pooled:
        rows.append(["Other bands, pooled", pooled])
    total = sum(per_sample.values())
    return ok(pid, title, cap, type="bars", rows=[{"label": r[0], "mean": r[1], "se": None, "n": r[1]} for r in rows],
              unit="genomes", table=table_of(["Positions with reference support", "Genomes"], rows),
              note=f"{len(seen)} genome(s) have a variant table; {total} position(s) in all were called as a difference while a minority of reads still read the "
                   "reference. A few such positions are ordinary; many in one genome point at a mixture, a contaminated well or a poorly resolved region, and the "
                   f"consensus there should not be read as certain. Bands below k={S.k} genomes are pooled.")


def p_reference_bias(S):
    """Q24: does the reference we chose make some lineages look further away than others?"""
    pid, title = "al_reference", "Does the choice of reference flatter some lineages?"
    cap = "Identity to the reference by lineage, over positions each genome called. A reference closer to one lineage makes the others look more divergent."
    field, curated = S.R.lineage_field()
    rows, tab = [], []
    for seg, tracks, _ in S.segment_rows():
        by_group = defaultdict(list)
        for sample, track in tracks.items():
            row = posmap.summarise({sample: track})[0]
            if row["called"] < 500:
                continue                                           # too little read to compare identity honestly
            group = str(S.by_sample.get(sample, {}).get(field, "") or "").strip()
            by_group[group or "Unassigned"].append(row["identity_to_reference"])
        kept, pooled, hidden = C.pool_small({g: len(v) for g, v in by_group.items()}, S.k)
        rng = np.random.default_rng(13)
        for group in sorted(kept):
            vals = np.asarray(by_group[group], float)
            boots = np.median(rng.choice(vals, size=(400, len(vals)), replace=True), axis=1)
            lo, hi = np.percentile(boots, [2.5, 97.5])
            rows.append({"label": f"{seg}: {group}", "value": float(100 * np.median(vals)),
                         "lo": float(100 * lo), "hi": float(100 * hi), "n": len(vals)})
            tab.append([seg, group, len(vals), round(float(100 * np.median(vals)), 3), round(float(100 * lo), 3), round(float(100 * hi), 3)])
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2, f"fewer than two groups have at least k={S.k} genomes with enough sequence read to compare", cap)
    spread = max(r["value"] for r in rows) - min(r["value"] for r in rows)
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="% identical to the reference",
              table=table_of(["Segment", ("Lineage" if curated else "Reference group"), "Genomes", "Median identity %", "Low", "High"], tab),
              note=f"Identity spans {spread:.2f} percentage points between the groups shown. A group further from the reference is not more variable: it is "
                   "further from the one sequence everything here is measured against, which moves distances, the diversity track and anything built on them. "
                   "Re-anchoring to a second reference is the way to test it, and needs a reference you supply."
                   + ("" if curated else " These are nearest-reference groups, not curated lineages."))


def p_oligo_windows(S):
    """Q13: before asking whether the primers match, ask whether the genomes could read where they sit."""
    pid, title = "al_oligo", "Could the genomes even read the PCR target sites?"
    cap = ("For each primer and probe, how many genomes read its whole window, and how many of those differ from it. "
           "A window nobody could read is not a matching window.")
    rows_in = S.R.tsv("09_assays/assay_oligo_mismatches.tsv")
    if not rows_in:
        return not_assessed(pid, title, "needs the assay step and an oligo table of your own (settings assay_table / primer and probe sequences), "
                            "which is what says where the PCR targets sit", "setting: assay table", cap)
    per_oligo = {}
    for r in rows_in:
        key = (str(r.get("assay", "")), str(r.get("oligo", "")), str(r.get("role", "")), str(r.get("segment", "")))
        got = per_oligo.setdefault(key, {"readable": 0, "unreadable": 0, "mismatched": 0, "three_prime": 0, "total": 0})
        got["total"] += 1
        unknown = C.num(r.get("n_unknown"))
        mism = C.num(r.get("mismatches"))
        if unknown is None or unknown > 0:
            got["unreadable"] += 1
            continue                                               # a window with unread bases cannot be scored for mismatches
        got["readable"] += 1
        if mism:
            got["mismatched"] += 1
        if C.num(r.get("n_unknown_3prime")) or 0:
            got["three_prime"] += 1
    rows, tab = [], []
    for (assay, oligo, role, seg), got in sorted(per_oligo.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        if got["total"] < S.k:
            continue
        lo, hi = _wilson(got["readable"], got["total"])
        value = 100 * got["readable"] / got["total"]
        label = f"{assay} {oligo}" + (f" ({role})" if role else "")
        rows.append({"label": label, "value": value, "lo": min(100 * lo, value), "hi": max(100 * hi, value), "n": got["total"]})
        mism = got["mismatched"]
        tab.append([assay, oligo, role, seg, got["total"], got["readable"], round(value, 1),
                    (mism if (mism == 0 or mism >= S.k) else f"<{S.k}")])
    if not rows:
        return insufficient(pid, title, len(per_oligo), S.k, f"no oligo window was looked at in at least k={S.k} genomes", cap)
    worst = min(rows, key=lambda r: r["value"])
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="% of genomes that read the whole window",
              table=table_of(["Assay", "Oligo", "Role", "Segment", "Genomes", "Read the whole window", "Share %", "Genomes differing"], tab),
              note=f"The least readable window is {worst['label']}, read in full by {worst['value']:.0f}% of the genomes looked at. A mismatch count is only "
                   "meaningful over genomes that read the window, so the two columns belong together: a window that is rarely readable tells you nothing "
                   "reassuring about the assay, and a mismatch share computed over a handful of readable genomes is a small number dressed as a rate. "
                   "The mismatch counts themselves, the 3' weighting and the predicted effect on detection are in the assay pack; this panel adds only "
                   f"what the coverage evidence says about whether those windows could be seen. Mismatch counts below k={S.k} are withheld.")


def p_carrier_distance(S):
    """Q19: are the genomes carrying a marker close to each other, or scattered through the set?"""
    pid, title = "al_carriers", "Are carriers of a marker related to each other?"
    cap = ("Median difference between two carriers of the same drug-target marker, against the difference between a "
           "carrier and a non-carrier, over shared callable positions.")
    sites = S.R.tsv("30_amr/amr_sites.tsv")
    if not sites:
        return not_assessed(pid, title, "needs the drug-target screen (step amr, 30_amr), which is what says who carries a marker",
                            "step: antiviral target sites (30_amr)", cap)
    segs = S.segment_rows()
    if not segs:
        return not_assessed(pid, title, "needs an alignment per segment from the tree step", "step: alignment and tree", cap)
    carriers = defaultdict(set)
    readable = defaultdict(set)
    for r in sites:
        sample, marker, state = str(r.get("sample", "")), str(r.get("marker_id", "")), str(r.get("state", ""))
        if not sample or not marker or state == "uncallable":
            continue
        readable[marker].add(sample)
        if state in ("marker_alt", "variant", "other_variant"):
            carriers[marker].add(sample)
    rows, tab = [], []
    rng = np.random.default_rng(23)
    for marker in sorted(carriers):
        have = carriers[marker]
        if len(have) < S.k:
            continue
        for seg, tracks, _seqs in segs:
            m = S.pair_matrix(seg)
            names = m["names"]
            idx_c = [i for i, n in enumerate(names) if n in have]
            idx_o = [i for i, n in enumerate(names) if n in readable[marker] and n not in have]
            if len(idx_c) < S.k or len(idx_o) < S.k:
                continue
            within = [int(m["diffs"][i][j]) for a, i in enumerate(idx_c) for j in idx_c[a + 1:] if m["ok"][i][j]]
            across = [int(m["diffs"][i][j]) for i in idx_c for j in idx_o if m["ok"][i][j]]
            if len(within) < S.k or len(across) < S.k:
                continue
            obs = float(np.median(across) - np.median(within))
            # Permutation: keep the pairs, shuffle which genomes are carriers. A difference that survives this
            # is a difference in who the carriers are, not in how many of them there are.
            pool = idx_c + idx_o
            null = []
            for _ in range(400):
                perm = list(rng.permutation(pool))
                c, o = set(perm[:len(idx_c)]), set(perm[len(idx_c):])
                w = [int(m["diffs"][i][j]) for a, i in enumerate(sorted(c)) for j in sorted(c)[a + 1:] if m["ok"][i][j]]
                x = [int(m["diffs"][i][j]) for i in c for j in o if m["ok"][i][j]]
                if w and x:
                    null.append(float(np.median(x) - np.median(w)))
            pval = ((1 + sum(1 for v in null if v >= obs)) / (len(null) + 1)) if null else None
            rows.append({"label": f"{marker} ({seg})", "value": obs, "lo": None, "hi": None, "n": len(have)})
            tab.append([marker, seg, len(have), len(readable[marker]) - len(have),
                        round(float(np.median(within)), 1), round(float(np.median(across)), 1),
                        round(obs, 1), ("" if pval is None else round(pval, 4))])
    if not rows:
        return insufficient(pid, title, len(carriers), S.k,
                            f"no marker has at least k={S.k} carriers and k={S.k} readable non-carriers with enough shared sequence to compare", cap)
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="extra differences to a non-carrier",
              table=table_of(["Marker", "Segment", "Carriers", "Non-carriers", "Median within carriers",
                              "Median carrier to non-carrier", "Difference", "Permutation p"], tab),
              note="A positive difference means carriers are closer to each other than to non-carriers, which is consistent with the change having arisen once "
                   "and spread; a difference near zero is consistent with it arising repeatedly. The permutation keeps the genomes and the distances fixed and "
                   "shuffles who counts as a carrier, so it asks only whether the carriers sit together. It is not a test of the marker's effect, it says nothing "
                   f"about resistance, and markers with fewer than k={S.k} carriers are not shown. The number of separate origins is counted on the tree in the "
                   "drug-target page; this panel is the distance view of the same question.")


def p_callrisk(S):
    """A6: what the reference sequence itself says about where coverage will fail."""
    pid, title = "al_callrisk", "Which stretches are likely to be hard to read, and why"
    cap = ("A model of callability against the reference sequence itself: GC content, the longest homopolymer "
           "and distance from the ends. The prediction is a hint about where to expect trouble, never a measurement.")
    from .. import callrisk
    segs = S.segment_rows()
    if not segs:
        return not_assessed(pid, title, "needs an alignment per segment from the tree step", "step: alignment and tree", cap)
    results, tab = [], []
    refused = []
    for seg, tracks, seqs in segs:
        reference = S.reference_for(seg)
        if not reference:
            refused.append(f"{seg}: no reference sequence to read features from")
            continue
        bins = [dict(b) for b in posmap.site_matrix(tracks, bin_size=50)]
        got = callrisk.run({"reference": reference, "bins": bins})
        if got["status"] != "ok":
            refused.append(f"{seg}: {got['need']}")
            continue
        results.append({"segment": seg, **got})
        for name, field in (("GC content", "gc"), ("Longest homopolymer", "homopolymer"), ("Within 500 bases of an end", "near_edge")):
            coef = got["coefficients"][field]
            tab.append([seg, name, coef["coef"], coef["odds_ratio"],
                        ("rises" if coef["coef"] > 0 else "falls"), got["bins"], got["risky"],
                        got["calibration"]["mean_absolute_error"]])
    if not results:
        return insufficient(pid, title, 0, 1, "; ".join(refused) or "no segment could be modelled", cap)
    worst = []
    for r in results:
        risky = sorted((row for row in r["rows"] if row["risk"] != "low"), key=lambda row: row["predicted"])[:5]
        for row in risky:
            worst.append([r["segment"], f"{row['start']}-{row['end']}", round(100 * row["observed"], 1),
                          round(100 * row["predicted"], 1), row["risk"], row["gc"], row["homopolymer"],
                          "yes" if row["near_edge"] else "no"])
    note = ("Fitted on this run's own evidence map, so it describes this protocol rather than sequencing in general. "
            "The observed share is what happened and is on every row beside the prediction; the prediction is a reason "
            "to check a site before trusting a count there, never a reason to discount what was actually read. ")
    for r in results:
        cal = r["calibration"]
        note += (f"Segment {r['segment']}: {r['bins']} bin(s), {r['risky']} predicted harder than most, "
                 f"average error {100 * cal['mean_absolute_error']:.1f} percentage points. ")
    if refused:
        note += "Not modelled: " + "; ".join(refused) + ". "
    note += "Exploratory."
    return ok(pid, title, cap, type="table",
              table=table_of(["Segment", "Feature", "Coefficient", "Odds ratio", "Callability", "Bins", "Predicted hard", "Mean error"], tab),
              worst=table_of(["Segment", "Stretch", "Observed % read", "Predicted % read", "Risk", "GC", "Longest homopolymer", "Near an end"], worst),
              segments=[{"segment": r["segment"], "rows": r["rows"], "calibration": r["calibration"]} for r in results],
              note=note)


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
                           ("al_discordant", "Plenty of virus by PCR, little genome recovered", p_discordant),
                           ("al_segments", "Do the two PCR targets and the two segments agree?", p_segments),
                           ("al_batch", "Is recovery a run effect or a time effect?", p_batch),
                           ("al_mixed", "Where the consensus call is not the whole story", p_mixed),
                           ("al_reference", "Does the choice of reference flatter some lineages?", p_reference_bias),
                           ("al_oligo", "Could the genomes even read the PCR target sites?", p_oligo_windows),
                           ("al_carriers", "Are carriers of a marker related to each other?", p_carrier_distance),
                           ("al_callrisk", "Which stretches are likely to be hard to read, and why", p_callrisk),
                           ("al_limits", "What these comparisons cannot say", p_limits)):
        panels[pid] = _guard(fn, pid, title)(S)
    genomes = sum(len(t) for t in S.tracks.values())
    tabs = [
        {"id": "coverage", "title": "1 · Coverage truth",
         "question": "At each position of the reference, which genomes can actually speak to it, and where are they lost?",
         "informs": "Shows whether a conserved-looking stretch is really conserved or simply unread, and where sequencing needs work.",
         "limit": "Masked and missing positions are excluded everywhere on this page; they are never counted as agreement with the reference.",
         "kpis": [C.kpi("Genomes with a track", genomes), C.kpi("Usable genomes", S.ready["ready"], f"at least {USABLE:.0%} called")],
         "panels": ["al_coverage", "al_usable", "al_diversity", "al_callrisk", "al_batch", "al_mixed"]},
        {"id": "pcr", "title": "2 · PCR against sequencing",
         "question": "Does the laboratory's PCR result predict what sequencing recovered, and where do the two disagree?",
         "informs": "Separates a sample problem from a sequencing problem, and points at identity checks when the two disagree.",
         "limit": "Ct depends on specimen and assay as well as on the amount of virus; these are associations in the sequenced set.",
         "kpis": [], "panels": ["al_ct_recovery", "al_result_usable", "al_discordant", "al_segments", "al_oligo"]},
        {"id": "relatedness", "title": "3 · Relatedness",
         "question": "How closely are these genomes related over the positions they share, and how stable are the groups that form?",
         "informs": "Can inform which genomes to look at together; it cannot establish a transmission link.",
         "limit": "Distances are computed only over positions both genomes called, and pairs without enough shared sequence are refused.",
         "kpis": [], "panels": ["al_neighbours", "al_clusters", "al_within_between", "al_reference", "al_carriers", "al_limits"]},
    ]
    pack = C.pack_payload("alignment", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["tier"] = "public"
    pack["strip"] = [C.kpi("Genomes with a track", genomes), C.kpi("Usable genomes", S.ready["ready"]),
                     C.kpi("Segments", len(S.tracks)), C.kpi("Samples", len(S.rows))]
    return pack


PACK = {"kind": "alignment", "build": build, "js": "pack_alignment.js"}
