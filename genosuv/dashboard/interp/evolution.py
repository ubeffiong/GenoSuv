"""Interpretation entries for the evolution pack (workstream F: depth gate, within-host variants, reassortment and recombination screens).

Format: see genosuv/dashboard/interp/__init__.py. The 'how' texts follow genosuv/dashboard/evolution.py; setting values are shown live by the card.
"""
from __future__ import annotations

import re

from . import generic as G


def _rows(p):
    t = p.get("table") or {}
    cols = t.get("columns") or []
    return [dict(zip(cols, r)) for r in t.get("rows") or []]


def _n(x):
    return G.num(x)


def _note_stats(p, limit=1):
    """The panel's own note often carries computed numbers (median, n, Spearman rho...): reuse its first sentence that has a digit."""
    sents = re.split(r"(?<=[.!?])\s+", str(p.get("note") or ""))
    return [s.strip() for s in sents if re.search(r"\d", s)][:limit]


def _with_note(fn):
    def reading(p, ctx):
        out = fn(p, ctx) if fn else G.analyse(p.get("table") or {})["sentences"]
        return (list(out) + _note_stats(p))[:4]
    return reading


def r_depth(p, ctx):
    rows = _rows(p)
    inn = [r for r in rows if str(r.get("In analysis", "")).strip().lower() in ("yes", "true", "1")]
    return [f"{len(inn)} of {len(rows)} samples ({G.pct(len(inn) / len(rows)) if rows else '0%'}) have every segment at or above the depth setting and enter the analysis."] if rows else []


def r_bars_total(label):
    def f(p, ctx):
        rows = _rows(p)
        cols = (p.get("table") or {}).get("columns") or []
        vc = cols[1] if len(cols) > 1 else None
        vals = [(r.get(cols[0]), _n(r.get(vc))) for r in rows if vc and _n(r.get(vc)) is not None]
        tot = sum(v for _, v in vals)
        if not vals or tot <= 0:
            return [f"{len(rows)} rows."]
        top = max(vals, key=lambda t: t[1])
        ci = G.wilson(top[1], tot)
        return [f"{G.n_fmt(tot)} {label} in total; the largest group is '{top[0]}' with {G.n_fmt(top[1])} ({G.pct(top[1] / tot)}" + (f", 95% CI {G.pct(ci[0])} to {G.pct(ci[1])}" if ci and tot >= 10 else "") + ")."]
    return f


def r_cascade(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    tot = sum(_n(r.get(cols[1])) or 0 for r in rows)
    kept = next((r for r in rows if str(r.get(cols[0], "")).lower().startswith(("kept", "passed", "pass"))), None)
    out = [f"{G.n_fmt(tot)} candidate calls were considered; the filter chain rejected or kept them as shown."]
    if kept:
        out[0] = f"{G.n_fmt(_n(kept.get(cols[1])))} of {G.n_fmt(tot)} candidate calls ({G.pct((_n(kept.get(cols[1])) or 0) / tot) if tot else '0%'}) passed every filter."
    rej = [r for r in rows if r is not kept and (_n(r.get(cols[1])) or 0) > 0]
    if rej:
        top = max(rej, key=lambda r: _n(r.get(cols[1])) or 0)
        out.append(f"The most common first rejection was '{top.get(cols[0])}' ({G.n_fmt(_n(top.get(cols[1])))} calls).")
    return out


def r_segments(p, ctx):
    return [f"Segment {r.get('Segment')}: {G.n_fmt(_n(r.get('Passing iSNVs')))} passing iSNVs in {G.n_fmt(_n(r.get('Samples with at least one')))} samples, {r.get('Per sample per kb')} per sample per kb." for r in _rows(p)]


def r_hits(p, ctx):
    rows = _rows(p)
    return [f"{len(rows)} screen hit{'s' if len(rows) != 1 else ''} listed; each needs read-level and independent-tree checks before it is called anything."]


def r_val(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    tot = sum(_n(r.get(cols[1])) or 0 for r in rows)
    return [f"{G.n_fmt(tot)} screen hit{'s' if tot != 1 else ''} in total: " + "; ".join(f"{r.get(cols[0])} {G.n_fmt(_n(r.get(cols[1])))}" for r in rows) + "."] if rows else []


def r_clin(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    n = sum(_n(r.get("Samples")) or 0 for r in rows)
    return [f"{G.n_fmt(n)} samples in {len(rows)} group{'s' if len(rows) != 1 else ''}; the group medians range from {min((_n(r.get(cols[2])) for r in rows if _n(r.get(cols[2])) is not None), default='?')} to {max((_n(r.get(cols[2])) for r in rows if _n(r.get(cols[2])) is not None), default='?')} iSNVs."] if rows and len(cols) > 2 else []


PACK = {
    "why": "Minority variants, segment discordance and recombination are signals of within-host diversity and genome exchange that can matter for surveillance, but they are easily mimicked by error and bias.",
    "informs": "It can inform which samples and which checks to prioritise in the laboratory; nothing on this page confirms within-host evolution, reassortment or recombination.",
    "cautions": ["These are screens: a hit is a lead to check with reads and independent methods.", "Counts rise with depth and with capture or amplification bias.",
                 "Limits (depth, minor-allele fraction, base quality) are operational defaults, not validated cut-offs."],
}

ISNV_SETTINGS = ["isnv_min_depth", "isnv_min_af", "isnv_min_baseq"]
CAVEAT_ISNV = "Read errors, PCR and reverse-transcription errors and capture bias look like low-frequency variants; the counts cannot be read as within-host evolution or mixed infection."

# The research question each panel answers; the panel shows it under its title and the card opens with it.
QUESTIONS = {
    "tanglegram": "Do the segment trees of the same samples disagree enough to suggest reassortment?",
    "segment_concordance": "Do the segment-level calls of the same samples agree?",
    "depth_gate": "How deeply was each segment sequenced in each sample?",
    "gate_breakdown": "How many samples have the depth for a within-host analysis?",
    "gate_bias": "Are the samples excluded by the depth gate different from the ones kept?",
    "isnv_burden": "How much within-host variation does each sample carry?",
    "isnv_spectrum": "At what frequencies do the within-host variants sit?",
    "isnv_cascade": "Where were candidate within-host calls rejected, and why?",
    "isnv_segments": "Does within-host variation differ between the segments?",
    "isnv_density": "Where along the genome does the within-host variation fall?",
    "isnv_capture": "Does the within-host burden simply follow sequencing depth?",
    "isnv_load": "Is within-host diversity higher where the laboratory found more virus, once depth is held still?",
    "isnv_floor": "Is a minority variant above this laboratory's own background noise, and does any sample hold two infections?",
    "isnv_linkage": "Do the minority variants of a sample sit on the same reads, or on different ones?",
    "reassort_flags": "Does any sample's segments disagree enough to suggest reassortment?",
    "reassort_hits": "Which samples did the reassortment screen flag?",
    "recomb_flags": "Does any alignment show a recombination signal?",
    "recomb_table": "Which samples did the recombination screen flag?",
    "recomb_map": "Where along the genome do the supported recombination windows fall?",
    "val_status": "Do the reads support the hits the screens flagged?",
    "val_detail": "What does the read-level evidence say for each flagged hit?",
    "val_howto": "How should a flagged hit be checked before it is believed?",
    "clin_outcome": "Does within-host variation differ between the outcome groups?",
    "clin_ct": "Does within-host variation follow the amount of virus detected?",
    "clin_context": "What clinical context do the flagged samples have?",
    "loss_accounting": "How many samples were lost at each step of this analysis?",
    "filter_stringency": "Which filter settings produced these within-host calls?",
    "can_say": "What can this within-host analysis not establish?",
    "followup": "What would have to be done next to confirm any of these screens?",
}


ENTRIES = {
    "depth_gate": {
        "what": "The mean sequencing depth of each sample on each segment, against the depth the variant caller needs.",
        "why": "Minority variants can only be called where depth is high enough, so the analysis must be limited to samples that have it on every segment.",
        "how": ["Mean depth per segment comes from the mapping statistics of the reference each sample was mapped to; a sample enters the analysis when every segment is at or above the iSNV depth setting.",
                "Mean depth is a proxy: the caller applies the depth rule at each site."],
        "settings": ISNV_SETTINGS[:1],
        "significance": ["Samples above both dashed lines enter the analysis; the depth limit is an operational default, not a validated cut-off."],
        "informs": "It can inform how many samples the iSNV analysis can use and whether deeper sequencing is needed.",
        "cautions": ["A high mean depth can hide poorly covered stretches.", "Segments are never combined: a sample can pass on one and fail on the other.", "Rows are anonymous labels."],
        "reading": r_depth,
    },
    "gate_breakdown": {
        "what": "How many samples reach the depth setting on none, one or both segments.",
        "why": "To state plainly how much of the run the iSNV analysis can use.",
        "how": ["Each sample is placed in a group by the set of segments that reach the iSNV depth setting; counts are laboratory counts and are not pooled."],
        "settings": ISNV_SETTINGS[:1],
        "significance": ["Read the counts directly; the share in each group has no threshold."],
        "informs": "It can inform sequencing depth planning.",
        "cautions": ["Counts are about samples, not patients.", "Repeat libraries of the same case may be counted separately."],
        "reading": r_bars_total("samples"),
    },
    "gate_bias": {
        "what": "Whether samples left out of the analysis differ from those kept, by viral load, place and lineage.",
        "why": "If left-out samples are systematically different (for example higher Ct), the iSNV results describe only a subset.",
        "how": ["Samples kept and left out are compared descriptively: median and interquartile range of Ct, and counts by place and lineage; groups below the small-cell limit are pooled. No test is run."],
        "significance": ["A visible difference (for example a higher median Ct among left-out samples) suggests the analysed set is biased towards high viral load."],
        "informs": "It can inform how far the iSNV findings generalise.",
        "cautions": ["Descriptive only; no test is applied.", "Ct is assay-specific and not comparable across assays."],
        "reading": _with_note(None),
    },
    "isnv_burden": {
        "what": "The number of passing minor variants (iSNVs) per sample, for samples in the analysis.",
        "why": "To describe how much minor-variant signal there is and how it is distributed across samples.",
        "how": ["The variant caller's passing calls (depth, minor-allele fraction, base quality and strand rules) are counted per sample and grouped into bands; bands with fewer samples than the small-cell limit are pooled."],
        "settings": ISNV_SETTINGS,
        "significance": ["There is no threshold for 'high' burden; compare bands with the depth panel, since counts rise with depth."],
        "informs": "It can inform which samples to examine at read level if a minor variant is of interest.",
        "cautions": [CAVEAT_ISNV, "Counts depend on depth and capture."],
        "reading": _with_note(r_bars_total("samples")),
    },
    "isnv_spectrum": {
        "what": "How common the minor allele is within a sample, for passing calls, per segment.",
        "why": "Errors pile up at the lowest frequencies, while real mixtures spread more widely; the shape helps judge which is which.",
        "how": ["Passing calls from samples in the analysis are binned by minor-allele fraction (at or above the minimum fraction setting) and counted per segment; bins carried by fewer samples than the small-cell limit are not drawn."],
        "settings": ISNV_SETTINGS[1:2],
        "significance": ["A spectrum piled at the lowest frequencies is what error and bias look like; real minor variants also sit there, so it cannot separate them."],
        "informs": "It can inform whether the minimum fraction setting is sensible for this data.",
        "cautions": [CAVEAT_ISNV, "Segments are not merged."],
        "reading": _with_note(None),
    },
    "isnv_cascade": {
        "what": "Where candidate minor-allele calls were rejected, by the first filter that rejected them.",
        "why": "To show how much of the raw signal survives the filters and which filter does most of the work.",
        "how": ["Every candidate call the caller considered is counted under the FIRST filter, in the caller's order, that rejected it; calls that pass every filter are counted as kept. Counts include all samples, not only those in the analysis."],
        "settings": ISNV_SETTINGS,
        "significance": ["A large share rejected for depth means most signal is at sites with too little depth to judge."],
        "informs": "It can inform whether filters are too strict or too lax for this data.",
        "cautions": ["A call is counted under one filter even if several would reject it.", "The filter limits are operational defaults."],
        "reading": r_cascade,
    },
    "isnv_segments": {
        "what": "Passing iSNVs per sample per kilobase of each segment.",
        "why": "To compare the segments after allowing for their different lengths.",
        "how": ["Passing calls on each segment are divided by the number of samples in the analysis and by the segment's expected length in kilobases."],
        "settings": ISNV_SETTINGS,
        "significance": ["Differences between segments reflect depth and capture efficiency as well as biology; there is no threshold."],
        "informs": "It can inform whether one segment needs better capture or depth.",
        "cautions": ["Segments are never merged.", CAVEAT_ISNV],
        "reading": r_segments,
    },
    "isnv_density": {
        "what": "Where along each segment the passing iSNVs fall.",
        "why": "Clustered calls point to difficult regions (low complexity, probe or primer sites, mapping ambiguity) rather than to biology.",
        "how": ["Passing calls are counted in 40 bins along each segment using the coordinates of the reference each sample was mapped to; bins carried by fewer samples than the small-cell limit are left empty."],
        "settings": ISNV_SETTINGS,
        "significance": ["A bin with many calls from many samples is more likely a technical hotspot than a biological one."],
        "informs": "It can inform masking of difficult regions and primer or probe review.",
        "cautions": ["Coordinates are approximate across different references.", "Empty bins can be withheld, not zero."],
    },
    "isnv_load": {
        "what": "Median within-host variant count by Ct band, compared only inside bins of similar sequencing depth.",
        "why": "More virus in the specimen could mean more diversity to find, or simply more material to sequence. The two look identical unless depth is held still, so the comparison is made inside depth bins rather than across the whole run.",
        "how": ["Depth bins are the quartiles of the depths this run actually has, so the bins are not invented.",
                "A cell is shown only where the bin holds at least the small-cell limit of samples in that Ct band; a bin with one band cannot be read across and is reported as such.",
                "The note counts how many readable bins show higher burden at the lower Ct, rather than quoting a p-value from a comparison this design does not support."],
        "significance": ["Read across a row, never down a column: down a column mixes depth back in, which is the thing this panel exists to avoid."],
        "informs": "It can inform whether to treat burden differences between samples as biology or as sequencing effort.",
        "cautions": ["Even within a depth bin, a lower Ct means more target material and better odds of seeing a minority allele, so a difference is still partly detection.",
                     "Ct is assay-specific and not comparable between laboratories or targets.",
                     "Burden counts passing calls, which depends on the filters as much as on the sample."],
    },
    "isnv_floor": {
        "what": "Whether the control libraries can justify a minority-variant floor other than the 3% convention, and which samples carry a spectrum that looks like two populations rather than one.",
        "why": "A fixed 3% cut-off is a convention. In a deeply sequenced run it discards real variants; in a noisy one it lets artefacts through. Both failures land on drug-target sites, where a minority variant is the earliest thing worth noticing.",
        "how": ["A measured floor needs per-base observations from controls - every base looked at, not only the sites the caller nominated - because a rate computed from called sites is the average frequency of called variants, not a background rate.",
                "Where those observations are absent the convention stands and the panel says why, rather than reporting the wrong arithmetic.",
                "The mixture half needs only the called spectrum: one component is fitted against two and chosen by BIC, with the second claimed only when it sits well above the noise band.",
                "A sample sharing most of its minority alleles with a plate neighbour is reported as possible contamination instead, that being the cheaper explanation."],
        "significance": ["A flagged sample is a sample to look at, not a result. Read the number flagged against the number of samples with a variant table at all."],
        "informs": "It can inform which samples to treat as provisional, and whether a contamination check is due before reading a cluster.",
        "cautions": ["Within-host diversity of a single infection can mimic a weak mixture, which is why a weak one is not claimed.",
                     "Nothing here excludes a sample; the panel flags and says what to check.",
                     "The caller rarely reports alleles below about a tenth of the reads, so absence of a minority variant is not evidence of absence."],
    },
    "isnv_linkage": {
        "what": "For pairs of within-host variants that the same read or read pair covers: how many pairs are linked, exclusive, unresolved or untestable, by the kind of variant pair.",
        "why": "Minority variants that sit on the same reads fit one minority population; variants that never share reads fit different populations. Linkage is a first look at that, from reads alone.",
        "how": ["For each pair of variant sites, reads and read pairs covering both are counted in four groups (both minority alleles, either one, neither); a pair is linked or exclusive only with enough spanning reads and an exact test below the set level, and untestable when too few reads span both.",
                "Overlapping mates count once, reads with an indel at the site are not counted, and low mapping or base quality is skipped. Classes carried by fewer samples than the small-cell limit are pooled and small cells are withheld."],
        "settings": ISNV_SETTINGS[:2],
        "significance": ["Linked and exclusive are descriptive labels at a fixed exact-test level that is not corrected for the number of pairs; they are not a haplotype call. Two sets that are linked inside and exclusive of each other are a hypothesis."],
        "informs": "It can inform whether a deeper look at a sample (longer reads, a repeat library, a check for a second population) is worth doing.",
        "cautions": ["Only variants within one fragment can be tested, so distant variants are untestable, not unlinked.",
                     "Reads from one amplicon are not independent, and unmarked duplicates inflate the counts.",
                     "Checked on simulated reads only; no real reads."],
        "reading": _with_note(None),
    },
    "isnv_capture": {
        "what": "Passing iSNVs against mean depth, one point per sample and segment.",
        "why": "If burden climbs with depth, part of the count is detection power or capture bias, not biology.",
        "how": ["Each point pairs a sample's mean depth on a segment with its passing iSNV count; a Spearman rank correlation is computed per segment."],
        "settings": ISNV_SETTINGS[:1],
        "significance": ["A positive rank correlation fits detection power or capture bias; a value near zero does not rule them out."],
        "informs": "It can inform whether burden comparisons between samples need to be adjusted for depth.",
        "cautions": ["Correlation is not cause.", "Points are per sample and segment, so they are not independent."],
        "reading": _with_note(None),
    },
    "tanglegram": {
        "what": "The same genomes on each segment's tree, joined by lines; flagged genomes are in red.",
        "why": "Genomes whose two segments tell different stories are candidates for reassortment.",
        "how": ["Trees for both segments are drawn with matching genomes joined; the neighbour screen flags genomes whose closest relatives differ between segments, and a normalised Robinson-Foulds distance compares the two trees."],
        "significance": ["Both are screens: a high distance does not show reassortment, and an absence of flags does not rule it out."],
        "informs": "It can inform which genomes to check with read-level evidence.",
        "cautions": ["Poorly resolved trees produce false discordance.", "Genomes with a missing segment cannot be assessed."],
    },
    "segment_concordance": {
        "what": "The call on one segment against the call on the other, as a table.",
        "why": "Off-diagonal cells are genomes whose two segments fall in different groups.",
        "how": ["Each genome is counted in the cell for its call on the first segment (rows) and the second (columns); cells below the small-cell limit show '<k'."],
        "significance": ["Diagonal cells are agreement; off-diagonal cells are candidates to check; hidden cells are not zero."],
        "informs": "It can inform which genomes to check with independent trees.",
        "cautions": ["Totals are not shown so a hidden cell cannot be recovered.", "Mismatches can come from poor assembly or naming differences."],
    },
    "reassort_flags": {
        "what": "How many samples the neighbour screen flags, passes or cannot assess.",
        "why": "To summarise the reassortment screen across the run.",
        "how": ["For each sample the set of its closest relatives on one segment is compared with the set on the other (Jaccard overlap); low overlap flags the sample, and samples with too few close relatives are uninformative. Counts are genomic results and are not pooled."],
        "significance": ["A flag marks a sample whose relatives differ between segments; it is not a test."],
        "informs": "It can inform which samples to put through read-level checks.",
        "cautions": ["A sample with no close relatives in the data cannot be assessed.", "No hit is not evidence of no reassortment."],
        "reading": _with_note(r_bars_total("samples")),
    },
    "reassort_hits": {
        "what": "The samples the neighbour screen flagged, with the overlap of their relatives on each segment.",
        "why": "To give a short list for confirmation work.",
        "how": ["Lists samples whose close relatives differ between the two segments, with the Jaccard overlap and the screen's status; labels are anonymous."],
        "significance": ["A smaller overlap means the relatives differ more between segments."],
        "informs": "It can inform which samples to validate; nothing here confirms reassortment.",
        "cautions": ["Screen hits only.", "No hit is not evidence of no reassortment."],
        "reading": r_hits,
    },
    "recomb_flags": {
        "what": "How many samples the recombination screen flags, per segment.",
        "why": "To summarise the screen that looks for mosaic ancestry along a genome.",
        "how": ["For each sample, windows along the alignment are examined for the nearest relative; a sample with two supported windows that pick different, well-separated relatives is a hit, and a permutation check tests whether support for the two parents is localised along the genome."],
        "significance": ["The permutation p-value tests whether support for the two parents is localised, not whether recombination happened."],
        "informs": "It can inform which samples to check at read level and on independent alignments.",
        "cautions": ["It is a screen, not a confirmation.", "Poor alignments and short windows give false hits."],
        "reading": _with_note(r_bars_total("samples")),
    },
    "recomb_map": {
        "what": "Where the supported windows of each recombination hit fall along the alignment.",
        "why": "To see whether a hit's two parents switch at a consistent position.",
        "how": ["For each hit the start of each supported window is drawn, coloured by the relative it picked; only supported hits are drawn (at most 24)."],
        "significance": ["Window starts are not breakpoints; the breakpoint lies somewhere between two supported windows."],
        "informs": "It can inform where to look when validating a hit.",
        "cautions": ["Window length and step are not recorded in the result file, so only starts are shown.", "Not a breakpoint estimate."],
    },
    "recomb_table": {
        "what": "The samples with two supported windows that pick different relatives, with the permutation p-value and the informative sites.",
        "why": "To list recombination screen hits for validation.",
        "how": ["Reads the recombination screen's result file per segment and lists hits with supported windows, mosaic p-value and the number of informative sites."],
        "significance": ["A small mosaic p-value means support for the two parents is localised along the genome; with many samples screened, some small p-values arise by chance."],
        "informs": "It can inform which hits to validate.",
        "cautions": ["Screen hits only.", "Relatives that are study samples are anonymous labels."],
        "reading": r_hits,
    },
    "val_status": {
        "what": "What is known about each screen hit: validated, not validated or no record.",
        "why": "A hit counts as validated only if a laboratory record says so.",
        "how": ["Reads an optional validation file (15_evolution/read_validation.tsv); hits without a record are shown as not validated."],
        "significance": ["Only a laboratory validation record changes a hit's status."],
        "informs": "It can inform how many screen hits have been followed up.",
        "cautions": ["GenoSuv does not produce read-level validation.", "Only the verdict and method are shown, never free-text notes."],
        "reading": r_val,
    },
    "val_detail": {
        "what": "Every screen hit with its validation status.",
        "why": "To track follow-up of each hit.",
        "how": ["Lists hits from the reassortment and recombination screens with the validation verdict and method from the validation file, if there is one."],
        "significance": ["A hit has been validated only when its row says so."],
        "informs": "It can inform which hits still need checking.",
        "cautions": ["Labels are anonymous; no clinical data are attached.", "No record is not a negative result."],
        "reading": r_hits,
    },
    "val_howto": {
        "what": "A checklist of what a laboratory should run before calling anything a reassortant or recombinant.",
        "why": "GenoSuv screens but does not confirm; this states what confirmation needs.",
        "how": ["Static guidance listed with the page; nothing is computed."],
        "significance": ["Not applicable: this panel gives instructions, not values."],
        "informs": "It can inform the design of a validation step in the laboratory.",
        "cautions": ["It is general guidance, not a protocol for your assay."],
        "reading": lambda p, ctx: ["This panel is static guidance; it contains no data from the run."],
    },
    "clin_outcome": {
        "what": "The median and spread of passing iSNVs per sample by recorded outcome.",
        "why": "To check descriptively whether minor-variant burden differs by outcome.",
        "how": ["Samples in the analysis are grouped by outcome from the sample table; the median and interquartile range of passing iSNVs are shown per group; groups below the small-cell limit are pooled. No test is run."],
        "significance": ["Differences between medians are read with the group sizes and the spread; overlap in the interquartile ranges means the groups are not clearly different."],
        "informs": "It can inform whether the question merits a properly designed study.",
        "cautions": ["Outcomes among sequenced patients reflect who was referred, tested and sequenced; nothing is adjusted.", "Treatment and time of sampling are not accounted for.", "Small groups are pooled."],
        "reading": _with_note(r_clin),
    },
    "clin_ct": {
        "what": "Median passing iSNVs by viral-load (Ct) band.",
        "why": "Viral load and depth move together, so this shows how much burden follows viral load.",
        "how": ["Samples in the analysis are grouped by Ct quartile and the median passing iSNVs per band is shown; a Spearman rank correlation of Ct with burden is reported; bands below the small-cell limit are pooled."],
        "significance": ["A correlation near zero means no monotonic pattern in these samples; a non-zero one fits viral load, depth or detection power."],
        "informs": "It can inform whether burden needs adjusting for viral load.",
        "cautions": ["Ct is assay-specific and not comparable across assays.", "Correlation is not cause."],
        "reading": _with_note(r_clin),
    },
    "clin_context": {
        "what": "A note that screen hits are not joined to clinical data.",
        "why": "A hit is unvalidated and linking it to a patient's clinical data could mislead and identify.",
        "how": ["Deliberately empty: no clinical or outcome data are attached to screen hits."],
        "significance": ["Not applicable."],
        "informs": "It can inform data-handling decisions: confirm hits first, then consider linkage under governance.",
        "cautions": ["Linking unvalidated hits to patients risks harm."],
        "reading": lambda p, ctx: ["Screen hits are not joined to clinical data."],
    },
    "loss_accounting": {
        "what": "How many samples remain at each step before the iSNV analysis.",
        "why": "To show where samples were lost so the analysed set can be understood.",
        "how": ["Counts samples at each step: sequenced, with mapping depth, with every segment at the depth setting. These are laboratory counts and are not pooled."],
        "settings": ISNV_SETTINGS[:1],
        "significance": ["Read the drop between steps; there is no threshold."],
        "informs": "It can inform where in the laboratory or pipeline samples are lost.",
        "cautions": ["Samples without mapping depth had no usable reads, were not mapped or had no statistics written."],
        "reading": r_bars_total("samples"),
    },
    "filter_stringency": {
        "what": "The limits this run applied to every candidate minor-variant call.",
        "why": "iSNV counts depend entirely on these limits, so they must be stated with the results.",
        "how": ["Lists the depth, minor-allele fraction and base-quality settings read from the run's settings."],
        "settings": ISNV_SETTINGS,
        "significance": ["Counts at lower limits are mostly noise; changing a limit changes the counts."],
        "informs": "It can inform whether the limits suit your depth and library type.",
        "cautions": ["The limits are operational defaults, not validated cut-offs.", "Report the values with any iSNV count."],
        "reading": lambda p, ctx: [f"{len(_rows(p))} settings listed; see the table for the values used."],
    },
    "can_say": {
        "what": "What this page can and cannot say about within-host variation, reassortment and recombination.",
        "why": "To prevent over-reading screens and minor-variant counts.",
        "how": ["Static statements with numbers filled in from this run's own counts."],
        "significance": ["Not applicable: this panel states limits."],
        "informs": "It can inform how results from this page are worded in reports.",
        "cautions": ["Static guidance does not replace judgement about your data."],
        "reading": _with_note(lambda p, ctx: []),
    },
    "followup": {
        "what": "Suggested follow-up for the laboratory.",
        "why": "To turn screen results into concrete next checks.",
        "how": ["Static suggestions listed with the page."],
        "significance": ["Not applicable."],
        "informs": "It can inform the laboratory's next steps; the laboratory decides.",
        "cautions": ["Suggestions only."],
        "reading": lambda p, ctx: ["This panel lists suggestions; it contains no data from the run."],
    },
}
