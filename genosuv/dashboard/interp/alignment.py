"""Interpretation cards for the coverage-truth and relatedness pack."""
from __future__ import annotations

UNREAD = "A position a genome never called is excluded from both sides of every comparison here: it is neither agreement with the reference nor a difference."
NOT_TRANSMISSION = "Genetic closeness is consistent with a shared source, with a chain of infections and with chance. Nothing on this page distinguishes them."
LAB_FIRST = "How much of a genome is recovered depends on the specimen, the protocol and the sequencing run as much as on the virus."

PACK = {
    "why": "To put every later claim on a denominator that is real: which positions each genome can actually speak to, and which genomes can be compared at all.",
    "informs": "Can inform where sequencing needs work, whether a PCR result predicts recovery, and which genomes are worth looking at together.",
    "cautions": [UNREAD, NOT_TRANSMISSION, LAB_FIRST, "Sampling is uneven between places and periods, so every comparison describes the sequenced set."],
}

# The research question each panel answers. No analytic ships without one: the panel shows it under its
# title, the interpretation card opens with it, and a test fails a panel that has none.
QUESTIONS = {
    "al_coverage": "At each position of the reference, which genomes genuinely cover it, and where are the systematic holes?",
    "al_usable": "How many samples reach a usable genome, and at which step are the others lost?",
    "al_ct_recovery": "Does the PCR result predict how much genome sequencing recovered?",
    "al_result_usable": "Does the recorded PCR result line up with whether a usable genome was produced?",
    "al_neighbours": "How closely is each genome related to its nearest comparable relative?",
    "al_clusters": "Do the genomes form groups, and how much does that depend on the threshold and the linkage rule?",
    "al_within_between": "Are genomes from the same place more alike than genomes from different places?",
    "al_diversity": "Where along the genome do these samples differ from the reference?",
    "al_limits": "What can a reference-anchored comparison not establish?",
}


ENTRIES = {
    "al_coverage": {
        "what": "For each stretch of the reference, the share of genomes that called it, masked it, or stopped before it.",
        "why": "A stretch that looks conserved may simply be unread. This panel separates the two before anything else is read.",
        "how": ["Each genome is placed on the reference's coordinates and every position is classed: called, masked (covered but not called), ambiguous, a called deletion, or absent (outside the part that aligned).",
                "The bars are those classes as a share of the genomes, in bins across the reference.",
                "Stretches where fewer than half the genomes called the position are shaded."],
        "significance": ["A deep masked band is a depth problem; a wide absent band at an end is a truncated assembly.",
                         "Two different problems need two different fixes, which is why they are drawn apart.",
                         "A high called share does not make the calls correct; it makes them present."],
        "informs": "Can inform protocol or primer work on the stretches that fail, and tells you which regions any later analysis can use.",
        "cautions": [UNREAD, "The bins are drawn against one reference; a different reference shifts the coordinates."],
    },
    "al_usable": {
        "what": "How many samples reach a usable genome, and where the rest are lost.",
        "why": "It is the honest headline for a sequencing run, and it explains most of the empty panels elsewhere.",
        "how": ["Each sample is counted once, at the first step it fails.",
                "Recovery is the largest share any segment called for that sample.",
                "The usable threshold is an operational default for this run and is named in the caption."],
        "significance": ["A loss concentrated between 'measured' and 'half called' points at the library or the run, not at the analysis.",
                         "Moving the threshold moves the count: it is a working choice, not a validated cut-off."],
        "informs": "Can inform whether to re-sequence or to proceed with what is here.",
        "cautions": [LAB_FIRST],
    },
    "al_ct_recovery": {
        "what": "The share of samples reaching a usable genome in each band of PCR Ct values.",
        "why": "The laboratory already measured how much target was present; if recovery does not follow it, the problem is downstream of the sample.",
        "how": ["Samples are grouped into fixed Ct bands; the L target is used when present, otherwise GPC.",
                "Each band shows the share reaching the usable threshold, with a Wilson 95% interval, and bands below the small-cell limit are left out.",
                "No sample is drawn as a point, so no individual can be read off the chart."],
        "significance": ["A steady fall in recovery as Ct rises is the expected pattern: less target, less genome.",
                         "A flat line means the losses are in the library preparation or the run rather than in the amount of virus.",
                         "Recovery in the highest Ct band is the hardest to improve and the least worth chasing."],
        "informs": "Can inform a Ct cut-off for selecting samples to sequence, and whether protocol work would pay off.",
        "cautions": [LAB_FIRST, "Ct is instrument and assay specific: these bands are not comparable with another laboratory's.",
                     "Samples recorded as not detected are left out, which removes the weakest from the comparison."],
    },
    "al_result_usable": {
        "what": "How the recorded PCR result lines up with whether a usable genome was produced.",
        "why": "The two disagree in two different ways, and each points somewhere specific.",
        "how": ["A two-way count of result against whether the sample reached the usable threshold, with Wilson intervals.",
                "A cell below the small-cell limit is withheld rather than printed."],
        "significance": ["Positive without a genome is routine: the assays measure different things, and sequencing has its own failure modes.",
                         "Negative with a usable genome is not routine: it points at a sample mix-up, contamination, or a result entered against the wrong record."],
        "informs": "Can inform identity checks on the records that disagree.",
        "cautions": ["This counts records in this run's sample table, so a data-entry error looks the same as a laboratory one."],
    },
    "al_neighbours": {
        "what": "How many differences separate each genome from its nearest comparable relative.",
        "why": "It describes how tightly the sequenced set clusters, without asserting any link between cases.",
        "how": ["Differences are counted only over positions both genomes called.",
                "A pair without enough shared called sequence is not compared at all, and the number refused is reported.",
                "The chart counts genomes at each nearest-neighbour distance."],
        "significance": ["A spike at zero means identical genomes, which is where investigation starts and not where it ends.",
                         "A long tail means the set is diverse, or that coverage differs so much that only distant comparisons were possible.",
                         "Refused pairs are a coverage statement, not a biological one."],
        "informs": "Can inform which genomes to examine together alongside field information.",
        "cautions": [NOT_TRANSMISSION, UNREAD],
    },
    "al_clusters": {
        "what": "How many groups form at several thresholds, under both linkage rules.",
        "why": "A cluster count quoted without its threshold is not a result; this panel shows how much the answer depends on both choices.",
        "how": ["Single linkage joins genomes through intermediates; complete linkage requires every pair in a group to be within the threshold.",
                "Group sizes below the small-cell limit are withheld.",
                "Distances come from the shared-position comparison, so poorly covered genomes stay out."],
        "significance": ["A steep line means the grouping is unstable: say so rather than quoting one number.",
                         "Single and complete linkage answering differently means the group is a chain, not a tight set.",
                         "Thresholds here are operational defaults, not validated definitions of a cluster."],
        "informs": "Can inform which threshold, if any, is worth quoting for this data.",
        "cautions": [NOT_TRANSMISSION, "A group of similar genomes is not an outbreak until case data say so."],
    },
    "al_within_between": {
        "what": "The median number of differences between genomes from the same state and from different states.",
        "why": "It asks whether place explains any of the genetic structure, with the uncertainty shown.",
        "how": ["Every comparable pair is classed as same-place or different-place and the medians are bootstrapped.",
                "Pairs without enough shared called sequence are left out."],
        "significance": ["Overlapping intervals give no evidence of structure.",
                         "Pairs are not independent: one genome appears in many of them, so read the intervals as indicative.",
                         "Uneven sampling between places moves both medians."],
        "informs": "Can inform whether a geographic analysis is worth running at all.",
        "cautions": [NOT_TRANSMISSION, "Place is where a sample was recorded, not necessarily where the infection happened."],
    },
    "al_diversity": {
        "what": "Where along the reference the genomes differ from it, as a share of those that could read each stretch.",
        "why": "It shows which parts of the genome carry the variation, and keeps unread stretches from looking conserved.",
        "how": ["Per bin: genomes calling a different base, over genomes calling anything at all.",
                "Bins no genome could read carry no value rather than a zero."],
        "significance": ["A peak is a question, not a finding: it can be real variation, an alignment artefact or a region only a few genomes read.",
                         "Compare peaks with the coverage track above before reading anything into them."],
        "informs": "Can inform which regions to examine in detail, including primer and probe sites.",
        "cautions": [UNREAD, "Variation against one reference is not evidence of selection."],
    },
    "al_limits": {
        "what": "The limits of a reference-anchored comparison, beside its numbers.",
        "why": "Distances and clusters are the easiest numbers on any dashboard to over-read.",
        "how": ["Written from the rules this pack applies: shared-position comparison, the overlap gate, the small-cell limit and a fixed reference."],
        "significance": ["More sequencing narrows intervals; it does not turn a distance into a transmission link."],
        "informs": "Can inform how to describe relatedness in a report.",
        "cautions": [NOT_TRANSMISSION],
    },
}
