"""Interpretation cards for the overview and readiness landing pack."""
from __future__ import annotations

NOT_VALIDATION = "Available means a panel could be computed from this run's own files. It does not mean the result was validated on real data."

PACK = {
    "why": "To answer, before any chart is read, which analyses this run can actually support and what would unlock the rest.",
    "informs": "Can inform where to spend the next effort: an input to supply, a setting to switch on, or more sequencing.",
    "cautions": [NOT_VALIDATION, "A panel can be available and still be underpowered or exploratory; its own card says so."],
}

# The research question each panel answers. No analytic ships without one: the panel shows it under its
# title, the interpretation card opens with it, and a test fails a panel that has none.
QUESTIONS = {
    "genome_readiness": "How many samples are usable for genomic analysis, and where are the rest lost?",
    "pack_status": "How much of the planned analysis can this run actually support?",
    "next_steps": "Which single missing input or setting would unlock the most analysis?",
    "gate_sensitivity": "How much of the usable-genome count is the data, and how much is where the quality gate was drawn?",
}


ENTRIES = {
    "gate_sensitivity": {
        "what": "The number of usable genomes recomputed at several completeness and depth gates, with this run's gate marked.",
        "why": "The usable count is the denominator of nearly every other page, and it is a choice rather than a fact. Showing it at several gates is the cheapest honest way to say how much of a headline is the data and how much is where the line was drawn.",
        "how": ["The same readiness rule is applied at each gate; nothing else changes.",
                "The rule actually applied is stated, because a run whose sample table records no per-segment depth cannot have a depth gate applied to it.",
                "The panel reports the spread between the gates, not a recommended gate."],
        "significance": ["A count that barely moves rests on the data. A count that collapses between two neighbouring gates should always be quoted with its gate attached."],
        "informs": "It can inform which gate to quote alongside a headline, and whether a looser gate would change a conclusion.",
        "cautions": ["Relaxing the gate admits genomes with more unread positions; it does not add information, and it weakens every comparison downstream.",
                     "A gate that cannot be applied, because the column it needs is missing, leaves that part of the sweep flat for a reason that has nothing to do with the samples."],
    },
    "genome_readiness": {
        "what": "How many samples survive each step from the sample table to a genome usable for analysis.",
        "why": "Most empty panels in a surveillance dashboard come from one place: too few usable genomes. This shows where they are lost.",
        "how": ["Counted over one primary library per sample, so a repeat library is never counted twice.",
                "Sequenced means at least one segment carries a completeness or depth value; assessed means both are present.",
                "Genome ready means a segment meets the completeness and depth gates named in the caption, which come from this run's settings."],
        "significance": ["A large drop between sequenced and genome ready points at sequencing depth or sample quality, not at the analysis.",
                         "A drop at the last step means genomes exist but no lineage or group call was made.",
                         "These gates are operational defaults for this run, not validated cut-offs: changing the setting moves the line."],
        "informs": "Can inform whether to re-sequence, re-extract, or proceed with analysis.",
        "cautions": ["Readiness is computed from QC columns in the sample table; a sample missing those columns is counted as not assessed, not as failed.",
                     "A sample that passes the gate can still be unusable for a particular analysis, such as a segment-specific one."],
    },
    "pack_status": {
        "what": "For each dashboard, how many of its panels are available, insufficient or not assessed with the inputs present in this run.",
        "why": "It separates three different problems: the analysis ran, the data were too thin, or an input was never supplied.",
        "how": ["Counted from the status every panel reported while it was built; nothing is recomputed here.",
                "Insufficient means the inputs exist but the data do not meet the panel's stated minimum.",
                "Not assessed means a required input, setting or pipeline step is absent; the panel itself names which."],
        "significance": ["A pack that is mostly not assessed is waiting on inputs; a pack that is mostly insufficient is waiting on more data.",
                         "The totals count panels, not importance: one blocked panel can matter more than ten available ones."],
        "informs": "Can inform which dashboard is worth opening now and which to revisit after the next run.",
        "cautions": [NOT_VALIDATION],
    },
    "next_steps": {
        "what": "The missing inputs and settings of this run, ranked by how many panels each one currently blocks.",
        "why": "It turns a page of empty panels into a short list of actions, each naming the exact setting or file.",
        "how": ["Every panel that reported not assessed also reported what it needs; those statements are grouped and counted here.",
                "The ranking is by the number of panels affected, so the same file can appear once for many panels."],
        "significance": ["A high count means breadth, not urgency: one input may unlock many small panels while another unlocks the one you need.",
                         "An input listed here is required only for those analyses; it is not needed by every run."],
        "informs": "Can inform the next concrete step: supply a table, switch on a stage, or sequence more samples.",
        "cautions": ["An input listed here must be sourced, not invented: tables without a stated source are rejected by the setup check.",
                     "Supplying an input makes a panel computable; it does not make it validated."],
    },
}
