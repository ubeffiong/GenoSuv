"""Interpretation cards for the cohort and diagnostics pack. Text only: every number comes from the panel's own table."""
from __future__ import annotations

SEQ = "These records are the samples that reached sequencing, not a random sample of infections, so shares here describe the sequenced set only."
DATES = "Dates are reported by the submitting site. A missing or mistyped date drops the record from the panel rather than shifting the estimate."

PACK = {
    "why": "To describe the cohort behind the genomes: how quickly cases were sampled, whether the diagnostic measurements agree, and what the record is missing.",
    "informs": "Can inform what to collect next, which diagnostic target to trust, and which analyses this cohort can support.",
    "cautions": [SEQ, "Every comparison here is descriptive: surveillance data move together with testing effort, severity and access to care.",
                 "Groups below the small-cell limit are pooled, so a withheld cell is not zero."],
}

_DELAY_SIG = [
    "Read the median and the interquartile range together: the median is the typical delay, the range shows how much the delay varies.",
    "A bootstrap interval is shown only when at least 30 complete pairs exist; with fewer pairs the median is printed without one.",
    "A long tail of large delays moves the mean but not the median, which is why the median is reported.",
]

# The research question each panel answers. No analytic ships without one: the panel shows it under its
# title, the interpretation card opens with it, and a test fails a panel that has none.
QUESTIONS = {
    "delay_collection": "How many days pass between a case's reported onset and the sample that was sequenced, and does that differ by place or period?",
    "delay_admission": "How long after onset do cases reach care, among the ones that were sequenced?",
    "ct_agreement": "Do the two PCR targets agree on the same specimen, and by how much?",
    "recovery_curve": "At what Ct does sequencing stop being likely to produce a usable genome in this laboratory?",
    "ct_time": "Is the amount of target detected drifting over the study window, in a way that would change how later results read?",
    "positivity_time": "What share of the tested records were positive in each period?",
    "outcome_selection": "Are the cases with a decided outcome different from those without, so that any outcome analysis is drawn from a selected subset?",
    "sequencing_selection": "Which cases produced a usable genome, and is that share even across places, ages, sexes and Ct bands?",
    "metadata_missingness": "Which cohort fields are incomplete, and is the missingness systematic rather than scattered?",
    "cohort_limits": "What can this cohort not support, at the size and shape it actually has?",
}


ENTRIES = {
    "recovery_curve": {
        "what": "The fitted chance of reaching a usable genome against the Ct the laboratory measured, with the Ct at which that chance passes a half and four in five.",
        "why": "Everyone knows a sample with very little virus rarely sequences well. Where the line falls is a local number that decides which samples are worth reagents, and it can only be answered by fitting this laboratory's own results.",
        "how": ["A ridge-stabilised logistic regression of success on Ct, with the sequencing run carried as a separate penalised effect so one bad run is not read as a Ct effect.",
                "Success is this run's own genome gate: the completeness threshold the readiness rule uses, on at least one segment.",
                "The cut-offs come from the fitted curve with a delta-method interval that uses the covariance between the two coefficients, not just their standard errors.",
                "A run below the events-per-variable gate is refused rather than fitted, and a cut-off outside the Ct range the run holds is labelled an extrapolation.",
                "A sequencing run with only a handful of samples is pooled rather than given its own effect, and a Ct of 40 or more is treated as 'never crossed the threshold' rather than a reading."],
        "significance": ["Read the interval and the observed range together: a cut-off of 30 means little if the run never sequenced anything above 25."],
        "informs": "It can inform which samples are worth sequencing, and whether a disappointing run was the samples or the run.",
        "cautions": ["Ct is assay-specific: this curve belongs to this assay, protocol and laboratory, and moves when any of them does.",
                     "This describes what happened here; it is not a validated threshold and nothing here is a clinical cut-off.",
                     "Samples are not sequenced at random, so the relationship is observed in a selected set."],
    },

    "delay_collection": {
        "what": "How many days passed between reported symptom onset and the collection of the sequenced sample.",
        "why": "A long delay means the genome describes an infection that started well before the sample, which matters for reading time trends and clusters.",
        "how": ["Days = collection date minus onset date, for records holding both dates (complete cases).",
                "Records whose collection date falls before onset are counted as date-entry issues and left out of the distribution.",
                "The days are grouped into fixed bands; a band below the small-cell limit is pooled."],
        "significance": _DELAY_SIG,
        "informs": "Can inform how quickly samples reach the laboratory and whether timeliness differs between periods.",
        "cautions": [DATES, "Onset is self-reported and often approximate.", SEQ],
    },
    "delay_admission": {
        "what": "How many days passed between reported symptom onset and admission.",
        "why": "Time from onset to admission describes how late in the illness cases enter care, which shapes the outcomes recorded for them.",
        "how": ["Days = admission date minus onset date, for records holding both dates.",
                "Records with an admission date before onset are counted as date-entry issues and left out."],
        "significance": _DELAY_SIG,
        "informs": "Can inform care-seeking and referral timeliness alongside the collection delay.",
        "cautions": [DATES, "Admission dates exist only for admitted cases, so this panel describes that subset.", SEQ],
    },
    "ct_agreement": {
        "what": "How closely the two PCR targets agree on the same samples, in cycles.",
        "why": "The two targets are measured on the same specimen, so a systematic gap between them is a property of the assays rather than of the infection.",
        "how": ["Only samples with both Ct values are used.",
                "The mean difference (L minus GPC) and the 95% limits of agreement describe the size and spread of the gap.",
                "Spearman's rho with a Fisher-z interval measures agreement in ranking, and a Deming regression slope (equal error variance assumed) measures whether the two scales run together."],
        "significance": ["The mean difference is the typical offset: a value near zero means the targets agree on average.",
                         "The limits of agreement show where most individual differences fall; they are wider than the mean difference and are what matters for a single sample.",
                         "A Deming slope near 1.00 means the targets move on the same scale; a slope away from 1 means they diverge at high or low Ct.",
                         "A high correlation can sit beside a large offset: ranking agreement is not agreement."],
        "informs": "Can inform which target to read when only one is available, and whether a target needs review.",
        "cautions": ["Both values are measured on the same extract, so this is assay agreement, not accuracy against a reference method.",
                     "Values recorded as not detected are left out, which removes the weakest samples from the comparison.",
                     "Deming regression assumes the two measurement errors are of equal size; it is exploratory here."],
    },
    "ct_time": {
        "what": "The median Ct of the samples collected in each period, with a bootstrap interval.",
        "why": "A drift in Ct over time points to a change in sampling, specimen handling or assay performance rather than in the virus.",
        "how": ["The L target is used when present, otherwise GPC. Values of 40 or above are treated as not detected and left out.",
                "Periods are months while every month holds at least the small-cell limit, otherwise quarters.",
                "The interval is a 2000-draw bootstrap of the median within each period."],
        "significance": ["A lower Ct means more target was detected, so the axis is drawn with lower values to the right.",
                         "Intervals that overlap across periods give no evidence of a change.",
                         "Period-to-period movement follows which cases were tested, not only how much virus they carried."],
        "informs": "Can inform whether specimen quality or sampling is drifting, before that drift is read as a biological signal.",
        "cautions": [SEQ, "Ct depends on the specimen, the extraction and the instrument as well as on the amount of virus."],
    },
    "positivity_time": {
        "what": "The share of tested records that were PCR positive in each period.",
        "why": "Positivity describes the testing stream behind the genomes and shows when the sequenced samples were drawn.",
        "how": ["Among records with a recognised positive or negative result; records with neither are left out and counted.",
                "Periods below the small-cell limit are pooled; each shown denominator meets it.",
                "The interval is a Wilson 95% interval for a proportion."],
        "significance": ["Wilson intervals widen sharply when a period holds few records: read the n beside each point.",
                         "Positivity is not incidence: it moves with who was tested as much as with how many were infected."],
        "informs": "Can inform how testing effort and detection changed over the study window.",
        "cautions": [SEQ, "This is the positivity of records in this run's sample table, not of a testing programme."],
    },
    "outcome_selection": {
        "what": "The share of PCR-positive cases whose outcome was recorded, broken down by state, age band and sex.",
        "why": "Outcome analyses use only the cases with a decided outcome; if that subset is selective, every outcome estimate inherits the selection.",
        "how": ["Decided means the outcome field says died or survived; anything else counts as undecided.",
                "A group is shown only when it holds at least the small-cell limit on both sides (decided and undecided); the rest are pooled.",
                "Each share carries a Wilson 95% interval, and the dashed line is the overall share."],
        "significance": ["Groups whose intervals do not overlap the overall line differ in how often an outcome was recorded.",
                         "A difference here does not mean a difference in survival: it means the record is more complete for some groups than others.",
                         "With few decided outcomes every interval is wide, so read this as a direction, not a measurement."],
        "informs": "Can inform how much weight to put on outcome analyses, and which groups need outcome follow-up.",
        "cautions": [SEQ, "Undecided includes cases still in care and cases lost to follow-up, which are not the same thing."],
    },
    "sequencing_selection": {
        "what": "The share of PCR-positive cases that produced a usable genome, by state, age band, sex and Ct band.",
        "why": "Genomic results describe the cases that were sequenced. If sequencing succeeded unevenly, every genomic panel inherits that unevenness.",
        "how": ["Usable means the sample met this run's genome gate; the gate actually applied is named in the note, because a depth gate is used only where the table records depth.",
                "A group is shown only when it holds at least the small-cell limit on both sides, sequenced and not; a grouping where no group qualifies is left out and named.",
                "Each share carries a Wilson 95% interval, and the dashed line is the overall share."],
        "significance": ["Groups whose interval sits away from the overall line are over- or under-represented among the genomes.",
                         "A high overall share is good news and also makes this comparison harder: with few unsequenced cases, most groups cannot be shown.",
                         "Differences here are about laboratory success, not about the virus."],
        "informs": "Can inform which places, ages or sample types need better sequencing before genomic results are generalised.",
        "cautions": [SEQ, "Ct bands depend on the assay, so they are not comparable with another laboratory's.",
                     "The gate is an operational setting for this run and moving it moves these shares."],
    },
    "metadata_missingness": {
        "what": "How complete each cohort field is, and which fields are missing together.",
        "why": "A field that is empty, or empty for one kind of record, silently decides which analyses can run and on whom.",
        "how": ["Completeness is counted over the primary library of each sample.",
                "A field missing on fewer records than the small-cell limit is shown as a masked count.",
                "Missingness patterns count the records that are missing exactly the same set of fields; patterns below the limit are pooled."],
        "significance": ["A field that is completely empty is listed by name: it was not collected in this run.",
                         "Patterns matter more than single fields: if the same records are missing several fields, those records drop out of several analyses at once."],
        "informs": "Can inform which fields to add to the collection form, and which analyses are currently out of reach.",
        "cautions": ["Completeness is measured among the records in this sample table, not among all eligible patients.",
                     "A recorded value is not a verified value: this panel counts presence, not correctness."],
    },
    "cohort_limits": {
        "what": "What this cohort cannot support, written from this run's own counts.",
        "why": "Stating the limits beside the numbers is what keeps a descriptive dashboard from being read as evidence of effect.",
        "how": ["The events-per-variable line counts the smaller outcome group among decided outcomes and allows one predictor per ten events.",
                "The other limits follow from the small-cell limit and from the absence of a sampling frame in this run."],
        "significance": ["These limits move only when the data change: more decided outcomes, more cases per group, or a case register to compare against."],
        "informs": "Can inform how results from this run should be described in a report or a meeting.",
        "cautions": ["A limit listed here is not removed by choosing a different statistical method."],
    },
}
