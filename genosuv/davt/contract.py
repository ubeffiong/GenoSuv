"""The DAVT data contract: what GenoSuv sends, in which shape, under which version.

Decision record (details and reasons: docs/davt_contract.md)

* One payload = one JSON envelope: metadata + several tables, each table an array of FLAT row objects (so SQL Server can `OPENJSON` a table straight
  into a table). CSV files are written alongside for audit and manual bulk load; they are not the API contract.
* The envelope carries its own versions: `SchemaVersion` (semver, additive = minor, breaking = major; the endpoint path carries the major only),
  `PayloadId`, `BatchId`, `Supersedes`, and one `TableVersion` per table.
* Column names are PascalCase (the SecureNigeria convention); table names start with `Genomic`.
* Two tiers: PUBLIC (aggregates, small cells pooled or suppressed) and RESTRICTED (case-level, keyed to the SORMAS join key, secure side only).

Schemas are TOLERANT readers (`additionalProperties` true): a later minor version may add tables and columns, and a receiver on an older minor must ignore them.
A table spec lists every column with its type, whether it may be null and what it means. The JSON Schemas under genosuv/data/davt/schema/v1/ are
generated from these specs (`export_schemas`) and a test keeps the two in step.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

SCHEMA_VERSION = "1.8.0"
SCHEMA_MAJOR = SCHEMA_VERSION.split(".")[0]
NULL_TOKEN = "\\N"                       # the explicit NULL in the CSV files (an empty cell is an empty string, never NULL)
PUBLIC, RESTRICTED = "public", "restricted"
KIND = {PUBLIC: "PublicAggregate", RESTRICTED: "RestrictedCaseLevel"}
SCHEMA_DIR = Path(__file__).resolve().parent.parent / "data" / "davt" / "schema" / f"v{SCHEMA_MAJOR}"

TYPES = {"string": "string", "integer": "integer", "number": "number", "boolean": "boolean", "date": "string", "month": "string", "datetime": "string"}
PATTERNS = {"month": r"^\d{4}-(0[1-9]|1[0-2])$", "date": r"^\d{4}-\d{2}-\d{2}$",
            "datetime": r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(\.\d+)?(Z|[+-]\d{2}:\d{2})$"}


@dataclass
class Col:
    name: str
    type: str
    desc: str
    nullable: bool = False
    enum: tuple = ()
    unit: str = ""


@dataclass
class Table:
    name: str
    tier: str
    key: tuple
    desc: str
    columns: list = field(default_factory=list)
    version: str = "1.0.0"
    caveat: str = ""
    kind: str = "fact"                         # fact | dimension | report
    grain: str = ""                            # what one row is
    min_n: str = ""                            # the disclosure rule for this table
    join: dict = field(default_factory=dict)   # column -> SORMAS columns the table is designed to join with

    @property
    def colnames(self) -> list:
        return [c.name for c in self.columns]

    def column(self, name: str) -> Col:
        return next(c for c in self.columns if c.name == name)


def _c(name, type_, desc, nullable=False, enum=()):
    return Col(name, type_, desc, nullable, tuple(enum))


# columns every row carries, so a row is self-describing once it has been loaded into a table
COMMON = [_c("PayloadId", "string", "The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent."),
          _c("RunId", "string", "GenoSuv run identifier.")]
SUPPRESS = [_c("Suppressed", "boolean", "True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number."),
            _c("Pooled", "boolean", "True when this row stands for several small categories pooled together.")]
LABEL = _c("LabelIsLineage", "boolean", "True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage.")
CAVEAT = _c("Caveat", "string", "Plain-language limit on how to read this row.", nullable=True)


def _t(name, tier, key, desc, cols, caveat="", version="1.0.0"):
    return Table(name, tier, tuple(key), desc, COMMON + cols, version, caveat)


TABLES: dict = {}


def _add(t: Table):
    TABLES[t.name] = t


_add(_t("GenomicRunSummary", PUBLIC, ["RunId"], "One row per run: how many samples were sequenced and how many genomes passed.", [
    _c("Pathogen", "string", "Pathogen profile id (for example lassa)."),
    _c("NSamples", "integer", "Samples in the run's sample table.", True),
    _c("NSequenced", "integer", "Samples that were sequenced.", True),
    _c("NNotSequenced", "integer", "Samples in the table that were not sequenced.", True),
    _c("NPass", "integer", "Samples whose genome passed QC.", True),
    _c("NPartial", "integer", "Samples with a partial genome.", True),
    _c("NFail", "integer", "Samples sequenced without a usable genome.", True),
    _c("DepthGate", "number", "Minimum depth used by the pipeline (operational default, not validated).", True),
    _c("DataCutoff", "month", "Latest collection month in the data.", True)] + SUPPRESS + [CAVEAT],
    "Totals describe sequenced samples, not incidence."))
_add(_t("GenomicSegmentSummary", PUBLIC, ["RunId", "Segment"], "Per segment genome quality. Segments are never collapsed into one number.", [
    _c("Segment", "string", "Genome segment (S, L for Lassa; G for one-segment pathogens)."),
    _c("NGenomes", "integer", "Genomes assessed for this segment.", True),
    _c("NPass", "integer", "Passing QC.", True),
    _c("NPartial", "integer", "Partial.", True),
    _c("NFail", "integer", "Failing.", True),
    _c("MedianCompleteness", "number", "Median called share of the expected segment length (0 to 1).", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicLineageByPeriod", PUBLIC, ["RunId", "Period", "Place", "Label"], "Sequenced genomes by month, place and lineage (or nearest-reference group).", [
    _c("Period", "month", "Collection month."),
    _c("Place", "string", "State (or LGA when the run used LGA detail); 'Other places' when small places were pooled; 'Withheld' when only a withheld row exists."),
    _c("Label", "string", "Lineage or nearest-reference group; 'Other' when small categories were pooled.", True),
    LABEL,
    _c("NGenomes", "integer", "Genomes with this label, place and month.", True)] + SUPPRESS + [CAVEAT],
    "Counts describe sequenced samples only, not all cases."))
_add(_t("GenomicSequencingByPeriodPlace", PUBLIC, ["RunId", "Period", "Place"], "Samples sequenced by month and place; CasesReported is for the SORMAS join.", [
    _c("Period", "month", "Collection month."),
    _c("Place", "string", "State (or LGA); 'Other places' when pooled; 'Withheld' for a withheld row."),
    _c("NSequenced", "integer", "Samples sequenced.", True),
    _c("NPassQc", "integer", "Samples whose genome passed QC.", True),
    _c("CasesReported", "integer", "Cases reported in SORMAS for the same month and place. Null until the SORMAS join fills it.", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicCompletenessByPeriod", PUBLIC, ["RunId", "Period", "Segment"], "Genome completeness by month and segment.", [
    _c("Period", "month", "Collection month."),
    _c("Segment", "string", "Genome segment."),
    _c("NGenomes", "integer", "Genomes assessed.", True),
    _c("MedianCompleteness", "number", "Median called share of the expected length.", True),
    _c("ShareComplete", "number", "Share of genomes at or above the completeness cut-off (0 to 1).", True),
    _c("CompleteCutoff", "number", "The cut-off used (operational default, not validated).", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicQcFailureReasons", PUBLIC, ["RunId", "Reason"], "Sequenced samples that did not give a passing genome, by reason.", [
    _c("Reason", "string", "Plain-language reason; 'Other reasons' when pooled."),
    _c("NSamples", "integer", "Samples with this reason.", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicClusterSummary", PUBLIC, ["RunId", "Segment", "SizeBand"], "SNP-distance clusters by size band. No membership is given.", [
    _c("Segment", "string", "Genome segment the clusters were built on."),
    _c("SizeBand", "string", "Cluster size band.", False, ("1", "2", "3-4", "5-9", "10+")),
    _c("NGenomes", "integer", "Genomes in clusters of this size band.", True),
    _c("NClusters", "integer", "Clusters in this band.", True)] + SUPPRESS + [CAVEAT],
    "A cluster is a SNP-distance group, not proof of a transmission chain."))
_add(_t("GenomicDiversityByGroup", PUBLIC, ["RunId", "Segment", "GroupLabel"], "Nucleotide diversity per group.", [
    _c("Segment", "string", "Genome segment."),
    _c("GroupLabel", "string", "ALL or group=value as written by the pipeline."),
    _c("NGenomes", "integer", "Genomes in the group.", True),
    _c("PiPerSite", "number", "Nucleotide diversity per site.", True),
    _c("TajimasD", "number", "Tajima's D (exploratory).", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicRtEstimates", PUBLIC, ["RunId", "Place", "WindowEnd", "Basis"], "Effective reproduction number from the epi models.", [
    _c("Place", "string", "All, or a state with enough cases."),
    _c("WindowEnd", "date", "Last day of the estimation window (week-level; never a case date)."),
    _c("Rt", "number", "Posterior median.", True),
    _c("RtLo95", "number", "Lower 95% credible bound.", True),
    _c("RtHi95", "number", "Upper 95% credible bound.", True),
    _c("Basis", "string", "sample_table (sequenced samples only) or case_counts (reported incidence).", False, ("sample_table", "case_counts")),
    _c("Provisional", "boolean", "True when recent data are still incomplete.", True)] + SUPPRESS + [CAVEAT],
    "Rt from sequenced samples is not incidence-based Rt."))
_add(_t("GenomicPhylogeographyTransitions", PUBLIC, ["RunId", "Segment", "FromPlace", "ToPlace"], "Expected place changes along the tree (parsimony).", [
    _c("Segment", "string", "Genome segment."),
    _c("FromPlace", "string", "Place of the parent branch (small places pooled as Other)."),
    _c("ToPlace", "string", "Place of the child branch."),
    _c("ExpectedChanges", "number", "Expected number of changes along the tree.", True)] + SUPPRESS + [CAVEAT],
    "Describes the sequences that were sampled, not the route or direction of spread."))
_add(_t("GenomicEarlyWarningSignals", PUBLIC, ["RunId", "Place", "WeekStart", "Method"], "Weeks flagged as unusual by the epi models.", [
    _c("Place", "string", "All, or a state with enough cases."),
    _c("WeekStart", "date", "First day of the week."),
    _c("Method", "string", "Detection method (farrington or ears)."),
    _c("Observed", "integer", "Cases or samples observed.", True),
    _c("UpperLimit", "number", "Upper limit of the expected range.", True),
    _c("Signal", "boolean", "True when the week exceeded the limit.")] + SUPPRESS + [CAVEAT],
    "A signal is a prompt to look, not an outbreak."))
_add(_t("GenomicSequencedDemographics", PUBLIC, ["RunId", "AgeBand", "Sex"], "Sequenced samples by age band and sex.", [
    _c("AgeBand", "string", "Age band.", False),
    _c("Sex", "string", "Sex as recorded; 'Unknown' when missing."),
    _c("NSequenced", "integer", "Samples sequenced.", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicMetadataCompleteness", PUBLIC, ["RunId", "Field"], "How completely each field of the sample table is filled.", [
    _c("Field", "string", "Field name in the sample table."),
    _c("NRecords", "integer", "Records in the sample table.", True),
    _c("ShareFilled", "number", "Share of records with a value (0 to 1).", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicPipelineVersions", PUBLIC, ["RunId", "Component"], "Software and settings that produced the results.", [
    _c("Component", "string", "Package, image or setting group."),
    _c("Version", "string", "Version or value."),
    _c("Kind", "string", "package | genosuv | params", False, ("package", "genosuv", "params"))]))
_add(_t("GenomicCatalog", PUBLIC, ["CatalogVersion", "AnalyticId"], "The analytics catalog: what is possible with GenoSuv output and what is not.", [
    _c("CatalogVersion", "string", "Catalog version."),
    _c("AnalyticId", "string", "Stable id of the analytic."),
    _c("Title", "string", "Name of the analytic."),
    _c("Domain", "string", "Surveillance domain."),
    _c("Audience", "string", "Who the analytic is for."),
    _c("Tier", "string", "public | restricted | internal", False, ("public", "restricted", "internal")),
    _c("Status", "string", "available | needs_sormas | needs_input | future_support | not_possible", False,
       ("available", "needs_sormas", "needs_input", "future_support", "not_possible")),
    _c("Needs", "string", "What is missing when the status is not available.", True),
    _c("FutureSupportNeeds", "string", "For future_support: the SORMAS contact fields expected (PLACEHOLDER names until DAVT confirms the real contact schema).", True),
    _c("SormasFields", "string", "SORMAS fields the analytic uses (semicolon separated).", True),
    _c("DavtTables", "string", "DAVT tables that carry the analytic (semicolon separated).", True),
    _c("RefreshCadence", "string", "How often the analytic changes."),
    _c("Caveat", "string", "How to read it.", True),
    _c("SinceVersion", "string", "First schema version in which it is available.", True),
    _c("Family", "string", "Kind of analytic (composition, coverage, timeliness, epi-model, phylo, quality, lab, outcome, genomic, assay, molecular, seasonality, contact, ops, governance, not-possible).", True),
    _c("Question", "string", "The decision or question the analytic supports.", True),
    _c("Definition", "string", "Definition in words or notation.", True),
    _c("Grain", "string", "Grain of the data the analytic uses.", True),
    _c("RequiredTables", "string", "DAVT tables it needs (semicolon separated).", True),
    _c("RequiredColumns", "string", "Table.Column pairs it needs (semicolon separated).", True),
    _c("MinimumN", "string", "Minimum numbers before it is shown.", True),
    _c("StatisticalMethod", "string", "Method used.", True),
    _c("Assumptions", "string", "Assumptions the reading depends on.", True),
    _c("KnownBiases", "string", "Known biases.", True),
    _c("DisclosureRules", "string", "Disclosure rules that apply.", True),
    _c("RecommendedVisual", "string", "Suggested visual.", True),
    _c("OwnerRole", "string", "Role that owns the analytic.", True),
    _c("QaChecks", "string", "Checks to run before publishing (separated by ' | ').", True),
    _c("Pitfalls", "string", "Ways it is commonly misread (separated by ' | ').", True)]))
_add(_t("GenomicSuppressionReport", PUBLIC, ["RunId", "TableName", "Rule"], "What was pooled or withheld, as counts only.", [
    _c("TableName", "string", "Table the rule applied to."),
    _c("Rule", "string", "The rule applied."),
    _c("NCellsPooled", "integer", "Cells folded into pooled rows."),
    _c("NCellsSuppressed", "integer", "Cells withheld."),
    _c("KAnonymity", "integer", "Smallest group shown (k).")]))
# ---- reserved for contact tracing data (SORMAS is being extended). Present from 1.0.0 so that filling them later is an additive, minor-version change.
_add(_t("GenomicClusterConcordanceSummary", PUBLIC, ["RunId", "Segment", "SnpThreshold", "Stratum"], "Genomic pairs within a SNP threshold, with and without a recorded contact link. RESERVED: no rows until a contact extract is supplied.", [
    _c("Segment", "string", "Genome segment the distances come from."),
    _c("SnpThreshold", "integer", "SNP distance at or below which a pair counts as genomically close."),
    _c("Stratum", "string", "Pairs split as: linked_close, close_not_linked, linked_not_close, not_close_not_linked."),
    _c("NPairs", "integer", "Pairs in the stratum.", True)] + SUPPRESS + [CAVEAT],
    "Close genomes without a recorded contact link may mean unrecorded contact, a shared source (for example rodents) or chance; it is not evidence of transmission."))
_add(_t("GenomicContactLinkConcordance", RESTRICTED, ["RunId", "PairKeyA", "PairKeyB"], "Pairs of cases whose genomes are plausibly close (SNP distance and days apart within the run settings), for DAVT to compare with contact data. ContactLinked stays null until SORMAS contact data is supplied. Secure side only.", [
    _c("PairKeyA", "string", "EpidNumber or anonymous sample label of the first case."),
    _c("PairKeyB", "string", "EpidNumber or anonymous sample label of the second case."),
    _c("PairKeyKind", "string", "What the keys are.", False, ("EpidNumber", "CaseId", "SampleRef")),
    _c("Segment", "string", "Genome segment the distance comes from."),
    _c("SnpDistance", "integer", "SNP distance between the two genomes."),
    _c("DaysApart", "integer", "Days between the two collection (or onset) dates.", True),
    _c("ContactLinked", "boolean", "True when SORMAS records a contact link between the two cases; null when unknown.", True),
    _c("ContactCategory", "string", "Contact category as recorded in SORMAS (placeholder field).", True)]))
_add(_t("GenomicCaseResults", RESTRICTED, ["RunId", "CaseKey"], "One row per sequenced sample, keyed to the SORMAS join key. Secure side only.", [
    _c("CaseKey", "string", "EpidNumber or CaseId when joinable; otherwise the anonymous sample label."),
    _c("CaseKeyKind", "string", "What CaseKey is.", False, ("EpidNumber", "CaseId", "SampleRef")),
    _c("LabNumber", "string", "The laboratory number the lab wrote on the sample sheet. Join it to the SORMAS sample (laboratory) record; null when the sheet had none.", True),
    _c("IsPrimaryLibrary", "boolean", "False for a repeat sequencing library of a case that has another library; analyses count only the primary library as a case.", True),
    _c("NLibraries", "integer", "Sequencing libraries that matched this case (1 = sequenced once).", True),
    _c("CtGpc", "number", "Ct of the GPC target from the laboratory sheet (a viral-load proxy; lower = more virus).", True),
    _c("CtL", "number", "Ct of the L target from the laboratory sheet.", True),
    _c("SequencingMonth", "month", "Month the sample was sequenced (never a full date).", True),
    _c("Joinable", "boolean", "True when CaseKey is a SORMAS key."),
    _c("GenomeStatus", "string", "PASS, PARTIAL, FAIL, REGION_ONLY or NO_GENOME."),
    _c("CompletenessS", "number", "Segment S completeness (Lassa).", True),
    _c("CompletenessL", "number", "Segment L completeness (Lassa).", True),
    _c("CompletenessPrimary", "number", "Completeness of the primary segment.", True),
    _c("Lineage", "string", "Curated lineage designation, when the label is one.", True),
    _c("RefGroup", "string", "Nearest-reference group (NOT a lineage).", True),
    _c("NextcladeClade", "string", "Nextclade clade call.", True),
    _c("ClusterLabel", "string", "Anonymised SNP-cluster label.", True),
    _c("GpcVariants", "string", "Amino-acid changes in the gene of interest (semicolon separated).", True),
    _c("CollectionMonth", "month", "Collection month (never a full date).", True),
    _c("SequencingLab", "string", "Laboratory that sequenced the sample (a stable code or name from the sample sheet); null when the sheet has none.", True),
    _c("ReferralLab", "string", "Laboratory that received the sample first, when different from SequencingLab; null when not stated.", True),
    _c("ExtractionBatch", "string", "Opaque extraction batch identifier (a hash of the sheet value; equal sheet values give equal identifiers across payloads).", True),
    _c("SequencingRun", "string", "Opaque sequencing run identifier (a hash of the sheet value).", True),
    _c("TreeTipId", "string", "The opaque tip id of this sample in GenomicTreeNodes, so DAVT can colour the public tree by linked clinical data. Null when the sample is not on a tree.", True)], "", "1.5.0"))

# ======================================================================================================================================================
# Schema 1.0.0 additions: dimension tables and further fact tables. Dimensions carry no counts. Fact tables follow the same suppression rules.
# ======================================================================================================================================================
_add(_t("GenomicDimPlace", PUBLIC, ["RunId", "PlaceKey", "PlaceLevel"], "Places used in the fact tables, with the exact string used in GenoSuv's data and the name to match in SORMAS.", [
    _c("PlaceKey", "string", "Exactly as it appears in the Place column of the fact tables (after trimming and capitalisation)."),
    _c("PlaceLevel", "string", "Detail level of the place.", False, ("state", "lga")),
    _c("ParentState", "string", "For an LGA, the state it belongs to.", True),
    _c("GeopoliticalZone", "string", "Nigerian geopolitical zone of the state (North-West, North-East, North-Central, South-West, South-East, South-South).", True),
    _c("SormasName", "string", "The name to join to SORMAS: the canonical state name (no 'State' suffix; FCT for the Federal Capital Territory), compared case-insensitively after trimming. Null when unmatched or pooled.", True),
    _c("MatchStatus", "string", "matched = a recognised Nigerian state; unmatched = not recognised, to be mapped by hand; pooled = the 'Other places' pool.", False, ("matched", "unmatched", "pooled")),
    _c("MatchRule", "string", "Plain-language mapping rule applied.")],
    "Only places with at least k sequenced samples are listed; smaller places are inside 'Other places'. No coordinates are ever given."))
_add(_t("GenomicDimDate", PUBLIC, ["RunId", "DateKey"], "One row per calendar day covering the data, with every week, month and season definition the fact tables use.", [
    _c("DateKey", "date", "Calendar day."),
    _c("Year", "integer", "Calendar year."),
    _c("Quarter", "string", "YYYY-Qn."),
    _c("Month", "month", "YYYY-MM (the Period of month-level fact tables)."),
    _c("IsoWeek", "string", "ISO-8601 week, Monday start, written YYYY-Www (the IsoWeek of week-level fact tables)."),
    _c("IsoWeekStart", "date", "Monday of the ISO week."),
    _c("EpiWeekSun", "string", "Sunday-start epidemiological week (MMWR / WHO style), written YYYY-SWww; week 1 is the first week with at least four days in the year. SORMAS and NCDC reports must be matched to whichever definition they use."),
    _c("EpiWeekSunStart", "date", "Sunday of the Sunday-start week."),
    _c("DayOfWeekIso", "integer", "1 = Monday ... 7 = Sunday."),
    _c("SeasonFlag", "boolean", "True when the month is in the assumed high-transmission season (the dashboard_season_months setting, default December to March). An assumption, not a finding."),
    _c("InDataRange", "boolean", "True from the first to the last collection month in the data.")],
    "Fact tables use: month tables = Month; week tables = IsoWeek (Monday start); quarter tables = Quarter."))
_add(_t("GenomicDimLineage", PUBLIC, ["RunId", "Label"], "Labels used in the fact tables and what each one means.", [
    _c("Label", "string", "Lineage or nearest-reference group, as in the Label columns; 'Other' for the pool."),
    _c("LabelKind", "string", "lineage = curated designation; reference_group = nearest-reference group, NOT a lineage; pooled = small labels pooled.", False, ("lineage", "reference_group", "pooled")),
    _c("IsCuratedLineage", "boolean", "True only for a curated lineage designation."),
    _c("Definition", "string", "How the label is assigned."),
    _c("Source", "string", "Where the label comes from (curated panel, Nextclade, nearest-reference screen).", True),
    _c("ParentGroup", "string", "Parent group when the label has one, otherwise null.", True)],
    "Only labels carried by at least k genomes are listed."))
_add(_t("GenomicDimSegment", PUBLIC, ["RunId", "Segment"], "Genome segments of the pathogen profile.", [
    _c("Segment", "string", "Segment id (S, L for Lassa; G for one-segment pathogens)."),
    _c("SegmentName", "string", "Name of the segment."),
    _c("ExpectedLength", "integer", "Expected length in nucleotides (approximate default)."),
    _c("MinLength", "integer", "Shortest plausible length.", True),
    _c("MaxLength", "integer", "Longest plausible length.", True),
    _c("Genes", "string", "Genes encoded (semicolon separated).", True)]))
_add(_t("GenomicDimLab", PUBLIC, ["RunId", "LabKey"], "The sequencing laboratory that produced this run.", [
    _c("LabKey", "string", "Stable key (LAB01 when the name is not shared)."),
    _c("LabName", "string", "Laboratory name from the lab_name setting, or a generic label.", True),
    _c("Role", "string", "Role of the laboratory.", False, ("sequencing",)),
    _c("Anonymised", "boolean", "True when the name was not supplied and a generic label is used.")],
    "SORMAS LabFacility names are matched by DAVT; GenoSuv does not hold the SORMAS laboratory list."))
_add(_t("GenomicDimAssay", PUBLIC, ["RunId", "AssayName", "OligoId"], "Oligos of the user's diagnostic assays (identifiers only: never sequences).", [
    _c("AssayName", "string", "Assay name from the user's assay table."),
    _c("OligoId", "string", "Oligo identifier (for example F1, R1, P1)."),
    _c("OligoRole", "string", "F = forward primer, R = reverse primer, P = probe.", True),
    _c("TargetSegment", "string", "Genome segment the oligo targets.", True)],
    "Built only when the user supplied an assay table; the public tier never carries sequences."))

_add(_t("GenomicLineageByWeekPlace", PUBLIC, ["RunId", "IsoWeek", "Place", "Label"], "Sequenced genomes by ISO week, place and lineage (or nearest-reference group).", [
    _c("IsoWeek", "string", "ISO-8601 week of collection, YYYY-Www (Monday start)."),
    _c("WeekStart", "date", "Monday of the week."),
    _c("Place", "string", "State (or LGA); 'Other places' when pooled; 'Withheld' for a withheld row.", ),
    _c("Label", "string", "Lineage or reference group; 'Other' when pooled.", True),
    LABEL,
    _c("NGenomes", "integer", "Genomes.", True)] + SUPPRESS + [CAVEAT],
    "Weekly counts are small: many cells are pooled; use the monthly table for trends."))
_add(_t("GenomicSampleFunnel", PUBLIC, ["RunId", "Period", "Stage"], "How many samples reached each stage, by collection month.", [
    _c("Period", "month", "Collection month."),
    _c("Stage", "string", "received = in the sample table; sequenced; genome_pass = passing QC; lineage_assigned = has a lineage or reference group; deposited = in a submission package.", False,
       ("received", "sequenced", "genome_pass", "lineage_assigned", "deposited")),
    _c("NSamples", "integer", "Samples that reached the stage.", True)] + SUPPRESS + [CAVEAT],
    "A stage is listed only when GenoSuv has the information; 'deposited' only when a submission package exists."))
_add(_t("GenomicTurnaroundStages", PUBLIC, ["RunId", "Period", "Stage"], "Time between steps of a sample's journey, by collection month. SORMAS laboratory dates are joined later by DAVT.", [
    _c("Period", "month", "Collection month."),
    _c("Stage", "string", "Interval measured.", False, ("onset_to_collection", "collection_to_sequencing", "onset_to_sequencing")),
    _c("NSamples", "integer", "Samples with both dates.", True),
    _c("MedianDays", "number", "Median interval in days.", True),
    _c("P90Days", "number", "90th percentile in days.", True)] + SUPPRESS + [CAVEAT],
    "Intervals are between recorded dates; a missing or wrong date is dropped, not guessed."))
_add(_t("GenomicCtBandByLineage", PUBLIC, ["RunId", "Target", "CtBand", "Label"], "Sequenced genomes by PCR cycle-threshold band and lineage.", [
    _c("Target", "string", "PCR target the Ct belongs to.", False, ("GPC", "L")),
    _c("CtBand", "string", "Ct band (<20, 20-24, 25-29, 30+); 'Other Ct bands' when pooled; 'Withheld' for a withheld row."),
    _c("Label", "string", "Lineage or reference group; 'Other' when pooled.", True),
    LABEL,
    _c("NGenomes", "integer", "Genomes.", True)] + SUPPRESS + [CAVEAT],
    "Ct is not comparable across assays and laboratories, and depends on the day of illness."))
_add(_t("GenomicAgeSexBandByLineage", PUBLIC, ["RunId", "AgeBand", "Sex", "Label"], "Sequenced genomes by age band, sex and lineage.", [
    _c("AgeBand", "string", "Age band; 'Other age bands' when pooled."),
    _c("Sex", "string", "Male, Female or Unknown; All when pooled."),
    _c("Label", "string", "Lineage or reference group; 'Other' when pooled.", True),
    LABEL,
    _c("NGenomes", "integer", "Genomes.", True)] + SUPPRESS + [CAVEAT]))
_add(_t("GenomicOutcomeByLineage", PUBLIC, ["RunId", "Label", "Outcome"], "Outcome among sequenced samples by lineage. Descriptive counts only.", [
    _c("Label", "string", "Lineage or reference group; 'Other' when pooled.", True),
    LABEL,
    _c("Outcome", "string", "Died, Survived or Unknown; 'Other' when small outcomes were pooled."),
    _c("NGenomes", "integer", "Genomes.", True),
    _c("OutcomeUnknownShare", "number", "Share of this label's genomes with unknown outcome (0 to 1).", True)] + SUPPRESS + [CAVEAT],
    "Outcome among sequenced samples is not a case fatality rate; who is sequenced, referred and followed up is not random."))
_add(_t("GenomicVariantFrequencyByPeriod", PUBLIC, ["RunId", "Period", "Gene", "Variant"], "Amino-acid changes in the gene of interest by quarter.", [
    _c("Period", "string", "Collection quarter (YYYY-Qn)."),
    _c("Gene", "string", "Gene of interest (GPC for Lassa)."),
    _c("Position", "integer", "Amino-acid position in the reference protein (1-based)."),
    _c("RefAa", "string", "Reference amino acid."),
    _c("AltAa", "string", "Amino acid found in the genome."),
    _c("Variant", "string", "RefAa + Position + AltAa (for example A76T)."),
    _c("ProteinNumbering", "string", "Numbering convention: 1-based position in the reference protein of the pathogen profile (or the user's reference protein), counted from the first methionine of the precursor."),
    _c("NGenomes", "integer", "Genomes assessed in the quarter.", True),
    _c("NCarriers", "integer", "Genomes carrying the change.", True)] + SUPPRESS + [CAVEAT],
    "Frequency among sequenced samples; not a measure of immune escape."))
_add(_t("GenomicSnpDistanceDistribution", PUBLIC, ["RunId", "Segment", "Scope", "BinLabel"], "Pairwise SNP distances between sequenced genomes, binned.", [
    _c("Segment", "string", "Genome segment."),
    _c("Scope", "string", "within_place = both genomes from the same place; between_place = different places; all = places not known.", False, ("within_place", "between_place", "all")),
    _c("BinLabel", "string", "SNP-distance bin."),
    _c("BinLow", "integer", "Smallest distance in the bin."),
    _c("BinHigh", "integer", "Largest distance in the bin; null for the open last bin.", True),
    _c("NPairs", "integer", "Genome pairs in the bin.", True)] + SUPPRESS + [CAVEAT],
    "Distances need an overlap of called bases; low-quality genomes inflate distances."))
_add(_t("GenomicGrowthRates", PUBLIC, ["RunId", "Label", "Method"], "Growth of each lineage's share over time (logistic regression of the share on collection month).", [
    _c("Label", "string", "Lineage or reference group."),
    LABEL,
    _c("Method", "string", "Estimation method.", False, ("logistic_vs_rest",)),
    _c("GrowthRatePerYear", "number", "Change in the log-odds of the label per year (positive = growing share).", True),
    _c("Lo95", "number", "Lower 95% Wald bound.", True),
    _c("Hi95", "number", "Upper 95% Wald bound.", True),
    _c("NGenomes", "integer", "Genomes of the label used.", True),
    _c("NPeriods", "integer", "Months with data.", True),
    _c("MinN", "integer", "Fewest genomes required before a rate is given (the rule applied).")] + SUPPRESS + [CAVEAT],
    "Exploratory; a share among sequenced samples, affected by who is sequenced and by lineage-assignment changes."))
_add(_t("GenomicDivergenceFromReference", PUBLIC, ["RunId", "Segment", "Label"], "How far genomes sit from their nearest reference (k-mer containment).", [
    _c("Segment", "string", "Genome segment."),
    _c("Label", "string", "Lineage or reference group.", True),
    LABEL,
    _c("NGenomes", "integer", "Genomes.", True),
    _c("MedianContainment", "number", "Median share of the genome's k-mers found in the nearest reference (0 to 1; lower = more divergent).", True),
    _c("Q10Containment", "number", "10th percentile of the same (the more divergent tail).", True)] + SUPPRESS + [CAVEAT],
    "A screen, not a phylogenetic distance."))
_add(_t("GenomicDepthBands", PUBLIC, ["RunId", "Segment", "Breadth10xBand"], "Genomes by the share of the segment covered at 10x or deeper.", [
    _c("Segment", "string", "Genome segment."),
    _c("Breadth10xBand", "string", "Share of the segment at >=10x depth.", False, ("<50%", "50-89%", "90-99%", "100%")),
    _c("NGenomes", "integer", "Genomes in the band.", True)] + SUPPRESS + [CAVEAT],
    "Best reference per segment; 10x is the pipeline's operational depth gate, not a validated cut-off."))
_add(_t("GenomicAssayMismatchSummary", PUBLIC, ["RunId", "AssayName", "OligoId"], "Per oligo: how many genomes carry mismatches. Oligo ids only, no sequences.", [
    _c("AssayName", "string", "Assay name."),
    _c("OligoId", "string", "Oligo identifier."),
    _c("OligoRole", "string", "F, R or P.", True),
    _c("Segment", "string", "Segment the oligo targets.", True),
    _c("NGenomes", "integer", "Genomes in which the oligo site was assessed.", True),
    _c("NWithMismatch", "integer", "Genomes with at least one mismatch.", True),
    _c("NWith3PrimeMismatch", "integer", "Genomes with a mismatch in the 3-prime end region (starred position).", True)] + SUPPRESS + [CAVEAT],
    "A mismatch is a hypothesis about assay performance, not proof of a false negative."))
_add(_t("GenomicNegativesAuditSummary", PUBLIC, ["RunId", "Call"], "PCR-negative samples by sequencing evidence call. Candidates only.", [
    _c("Call", "string", "Evidence category as written by the audit; 'Other calls' when pooled."),
    _c("NSamples", "integer", "PCR-negative samples in the category.", True),
    _c("ControlPresent", "boolean", "True when a negative-template control was on the run; without one no call is a detection.")] + SUPPRESS + [CAVEAT],
    "A candidate is not a diagnosis."))
_add(_t("GenomicEvolutionScreenSummary", PUBLIC, ["RunId", "Screen", "Result"], "Outcome of the reassortment and recombination screens.", [
    _c("Screen", "string", "Which screen.", False, ("reassortment_screen", "recombination_screen")),
    _c("Result", "string", "Flag value as written by the screen (for example concordant, flagged, no_evidence)."),
    _c("NTested", "integer", "Samples or genomes tested by the screen.", True),
    _c("NResult", "integer", "Those with this result.", True)] + SUPPRESS + [CAVEAT],
    "Screen hits are not confirmed reassortants or recombinants."))
_add(_t("GenomicTmrcaSkygrid", PUBLIC, ["RunId", "Segment", "Kind", "TimePoint"], "Dated-tree results from BEAST when it was run: root date, clock rate and the skygrid trajectory.", [
    _c("Segment", "string", "Genome segment."),
    _c("Kind", "string", "tmrca_year, clock_rate or skygrid_popsize.", False, ("tmrca_year", "clock_rate", "skygrid_popsize")),
    _c("TimePoint", "string", "For skygrid_popsize the epoch (calendar year start); 'ALL' otherwise."),
    _c("Estimate", "number", "Posterior median (calendar year, substitutions/site/year, or effective population size x generation time)."),
    _c("Lo95", "number", "Lower 95% highest posterior density bound.", True),
    _c("Hi95", "number", "Upper 95% highest posterior density bound.", True),
    _c("Ess", "number", "Effective sample size of the estimate.", True),
    _c("Converged", "boolean", "False when ESS is below 200: do not interpret.")] + [CAVEAT],
    "Ne x generation time is not the number of cases; dating is unreliable without temporal signal."))
_add(_t("GenomicDataQualityChecks", PUBLIC, ["RunId", "CheckId"], "Every reconciliation check the exporter ran on this payload.", [
    _c("CheckId", "string", "Stable id of the check."),
    _c("Description", "string", "What the check asserts."),
    _c("TableName", "string", "Table checked.", True),
    _c("Result", "string", "pass, fail or skipped.", False, ("pass", "fail", "skipped")),
    _c("Observed", "string", "Observed value (text).", True),
    _c("Expected", "string", "Expected value or rule (text).", True)],
    "A failing check does not stop the export: it is reported so DAVT can decide."))

# ---- Schema 1.1.0 (additive): per-lineage variants and drug-target marker screening. A receiver built on 1.0.x ignores both tables.
_add(_t("GenomicVariantByLineage", PUBLIC, ["RunId", "Label", "Gene", "Variant"], "Amino-acid changes in the gene of interest, split by lineage (or reference group), over the whole run.", [
    _c("Label", "string", "Lineage or reference group."),
    LABEL,
    _c("Gene", "string", "Gene of interest (GPC for Lassa)."),
    _c("Position", "integer", "Amino-acid position in the reference protein (1-based)."),
    _c("RefAa", "string", "Reference amino acid."),
    _c("AltAa", "string", "Amino acid found in the genome."),
    _c("Variant", "string", "RefAa + Position + AltAa (for example A76T)."),
    _c("ProteinNumbering", "string", "Numbering convention: 1-based position in the reference protein, counted from the first methionine of the precursor."),
    _c("NGenomes", "integer", "Genomes of this lineage assessed for the gene.", True),
    _c("NCarriers", "integer", "Genomes of this lineage carrying the change.", True)] + SUPPRESS + [CAVEAT],
    "Frequency among sequenced samples of one lineage; not a measure of immune escape or of lineage-defining status.", "1.1.0"))
_add(_t("GenomicResistanceMarkerSummary", PUBLIC, ["RunId", "TargetId", "MarkerId"], "For each listed drug-target marker: how many readable genomes carry the listed change. Variation is not resistance.", [
    _c("TargetId", "string", "Drug target (gene or protein) the marker sits in."),
    _c("MarkerId", "string", "Identifier of the marker in the supplied marker table."),
    _c("Position", "integer", "Position of the marker in the target (1-based).", True),
    _c("Drug", "string", "Drug the literature links to the marker.", True),
    _c("ReportedEffect", "string", "Effect reported for the marker in the source table (text as supplied).", True),
    _c("Evidence", "string", "Evidence grade or class as supplied with the marker table.", True),
    _c("Source", "string", "Citation or database for the marker (short text).", True),
    _c("NReadable", "integer", "Genomes in which the marker position could be read.", True),
    _c("NCarriers", "integer", "Readable genomes carrying the listed change.", True),
    _c("ShareLo95", "number", "Lower end of the Wilson 95 percent interval for NCarriers / NReadable.", True),
    _c("ShareHi95", "number", "Upper end of the Wilson 95 percent interval for NCarriers / NReadable.", True),
    _c("UpperBoundIfNone", "number", "When no carrier was seen: the highest carrier share (95 percent) still consistent with the genomes read; null otherwise.", True)] + SUPPRESS + [CAVEAT],
    "A marker present says nothing about whether a drug would work: that needs a laboratory measurement. Unreadable is not reference.", "1.1.0"))

# ---- Schema 1.2.0 (additive): national roll-up, variants by lineage over time, lineage-to-lineage distance (a collapsed tree). A 1.1.x receiver ignores all three.
_add(_t("GenomicLineageNational", PUBLIC, ["RunId", "Period", "Label"], "Sequenced genomes by collection month and lineage for the whole country, with its own disclosure control.", [
    _c("Period", "string", "Collection month (YYYY-MM)."),
    _c("Label", "string", "Lineage or reference group; Other = small labels pooled."),
    LABEL,
    _c("NGenomes", "integer", "Sequenced genomes of this label in the month, country-wide.", True)] + SUPPRESS + [CAVEAT],
    "Sequenced samples only, not all cases. Do not subtract this table from the place tables: the two have separate disclosure control.", "1.2.0"))
_add(_t("GenomicVariantByLineagePeriod", PUBLIC, ["RunId", "Period", "Label", "Gene", "Variant"], "Amino-acid changes in the gene of interest by quarter and lineage.", [
    _c("Period", "string", "Collection quarter (YYYY-Qn)."),
    _c("Label", "string", "Lineage or reference group."),
    LABEL,
    _c("Gene", "string", "Gene of interest (GPC for Lassa)."),
    _c("Position", "integer", "Amino-acid position in the reference protein (1-based)."),
    _c("RefAa", "string", "Reference amino acid."),
    _c("AltAa", "string", "Amino acid found in the genome."),
    _c("Variant", "string", "RefAa + Position + AltAa (for example A76T)."),
    _c("NGenomes", "integer", "Genomes of this lineage assessed in the quarter.", True),
    _c("NCarriers", "integer", "Genomes of this lineage carrying the change in the quarter.", True)] + SUPPRESS + [CAVEAT],
    "Most cells of a small lineage are withheld; use GenomicVariantByLineage for the whole run.", "1.2.0"))
_add(_t("GenomicLineageDistance", PUBLIC, ["RunId", "Segment", "LabelA", "LabelB"], "How far apart two lineages are: the distribution of pairwise SNP distances between their genomes. Draw a collapsed lineage tree from it.", [
    _c("Segment", "string", "Genome segment."),
    _c("LabelA", "string", "First lineage (alphabetically first)."),
    _c("LabelB", "string", "Second lineage; equal to LabelA for the spread inside one lineage."),
    LABEL,
    _c("NGenomesA", "integer", "Genomes of LabelA in the comparison.", True),
    _c("NGenomesB", "integer", "Genomes of LabelB in the comparison.", True),
    _c("NPairs", "integer", "Genome pairs compared.", True),
    _c("MedianSnp", "number", "Median number of SNPs between a genome of A and a genome of B.", True),
    _c("Q25Snp", "number", "25th percentile of the SNP distance.", True),
    _c("Q75Snp", "number", "75th percentile of the SNP distance.", True)] + SUPPRESS + [CAVEAT],
    "Distances need overlapping called bases; a lineage with fewer than k genomes is not listed. No genome-level distance is sent, so there is no tree of individuals.", "1.2.0"))

# ---- Schema 1.4.0 (additive): link coverage, cluster rule summary (public); case pairs (restricted). A 1.3.x receiver ignores them.
_add(_t("GenomicLinkCoverage", PUBLIC, ["RunId", "Period", "Place"], "How many sequenced cases carry an EPID number and a lab number, by collection month and place. The gate for every case-linked analysis.", [
    _c("Period", "string", "Collection month (YYYY-MM)."),
    _c("Place", "string", "State (or LGA when the payload says so); small places pooled into Other places."),
    _c("NSequenced", "integer", "Sequenced samples.", True),
    _c("NWithEpid", "integer", "Of those, samples with a usable EPID number.", True),
    _c("NWithLabNumber", "integer", "Of those, samples with a lab number.", True)] + SUPPRESS + [CAVEAT],
    "A rate here is the share the laboratory supplied, not the share DAVT matched to a SORMAS case; DAVT measures that on the secure side.", "1.4.0"))
_add(_t("GenomicClusterRuleSummary", PUBLIC, ["RunId", "Segment"], "How many pairs of genomes the chain rule supports, rules out or finds uninformative, for the clock the run was given.", [
    _c("Segment", "string", "Genome segment."),
    _c("NSamples", "integer", "Genomes with a collection date.", True),
    _c("NPairsTested", "integer", "Pairs tested.", True),
    _c("NRuledOut", "integer", "Pairs with more differences than one chain makes plausible.", True),
    _c("NSupported", "integer", "Pairs compatible with one chain and unusually close among all pairs.", True),
    _c("NUninformative", "integer", "Pairs compatible with one chain but so common a closeness that it cannot tell a chain from background.", True),
    _c("NCloserThanClock", "integer", "Pairs closer than the clock predicts (duplicate, contamination or a shared long-lived source).", True),
    _c("RatePerSitePerYear", "number", "The substitution rate the run was given (a setting, not a finding)."),
    _c("SlackDays", "number", "The slack the run was given."),
    _c("MedianPairSnps", "number", "Median SNP distance over all pairs.", True)] + SUPPRESS + [CAVEAT],
    "The rate and slack are settings: change them and every verdict changes. Supported is not proven; only contact data prove a link.", "1.4.0"))

# ======================================================================================================================================================
# Schema 1.5.0 (additive): laboratory performance, lineage dating, introductions, genome-level tree, One Health samples.
# ======================================================================================================================================================
_add(_t("GenomicLabPerformance", PUBLIC, ["RunId", "Period", "Lab"], "Per sequencing laboratory and collection month: results, usable genomes, failures, turnaround and Ct.", [
    _c("Period", "month", "Collection month."),
    _c("Lab", "string", "Sequencing laboratory as written on the sample sheet; 'Other laboratories' when small laboratories were pooled; 'Not stated' when the sheet had none."),
    _c("NResults", "integer", "Sequenced samples.", True),
    _c("NUsable", "integer", "Samples with a usable genome (PASS or PARTIAL).", True),
    _c("NFail", "integer", "Sequenced samples without a usable genome.", True),
    _c("MedianTurnaroundMonths", "integer", "Median whole months from collection to sequencing (0 = the same month).", True),
    _c("MedianCtGpc", "number", "Median Ct of the GPC target (lower = more virus).", True)] + SUPPRESS + [CAVEAT],
    "A laboratory that receives harder samples will look worse. Turnaround is in whole months because dates are never sent.", "1.5.0"))
_add(_t("GenomicLineageTmrca", PUBLIC, ["RunId", "Segment", "Label"], "Time of the most recent common ancestor of each lineage (or reference group) on the dated tree, with the clock rate and method used.", [
    _c("Segment", "string", "Genome segment."),
    LABEL,
    _c("Label", "string", "Lineage or reference group."),
    _c("NGenomes", "integer", "Genomes of this label on the dated tree.", True),
    _c("TmrcaMonth", "month", "Month of the lineage's most recent common ancestor (posterior or point estimate).", True),
    _c("TmrcaLo95Month", "month", "Lower bound of the 95% interval; null when the method gave no interval.", True),
    _c("TmrcaHi95Month", "month", "Upper bound of the 95% interval; null when the method gave no interval.", True),
    _c("ClockRate", "number", "Substitution rate of the dated tree (substitutions per site per year); the same for every label of one tree.", True),
    _c("Method", "string", "Software, version and settings behind the dating (provenance)."),
    _c("TemporalSignal", "boolean", "True when the root-to-tip test found a clock signal; when false or null the dates are not to be interpreted.", True)] + SUPPRESS + [CAVEAT],
    "Dating is unreliable without temporal signal; a lineage's ancestor is later than the lineage's origin when sampling is sparse.", "1.5.0"))
_add(_t("GenomicIntroductionsByLineage", PUBLIC, ["RunId", "Segment", "Label", "FromPlace", "ToPlace"], "Inferred introductions into each place, by lineage and place of origin, from the ancestral place reconstruction.", [
    _c("Segment", "string", "Genome segment."),
    LABEL,
    _c("Label", "string", "Lineage or reference group of the introduced clade (the commonest label among its genomes)."),
    _c("FromPlace", "string", "Most probable place of the parent branch ('inferred origin'); small places are pooled as Other places."),
    _c("ToPlace", "string", "The place entered."),
    _c("NIntroductions", "integer", "Well-supported introductions (clades entering the place).", True),
    _c("NSingletons", "integer", "Of those, how many contain a single genome of the place (no local spread seen).", True),
    _c("Method", "string", "Method and settings (provenance)."),
    _c("MinPosterior", "number", "Posterior probability needed on both ends of a branch for it to count.")] + SUPPRESS + [CAVEAT],
    "Counts depend on who was sampled; a singleton is also what a sampling gap looks like. Not a count of people who moved.", "1.5.0"))
_add(_t("GenomicCoverageTrack", PUBLIC, ["RunId", "Segment", "BinStart"], "Sequencing depth along each genome segment in 100 bp bins, over the genomes mapped to one named reference.", [
    _c("Segment", "string", "Genome segment."),
    _c("Reference", "string", "Reference sequence the bins are counted on (the one most genomes of this segment were mapped to). Positions are on this reference; the accession is a public reference, never a sample."),
    _c("BinStart", "integer", "First position of the bin, 1-based, on the reference."),
    _c("BinEnd", "integer", "Last position of the bin."),
    _c("NGenomes", "integer", "Genomes of this segment mapped to this reference (at least k, otherwise the segment is not listed)."),
    _c("NCovered10x", "integer", "Of those, genomes with mean depth of at least 10 in this bin; null when it or its complement is 1 to k-1.", True),
    _c("MedianDepth", "number", "Median over the genomes of the mean depth in the bin.", True),
    _c("CoveredDepth", "integer", "Mean depth at or above which a genome counts as covered in a bin (10).")] + SUPPRESS + [CAVEAT],
    "Depth is read depth, not quality. Genomes mapped to another reference of the segment are not counted. Dips can be real deletions or primer or assay dropout.", "1.6.0"))
_add(_t("GenomicDiseaseMap", PUBLIC, ["RunId", "PathogenProfile", "SormasDisease"], "Which of DAVT's (SORMAS) disease names belongs to each GenoSuv isolate profile, so a genomic result can be joined to the disease of a case.", [
    _c("PathogenProfile", "string", "GenoSuv isolate profile id (the PathogenProfile of the envelope for the profile of this run)."),
    _c("ProfileName", "string", "Name of the profile."),
    _c("IsRunProfile", "boolean", "True for the profile this payload was made with."),
    _c("SormasDisease", "string", "A SORMAS disease name from DAVT's list, or NOT LISTED when DAVT has none for this profile."),
    _c("IndicatorCode", "string", "DAVT reporting indicator of that disease.", True),
    _c("DisplayName", "string", "DAVT display name of the indicator.", True),
    _c("MatchStatus", "string", "How the profile was matched to the disease name.", False, ("exact", "alias", "fuzzy", "none")),
    _c("MatchScore", "integer", "Similarity in percent (100 for exact and alias).", True),
    _c("MatchRule", "string", "Plain-language reason for the match, or why there is none.")] + SUPPRESS + [CAVEAT],
    "Reference data, not a count. An alias is a wider reporting name (polio under AFP): the profile is one cause within it. NOT LISTED means DAVT has no name: do not guess one.", "1.8.0"))
_add(_t("GenomicGeoValidation", PUBLIC, ["RunId", "Field"], "How the Nigerian rows of the sample sheet matched the SORMAS lists of states, LGAs and wards (80 percent fuzzy match). Counts only.", [
    _c("Field", "string", "state, lga or ward.", False, ("state", "lga", "ward")),
    _c("NChecked", "integer", "Nigerian rows checked (other countries are ignored)."),
    _c("NExact", "integer", "Values equal to a SORMAS name.", True),
    _c("NFuzzy", "integer", "Values matched to a SORMAS name at 80 percent or more but spelt differently.", True),
    _c("NUnknown", "integer", "Values that match no SORMAS name; the sender was asked to correct them.", True),
    _c("NMissing", "integer", "Blank values (allowed).", True)] + SUPPRESS + [CAVEAT],
    "A name that matches is not proof that the place is right, only that DAVT can join on it. Blank is allowed.", "1.8.0"))
_add(_t("GenomicTreeInfo", PUBLIC, ["RunId", "Segment"], "How the tree in GenomicTreeNodes was built, and how many tips were shown or collapsed.", [
    _c("Segment", "string", "Genome segment."),
    _c("Method", "string", "Alignment and tree method with settings."),
    _c("BranchUnit", "string", "Unit of BranchLength."),
    _c("NTips", "integer", "Sample genomes on the tree (references are not counted)."),
    _c("NTipsShown", "integer", "Tips listed in GenomicTreeNodes."),
    _c("NCollapsedTips", "integer", "Tips left out because their place had fewer than k genomes; null (withheld) when that count is 1 to k-1.", True),
    _c("MonthsWithheld", "integer", "Tips shown with the month withheld because the place and month held fewer than k genomes.")] + [CAVEAT],
    "The tree describes the sampled genomes only.", "1.5.0"))
_add(_t("GenomicTreeNodes", PUBLIC, ["RunId", "Segment", "NodeId"], "The maximum-likelihood tree as a node table: opaque tip ids, branch lengths, and per tip only label, state and collection month.", [
    _c("Segment", "string", "Genome segment."),
    LABEL,
    _c("NodeId", "string", "Opaque node id. A tip's id is the TreeTipId in GenomicCaseResults."),
    _c("ParentId", "string", "NodeId of the parent; null for the root.", True),
    _c("BranchLength", "number", "Substitutions per site on the branch above this node.", True),
    _c("IsTip", "boolean", "True for a genome."),
    _c("Label", "string", "Tips only: lineage or reference group.", True),
    _c("Place", "string", "Tips only: state (or LGA when the run used LGA detail).", True),
    _c("Month", "month", "Tips only: collection month; null when the place and month held fewer than k genomes.", True),
    _c("TipsBelow", "integer", "Listed tips below this node (1 for a tip); collapsed tips are not included."),
    _c("NCollapsedTips", "integer", "Tips of small places folded into this node; null (withheld) when 1 to k-1.", True)] + SUPPRESS + [CAVEAT],
    "A tree shows ancestry of the sequenced genomes only. Closeness on a tree is not a transmission link.", "1.5.0"))
_add(_t("GenomicOneHealthSamples", PUBLIC, ["RunId", "Period", "Place", "HostGroup"], "Non-human samples (for example rodents): tested, positive and sequenced by month, place and host group. Never mixed with human results.", [
    _c("Period", "month", "Collection month."),
    _c("Place", "string", "State (or LGA when the run used LGA detail); 'Other places' when small places were pooled."),
    _c("HostGroup", "string", "Host genus or group (for example Mastomys), generalised from the species on the sheet."),
    _c("NTested", "integer", "Samples tested.", True),
    _c("NPositive", "integer", "Samples positive.", True),
    _c("NSequenced", "integer", "Samples with a genome sequenced.", True)] + SUPPRESS + [CAVEAT],
    "Trapping effort and site choice drive these counts; a rate needs the number of traps, which is not sent.", "1.5.0"))
_add(_t("GenomicOneHealthLineage", PUBLIC, ["RunId", "Place", "HostGroup", "Label"], "Lineage counts of sequenced non-human samples by place and host group over the whole run.", [
    _c("Place", "string", "State (or LGA); 'Other places' when pooled."),
    _c("HostGroup", "string", "Host genus or group."),
    LABEL,
    _c("Label", "string", "Lineage or reference group."),
    _c("NGenomes", "integer", "Genomes of this label.", True)] + SUPPRESS + [CAVEAT],
    "Describes what was sequenced, which is the positive samples that gave a usable genome.", "1.5.0"))

# ---------------------------------------------------------------- per-table metadata used by the data dictionary (single source of truth with the specs above)
_K_RULE = ("Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no "
           "single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.")
GRAIN = {
    "GenomicRunSummary": "one row per run", "GenomicSegmentSummary": "run x segment", "GenomicLineageByPeriod": "month x place x label",
    "GenomicLineageByWeekPlace": "ISO week x place x label", "GenomicSequencingByPeriodPlace": "month x place", "GenomicCompletenessByPeriod": "month x segment",
    "GenomicQcFailureReasons": "run x reason", "GenomicClusterSummary": "segment x cluster size band", "GenomicVariantFrequencyByPeriod": "quarter x gene x variant",
    "GenomicDiversityByGroup": "segment x group", "GenomicRtEstimates": "place x window end x basis", "GenomicPhylogeographyTransitions": "segment x from-place x to-place",
    "GenomicEarlyWarningSignals": "flagged week x place x method", "GenomicSequencedDemographics": "age band x sex", "GenomicMetadataCompleteness": "run x field",
    "GenomicPipelineVersions": "run x component", "GenomicCatalog": "catalog version x analytic", "GenomicSuppressionReport": "run x table x rule",
    "GenomicSampleFunnel": "month x stage", "GenomicTurnaroundStages": "month x interval", "GenomicCtBandByLineage": "Ct target x band x label",
    "GenomicAgeSexBandByLineage": "age band x sex x label", "GenomicOutcomeByLineage": "label x outcome", "GenomicSnpDistanceDistribution": "segment x scope x distance bin",
    "GenomicGrowthRates": "label x method", "GenomicDivergenceFromReference": "segment x label", "GenomicDepthBands": "segment x breadth band",
    "GenomicVariantByLineage": "label x gene x variant", "GenomicLinkCoverage": "month x place", "GenomicClusterRuleSummary": "segment", "GenomicLineageNational": "month x label", "GenomicVariantByLineagePeriod": "quarter x label x variant", "GenomicLineageDistance": "segment x label pair", "GenomicResistanceMarkerSummary": "target x marker",
    "GenomicAssayMismatchSummary": "assay x oligo", "GenomicNegativesAuditSummary": "evidence call", "GenomicEvolutionScreenSummary": "screen x result",
    "GenomicTmrcaSkygrid": "segment x kind x time point", "GenomicDataQualityChecks": "one row per check",
    "GenomicDimPlace": "one row per place", "GenomicDimDate": "one row per calendar day", "GenomicDimLineage": "one row per label", "GenomicDimSegment": "one row per segment",
    "GenomicDimLab": "one row per laboratory", "GenomicDimAssay": "assay x oligo",
    "GenomicClusterConcordanceSummary": "segment x SNP threshold x stratum (reserved)", "GenomicContactLinkConcordance": "genome pair",
    "GenomicCaseResults": "one row per sequenced sample",
    "GenomicLabPerformance": "month x sequencing laboratory", "GenomicLineageTmrca": "segment x label", "GenomicIntroductionsByLineage": "segment x label x from-place x to-place",
    "GenomicCoverageTrack": "segment x 100 bp bin", "GenomicDiseaseMap": "profile x DAVT disease name", "GenomicGeoValidation": "state, lga or ward", "GenomicTreeInfo": "one row per segment", "GenomicTreeNodes": "segment x tree node", "GenomicOneHealthSamples": "month x place x host group", "GenomicOneHealthLineage": "place x host group x label"}
JOIN = {  # table column -> the SORMAS column(s) it is designed to be joined with (on DAVT's side)
    "GenomicLineageByPeriod": {"Period": ["DateOfOnset (month)", "DateSampleCollected (month)", "DateOfReport (month)"], "Place": ["ResponsibleRegion", "ResponsibleDistrict"]},
    "GenomicLineageByWeekPlace": {"IsoWeek": ["DateOfOnset", "DateSampleCollected", "DateOfReport (via GenomicDimDate)"], "Place": ["ResponsibleRegion", "ResponsibleDistrict"]},
    "GenomicSequencingByPeriodPlace": {"Period": ["DateOfReport (month)", "DateOfOnset (month)"], "Place": ["ResponsibleRegion", "ResponsibleDistrict"], "CasesReported": ["count of CaseId (Disease = Lassa, IsDeleted = 0)"]},
    "GenomicSampleFunnel": {"Period": ["DateSampleCollected (month)"], "Stage": ["received <- SampleUuid / FieldSampleNumber"]},
    "GenomicTurnaroundStages": {"Period": ["DateSampleCollected (month)"], "Stage": ["DateOfOnset", "DateSampleCollected", "DateSentToLaboratory", "DateReceivedInTheLaboratory", "PathogenTestDateResultReleased"]},
    "GenomicAgeSexBandByLineage": {"AgeBand": ["AgeGroup", "Age"], "Sex": ["Sex"]}, "GenomicSequencedDemographics": {"AgeBand": ["AgeGroup", "Age"], "Sex": ["Sex"]},
    "GenomicOutcomeByLineage": {"Outcome": ["CaseOutcome (Died/Survived/Unknown)", "PresentCondition"]}, "GenomicRtEstimates": {"Place": ["ResponsibleRegion"], "WindowEnd": ["DateOfOnset (case counts)"]},
    "GenomicEarlyWarningSignals": {"Place": ["ResponsibleRegion"], "WeekStart": ["DateOfOnset", "DateOfReport"]},
    "GenomicCtBandByLineage": {"Target": ["PathogenTestType", "PathogenTestResult"]}, "GenomicAssayMismatchSummary": {"AssayName": ["PathogenTestType"]},
    "GenomicNegativesAuditSummary": {"Call": ["PathogenTestResult (negative)", "CaseClassification"]},
    "GenomicDimPlace": {"SormasName": ["ResponsibleRegion", "ResponsibleDistrict"]}, "GenomicDimDate": {"DateKey": ["DateOfOnset", "DateOfReport", "DateSampleCollected", "DateReceivedInTheLaboratory", "CaseOutcomeDate"]},
    "GenomicDimLab": {"LabKey": ["LabFacility (test results table)", "LaboratoryUuid"]},
    "GenomicCaseResults": {"CaseKey": ["EpidNumber", "CaseId", "FieldSampleNumber", "SampleUuid"]},
    "GenomicContactLinkConcordance": {"PairKeyA": ["EpidNumber", "CaseId"], "PairKeyB": ["EpidNumber", "CaseId"], "ContactLinked": ["contact tracing fields (placeholders)"]},
    "GenomicClusterConcordanceSummary": {"Stratum": ["contact tracing fields (placeholders)"]}}
MIN_N = {
    "GenomicLinkCoverage": _K_RULE + " Places below k sequenced samples are pooled into Other places; NWithEpid and NWithLabNumber are null when the with or without count of a place is between 1 and k-1.",
    "GenomicClusterRuleSummary": _K_RULE + " A pair count between 1 and k-1 is null (one supported pair is two identifiable cases); a segment with fewer than k genomes is one withheld row.",
    "GenomicLineageNational": _K_RULE + " Labels below k in a month are pooled into Other (topped up); a month with fewer than k genomes is one withheld row.",
    "GenomicVariantByLineagePeriod": _K_RULE + " Listed only for a lineage-variant pair carried by at least k genomes in the run. A quarter is withheld when its genomes, carriers or non-carriers are fewer than k, and further quarters are withheld until the withheld total of each is 0 or at least k, so no cell can be recovered from GenomicVariantByLineage.",
    "GenomicLineageDistance": "A lineage with fewer than k genomes in the alignment is not listed; a pair needs at least k pairs of genomes. Aggregates only (median and quartiles), never a distance between two named genomes.",
    "GenomicVariantByLineage": _K_RULE + " A variant is listed for a lineage only if at least k of its genomes carry it; a lineage with fewer than k assessed genomes is not listed. The row is withheld when the carriers or the non-carriers number fewer than k.",
    "GenomicResistanceMarkerSummary": _K_RULE + " A marker with fewer than 10 readable genomes is listed without an estimate (NReadable only). Carriers between 1 and k-1, or non-carriers between 1 and k-1, are withheld; zero carriers is shown exactly, with UpperBoundIfNone.",
    "GenomicVariantFrequencyByPeriod": _K_RULE + " A variant carried by fewer than k genomes in total is not listed at all; a quarter is withheld when the carriers or the non-carriers are fewer than k.",
    "GenomicGrowthRates": _K_RULE + " A rate is given only for a label with at least MinN genomes (default 30) across at least 4 months.",
    "GenomicTurnaroundStages": _K_RULE + " Median and P90 are given only for at least k samples with both dates.",
    "GenomicCompletenessByPeriod": _K_RULE + " ShareComplete is also withheld when the complete or the incomplete genomes number fewer than k.",
    "GenomicOutcomeByLineage": _K_RULE + " OutcomeUnknownShare is withheld when the unknown or the known outcomes number fewer than k.",
    "GenomicClusterSummary": _K_RULE + " A cluster size band is withheld when it holds fewer than k genomes (or was pooled to protect a smaller band).",
    "GenomicRtEstimates": "Estimated by the epi models, which hide windows with fewer than k cases; DAVT must not re-derive counts from it.",
    "GenomicEarlyWarningSignals": "Only flagged weeks are listed; Observed and UpperLimit are null when the count is below k.",
    "GenomicPhylogeographyTransitions": "Places with fewer than k tips are pooled into 'Other places'; if the pool is still below k its transitions are left out.",
    "GenomicTmrcaSkygrid": "Model estimates over the whole run; no small-cell issue, but not given when BEAST refused to run.",
    "GenomicDimPlace": "Only places with at least k sequenced samples are listed (the rest are in 'Other places').",
    "GenomicDimLineage": "Only labels carried by at least k genomes are listed.", "GenomicDimDate": "No counts.", "GenomicDimSegment": "No counts.", "GenomicDimLab": "No counts.", "GenomicDimAssay": "No counts.",
    "GenomicPipelineVersions": "No counts.", "GenomicCatalog": "No counts.", "GenomicSuppressionReport": "Counts of cells only, never the withheld values.",
    "GenomicDataQualityChecks": "No counts of people.", "GenomicClusterConcordanceSummary": _K_RULE + " (reserved)", "GenomicContactLinkConcordance": "Restricted tier; case level; secure side only (reserved).",
    "GenomicCaseResults": "Restricted tier; case level; secure side only.",
    "GenomicLabPerformance": _K_RULE + " Laboratories below k results in a month are pooled into Other laboratories (topped up); NUsable and NFail are both null when either number is between 1 and k-1; the median turnaround and Ct are given only for at least k samples.",
    "GenomicLineageTmrca": "A label with fewer than k genomes on the tree is not listed. Model estimates; no counts of people.",
    "GenomicIntroductionsByLineage": _K_RULE + " Places with fewer than k genomes are pooled as Other places before the reconstruction. A count between 1 and k-1 is null.",
    "GenomicCoverageTrack": "A segment with fewer than k genomes on its reference is not listed; a covered count of 1 to k-1 (or its complement) is null; the median is over at least k genomes.",
    "GenomicDiseaseMap": "Reference data: no counts.",
    "GenomicGeoValidation": "A count of 1 to k-1 (and any value that would reveal it by subtraction) is null; a field with fewer than k Nigerian rows is not listed.",
    "GenomicTreeInfo": "No counts of people; NTips is given only when at least k genomes are on the tree.",
    "GenomicTreeNodes": "Tips of places with fewer than k genomes are collapsed into their parent. The month of a tip is withheld when its place and month held fewer than k genomes. Tip ids are opaque; the mapping to a case is in the restricted GenomicCaseResults only.",
    "GenomicOneHealthSamples": _K_RULE + " Places below k tested samples in a month and host group are pooled; positive and sequenced counts are withheld when the with or without number is between 1 and k-1.",
    "GenomicOneHealthLineage": _K_RULE + " A place and host group with fewer than k genomes is pooled or withheld."}
UNITS = {"NCovered10x": "genomes", "MedianDepth": "mean read depth", "NWithEpid": "samples", "NResults": "samples", "NUsable": "samples", "MedianTurnaroundMonths": "months", "MedianCtGpc": "Ct", "ClockRate": "substitutions per site per year", "NIntroductions": "introductions", "NSingletons": "introductions", "BranchLength": "substitutions per site", "NTipsBelow": "genomes", "NCollapsedTips": "genomes", "NTips": "genomes", "NTipsShown": "genomes", "MonthsWithheld": "genomes", "NPositive": "samples", "NWithLabNumber": "samples", "NPairsTested": "pairs", "NRuledOut": "pairs", "NSupported": "pairs", "NUninformative": "pairs", "NCloserThanClock": "pairs", "RatePerSitePerYear": "substitutions per site per year", "SlackDays": "days", "MedianPairSnps": "SNPs", "ComparedSites": "sites", "ExpectedSnps": "SNPs", "ShareOfPairsThisClose": "proportion (0-1)", "NLibraries": "libraries", "CtGpc": "Ct", "CtL": "Ct", "MedianSnp": "SNPs", "Q25Snp": "SNPs", "Q75Snp": "SNPs", "NGenomesA": "genomes", "NGenomesB": "genomes", "NReadable": "genomes", "ShareLo95": "proportion (0-1)", "ShareHi95": "proportion (0-1)", "UpperBoundIfNone": "proportion (0-1)", "NGenomes": "genomes", "NSamples": "samples", "NSequenced": "samples", "NPassQc": "samples", "NPass": "samples", "NPartial": "samples", "NFail": "samples", "NNotSequenced": "samples",
         "NClusters": "clusters", "NCarriers": "genomes", "NPairs": "genome pairs", "NTested": "samples or genomes", "NResult": "samples or genomes", "NRecords": "records", "NCellsPooled": "cells",
         "NCellsSuppressed": "cells", "NWithMismatch": "genomes", "NWith3PrimeMismatch": "genomes", "NPeriods": "months", "MinN": "genomes", "CasesReported": "cases", "Observed": "cases or samples",
         "MedianCompleteness": "proportion (0-1)", "ShareComplete": "proportion (0-1)", "ShareFilled": "proportion (0-1)", "OutcomeUnknownShare": "proportion (0-1)", "CompleteCutoff": "proportion (0-1)",
         "MedianContainment": "proportion (0-1)", "Q10Containment": "proportion (0-1)", "PiPerSite": "substitutions per site", "TajimasD": "unitless", "Rt": "ratio", "RtLo95": "ratio", "RtHi95": "ratio",
         "GrowthRatePerYear": "log-odds per year", "Lo95": "same as Estimate / GrowthRatePerYear", "Hi95": "same as Estimate / GrowthRatePerYear", "Estimate": "calendar year, substitutions/site/year or Ne x generation time (see Kind)",
         "Ess": "effective samples", "MedianDays": "days", "P90Days": "days", "DaysApart": "days", "SnpDistance": "SNPs", "BinLow": "SNPs", "BinHigh": "SNPs", "DepthGate": "x (read depth)",
         "ExpectedChanges": "expected place changes", "KAnonymity": "genomes (k)", "ExpectedLength": "nucleotides", "MinLength": "nucleotides", "MaxLength": "nucleotides", "Position": "amino-acid position",
         "UpperLimit": "same as Observed", "CompletenessS": "proportion (0-1)", "CompletenessL": "proportion (0-1)", "CompletenessPrimary": "proportion (0-1)", "Year": "calendar year", "DayOfWeekIso": "1 = Monday"}
for _n, _t_ in TABLES.items():
    _t_.kind = "dimension" if _n.startswith("GenomicDim") else ("report" if _n in ("GenomicSuppressionReport", "GenomicDataQualityChecks", "GenomicCatalog", "GenomicPipelineVersions") else "fact")
    _t_.grain = GRAIN.get(_n, "")
    _t_.join = JOIN.get(_n, {})
    _t_.min_n = MIN_N.get(_n, _K_RULE if any(c.name == "Suppressed" for c in _t_.columns) else "No counts.")
    for _c_ in _t_.columns:
        _c_.unit = UNITS.get(_c_.name, _c_.unit)

PUBLIC_TABLES = [n for n, t in TABLES.items() if t.tier == PUBLIC]
RESTRICTED_TABLES = [n for n, t in TABLES.items() if t.tier == RESTRICTED]

ENVELOPE_FIELDS = [
    ("SchemaVersion", "string", "Semver of this contract."), ("PayloadKind", "string", "PublicAggregate or RestrictedCaseLevel."),
    ("PayloadId", "string", "uuid4 of this payload (the Idempotency-Key)."), ("BatchId", "string", "Run id plus a generation counter."),
    ("Supersedes", "string|null", "PayloadId this payload replaces (same run and kind), or null."), ("GeneratedAt", "datetime", "UTC time the payload was built."),
    ("DataCutoff", "month|null", "Latest collection month in the data."), ("GenosuvVersion", "string", "GenoSuv version."),
    ("PathogenProfile", "string", "Pathogen profile id."), ("RunId", "string", "Run id."), ("ParamsHash", "string", "sha256 of the run settings without secrets."),
    ("KAnonymity", "integer", "Smallest group shown."), ("GeoLevel", "string", "state or lga."), ("Tables", "object", "Table name to {TableVersion, Rows}.")]

# Optional envelope blocks (1.7.0). Absent in older payloads; a receiver must accept a payload without them.
ENVELOPE_OPTIONAL = [
    ("Submitter", "object|null", "Who sent this payload: Name, Email, Organisation, Role (optional), ConsentToShare (always true when present) and RecordedAt. Contact details of the sender, never of a patient; "
                                 "used to ask about a payload."),
    ("RunInfo", "object|null", "How the payload was made: Interface (command line, web interface or pipeline), OperatingSystem, PythonVersion and the Settings that shape the numbers.")]


# ---------------------------------------------------------------- JSON Schema export
def _col_schema(c: Col) -> dict:
    s: dict = {"type": [TYPES[c.type], "null"] if c.nullable else TYPES[c.type], "description": c.desc}
    if c.type in PATTERNS:
        s["pattern"] = PATTERNS[c.type]
    if c.enum:
        s["enum"] = list(c.enum) + ([None] if c.nullable else [])
    return s


def table_schema(t: Table) -> dict:
    return {"$schema": "https://json-schema.org/draft/2020-12/schema", "$id": f"https://example.invalid/genosuv/davt/v{SCHEMA_MAJOR}/{t.name}.json",
            "title": t.name, "description": t.desc, "type": "object",
            "properties": {c.name: _col_schema(c) for c in t.columns}, "required": t.colnames, "additionalProperties": True}


def envelope_schema() -> dict:
    tables = {}
    for n, t in TABLES.items():
        row = table_schema(t)
        row.pop("$schema"), row.pop("$id")
        tables[n] = {"type": "object", "properties": {"TableVersion": {"type": "string", "pattern": r"^\d+\.\d+\.\d+$"},
                                                      "Rows": {"type": "array", "items": row}},
                     "required": ["TableVersion", "Rows"], "additionalProperties": True}
    props = {}
    for n, ty, d in ENVELOPE_FIELDS:
        if n == "Tables":
            props[n] = {"type": "object", "properties": tables, "additionalProperties": True}
        elif n == "SchemaVersion":
            props[n] = {"type": "string", "pattern": rf"^{SCHEMA_MAJOR}\.\d+\.\d+$", "description": d}
        elif n == "PayloadKind":
            props[n] = {"type": "string", "enum": list(KIND.values()), "description": d}
        elif n == "KAnonymity":
            props[n] = {"type": "integer", "minimum": 2, "description": d}
        elif n == "GeoLevel":
            props[n] = {"type": "string", "enum": ["state", "lga"], "description": d}
        elif n == "PayloadId":
            props[n] = {"type": "string", "pattern": r"^[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$", "description": d}
        else:
            base = ty.split("|")[0]
            nullable = ty.endswith("|null")
            s = {"type": [TYPES.get(base, base), "null"] if nullable else TYPES.get(base, base), "description": d}
            if base in PATTERNS:
                s["pattern"] = PATTERNS[base]
            props[n] = s
    props["Submitter"] = {"type": ["object", "null"], "description": ENVELOPE_OPTIONAL[0][2],
                          "properties": {"Name": {"type": "string", "minLength": 2, "maxLength": 200}, "Email": {"type": "string", "maxLength": 254, "pattern": r"^[^@\s]+@[^@\s]+\.[A-Za-z]{2,}$"},
                                         "Organisation": {"type": "string", "minLength": 1, "maxLength": 200}, "Role": {"type": ["string", "null"], "maxLength": 100},
                                         "ConsentToShare": {"const": True}, "RecordedAt": {"type": "string"}},
                          "required": ["Name", "Email", "Organisation", "ConsentToShare"], "additionalProperties": True}
    props["RunInfo"] = {"type": ["object", "null"], "description": ENVELOPE_OPTIONAL[1][2],
                        "properties": {"Interface": {"type": "string"}, "OperatingSystem": {"type": "string"}, "PythonVersion": {"type": "string"}, "Settings": {"type": "object"}},
                        "additionalProperties": True}
    return {"$schema": "https://json-schema.org/draft/2020-12/schema", "$id": f"https://example.invalid/genosuv/davt/v{SCHEMA_MAJOR}/envelope.json",
            "title": "GenoSuv DAVT payload envelope", "type": "object", "properties": props,
            "required": [n for n, _, _ in ENVELOPE_FIELDS], "additionalProperties": True}


def export_schemas(directory=None) -> list:
    d = Path(directory or SCHEMA_DIR)
    d.mkdir(parents=True, exist_ok=True)
    written = []
    docs = {"envelope.json": envelope_schema(), **{f"{n}.json": table_schema(t) for n, t in TABLES.items()}}
    for name, obj in docs.items():
        p = d / name
        p.write_text(json.dumps(obj, indent=1, sort_keys=False) + "\n", encoding="utf-8", newline="\n")
        written.append(p)
    return written
