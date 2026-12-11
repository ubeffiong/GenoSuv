# DAVT data dictionary (schema 1.8.0)

Generated from `genosuv/davt/contract.py` by `genosuv davt-dictionary`. Do not edit by hand; the machine-readable copy is `genosuv/data/davt/data_dictionary.json` (and `DATA_DICTIONARY.json` inside every archived payload).

## Conventions

- **Keys and versions.** Every row carries PayloadId and RunId. A table's key is listed with it; the key is unique within a payload. SchemaVersion and TableVersion are in the envelope (semver).
- **Suppressed.** True when one or more values in the row were withheld by disclosure control (small cell). The withheld values are NULL, never a small number. Rows with Suppressed = true must be kept and shown as 'withheld', not dropped or treated as zero.
- **Pooled.** True when the row stands for several small categories pooled together ('Other places', 'Other', 'Other age bands'). Pooled rows are not additive with the rows they absorbed.
- **NULL.** NULL = not applicable or not available. In a table with Suppressed, NULL together with Suppressed = true means withheld; they are distinct. In the CSV copies NULL is written as the token \N and an empty cell is an empty string.
- **k-anonymity.** KAnonymity (envelope, at least 2, default 5) is the smallest group shown. Each table's MinimumN rule says exactly what is pooled or withheld.
- **Label and LabelIsLineage.** A label is a lineage only when LabelIsLineage = true. Otherwise it is a nearest-reference group, which is a clustering label and must not be shown as a lineage.
- **Dates.** Fact tables use calendar months (YYYY-MM), quarters (YYYY-Qn) or ISO weeks (YYYY-Www, Monday start). GenomicDimDate also gives the Sunday-start (MMWR / WHO style) week; no fact table uses it, so DAVT can regroup SORMAS dates to either definition through GenomicDimDate. No case's exact date appears in the public tier.
- **Places.** State level unless the run used LGA detail (envelope GeoLevel). PlaceKey is the exact string in the fact tables; GenomicDimPlace gives the matching rule to SORMAS ResponsibleRegion / ResponsibleDistrict and lists unmatched places. No coordinates are given.
- **Counts describe sequenced samples.** Unless a column says otherwise, counts are of samples that were sequenced, not of all cases. Incidence comes from SORMAS (joined by DAVT).
- **Nothing is imputed.** A value that could not be computed is NULL; GenomicDataQualityChecks lists every reconciliation check run on the payload.

## Relationships

```mermaid
erDiagram
    GenomicSegmentSummary }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicLineageByPeriod }o--|| GenomicDimDate : "Period = Month"
    GenomicLineageByPeriod }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicLineageByPeriod }o--|| GenomicDimLineage : "Label = Label"
    GenomicSequencingByPeriodPlace }o--|| GenomicDimDate : "Period = Month"
    GenomicSequencingByPeriodPlace }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicCompletenessByPeriod }o--|| GenomicDimDate : "Period = Month"
    GenomicCompletenessByPeriod }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicClusterSummary }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicDiversityByGroup }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicRtEstimates }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicPhylogeographyTransitions }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicEarlyWarningSignals }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicClusterConcordanceSummary }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicContactLinkConcordance }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicLineageByWeekPlace }o--|| GenomicDimDate : "IsoWeek = IsoWeek"
    GenomicLineageByWeekPlace }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicLineageByWeekPlace }o--|| GenomicDimLineage : "Label = Label"
    GenomicSampleFunnel }o--|| GenomicDimDate : "Period = Month"
    GenomicTurnaroundStages }o--|| GenomicDimDate : "Period = Month"
    GenomicCtBandByLineage }o--|| GenomicDimLineage : "Label = Label"
    GenomicAgeSexBandByLineage }o--|| GenomicDimLineage : "Label = Label"
    GenomicOutcomeByLineage }o--|| GenomicDimLineage : "Label = Label"
    GenomicVariantFrequencyByPeriod }o--|| GenomicDimDate : "Period = Quarter"
    GenomicSnpDistanceDistribution }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicGrowthRates }o--|| GenomicDimLineage : "Label = Label"
    GenomicDivergenceFromReference }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicDivergenceFromReference }o--|| GenomicDimLineage : "Label = Label"
    GenomicDepthBands }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicAssayMismatchSummary }o--|| GenomicDimAssay : "AssayName = AssayName"
    GenomicAssayMismatchSummary }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicTmrcaSkygrid }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicVariantByLineage }o--|| GenomicDimLineage : "Label = Label"
    GenomicLineageNational }o--|| GenomicDimLineage : "Label = Label"
    GenomicVariantByLineagePeriod }o--|| GenomicDimLineage : "Label = Label"
    GenomicLineageDistance }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicLinkCoverage }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicClusterRuleSummary }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicLabPerformance }o--|| GenomicDimDate : "Period = Month"
    GenomicLineageTmrca }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicLineageTmrca }o--|| GenomicDimLineage : "Label = Label"
    GenomicIntroductionsByLineage }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicIntroductionsByLineage }o--|| GenomicDimLineage : "Label = Label"
    GenomicCoverageTrack }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicTreeInfo }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicTreeNodes }o--|| GenomicDimSegment : "Segment = Segment"
    GenomicTreeNodes }o--|| GenomicDimLineage : "Label = Label"
    GenomicTreeNodes }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicTreeNodes }o--|| GenomicDimDate : "Month = Month"
    GenomicOneHealthSamples }o--|| GenomicDimDate : "Period = Month"
    GenomicOneHealthSamples }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicOneHealthLineage }o--|| GenomicDimPlace : "Place = PlaceKey"
    GenomicOneHealthLineage }o--|| GenomicDimLineage : "Label = Label"
```

Fact tables relate to dimensions many-to-one. Join on the exact strings; rows with `Pooled = true` or `Suppressed = true` have no dimension row to match.

## SORMAS join guide (joins are done on DAVT's side, in SQL)

| Table | Column | Designed to join with SORMAS |
|---|---|---|
| GenomicLineageByPeriod | Period | DateOfOnset (month); DateSampleCollected (month); DateOfReport (month) |
| GenomicLineageByPeriod | Place | ResponsibleRegion; ResponsibleDistrict |
| GenomicSequencingByPeriodPlace | Period | DateOfReport (month); DateOfOnset (month) |
| GenomicSequencingByPeriodPlace | Place | ResponsibleRegion; ResponsibleDistrict |
| GenomicSequencingByPeriodPlace | CasesReported | count of CaseId (Disease = Lassa, IsDeleted = 0) |
| GenomicRtEstimates | Place | ResponsibleRegion |
| GenomicRtEstimates | WindowEnd | DateOfOnset (case counts) |
| GenomicEarlyWarningSignals | Place | ResponsibleRegion |
| GenomicEarlyWarningSignals | WeekStart | DateOfOnset; DateOfReport |
| GenomicSequencedDemographics | AgeBand | AgeGroup; Age |
| GenomicSequencedDemographics | Sex | Sex |
| GenomicClusterConcordanceSummary | Stratum | contact tracing fields (placeholders) |
| GenomicContactLinkConcordance | PairKeyA | EpidNumber; CaseId |
| GenomicContactLinkConcordance | PairKeyB | EpidNumber; CaseId |
| GenomicContactLinkConcordance | ContactLinked | contact tracing fields (placeholders) |
| GenomicCaseResults | CaseKey | EpidNumber; CaseId; FieldSampleNumber; SampleUuid |
| GenomicDimPlace | SormasName | ResponsibleRegion; ResponsibleDistrict |
| GenomicDimDate | DateKey | DateOfOnset; DateOfReport; DateSampleCollected; DateReceivedInTheLaboratory; CaseOutcomeDate |
| GenomicDimLab | LabKey | LabFacility (test results table); LaboratoryUuid |
| GenomicLineageByWeekPlace | IsoWeek | DateOfOnset; DateSampleCollected; DateOfReport (via GenomicDimDate) |
| GenomicLineageByWeekPlace | Place | ResponsibleRegion; ResponsibleDistrict |
| GenomicSampleFunnel | Period | DateSampleCollected (month) |
| GenomicSampleFunnel | Stage | received <- SampleUuid / FieldSampleNumber |
| GenomicTurnaroundStages | Period | DateSampleCollected (month) |
| GenomicTurnaroundStages | Stage | DateOfOnset; DateSampleCollected; DateSentToLaboratory; DateReceivedInTheLaboratory; PathogenTestDateResultReleased |
| GenomicCtBandByLineage | Target | PathogenTestType; PathogenTestResult |
| GenomicAgeSexBandByLineage | AgeBand | AgeGroup; Age |
| GenomicAgeSexBandByLineage | Sex | Sex |
| GenomicOutcomeByLineage | Outcome | CaseOutcome (Died/Survived/Unknown); PresentCondition |
| GenomicAssayMismatchSummary | AssayName | PathogenTestType |
| GenomicNegativesAuditSummary | Call | PathogenTestResult (negative); CaseClassification |

Tables by tier: **public** tables are aggregates safe for a public visualisation; **restricted** tables are case level, for DAVT's secure side only; **dimension** tables carry no counts.

## Dimension tables

### GenomicDimPlace

Places used in the fact tables, with the exact string used in GenoSuv's data and the name to match in SORMAS.

- Tier: **public**; version 1.0.0; grain: one row per place; key: `RunId, PlaceKey, PlaceLevel`
- Minimum-n rule: Only places with at least k sequenced samples are listed (the rest are in 'Other places').
- Reading note: Only places with at least k sequenced samples are listed; smaller places are inside 'Other places'. No coordinates are ever given.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| PlaceKey | string | no |  |  | Exactly as it appears in the Place column of the fact tables (after trimming and capitalisation). |
| PlaceLevel | string | no |  | state, lga | Detail level of the place. |
| ParentState | string | yes |  |  | For an LGA, the state it belongs to. |
| GeopoliticalZone | string | yes |  |  | Nigerian geopolitical zone of the state (North-West, North-East, North-Central, South-West, South-East, South-South). |
| SormasName | string | yes |  |  | The name to join to SORMAS: the canonical state name (no 'State' suffix; FCT for the Federal Capital Territory), compared case-insensitively after trimming. Null when unmatched or pooled. |
| MatchStatus | string | no |  | matched, unmatched, pooled | matched = a recognised Nigerian state; unmatched = not recognised, to be mapped by hand; pooled = the 'Other places' pool. |
| MatchRule | string | no |  |  | Plain-language mapping rule applied. |

### GenomicDimDate

One row per calendar day covering the data, with every week, month and season definition the fact tables use.

- Tier: **public**; version 1.0.0; grain: one row per calendar day; key: `RunId, DateKey`
- Minimum-n rule: No counts.
- Reading note: Fact tables use: month tables = Month; week tables = IsoWeek (Monday start); quarter tables = Quarter.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| DateKey | date | no |  |  | Calendar day. |
| Year | integer | no | calendar year |  | Calendar year. |
| Quarter | string | no |  |  | YYYY-Qn. |
| Month | month | no |  |  | YYYY-MM (the Period of month-level fact tables). |
| IsoWeek | string | no |  |  | ISO-8601 week, Monday start, written YYYY-Www (the IsoWeek of week-level fact tables). |
| IsoWeekStart | date | no |  |  | Monday of the ISO week. |
| EpiWeekSun | string | no |  |  | Sunday-start epidemiological week (MMWR / WHO style), written YYYY-SWww; week 1 is the first week with at least four days in the year. SORMAS and NCDC reports must be matched to whichever definition they use. |
| EpiWeekSunStart | date | no |  |  | Sunday of the Sunday-start week. |
| DayOfWeekIso | integer | no | 1 = Monday |  | 1 = Monday ... 7 = Sunday. |
| SeasonFlag | boolean | no |  |  | True when the month is in the assumed high-transmission season (the dashboard_season_months setting, default December to March). An assumption, not a finding. |
| InDataRange | boolean | no |  |  | True from the first to the last collection month in the data. |

### GenomicDimLineage

Labels used in the fact tables and what each one means.

- Tier: **public**; version 1.0.0; grain: one row per label; key: `RunId, Label`
- Minimum-n rule: Only labels carried by at least k genomes are listed.
- Reading note: Only labels carried by at least k genomes are listed.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Label | string | no |  |  | Lineage or nearest-reference group, as in the Label columns; 'Other' for the pool. |
| LabelKind | string | no |  | lineage, reference_group, pooled | lineage = curated designation; reference_group = nearest-reference group, NOT a lineage; pooled = small labels pooled. |
| IsCuratedLineage | boolean | no |  |  | True only for a curated lineage designation. |
| Definition | string | no |  |  | How the label is assigned. |
| Source | string | yes |  |  | Where the label comes from (curated panel, Nextclade, nearest-reference screen). |
| ParentGroup | string | yes |  |  | Parent group when the label has one, otherwise null. |

### GenomicDimSegment

Genome segments of the pathogen profile.

- Tier: **public**; version 1.0.0; grain: one row per segment; key: `RunId, Segment`
- Minimum-n rule: No counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Segment id (S, L for Lassa; G for one-segment pathogens). |
| SegmentName | string | no |  |  | Name of the segment. |
| ExpectedLength | integer | no | nucleotides |  | Expected length in nucleotides (approximate default). |
| MinLength | integer | yes | nucleotides |  | Shortest plausible length. |
| MaxLength | integer | yes | nucleotides |  | Longest plausible length. |
| Genes | string | yes |  |  | Genes encoded (semicolon separated). |

### GenomicDimLab

The sequencing laboratory that produced this run.

- Tier: **public**; version 1.0.0; grain: one row per laboratory; key: `RunId, LabKey`
- Minimum-n rule: No counts.
- Reading note: SORMAS LabFacility names are matched by DAVT; GenoSuv does not hold the SORMAS laboratory list.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| LabKey | string | no |  |  | Stable key (LAB01 when the name is not shared). |
| LabName | string | yes |  |  | Laboratory name from the lab_name setting, or a generic label. |
| Role | string | no |  | sequencing | Role of the laboratory. |
| Anonymised | boolean | no |  |  | True when the name was not supplied and a generic label is used. |

### GenomicDimAssay

Oligos of the user's diagnostic assays (identifiers only: never sequences).

- Tier: **public**; version 1.0.0; grain: assay x oligo; key: `RunId, AssayName, OligoId`
- Minimum-n rule: No counts.
- Reading note: Built only when the user supplied an assay table; the public tier never carries sequences.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| AssayName | string | no |  |  | Assay name from the user's assay table. |
| OligoId | string | no |  |  | Oligo identifier (for example F1, R1, P1). |
| OligoRole | string | yes |  |  | F = forward primer, R = reverse primer, P = probe. |
| TargetSegment | string | yes |  |  | Genome segment the oligo targets. |

## Fact tables

### GenomicRunSummary

One row per run: how many samples were sequenced and how many genomes passed.

- Tier: **public**; version 1.0.0; grain: one row per run; key: `RunId`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: Totals describe sequenced samples, not incidence.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Pathogen | string | no |  |  | Pathogen profile id (for example lassa). |
| NSamples | integer | yes | samples |  | Samples in the run's sample table. |
| NSequenced | integer | yes | samples |  | Samples that were sequenced. |
| NNotSequenced | integer | yes | samples |  | Samples in the table that were not sequenced. |
| NPass | integer | yes | samples |  | Samples whose genome passed QC. |
| NPartial | integer | yes | samples |  | Samples with a partial genome. |
| NFail | integer | yes | samples |  | Samples sequenced without a usable genome. |
| DepthGate | number | yes | x (read depth) |  | Minimum depth used by the pipeline (operational default, not validated). |
| DataCutoff | month | yes |  |  | Latest collection month in the data. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicSegmentSummary

Per segment genome quality. Segments are never collapsed into one number.

- Tier: **public**; version 1.0.0; grain: run x segment; key: `RunId, Segment`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment (S, L for Lassa; G for one-segment pathogens). |
| NGenomes | integer | yes | genomes |  | Genomes assessed for this segment. |
| NPass | integer | yes | samples |  | Passing QC. |
| NPartial | integer | yes | samples |  | Partial. |
| NFail | integer | yes | samples |  | Failing. |
| MedianCompleteness | number | yes | proportion (0-1) |  | Median called share of the expected segment length (0 to 1). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicLineageByPeriod

Sequenced genomes by month, place and lineage (or nearest-reference group).

- Tier: **public**; version 1.0.0; grain: month x place x label; key: `RunId, Period, Place, Label`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: Counts describe sequenced samples only, not all cases.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | month | no |  |  | Collection month. |
| Place | string | no |  |  | State (or LGA when the run used LGA detail); 'Other places' when small places were pooled; 'Withheld' when only a withheld row exists. |
| Label | string | yes |  |  | Lineage or nearest-reference group; 'Other' when small categories were pooled. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NGenomes | integer | yes | genomes |  | Genomes with this label, place and month. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicSequencingByPeriodPlace

Samples sequenced by month and place; CasesReported is for the SORMAS join.

- Tier: **public**; version 1.0.0; grain: month x place; key: `RunId, Period, Place`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | month | no |  |  | Collection month. |
| Place | string | no |  |  | State (or LGA); 'Other places' when pooled; 'Withheld' for a withheld row. |
| NSequenced | integer | yes | samples |  | Samples sequenced. |
| NPassQc | integer | yes | samples |  | Samples whose genome passed QC. |
| CasesReported | integer | yes | cases |  | Cases reported in SORMAS for the same month and place. Null until the SORMAS join fills it. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicCompletenessByPeriod

Genome completeness by month and segment.

- Tier: **public**; version 1.0.0; grain: month x segment; key: `RunId, Period, Segment`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. ShareComplete is also withheld when the complete or the incomplete genomes number fewer than k.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | month | no |  |  | Collection month. |
| Segment | string | no |  |  | Genome segment. |
| NGenomes | integer | yes | genomes |  | Genomes assessed. |
| MedianCompleteness | number | yes | proportion (0-1) |  | Median called share of the expected length. |
| ShareComplete | number | yes | proportion (0-1) |  | Share of genomes at or above the completeness cut-off (0 to 1). |
| CompleteCutoff | number | yes | proportion (0-1) |  | The cut-off used (operational default, not validated). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicQcFailureReasons

Sequenced samples that did not give a passing genome, by reason.

- Tier: **public**; version 1.0.0; grain: run x reason; key: `RunId, Reason`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Reason | string | no |  |  | Plain-language reason; 'Other reasons' when pooled. |
| NSamples | integer | yes | samples |  | Samples with this reason. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicClusterSummary

SNP-distance clusters by size band. No membership is given.

- Tier: **public**; version 1.0.0; grain: segment x cluster size band; key: `RunId, Segment, SizeBand`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. A cluster size band is withheld when it holds fewer than k genomes (or was pooled to protect a smaller band).
- Reading note: A cluster is a SNP-distance group, not proof of a transmission chain.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment the clusters were built on. |
| SizeBand | string | no |  | 1, 2, 3-4, 5-9, 10+ | Cluster size band. |
| NGenomes | integer | yes | genomes |  | Genomes in clusters of this size band. |
| NClusters | integer | yes | clusters |  | Clusters in this band. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicDiversityByGroup

Nucleotide diversity per group.

- Tier: **public**; version 1.0.0; grain: segment x group; key: `RunId, Segment, GroupLabel`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| GroupLabel | string | no |  |  | ALL or group=value as written by the pipeline. |
| NGenomes | integer | yes | genomes |  | Genomes in the group. |
| PiPerSite | number | yes | substitutions per site |  | Nucleotide diversity per site. |
| TajimasD | number | yes | unitless |  | Tajima's D (exploratory). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicRtEstimates

Effective reproduction number from the epi models.

- Tier: **public**; version 1.0.0; grain: place x window end x basis; key: `RunId, Place, WindowEnd, Basis`
- Minimum-n rule: Estimated by the epi models, which hide windows with fewer than k cases; DAVT must not re-derive counts from it.
- Reading note: Rt from sequenced samples is not incidence-based Rt.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Place | string | no |  |  | All, or a state with enough cases. |
| WindowEnd | date | no |  |  | Last day of the estimation window (week-level; never a case date). |
| Rt | number | yes | ratio |  | Posterior median. |
| RtLo95 | number | yes | ratio |  | Lower 95% credible bound. |
| RtHi95 | number | yes | ratio |  | Upper 95% credible bound. |
| Basis | string | no |  | sample_table, case_counts | sample_table (sequenced samples only) or case_counts (reported incidence). |
| Provisional | boolean | yes |  |  | True when recent data are still incomplete. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicPhylogeographyTransitions

Expected place changes along the tree (parsimony).

- Tier: **public**; version 1.0.0; grain: segment x from-place x to-place; key: `RunId, Segment, FromPlace, ToPlace`
- Minimum-n rule: Places with fewer than k tips are pooled into 'Other places'; if the pool is still below k its transitions are left out.
- Reading note: Describes the sequences that were sampled, not the route or direction of spread.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| FromPlace | string | no |  |  | Place of the parent branch (small places pooled as Other). |
| ToPlace | string | no |  |  | Place of the child branch. |
| ExpectedChanges | number | yes | expected place changes |  | Expected number of changes along the tree. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicEarlyWarningSignals

Weeks flagged as unusual by the epi models.

- Tier: **public**; version 1.0.0; grain: flagged week x place x method; key: `RunId, Place, WeekStart, Method`
- Minimum-n rule: Only flagged weeks are listed; Observed and UpperLimit are null when the count is below k.
- Reading note: A signal is a prompt to look, not an outbreak.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Place | string | no |  |  | All, or a state with enough cases. |
| WeekStart | date | no |  |  | First day of the week. |
| Method | string | no |  |  | Detection method (farrington or ears). |
| Observed | integer | yes | cases or samples |  | Cases or samples observed. |
| UpperLimit | number | yes | same as Observed |  | Upper limit of the expected range. |
| Signal | boolean | no |  |  | True when the week exceeded the limit. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicSequencedDemographics

Sequenced samples by age band and sex.

- Tier: **public**; version 1.0.0; grain: age band x sex; key: `RunId, AgeBand, Sex`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| AgeBand | string | no |  |  | Age band. |
| Sex | string | no |  |  | Sex as recorded; 'Unknown' when missing. |
| NSequenced | integer | yes | samples |  | Samples sequenced. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicMetadataCompleteness

How completely each field of the sample table is filled.

- Tier: **public**; version 1.0.0; grain: run x field; key: `RunId, Field`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Field | string | no |  |  | Field name in the sample table. |
| NRecords | integer | yes | records |  | Records in the sample table. |
| ShareFilled | number | yes | proportion (0-1) |  | Share of records with a value (0 to 1). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicClusterConcordanceSummary

Genomic pairs within a SNP threshold, with and without a recorded contact link. RESERVED: no rows until a contact extract is supplied.

- Tier: **public**; version 1.0.0; grain: segment x SNP threshold x stratum (reserved); key: `RunId, Segment, SnpThreshold, Stratum`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. (reserved)
- Reading note: Close genomes without a recorded contact link may mean unrecorded contact, a shared source (for example rodents) or chance; it is not evidence of transmission.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment the distances come from. |
| SnpThreshold | integer | no |  |  | SNP distance at or below which a pair counts as genomically close. |
| Stratum | string | no |  |  | Pairs split as: linked_close, close_not_linked, linked_not_close, not_close_not_linked. |
| NPairs | integer | yes | genome pairs |  | Pairs in the stratum. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicContactLinkConcordance

Pairs of cases whose genomes are plausibly close (SNP distance and days apart within the run settings), for DAVT to compare with contact data. ContactLinked stays null until SORMAS contact data is supplied. Secure side only.

- Tier: **restricted**; version 1.0.0; grain: genome pair; key: `RunId, PairKeyA, PairKeyB`
- Minimum-n rule: Restricted tier; case level; secure side only (reserved).

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| PairKeyA | string | no |  |  | EpidNumber or anonymous sample label of the first case. |
| PairKeyB | string | no |  |  | EpidNumber or anonymous sample label of the second case. |
| PairKeyKind | string | no |  | EpidNumber, CaseId, SampleRef | What the keys are. |
| Segment | string | no |  |  | Genome segment the distance comes from. |
| SnpDistance | integer | no | SNPs |  | SNP distance between the two genomes. |
| DaysApart | integer | yes | days |  | Days between the two collection (or onset) dates. |
| ContactLinked | boolean | yes |  |  | True when SORMAS records a contact link between the two cases; null when unknown. |
| ContactCategory | string | yes |  |  | Contact category as recorded in SORMAS (placeholder field). |

### GenomicCaseResults

One row per sequenced sample, keyed to the SORMAS join key. Secure side only.

- Tier: **restricted**; version 1.5.0; grain: one row per sequenced sample; key: `RunId, CaseKey`
- Minimum-n rule: Restricted tier; case level; secure side only.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| CaseKey | string | no |  |  | EpidNumber or CaseId when joinable; otherwise the anonymous sample label. |
| CaseKeyKind | string | no |  | EpidNumber, CaseId, SampleRef | What CaseKey is. |
| LabNumber | string | yes |  |  | The laboratory number the lab wrote on the sample sheet. Join it to the SORMAS sample (laboratory) record; null when the sheet had none. |
| IsPrimaryLibrary | boolean | yes |  |  | False for a repeat sequencing library of a case that has another library; analyses count only the primary library as a case. |
| NLibraries | integer | yes | libraries |  | Sequencing libraries that matched this case (1 = sequenced once). |
| CtGpc | number | yes | Ct |  | Ct of the GPC target from the laboratory sheet (a viral-load proxy; lower = more virus). |
| CtL | number | yes | Ct |  | Ct of the L target from the laboratory sheet. |
| SequencingMonth | month | yes |  |  | Month the sample was sequenced (never a full date). |
| Joinable | boolean | no |  |  | True when CaseKey is a SORMAS key. |
| GenomeStatus | string | no |  |  | PASS, PARTIAL, FAIL, REGION_ONLY or NO_GENOME. |
| CompletenessS | number | yes | proportion (0-1) |  | Segment S completeness (Lassa). |
| CompletenessL | number | yes | proportion (0-1) |  | Segment L completeness (Lassa). |
| CompletenessPrimary | number | yes | proportion (0-1) |  | Completeness of the primary segment. |
| Lineage | string | yes |  |  | Curated lineage designation, when the label is one. |
| RefGroup | string | yes |  |  | Nearest-reference group (NOT a lineage). |
| NextcladeClade | string | yes |  |  | Nextclade clade call. |
| ClusterLabel | string | yes |  |  | Anonymised SNP-cluster label. |
| GpcVariants | string | yes |  |  | Amino-acid changes in the gene of interest (semicolon separated). |
| CollectionMonth | month | yes |  |  | Collection month (never a full date). |
| SequencingLab | string | yes |  |  | Laboratory that sequenced the sample (a stable code or name from the sample sheet); null when the sheet has none. |
| ReferralLab | string | yes |  |  | Laboratory that received the sample first, when different from SequencingLab; null when not stated. |
| ExtractionBatch | string | yes |  |  | Opaque extraction batch identifier (a hash of the sheet value; equal sheet values give equal identifiers across payloads). |
| SequencingRun | string | yes |  |  | Opaque sequencing run identifier (a hash of the sheet value). |
| TreeTipId | string | yes |  |  | The opaque tip id of this sample in GenomicTreeNodes, so DAVT can colour the public tree by linked clinical data. Null when the sample is not on a tree. |

### GenomicLineageByWeekPlace

Sequenced genomes by ISO week, place and lineage (or nearest-reference group).

- Tier: **public**; version 1.0.0; grain: ISO week x place x label; key: `RunId, IsoWeek, Place, Label`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: Weekly counts are small: many cells are pooled; use the monthly table for trends.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| IsoWeek | string | no |  |  | ISO-8601 week of collection, YYYY-Www (Monday start). |
| WeekStart | date | no |  |  | Monday of the week. |
| Place | string | no |  |  | State (or LGA); 'Other places' when pooled; 'Withheld' for a withheld row. |
| Label | string | yes |  |  | Lineage or reference group; 'Other' when pooled. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NGenomes | integer | yes | genomes |  | Genomes. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicSampleFunnel

How many samples reached each stage, by collection month.

- Tier: **public**; version 1.0.0; grain: month x stage; key: `RunId, Period, Stage`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: A stage is listed only when GenoSuv has the information; 'deposited' only when a submission package exists.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | month | no |  |  | Collection month. |
| Stage | string | no |  | received, sequenced, genome_pass, lineage_assigned, deposited | received = in the sample table; sequenced; genome_pass = passing QC; lineage_assigned = has a lineage or reference group; deposited = in a submission package. |
| NSamples | integer | yes | samples |  | Samples that reached the stage. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicTurnaroundStages

Time between steps of a sample's journey, by collection month. SORMAS laboratory dates are joined later by DAVT.

- Tier: **public**; version 1.0.0; grain: month x interval; key: `RunId, Period, Stage`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. Median and P90 are given only for at least k samples with both dates.
- Reading note: Intervals are between recorded dates; a missing or wrong date is dropped, not guessed.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | month | no |  |  | Collection month. |
| Stage | string | no |  | onset_to_collection, collection_to_sequencing, onset_to_sequencing | Interval measured. |
| NSamples | integer | yes | samples |  | Samples with both dates. |
| MedianDays | number | yes | days |  | Median interval in days. |
| P90Days | number | yes | days |  | 90th percentile in days. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicCtBandByLineage

Sequenced genomes by PCR cycle-threshold band and lineage.

- Tier: **public**; version 1.0.0; grain: Ct target x band x label; key: `RunId, Target, CtBand, Label`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: Ct is not comparable across assays and laboratories, and depends on the day of illness.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Target | string | no |  | GPC, L | PCR target the Ct belongs to. |
| CtBand | string | no |  |  | Ct band (<20, 20-24, 25-29, 30+); 'Other Ct bands' when pooled; 'Withheld' for a withheld row. |
| Label | string | yes |  |  | Lineage or reference group; 'Other' when pooled. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NGenomes | integer | yes | genomes |  | Genomes. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicAgeSexBandByLineage

Sequenced genomes by age band, sex and lineage.

- Tier: **public**; version 1.0.0; grain: age band x sex x label; key: `RunId, AgeBand, Sex, Label`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| AgeBand | string | no |  |  | Age band; 'Other age bands' when pooled. |
| Sex | string | no |  |  | Male, Female or Unknown; All when pooled. |
| Label | string | yes |  |  | Lineage or reference group; 'Other' when pooled. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NGenomes | integer | yes | genomes |  | Genomes. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicOutcomeByLineage

Outcome among sequenced samples by lineage. Descriptive counts only.

- Tier: **public**; version 1.0.0; grain: label x outcome; key: `RunId, Label, Outcome`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. OutcomeUnknownShare is withheld when the unknown or the known outcomes number fewer than k.
- Reading note: Outcome among sequenced samples is not a case fatality rate; who is sequenced, referred and followed up is not random.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Label | string | yes |  |  | Lineage or reference group; 'Other' when pooled. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| Outcome | string | no |  |  | Died, Survived or Unknown; 'Other' when small outcomes were pooled. |
| NGenomes | integer | yes | genomes |  | Genomes. |
| OutcomeUnknownShare | number | yes | proportion (0-1) |  | Share of this label's genomes with unknown outcome (0 to 1). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicVariantFrequencyByPeriod

Amino-acid changes in the gene of interest by quarter.

- Tier: **public**; version 1.0.0; grain: quarter x gene x variant; key: `RunId, Period, Gene, Variant`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. A variant carried by fewer than k genomes in total is not listed at all; a quarter is withheld when the carriers or the non-carriers are fewer than k.
- Reading note: Frequency among sequenced samples; not a measure of immune escape.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | string | no |  |  | Collection quarter (YYYY-Qn). |
| Gene | string | no |  |  | Gene of interest (GPC for Lassa). |
| Position | integer | no | amino-acid position |  | Amino-acid position in the reference protein (1-based). |
| RefAa | string | no |  |  | Reference amino acid. |
| AltAa | string | no |  |  | Amino acid found in the genome. |
| Variant | string | no |  |  | RefAa + Position + AltAa (for example A76T). |
| ProteinNumbering | string | no |  |  | Numbering convention: 1-based position in the reference protein of the pathogen profile (or the user's reference protein), counted from the first methionine of the precursor. |
| NGenomes | integer | yes | genomes |  | Genomes assessed in the quarter. |
| NCarriers | integer | yes | genomes |  | Genomes carrying the change. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicSnpDistanceDistribution

Pairwise SNP distances between sequenced genomes, binned.

- Tier: **public**; version 1.0.0; grain: segment x scope x distance bin; key: `RunId, Segment, Scope, BinLabel`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: Distances need an overlap of called bases; low-quality genomes inflate distances.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| Scope | string | no |  | within_place, between_place, all | within_place = both genomes from the same place; between_place = different places; all = places not known. |
| BinLabel | string | no |  |  | SNP-distance bin. |
| BinLow | integer | no | SNPs |  | Smallest distance in the bin. |
| BinHigh | integer | yes | SNPs |  | Largest distance in the bin; null for the open last bin. |
| NPairs | integer | yes | genome pairs |  | Genome pairs in the bin. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicGrowthRates

Growth of each lineage's share over time (logistic regression of the share on collection month).

- Tier: **public**; version 1.0.0; grain: label x method; key: `RunId, Label, Method`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. A rate is given only for a label with at least MinN genomes (default 30) across at least 4 months.
- Reading note: Exploratory; a share among sequenced samples, affected by who is sequenced and by lineage-assignment changes.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Label | string | no |  |  | Lineage or reference group. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| Method | string | no |  | logistic_vs_rest | Estimation method. |
| GrowthRatePerYear | number | yes | log-odds per year |  | Change in the log-odds of the label per year (positive = growing share). |
| Lo95 | number | yes | same as Estimate / GrowthRatePerYear |  | Lower 95% Wald bound. |
| Hi95 | number | yes | same as Estimate / GrowthRatePerYear |  | Upper 95% Wald bound. |
| NGenomes | integer | yes | genomes |  | Genomes of the label used. |
| NPeriods | integer | yes | months |  | Months with data. |
| MinN | integer | no | genomes |  | Fewest genomes required before a rate is given (the rule applied). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicDivergenceFromReference

How far genomes sit from their nearest reference (k-mer containment).

- Tier: **public**; version 1.0.0; grain: segment x label; key: `RunId, Segment, Label`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: A screen, not a phylogenetic distance.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| Label | string | yes |  |  | Lineage or reference group. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NGenomes | integer | yes | genomes |  | Genomes. |
| MedianContainment | number | yes | proportion (0-1) |  | Median share of the genome's k-mers found in the nearest reference (0 to 1; lower = more divergent). |
| Q10Containment | number | yes | proportion (0-1) |  | 10th percentile of the same (the more divergent tail). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicDepthBands

Genomes by the share of the segment covered at 10x or deeper.

- Tier: **public**; version 1.0.0; grain: segment x breadth band; key: `RunId, Segment, Breadth10xBand`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: Best reference per segment; 10x is the pipeline's operational depth gate, not a validated cut-off.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| Breadth10xBand | string | no |  | <50%, 50-89%, 90-99%, 100% | Share of the segment at >=10x depth. |
| NGenomes | integer | yes | genomes |  | Genomes in the band. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicAssayMismatchSummary

Per oligo: how many genomes carry mismatches. Oligo ids only, no sequences.

- Tier: **public**; version 1.0.0; grain: assay x oligo; key: `RunId, AssayName, OligoId`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: A mismatch is a hypothesis about assay performance, not proof of a false negative.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| AssayName | string | no |  |  | Assay name. |
| OligoId | string | no |  |  | Oligo identifier. |
| OligoRole | string | yes |  |  | F, R or P. |
| Segment | string | yes |  |  | Segment the oligo targets. |
| NGenomes | integer | yes | genomes |  | Genomes in which the oligo site was assessed. |
| NWithMismatch | integer | yes | genomes |  | Genomes with at least one mismatch. |
| NWith3PrimeMismatch | integer | yes | genomes |  | Genomes with a mismatch in the 3-prime end region (starred position). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicNegativesAuditSummary

PCR-negative samples by sequencing evidence call. Candidates only.

- Tier: **public**; version 1.0.0; grain: evidence call; key: `RunId, Call`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: A candidate is not a diagnosis.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Call | string | no |  |  | Evidence category as written by the audit; 'Other calls' when pooled. |
| NSamples | integer | yes | samples |  | PCR-negative samples in the category. |
| ControlPresent | boolean | no |  |  | True when a negative-template control was on the run; without one no call is a detection. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicEvolutionScreenSummary

Outcome of the reassortment and recombination screens.

- Tier: **public**; version 1.0.0; grain: screen x result; key: `RunId, Screen, Result`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts.
- Reading note: Screen hits are not confirmed reassortants or recombinants.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Screen | string | no |  | reassortment_screen, recombination_screen | Which screen. |
| Result | string | no |  |  | Flag value as written by the screen (for example concordant, flagged, no_evidence). |
| NTested | integer | yes | samples or genomes |  | Samples or genomes tested by the screen. |
| NResult | integer | yes | samples or genomes |  | Those with this result. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicTmrcaSkygrid

Dated-tree results from BEAST when it was run: root date, clock rate and the skygrid trajectory.

- Tier: **public**; version 1.0.0; grain: segment x kind x time point; key: `RunId, Segment, Kind, TimePoint`
- Minimum-n rule: Model estimates over the whole run; no small-cell issue, but not given when BEAST refused to run.
- Reading note: Ne x generation time is not the number of cases; dating is unreliable without temporal signal.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| Kind | string | no |  | tmrca_year, clock_rate, skygrid_popsize | tmrca_year, clock_rate or skygrid_popsize. |
| TimePoint | string | no |  |  | For skygrid_popsize the epoch (calendar year start); 'ALL' otherwise. |
| Estimate | number | no | calendar year, substitutions/site/year or Ne x generation time (see Kind) |  | Posterior median (calendar year, substitutions/site/year, or effective population size x generation time). |
| Lo95 | number | yes | same as Estimate / GrowthRatePerYear |  | Lower 95% highest posterior density bound. |
| Hi95 | number | yes | same as Estimate / GrowthRatePerYear |  | Upper 95% highest posterior density bound. |
| Ess | number | yes | effective samples |  | Effective sample size of the estimate. |
| Converged | boolean | no |  |  | False when ESS is below 200: do not interpret. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicVariantByLineage

Amino-acid changes in the gene of interest, split by lineage (or reference group), over the whole run.

- Tier: **public**; version 1.1.0; grain: label x gene x variant; key: `RunId, Label, Gene, Variant`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. A variant is listed for a lineage only if at least k of its genomes carry it; a lineage with fewer than k assessed genomes is not listed. The row is withheld when the carriers or the non-carriers number fewer than k.
- Reading note: Frequency among sequenced samples of one lineage; not a measure of immune escape or of lineage-defining status.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Label | string | no |  |  | Lineage or reference group. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| Gene | string | no |  |  | Gene of interest (GPC for Lassa). |
| Position | integer | no | amino-acid position |  | Amino-acid position in the reference protein (1-based). |
| RefAa | string | no |  |  | Reference amino acid. |
| AltAa | string | no |  |  | Amino acid found in the genome. |
| Variant | string | no |  |  | RefAa + Position + AltAa (for example A76T). |
| ProteinNumbering | string | no |  |  | Numbering convention: 1-based position in the reference protein, counted from the first methionine of the precursor. |
| NGenomes | integer | yes | genomes |  | Genomes of this lineage assessed for the gene. |
| NCarriers | integer | yes | genomes |  | Genomes of this lineage carrying the change. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicResistanceMarkerSummary

For each listed drug-target marker: how many readable genomes carry the listed change. Variation is not resistance.

- Tier: **public**; version 1.1.0; grain: target x marker; key: `RunId, TargetId, MarkerId`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. A marker with fewer than 10 readable genomes is listed without an estimate (NReadable only). Carriers between 1 and k-1, or non-carriers between 1 and k-1, are withheld; zero carriers is shown exactly, with UpperBoundIfNone.
- Reading note: A marker present says nothing about whether a drug would work: that needs a laboratory measurement. Unreadable is not reference.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| TargetId | string | no |  |  | Drug target (gene or protein) the marker sits in. |
| MarkerId | string | no |  |  | Identifier of the marker in the supplied marker table. |
| Position | integer | yes | amino-acid position |  | Position of the marker in the target (1-based). |
| Drug | string | yes |  |  | Drug the literature links to the marker. |
| ReportedEffect | string | yes |  |  | Effect reported for the marker in the source table (text as supplied). |
| Evidence | string | yes |  |  | Evidence grade or class as supplied with the marker table. |
| Source | string | yes |  |  | Citation or database for the marker (short text). |
| NReadable | integer | yes | genomes |  | Genomes in which the marker position could be read. |
| NCarriers | integer | yes | genomes |  | Readable genomes carrying the listed change. |
| ShareLo95 | number | yes | proportion (0-1) |  | Lower end of the Wilson 95 percent interval for NCarriers / NReadable. |
| ShareHi95 | number | yes | proportion (0-1) |  | Upper end of the Wilson 95 percent interval for NCarriers / NReadable. |
| UpperBoundIfNone | number | yes | proportion (0-1) |  | When no carrier was seen: the highest carrier share (95 percent) still consistent with the genomes read; null otherwise. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicLineageNational

Sequenced genomes by collection month and lineage for the whole country, with its own disclosure control.

- Tier: **public**; version 1.2.0; grain: month x label; key: `RunId, Period, Label`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. Labels below k in a month are pooled into Other (topped up); a month with fewer than k genomes is one withheld row.
- Reading note: Sequenced samples only, not all cases. Do not subtract this table from the place tables: the two have separate disclosure control.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | string | no |  |  | Collection month (YYYY-MM). |
| Label | string | no |  |  | Lineage or reference group; Other = small labels pooled. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NGenomes | integer | yes | genomes |  | Sequenced genomes of this label in the month, country-wide. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicVariantByLineagePeriod

Amino-acid changes in the gene of interest by quarter and lineage.

- Tier: **public**; version 1.2.0; grain: quarter x label x variant; key: `RunId, Period, Label, Gene, Variant`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. Listed only for a lineage-variant pair carried by at least k genomes in the run. A quarter is withheld when its genomes, carriers or non-carriers are fewer than k, and further quarters are withheld until the withheld total of each is 0 or at least k, so no cell can be recovered from GenomicVariantByLineage.
- Reading note: Most cells of a small lineage are withheld; use GenomicVariantByLineage for the whole run.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | string | no |  |  | Collection quarter (YYYY-Qn). |
| Label | string | no |  |  | Lineage or reference group. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| Gene | string | no |  |  | Gene of interest (GPC for Lassa). |
| Position | integer | no | amino-acid position |  | Amino-acid position in the reference protein (1-based). |
| RefAa | string | no |  |  | Reference amino acid. |
| AltAa | string | no |  |  | Amino acid found in the genome. |
| Variant | string | no |  |  | RefAa + Position + AltAa (for example A76T). |
| NGenomes | integer | yes | genomes |  | Genomes of this lineage assessed in the quarter. |
| NCarriers | integer | yes | genomes |  | Genomes of this lineage carrying the change in the quarter. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicLineageDistance

How far apart two lineages are: the distribution of pairwise SNP distances between their genomes. Draw a collapsed lineage tree from it.

- Tier: **public**; version 1.2.0; grain: segment x label pair; key: `RunId, Segment, LabelA, LabelB`
- Minimum-n rule: A lineage with fewer than k genomes in the alignment is not listed; a pair needs at least k pairs of genomes. Aggregates only (median and quartiles), never a distance between two named genomes.
- Reading note: Distances need overlapping called bases; a lineage with fewer than k genomes is not listed. No genome-level distance is sent, so there is no tree of individuals.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| LabelA | string | no |  |  | First lineage (alphabetically first). |
| LabelB | string | no |  |  | Second lineage; equal to LabelA for the spread inside one lineage. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NGenomesA | integer | yes | genomes |  | Genomes of LabelA in the comparison. |
| NGenomesB | integer | yes | genomes |  | Genomes of LabelB in the comparison. |
| NPairs | integer | yes | genome pairs |  | Genome pairs compared. |
| MedianSnp | number | yes | SNPs |  | Median number of SNPs between a genome of A and a genome of B. |
| Q25Snp | number | yes | SNPs |  | 25th percentile of the SNP distance. |
| Q75Snp | number | yes | SNPs |  | 75th percentile of the SNP distance. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicLinkCoverage

How many sequenced cases carry an EPID number and a lab number, by collection month and place. The gate for every case-linked analysis.

- Tier: **public**; version 1.4.0; grain: month x place; key: `RunId, Period, Place`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. Places below k sequenced samples are pooled into Other places; NWithEpid and NWithLabNumber are null when the with or without count of a place is between 1 and k-1.
- Reading note: A rate here is the share the laboratory supplied, not the share DAVT matched to a SORMAS case; DAVT measures that on the secure side.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | string | no |  |  | Collection month (YYYY-MM). |
| Place | string | no |  |  | State (or LGA when the payload says so); small places pooled into Other places. |
| NSequenced | integer | yes | samples |  | Sequenced samples. |
| NWithEpid | integer | yes | samples |  | Of those, samples with a usable EPID number. |
| NWithLabNumber | integer | yes | samples |  | Of those, samples with a lab number. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicClusterRuleSummary

How many pairs of genomes the chain rule supports, rules out or finds uninformative, for the clock the run was given.

- Tier: **public**; version 1.4.0; grain: segment; key: `RunId, Segment`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. A pair count between 1 and k-1 is null (one supported pair is two identifiable cases); a segment with fewer than k genomes is one withheld row.
- Reading note: The rate and slack are settings: change them and every verdict changes. Supported is not proven; only contact data prove a link.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| NSamples | integer | yes | samples |  | Genomes with a collection date. |
| NPairsTested | integer | yes | pairs |  | Pairs tested. |
| NRuledOut | integer | yes | pairs |  | Pairs with more differences than one chain makes plausible. |
| NSupported | integer | yes | pairs |  | Pairs compatible with one chain and unusually close among all pairs. |
| NUninformative | integer | yes | pairs |  | Pairs compatible with one chain but so common a closeness that it cannot tell a chain from background. |
| NCloserThanClock | integer | yes | pairs |  | Pairs closer than the clock predicts (duplicate, contamination or a shared long-lived source). |
| RatePerSitePerYear | number | no | substitutions per site per year |  | The substitution rate the run was given (a setting, not a finding). |
| SlackDays | number | no | days |  | The slack the run was given. |
| MedianPairSnps | number | yes | SNPs |  | Median SNP distance over all pairs. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicLabPerformance

Per sequencing laboratory and collection month: results, usable genomes, failures, turnaround and Ct.

- Tier: **public**; version 1.5.0; grain: month x sequencing laboratory; key: `RunId, Period, Lab`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. Laboratories below k results in a month are pooled into Other laboratories (topped up); NUsable and NFail are both null when either number is between 1 and k-1; the median turnaround and Ct are given only for at least k samples.
- Reading note: A laboratory that receives harder samples will look worse. Turnaround is in whole months because dates are never sent.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | month | no |  |  | Collection month. |
| Lab | string | no |  |  | Sequencing laboratory as written on the sample sheet; 'Other laboratories' when small laboratories were pooled; 'Not stated' when the sheet had none. |
| NResults | integer | yes | samples |  | Sequenced samples. |
| NUsable | integer | yes | samples |  | Samples with a usable genome (PASS or PARTIAL). |
| NFail | integer | yes | samples |  | Sequenced samples without a usable genome. |
| MedianTurnaroundMonths | integer | yes | months |  | Median whole months from collection to sequencing (0 = the same month). |
| MedianCtGpc | number | yes | Ct |  | Median Ct of the GPC target (lower = more virus). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicLineageTmrca

Time of the most recent common ancestor of each lineage (or reference group) on the dated tree, with the clock rate and method used.

- Tier: **public**; version 1.5.0; grain: segment x label; key: `RunId, Segment, Label`
- Minimum-n rule: A label with fewer than k genomes on the tree is not listed. Model estimates; no counts of people.
- Reading note: Dating is unreliable without temporal signal; a lineage's ancestor is later than the lineage's origin when sampling is sparse.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| Label | string | no |  |  | Lineage or reference group. |
| NGenomes | integer | yes | genomes |  | Genomes of this label on the dated tree. |
| TmrcaMonth | month | yes |  |  | Month of the lineage's most recent common ancestor (posterior or point estimate). |
| TmrcaLo95Month | month | yes |  |  | Lower bound of the 95% interval; null when the method gave no interval. |
| TmrcaHi95Month | month | yes |  |  | Upper bound of the 95% interval; null when the method gave no interval. |
| ClockRate | number | yes | substitutions per site per year |  | Substitution rate of the dated tree (substitutions per site per year); the same for every label of one tree. |
| Method | string | no |  |  | Software, version and settings behind the dating (provenance). |
| TemporalSignal | boolean | yes |  |  | True when the root-to-tip test found a clock signal; when false or null the dates are not to be interpreted. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicIntroductionsByLineage

Inferred introductions into each place, by lineage and place of origin, from the ancestral place reconstruction.

- Tier: **public**; version 1.5.0; grain: segment x label x from-place x to-place; key: `RunId, Segment, Label, FromPlace, ToPlace`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. Places with fewer than k genomes are pooled as Other places before the reconstruction. A count between 1 and k-1 is null.
- Reading note: Counts depend on who was sampled; a singleton is also what a sampling gap looks like. Not a count of people who moved.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| Label | string | no |  |  | Lineage or reference group of the introduced clade (the commonest label among its genomes). |
| FromPlace | string | no |  |  | Most probable place of the parent branch ('inferred origin'); small places are pooled as Other places. |
| ToPlace | string | no |  |  | The place entered. |
| NIntroductions | integer | yes | introductions |  | Well-supported introductions (clades entering the place). |
| NSingletons | integer | yes | introductions |  | Of those, how many contain a single genome of the place (no local spread seen). |
| Method | string | no |  |  | Method and settings (provenance). |
| MinPosterior | number | no |  |  | Posterior probability needed on both ends of a branch for it to count. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicCoverageTrack

Sequencing depth along each genome segment in 100 bp bins, over the genomes mapped to one named reference.

- Tier: **public**; version 1.6.0; grain: segment x 100 bp bin; key: `RunId, Segment, BinStart`
- Minimum-n rule: A segment with fewer than k genomes on its reference is not listed; a covered count of 1 to k-1 (or its complement) is null; the median is over at least k genomes.
- Reading note: Depth is read depth, not quality. Genomes mapped to another reference of the segment are not counted. Dips can be real deletions or primer or assay dropout.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| Reference | string | no |  |  | Reference sequence the bins are counted on (the one most genomes of this segment were mapped to). Positions are on this reference; the accession is a public reference, never a sample. |
| BinStart | integer | no |  |  | First position of the bin, 1-based, on the reference. |
| BinEnd | integer | no |  |  | Last position of the bin. |
| NGenomes | integer | no | genomes |  | Genomes of this segment mapped to this reference (at least k, otherwise the segment is not listed). |
| NCovered10x | integer | yes | genomes |  | Of those, genomes with mean depth of at least 10 in this bin; null when it or its complement is 1 to k-1. |
| MedianDepth | number | yes | mean read depth |  | Median over the genomes of the mean depth in the bin. |
| CoveredDepth | integer | no |  |  | Mean depth at or above which a genome counts as covered in a bin (10). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicDiseaseMap

Which of DAVT's (SORMAS) disease names belongs to each GenoSuv isolate profile, so a genomic result can be joined to the disease of a case.

- Tier: **public**; version 1.8.0; grain: profile x DAVT disease name; key: `RunId, PathogenProfile, SormasDisease`
- Minimum-n rule: Reference data: no counts.
- Reading note: Reference data, not a count. An alias is a wider reporting name (polio under AFP): the profile is one cause within it. NOT LISTED means DAVT has no name: do not guess one.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| PathogenProfile | string | no |  |  | GenoSuv isolate profile id (the PathogenProfile of the envelope for the profile of this run). |
| ProfileName | string | no |  |  | Name of the profile. |
| IsRunProfile | boolean | no |  |  | True for the profile this payload was made with. |
| SormasDisease | string | no |  |  | A SORMAS disease name from DAVT's list, or NOT LISTED when DAVT has none for this profile. |
| IndicatorCode | string | yes |  |  | DAVT reporting indicator of that disease. |
| DisplayName | string | yes |  |  | DAVT display name of the indicator. |
| MatchStatus | string | no |  | exact, alias, fuzzy, none | How the profile was matched to the disease name. |
| MatchScore | integer | yes |  |  | Similarity in percent (100 for exact and alias). |
| MatchRule | string | no |  |  | Plain-language reason for the match, or why there is none. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicGeoValidation

How the Nigerian rows of the sample sheet matched the SORMAS lists of states, LGAs and wards (80 percent fuzzy match). Counts only.

- Tier: **public**; version 1.8.0; grain: state, lga or ward; key: `RunId, Field`
- Minimum-n rule: A count of 1 to k-1 (and any value that would reveal it by subtraction) is null; a field with fewer than k Nigerian rows is not listed.
- Reading note: A name that matches is not proof that the place is right, only that DAVT can join on it. Blank is allowed.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Field | string | no |  | state, lga, ward | state, lga or ward. |
| NChecked | integer | no |  |  | Nigerian rows checked (other countries are ignored). |
| NExact | integer | yes |  |  | Values equal to a SORMAS name. |
| NFuzzy | integer | yes |  |  | Values matched to a SORMAS name at 80 percent or more but spelt differently. |
| NUnknown | integer | yes |  |  | Values that match no SORMAS name; the sender was asked to correct them. |
| NMissing | integer | yes |  |  | Blank values (allowed). |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicTreeInfo

How the tree in GenomicTreeNodes was built, and how many tips were shown or collapsed.

- Tier: **public**; version 1.5.0; grain: one row per segment; key: `RunId, Segment`
- Minimum-n rule: No counts of people; NTips is given only when at least k genomes are on the tree.
- Reading note: The tree describes the sampled genomes only.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| Method | string | no |  |  | Alignment and tree method with settings. |
| BranchUnit | string | no |  |  | Unit of BranchLength. |
| NTips | integer | no | genomes |  | Sample genomes on the tree (references are not counted). |
| NTipsShown | integer | no | genomes |  | Tips listed in GenomicTreeNodes. |
| NCollapsedTips | integer | yes | genomes |  | Tips left out because their place had fewer than k genomes; null (withheld) when that count is 1 to k-1. |
| MonthsWithheld | integer | no | genomes |  | Tips shown with the month withheld because the place and month held fewer than k genomes. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicTreeNodes

The maximum-likelihood tree as a node table: opaque tip ids, branch lengths, and per tip only label, state and collection month.

- Tier: **public**; version 1.5.0; grain: segment x tree node; key: `RunId, Segment, NodeId`
- Minimum-n rule: Tips of places with fewer than k genomes are collapsed into their parent. The month of a tip is withheld when its place and month held fewer than k genomes. Tip ids are opaque; the mapping to a case is in the restricted GenomicCaseResults only.
- Reading note: A tree shows ancestry of the sequenced genomes only. Closeness on a tree is not a transmission link.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Segment | string | no |  |  | Genome segment. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| NodeId | string | no |  |  | Opaque node id. A tip's id is the TreeTipId in GenomicCaseResults. |
| ParentId | string | yes |  |  | NodeId of the parent; null for the root. |
| BranchLength | number | yes | substitutions per site |  | Substitutions per site on the branch above this node. |
| IsTip | boolean | no |  |  | True for a genome. |
| Label | string | yes |  |  | Tips only: lineage or reference group. |
| Place | string | yes |  |  | Tips only: state (or LGA when the run used LGA detail). |
| Month | month | yes |  |  | Tips only: collection month; null when the place and month held fewer than k genomes. |
| TipsBelow | integer | no |  |  | Listed tips below this node (1 for a tip); collapsed tips are not included. |
| NCollapsedTips | integer | yes | genomes |  | Tips of small places folded into this node; null (withheld) when 1 to k-1. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicOneHealthSamples

Non-human samples (for example rodents): tested, positive and sequenced by month, place and host group. Never mixed with human results.

- Tier: **public**; version 1.5.0; grain: month x place x host group; key: `RunId, Period, Place, HostGroup`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. Places below k tested samples in a month and host group are pooled; positive and sequenced counts are withheld when the with or without number is between 1 and k-1.
- Reading note: Trapping effort and site choice drive these counts; a rate needs the number of traps, which is not sent.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Period | month | no |  |  | Collection month. |
| Place | string | no |  |  | State (or LGA when the run used LGA detail); 'Other places' when small places were pooled. |
| HostGroup | string | no |  |  | Host genus or group (for example Mastomys), generalised from the species on the sheet. |
| NTested | integer | yes | samples or genomes |  | Samples tested. |
| NPositive | integer | yes | samples |  | Samples positive. |
| NSequenced | integer | yes | samples |  | Samples with a genome sequenced. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

### GenomicOneHealthLineage

Lineage counts of sequenced non-human samples by place and host group over the whole run.

- Tier: **public**; version 1.5.0; grain: place x host group x label; key: `RunId, Place, HostGroup, Label`
- Minimum-n rule: Disclosure control with k = the payload's KAnonymity (at least 2, default 5): a count between 1 and k-1 is never shown. Small categories are pooled (the pool is topped up so no single small cell can be recovered by subtraction); a cell that cannot be shown is a row with Suppressed = true and null counts. A place and host group with fewer than k genomes is pooled or withheld.
- Reading note: Describes what was sequenced, which is the positive samples that gave a usable genome.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Place | string | no |  |  | State (or LGA); 'Other places' when pooled. |
| HostGroup | string | no |  |  | Host genus or group. |
| LabelIsLineage | boolean | no |  |  | True only when the label is a curated lineage designation. False means it is a nearest-reference group, which is NOT a lineage. |
| Label | string | no |  |  | Lineage or reference group. |
| NGenomes | integer | yes | genomes |  | Genomes of this label. |
| Suppressed | boolean | no |  |  | True when one or more values in this row were withheld (small cell). Withheld counts are null; a withheld cell is never a small number. |
| Pooled | boolean | no |  |  | True when this row stands for several small categories pooled together. |
| Caveat | string | yes |  |  | Plain-language limit on how to read this row. |

## Report and provenance tables

### GenomicPipelineVersions

Software and settings that produced the results.

- Tier: **public**; version 1.0.0; grain: run x component; key: `RunId, Component`
- Minimum-n rule: No counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| Component | string | no |  |  | Package, image or setting group. |
| Version | string | no |  |  | Version or value. |
| Kind | string | no |  | package, genosuv, params | package / genosuv / params |

### GenomicCatalog

The analytics catalog: what is possible with GenoSuv output and what is not.

- Tier: **public**; version 1.0.0; grain: catalog version x analytic; key: `CatalogVersion, AnalyticId`
- Minimum-n rule: No counts.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| CatalogVersion | string | no |  |  | Catalog version. |
| AnalyticId | string | no |  |  | Stable id of the analytic. |
| Title | string | no |  |  | Name of the analytic. |
| Domain | string | no |  |  | Surveillance domain. |
| Audience | string | no |  |  | Who the analytic is for. |
| Tier | string | no |  | public, restricted, internal | public / restricted / internal |
| Status | string | no |  | available, needs_sormas, needs_input, future_support, not_possible | available / needs_sormas / needs_input / future_support / not_possible |
| Needs | string | yes |  |  | What is missing when the status is not available. |
| FutureSupportNeeds | string | yes |  |  | For future_support: the SORMAS contact fields expected (PLACEHOLDER names until DAVT confirms the real contact schema). |
| SormasFields | string | yes |  |  | SORMAS fields the analytic uses (semicolon separated). |
| DavtTables | string | yes |  |  | DAVT tables that carry the analytic (semicolon separated). |
| RefreshCadence | string | no |  |  | How often the analytic changes. |
| Caveat | string | yes |  |  | How to read it. |
| SinceVersion | string | yes |  |  | First schema version in which it is available. |
| Family | string | yes |  |  | Kind of analytic (composition, coverage, timeliness, epi-model, phylo, quality, lab, outcome, genomic, assay, molecular, seasonality, contact, ops, governance, not-possible). |
| Question | string | yes |  |  | The decision or question the analytic supports. |
| Definition | string | yes |  |  | Definition in words or notation. |
| Grain | string | yes |  |  | Grain of the data the analytic uses. |
| RequiredTables | string | yes |  |  | DAVT tables it needs (semicolon separated). |
| RequiredColumns | string | yes |  |  | Table.Column pairs it needs (semicolon separated). |
| MinimumN | string | yes |  |  | Minimum numbers before it is shown. |
| StatisticalMethod | string | yes |  |  | Method used. |
| Assumptions | string | yes |  |  | Assumptions the reading depends on. |
| KnownBiases | string | yes |  |  | Known biases. |
| DisclosureRules | string | yes |  |  | Disclosure rules that apply. |
| RecommendedVisual | string | yes |  |  | Suggested visual. |
| OwnerRole | string | yes |  |  | Role that owns the analytic. |
| QaChecks | string | yes |  |  | Checks to run before publishing (separated by ' / '). |
| Pitfalls | string | yes |  |  | Ways it is commonly misread (separated by ' / '). |

### GenomicSuppressionReport

What was pooled or withheld, as counts only.

- Tier: **public**; version 1.0.0; grain: run x table x rule; key: `RunId, TableName, Rule`
- Minimum-n rule: Counts of cells only, never the withheld values.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| TableName | string | no |  |  | Table the rule applied to. |
| Rule | string | no |  |  | The rule applied. |
| NCellsPooled | integer | no | cells |  | Cells folded into pooled rows. |
| NCellsSuppressed | integer | no | cells |  | Cells withheld. |
| KAnonymity | integer | no | genomes (k) |  | Smallest group shown (k). |

### GenomicDataQualityChecks

Every reconciliation check the exporter ran on this payload.

- Tier: **public**; version 1.0.0; grain: one row per check; key: `RunId, CheckId`
- Minimum-n rule: No counts of people.
- Reading note: A failing check does not stop the export: it is reported so DAVT can decide.

| Column | Type | Null? | Unit | Allowed values | Description |
|---|---|---|---|---|---|
| PayloadId | string | no |  |  | The payload this row arrived in (uuid4). Recommended DAVT column; also see IsCurrent. |
| RunId | string | no |  |  | GenoSuv run identifier. |
| CheckId | string | no |  |  | Stable id of the check. |
| Description | string | no |  |  | What the check asserts. |
| TableName | string | yes |  |  | Table checked. |
| Result | string | no |  | pass, fail, skipped | pass, fail or skipped. |
| Observed | string | yes | cases or samples |  | Observed value (text). |
| Expected | string | yes |  |  | Expected value or rule (text). |
