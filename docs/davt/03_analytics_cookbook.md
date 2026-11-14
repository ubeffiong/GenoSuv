# DAVT analytics cookbook

Generated from the recipe registry (`genosuv/davt/cookbook/`) and the catalog by `genosuv davt-cookbook --markdown docs/davt/03_analytics_cookbook.md`. Do not edit by hand.

One recipe per analytic. Every recipe is written once and rendered to two dialects:

- **ANSI / SQLite** (`sql/ansi/analytics/<recipe>.sql`): **executed** in the tests against a synthetic bundle; the result equals the pure-Python reference exactly.
- **T-SQL for SQL Server** (`sql/tsql/analytics/<recipe>.sql`, shown below): **translated, not executed** by GenoSuv (no SQL Server was available). Run the self-check bundle (`docs/davt/testdata/`) against your database and compare with `expected/` before trusting a number.

Written by a team: **Genomic epidemiologist** (what a lineage, a cluster or a divergence can and cannot say); **Biostatistician** (intervals, minimum n, and why medians are not averaged); **Laboratory QA specialist** (quality gates, turnaround and laboratory comparisons); **Surveillance epidemiologist** (denominators, case definitions, delay and right truncation); **Data engineer** (joins, keys, views and refresh); **Privacy and ethics officer** (small cells, tiers, wording).

## Before you start

1. Load payloads with the procedure in `docs/davt/01_ingestion.md` (current rows are `IsCurrent = 1 AND IsDeleted = 0`).
2. Create the conformed views in `docs/davt/02_sormas_joins.md` (SORMAS Lassa cases, lab results, place and date maps, weekly incidence).
3. Read `docs/davt/04_governance_disclosure.md`: anything you derive from the restricted join, or by combining public tables with SORMAS, needs the disclosure rules there.

Five rules every recipe follows: read current rows only; a Suppressed row means *withheld*, never zero; a Pooled row is not additive with the rows it absorbed; counts are summed over current runs (right only if runs hold different samples); medians are never averaged.

## Translation table (ANSI to T-SQL)

| Macro                | ansi (SQLite)                                  | tsql (SQL Server)                           |
|----------------------|------------------------------------------------|---------------------------------------------|
| {G}                  | (nothing)                                      | genomics.                                   |
| {R}                  | (nothing)                                      | genomics_restricted.                        |
| {S}                  | (nothing)                                      | dbo.                                        |
| {CUR:t}              | t.IsCurrent = 1 AND t.IsDeleted = 0            | same                                        |
| {DAYS:a,b}           | CAST(ROUND(julianday(b) - julianday(a)) AS INTEGER) | DATEDIFF(day, a, b)                    |
| {MONTH:d}            | substr(d, 1, 7)                                | CONVERT(char(7), d, 23)                     |
| {MOY:d}              | CAST(substr(d, 6, 2) AS INTEGER)               | MONTH(d)                                    |
| {MOYSTR:p}           | CAST(substr(p, 6, 2) AS INTEGER) (p is 'YYYY-MM') | CAST(RIGHT(p, 2) AS INT)                 |
| {YEAR:d}             | CAST(substr(d, 1, 4) AS INTEGER)               | YEAR(d)                                     |
| {CONCAT:a,b}         | (a || b)                                       | CONCAT(a, b)                                |
| {CAT:a,b,c,...}      | (a || b || c)                                  | CONCAT(a, b, c)                             |
| {REAL}               | REAL                                           | FLOAT                                       |
| {CREATE_VIEW:name}   | CREATE VIEW name AS                            | CREATE OR ALTER VIEW genomics.name AS       |
| {CREATE_RVIEW:name}  | CREATE VIEW name AS                            | CREATE OR ALTER VIEW genomics_restricted.name AS |
| {LEFTN:x,n}          | substr(x, 1, n)                                | LEFT(x, n)                                  |
| {DATE:x}             | x                                              | CAST(x AS DATE)                             |
| {GO}                 | (nothing)                                      | GO                                          |
| {K}                  | 5                                              | 5  (the small-cell rule k: change it in one place) |
| {WLO:x,n} {WHI:x,n}  | Wilson 95 % interval bounds (z = 1.96) for x of n; NULL when n = 0 | same expression (SQRT is built in)        |

Both dialects use the nearest-rank percentile rule (`rank >= (p x n + 99) / 100` with integer division) so that medians and 90th percentiles agree exactly; `PERCENTILE_CONT` interpolates and would give different numbers.

## Recipe index

| Recipe | Answers (catalog ids) | Tier | Reads |
|---|---|---|---|
| [run_summary](#run_summary) | own-run-summary | public | GenomicRunSummary |
| [funnel_by_month](#funnel_by_month) | pipe-funnel, life-throughput, lab-sequencing-capacity | public | GenomicSampleFunnel |
| [segment_quality](#segment_quality) | qc-gates, own-segment-quality | public | GenomicSegmentSummary |
| [depth_bands](#depth_bands) | gen-depth-quality | public | GenomicDepthBands |
| [qc_failure_reasons](#qc_failure_reasons) | qc-failure-reasons | public | GenomicQcFailureReasons |
| [pipeline_versions](#pipeline_versions) | pipe-versions, qa-version-history | public | GenomicPipelineVersions |
| [provenance_footer](#provenance_footer) | gov-payload-provenance | public | IngestLog |
| [payload_freshness](#payload_freshness) | payload-freshness | internal | IngestLog |
| [payload_changes](#payload_changes) | dec-changes | internal | IngestLog, IngestTableCounts |
| [catalog_status](#catalog_status) | dec-coverage, dec-gap-closure | internal | GenomicCatalog |
| [sormas_field_map](#sormas_field_map) | sormas-schema-map | internal | GenomicCatalog |
| [metadata_completeness](#metadata_completeness) | sormas-field-coverage, gen-metadata-completeness, dq-completeness-trend | public | GenomicMetadataCompleteness |
| [snp_distance_distribution](#snp_distance_distribution) | tx-snp-distribution | public | GenomicSnpDistanceDistribution |
| [cluster_sizes](#cluster_sizes) | tx-clusters | public | GenomicClusterSummary |
| [migration_top_routes](#migration_top_routes) | tx-migration | public | GenomicPhylogeographyTransitions |
| [lineage_by_month](#lineage_by_month) | spread-cases-lineage, turnover-frequency | public | GenomicLineageByPeriod |
| [lineage_by_zone](#lineage_by_zone) | own-lineage-place | public | GenomicLineageByPeriod, GenomicDimPlace |
| [lineage_growth](#lineage_growth) | turnover-growth | public | GenomicGrowthRates |
| [first_detection](#first_detection) | gen-first-detection | public | GenomicLineageByPeriod |
| [rt_latest](#rt_latest) | rt-sequenced, rt-table | public | GenomicRtEstimates |
| [ews_signals](#ews_signals) | ews-aberration, ews-active, ews-history | public | GenomicEarlyWarningSignals |
| [demographics_age_sex](#demographics_age_sex) | equity-age, gen-age-sex-lineage | public | GenomicSequencedDemographics |
| [variant_frequency](#variant_frequency) | escape-baseline, escape-log | public | GenomicVariantFrequencyByPeriod |
| [diversity_divergence](#diversity_divergence) | own-diversity, gen-divergence | public | GenomicDiversityByGroup, GenomicDivergenceFromReference |
| [outcomes_by_lineage](#outcomes_by_lineage) | own-outcomes | public | GenomicOutcomeByLineage |
| [negatives_summary](#negatives_summary) | own-negatives | public | GenomicNegativesAuditSummary |
| [evolution_screens](#evolution_screens) | gen-evolution-screens | public | GenomicEvolutionScreenSummary |
| [ct_by_lineage](#ct_by_lineage) | gen-ct-by-lineage | public | GenomicCtBandByLineage |
| [turnaround_end_to_end](#turnaround_end_to_end) | time-end-to-end | public | GenomicTurnaroundStages |
| [seasonality_sequenced](#seasonality_sequenced) | season-sequenced-by-month | public | GenomicSequencingByPeriodPlace, GenomicDimDate |
| [seasonality_lineage](#seasonality_lineage) | season-lineage | public | GenomicLineageByPeriod, GenomicDimDate |
| [dq_reconciliation](#dq_reconciliation) | dq-reconciliation | internal | GenomicDataQualityChecks, GenomicLineageByPeriod, GenomicSequencingByPeriodPlace |
| [suppression_transparency](#suppression_transparency) | dq-suppression-transparency | public | GenomicSuppressionReport |
| [unmatched_places](#unmatched_places) | (support) | internal | vw_UnmatchedPlaces |
| [qc_failed_log](#qc_failed_log) | qc-failed-log | restricted | GenomicCaseResults |
| [coverage_share_of_cases](#coverage_share_of_cases) | spread-share-of-cases | public | GenomicSequencingByPeriodPlace, vw_GenomicPlaceMap, vw_SormasLassaCases |
| [equity_sequencing_place](#equity_sequencing_place) | equity-sequencing | public | GenomicSequencingByPeriodPlace, vw_GenomicPlaceMap, vw_SormasLassaCases |
| [cov_representativeness](#cov_representativeness) | cov-representativeness | public | GenomicSequencedDemographics, vw_SormasLassaCases |
| [cov_by_outcome_class](#cov_by_outcome_class) | cov-by-outcome-class | restricted | vw_SormasLassaCases, vw_CaseGenomeLink |
| [cov_by_onset_delay](#cov_by_onset_delay) | cov-by-onset-delay | restricted | vw_SormasLassaCases, vw_CaseGenomeLink |
| [cov_by_lab](#cov_by_lab) | cov-by-lab | restricted | vw_SormasLassaCases, vw_SormasLabResults, vw_CaseGenomeLink |
| [desc_sequenced_vs_unsequenced](#desc_sequenced_vs_unsequenced) | desc-sequenced-vs-unsequenced | restricted | vw_SormasLassaCases, vw_CaseGenomeLink |
| [own_rodent_exposure](#own_rodent_exposure) | own-rodent-exposure | restricted | vw_SormasLassaCases, vw_CaseGenomeLink |
| [own_sormas_outcome](#own_sormas_outcome) | own-sormas-outcome | restricted | vw_CaseGenomeLink, vw_SormasLassaCases |
| [clin_symptoms_by_label](#clin_symptoms_by_label) | clin-symptoms-by-label | restricted | vw_CaseGenomeLink, vw_SormasLassaCases |
| [own_case_results](#own_case_results) | own-case-results | restricted | vw_CaseGenomeLink |
| [dq_sormas_id_match](#dq_sormas_id_match) | dq-sormas-id-match | internal | vw_KeyMatchRate |
| [time_onset_to_sample](#time_onset_to_sample) | time-onset-to-sample | public | vw_SormasLassaCases |
| [time_notification_delay](#time_notification_delay) | time-notification-delay | public | vw_SormasLassaCases |
| [lab_turnaround](#lab_turnaround) | lab-turnaround, time-sample-to-result | public | vw_SormasLassaCases, vw_SormasLabResults |
| [time_end_to_end_side_by_side](#time_end_to_end_side_by_side) | life-latency, time-result-to-sequence | restricted | vw_SormasLassaCases, GenomicTurnaroundStages |
| [reporting_delay_cdf](#reporting_delay_cdf) | time-reporting-completeness | public | vw_SormasLassaCases |
| [lab_performance](#lab_performance) | lab-performance, lab-positive-rate | public | vw_SormasLassaCases |
| [lab_concordance_pcr_seq](#lab_concordance_pcr_seq) | lab-concordance-pcr-seq | restricted | vw_SormasLassaCases, vw_CaseGenomeLink |
| [incidence_series](#incidence_series) | rt-incidence, rt-nowcast-incidence | public | vw_SormasWeeklyIncidence, vw_GenomicDateMap |
| [phase_by_place](#phase_by_place) | phase-by-lga | public | vw_SormasWeeklyIncidence, vw_GenomicDateMap |
| [ews_sormas_rules](#ews_sormas_rules) | ews-weekly-rules | public | vw_SormasWeeklyIncidence, vw_GenomicDateMap |
| [ews_lead_time](#ews_lead_time) | ews-lead-time | public | GenomicEarlyWarningSignals, ews_sormas_rules |
| [season_incidence_overlay](#season_incidence_overlay) | season-incidence-overlay | public | vw_SormasLassaCases, vw_GenomicDateMap, GenomicSequencingByPeriodPlace |
| [dq_date_consistency](#dq_date_consistency) | dq-date-consistency | internal | vw_SormasLassaCases |
| [dq_incidence_date_coverage](#dq_incidence_date_coverage) | (support) | internal | vw_SormasLassaCases, vw_GenomicDateMap |
| [internal_pipeline_dag](#internal_pipeline_dag) | pipe-dag | internal | (a GenoSuv page or file, no SQL) |
| [internal_stage_latency](#internal_stage_latency) | pipe-stage-latency | internal | (a GenoSuv page or file, no SQL) |
| [internal_auspice_export](#internal_auspice_export) | ns-auspice-export | internal | (a GenoSuv page or file, no SQL) |
| [internal_field_mapping](#internal_field_mapping) | sormas-field-mapping | internal | (a GenoSuv page or file, no SQL) |
| [internal_ethics_blocked](#internal_ethics_blocked) | ethics-blocked | restricted | (a GenoSuv page or file, no SQL) |

## Recipes

### run_summary

**Run summary: sequenced, passing QC and the pass share with its 95 % interval**

Answers: `own-run-summary` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/run_summary.sql` (executed in tests), `sql/tsql/analytics/run_summary.sql` (translated, not executed).

- **Question.** How did this run go?
- **Definition.** Counts of samples and genome statuses.
- **Reads.** GenomicRunSummary
- **Output columns.** RunId, NSamples, NSequenced, NPass, PassShare, PassLo, PassHi
- **How to read it.** One row per run. PassShare = genomes passing QC among sequenced samples; PassLo and PassHi are the Wilson 95 % interval, which stays inside 0 to 1 and behaves for small n. NPass counts samples whose genome met the pass rule for the pathogen profile (see GenomicDimSegment and the profile's completeness cut-off).

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.RunId, t.NSamples, t.NSequenced, t.NPass,
       ROUND(1.0E0 * t.NPass / t.NSequenced, 6) AS PassShare,
       ROUND((CASE WHEN (t.NSequenced) > 0 THEN (((1.0E0 * (t.NPass) / (t.NSequenced)) + 3.8416E0 / (2.0E0 * (t.NSequenced))) - 1.96E0 * SQRT((1.0E0 * (t.NPass) / (t.NSequenced)) * (1 - (1.0E0 * (t.NPass) / (t.NSequenced))) / (t.NSequenced) + 3.8416E0 / (4.0E0 * (t.NSequenced) * (t.NSequenced)))) / (1 + 3.8416E0 / (t.NSequenced)) END), 6) AS PassLo,
       ROUND((CASE WHEN (t.NSequenced) > 0 THEN (((1.0E0 * (t.NPass) / (t.NSequenced)) + 3.8416E0 / (2.0E0 * (t.NSequenced))) + 1.96E0 * SQRT((1.0E0 * (t.NPass) / (t.NSequenced)) * (1 - (1.0E0 * (t.NPass) / (t.NSequenced))) / (t.NSequenced) + 3.8416E0 / (4.0E0 * (t.NSequenced) * (t.NSequenced)))) / (1 + 3.8416E0 / (t.NSequenced)) END), 6) AS PassHi
FROM genomics.GenomicRunSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NSequenced > 0
ORDER BY t.RunId;
```

**Pitfalls**

- Pass is defined per segment and then per sample by the pathogen profile: never compare pass shares between pathogens or profile versions.
- Withheld (Suppressed) rows are not zero: draw them as hatched or 'withheld', and keep them out of denominators unless the recipe says otherwise.

- **Minimum n and suppression.** Show the interval whenever NSequenced < 100.
- **Recommended visual.** Table with a dot-and-interval column; one row per run; footer: PayloadId and ParamsHash.
- **QA checks.** NPass + NPartial + NFail = NSequenced in the source row.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### funnel_by_month

**Sample funnel by month: received, sequenced, passing QC, lineage assigned**

Answers: `pipe-funnel` (available, public); `life-throughput` (available, public); `lab-sequencing-capacity` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/funnel_by_month.sql` (executed in tests), `sql/tsql/analytics/funnel_by_month.sql` (translated, not executed).

- **Question.** How many samples reached each stage?
- **Definition.** Count of samples at received, sequenced, genome_pass, lineage_assigned, per collection month.
- **Reads.** GenomicSampleFunnel
- **Output columns.** Period, NReceived, NSequenced, NGenomePass, NLineage, SequencedShare, PassShare
- **How to read it.** One row per collection month with the count at each stage and two conversion shares: SequencedShare = sequenced / received and PassShare = genome_pass / sequenced. Throughput is the NSequenced column over time; capacity is its maximum.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Period,
       SUM(CASE WHEN t.Stage = 'received'         THEN t.NSamples END) AS NReceived,
       SUM(CASE WHEN t.Stage = 'sequenced'        THEN t.NSamples END) AS NSequenced,
       SUM(CASE WHEN t.Stage = 'genome_pass'      THEN t.NSamples END) AS NGenomePass,
       SUM(CASE WHEN t.Stage = 'lineage_assigned' THEN t.NSamples END) AS NLineage,
       ROUND(1.0E0 * SUM(CASE WHEN t.Stage = 'sequenced' THEN t.NSamples END) / NULLIF(SUM(CASE WHEN t.Stage = 'received' THEN t.NSamples END), 0), 6) AS SequencedShare,
       ROUND(1.0E0 * SUM(CASE WHEN t.Stage = 'genome_pass' THEN t.NSamples END) / NULLIF(SUM(CASE WHEN t.Stage = 'sequenced' THEN t.NSamples END), 0), 6) AS PassShare
FROM genomics.GenomicSampleFunnel AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.Period
ORDER BY t.Period;
```

**Pitfalls**

- The month is the collection month: a batch sequenced in March can fill January's row.
- 'deposited' is not part of the funnel here: GenoSuv sends no deposition data.
- Cells below k = 5 are pooled or withheld by GenoSuv; a share built from visible cells can differ from the true share. Say 'among visible cells' on the chart.

- **Minimum n and suppression.** No share for a month with fewer than 20 received samples.
- **Recommended visual.** Stacked bars per month (received behind sequenced behind pass) with the two shares as a line on a secondary axis; label the axis 'collection month'.
- **QA checks.** NSequenced <= NReceived every month. Months with a withheld stage are flagged.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### segment_quality

**Genome quality by segment (S and L are never collapsed)**

Answers: `qc-gates` (available, public); `own-segment-quality` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/segment_quality.sql` (executed in tests), `sql/tsql/analytics/segment_quality.sql` (translated, not executed).

- **Question.** How many genomes pass each quality gate?
- **Definition.** Counts of PASS / PARTIAL / FAIL per segment.
- **Reads.** GenomicSegmentSummary
- **Output columns.** Segment, NGenomes, NPass, NPartial, NFail, PassShare, PassLo, PassHi
- **How to read it.** One row per segment (summed over runs). The large segment usually recovers worse than the small one: that is a property of the assay and the capture, and it carries different phylogenetic information, so the segments are reported side by side and never merged into one 'genome completeness'.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Segment, SUM(t.NGenomes) AS NGenomes, SUM(t.NPass) AS NPass, SUM(t.NPartial) AS NPartial, SUM(t.NFail) AS NFail,
       ROUND(1.0E0 * SUM(t.NPass) / SUM(t.NGenomes), 6) AS PassShare,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) - 1.96E0 * SQRT((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS PassLo,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) + 1.96E0 * SQRT((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS PassHi
FROM genomics.GenomicSegmentSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment
ORDER BY t.Segment;
```

**Pitfalls**

- A genome 'passing' for one segment says nothing about the other.
- Counts are summed over every current run. If a sample can appear in two runs (a re-sequencing), restrict to one RunId or exclude the repeated run, or you count it twice.
- Withheld (Suppressed) rows are not zero: draw them as hatched or 'withheld', and keep them out of denominators unless the recipe says otherwise.

- **Minimum n and suppression.** Interval always shown.
- **Recommended visual.** Two small multiples (one per segment): stacked bar pass / partial / fail with the Wilson interval on the pass share.
- **QA checks.** NPass + NPartial + NFail = NGenomes.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### depth_bands

**Breadth at 10x: how much of each genome is covered deeply enough**

Answers: `gen-depth-quality` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/depth_bands.sql` (executed in tests), `sql/tsql/analytics/depth_bands.sql` (translated, not executed).

- **Question.** How much of each genome is covered deeply enough?
- **Definition.** Genomes by share of segment at >=10x (bands), per segment.
- **Reads.** GenomicDepthBands
- **Output columns.** Segment, Breadth10xBand, NGenomes, ShareOfSegment
- **How to read it.** Genomes per band of breadth at 10x depth, by segment, with each band's share of the segment's genomes. A pile-up at '<50%' for the large segment is a laboratory signal, not an epidemiological one.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Segment, t.Breadth10xBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfSegment
FROM genomics.GenomicDepthBands AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment, t.Breadth10xBand
ORDER BY t.Segment, t.Breadth10xBand;
```

**Pitfalls**

- Breadth is a laboratory quality measure: do not map it to places or lineages without a reason.
- Cells below k = 5 are pooled or withheld by GenoSuv; a share built from visible cells can differ from the true share. Say 'among visible cells' on the chart.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Horizontal 100 % stacked bar per segment, bands ordered from poor to complete in a sequential single-hue palette.
- **QA checks.** Shares per segment add to 1.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### qc_failure_reasons

**Why samples did not give a genome**

Answers: `qc-failure-reasons` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/qc_failure_reasons.sql` (executed in tests), `sql/tsql/analytics/qc_failure_reasons.sql` (translated, not executed).

- **Question.** Why do samples fail?
- **Definition.** Count of sequenced samples without a passing genome by reason.
- **Reads.** GenomicQcFailureReasons
- **Output columns.** Reason, NSamples, Share
- **How to read it.** The primary failure reason for samples that did not produce a usable genome, with each reason's share of all failures.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Reason, SUM(t.NSamples) AS NSamples,
       ROUND(1.0E0 * SUM(t.NSamples) / SUM(SUM(t.NSamples)) OVER (), 6) AS Share
FROM genomics.GenomicQcFailureReasons AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Reason
ORDER BY NSamples DESC, t.Reason;
```

**Pitfalls**

- Reasons are laboratory categories (low depth, too short, contamination): they guide the laboratory, not the epidemiology.
- Withheld (Suppressed) rows are not zero: draw them as hatched or 'withheld', and keep them out of denominators unless the recipe says otherwise.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Sorted horizontal bar of counts; no pie.
- **QA checks.** Sum of reasons equals the number of failed samples.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### pipeline_versions

**Software and settings behind each run**

Answers: `pipe-versions` (available, public); `qa-version-history` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/pipeline_versions.sql` (executed in tests), `sql/tsql/analytics/pipeline_versions.sql` (translated, not executed).

- **Question.** Which software versions produced these numbers?
- **Definition.** Package, GenoSuv and setting values recorded for the run (GenomicPipelineVersions).
- **Reads.** GenomicPipelineVersions
- **Output columns.** RunId, Kind, Component, Version
- **How to read it.** Every tool version, the GenoSuv version and the non-sensitive settings of each current run. When a number changes between payloads, this table says whether the software or the settings changed.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.RunId, t.Kind, t.Component, t.Version
FROM genomics.GenomicPipelineVersions AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
ORDER BY t.RunId, t.Kind, t.Component;
```

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Plain table grouped by Kind; show only on a methods page.
- **QA checks.** Every current run has a genosuv row.
- **Method and assumptions (catalog).** Operational counts, durations and statuses from run files. Assumptions: Run files are complete. Known biases: Describes the pipeline, not the epidemic.

### provenance_footer

**The provenance line for every published chart**

Answers: `gov-payload-provenance` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/provenance_footer.sql` (executed in tests), `sql/tsql/analytics/provenance_footer.sql` (translated, not executed).

- **Question.** Can I trace a number to its run and settings?
- **Definition.** PayloadId, BatchId, ParamsHash, versions in GenomicPipelineVersions and CHANGELOG.
- **Reads.** IngestLog
- **Output columns.** RunId, FooterText
- **How to read it.** One line per current run, built from the ingest log: payload id, schema version, generation time and the first 12 characters of the settings hash. Print it as the footer of every chart so any number can be traced to the exact payload and settings that produced it.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH newest AS (
    SELECT l.*, ROW_NUMBER() OVER (PARTITION BY l.RunId ORDER BY l.GeneratedAt DESC) AS rn
    FROM genomics.IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT n.RunId,
       CONCAT('GenoSuv payload ', n.PayloadId, ' (schema ', n.SchemaVersion, '; settings ', LEFT(n.ParamsHash, 12), ')') AS FooterText
FROM newest AS n
WHERE n.rn = 1
ORDER BY n.RunId;
```

**Pitfalls**

- If a chart mixes runs, list every run's footer.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Small grey caption under the chart.
- **QA checks.** Footer present on every published chart.
- **Method and assumptions (catalog).** Registers and statuses; no statistics. Assumptions: Statuses are recorded by people. Known biases: Not applicable.

### payload_freshness

**Is each run's data up to date?**

Answers: `payload-freshness` (available, internal).
Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/payload_freshness.sql` (executed in tests), `sql/tsql/analytics/payload_freshness.sql` (translated, not executed).

- **Question.** When was the data last refreshed and what did it replace?
- **Definition.** CHANGELOG rows: GeneratedAt, BatchId, Supersedes.
- **Reads.** IngestLog
- **Output columns.** RunId, LastGeneratedAt, DaysSince, Late
- **How to read it.** The newest public payload per run and its age against an as-of date. In production replace the literal as-of date with today's date (CURRENT_DATE or SYSUTCDATETIME()); it is a literal here so the result is reproducible. 'Late' uses 35 days: set it to your sequencing cadence.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH p AS (SELECT '2026-05-15' AS AsOf),
newest AS (
    SELECT l.RunId, MAX(l.GeneratedAt) AS LastGeneratedAt
    FROM genomics.IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
    GROUP BY l.RunId
)
SELECT n.RunId, n.LastGeneratedAt,
       DATEDIFF(day, n.LastGeneratedAt, p.AsOf) AS DaysSince,
       CASE WHEN DATEDIFF(day, n.LastGeneratedAt, p.AsOf) > 35 THEN 1 ELSE 0 END AS Late
FROM newest AS n CROSS JOIN p
ORDER BY n.RunId;
```

**Pitfalls**

- A run that is finished and no longer updated will always look late: keep a list of closed runs and exclude them.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Status table with a green / amber / red chip; no chart.
- **QA checks.** Every run you expect has a row.
- **Method and assumptions (catalog).** Operational counts, durations and statuses from run files. Assumptions: Run files are complete. Known biases: Describes the pipeline, not the epidemic.

### payload_changes

**What changed since the previous payload of each run**

Answers: `dec-changes` (available, internal).
Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/payload_changes.sql` (executed in tests), `sql/tsql/analytics/payload_changes.sql` (translated, not executed).

- **Question.** What changed since the last payload?
- **Definition.** Row-level difference between two payloads of the same run.
- **Reads.** IngestLog, IngestTableCounts
- **Output columns.** RunId, TableName, PrevRows, NRows, Delta
- **How to read it.** For the newest payload of each run, the row count of every table against the previous payload of the same run. A large jump after a supersession is worth a look before publishing.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH c AS (
    SELECT l.RunId, l.PayloadId, l.GeneratedAt, k.TableName, k.NRows,
           LAG(k.NRows) OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt) AS PrevRows,
           ROW_NUMBER() OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt DESC) AS rn
    FROM genomics.IngestLog AS l
    JOIN genomics.IngestTableCounts AS k ON k.PayloadId = l.PayloadId
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT c.RunId, c.TableName, c.PrevRows, c.NRows, c.NRows - c.PrevRows AS Delta
FROM c
WHERE c.rn = 1 AND c.PrevRows IS NOT NULL
ORDER BY c.RunId, c.TableName;
```

**Pitfalls**

- Row counts move legitimately when a run gains months of data; read them with the data cut-off in the ingest log.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Table sorted by absolute change.
- **QA checks.** Zero rows quarantined for the newest payload.
- **Method and assumptions (catalog).** Operational counts, durations and statuses from run files. Assumptions: Run files are complete. Known biases: Describes the pipeline, not the epidemic.

### catalog_status

**How much of the analytics catalog each status covers, by catalog version**

Answers: `dec-coverage` (available, public); `dec-gap-closure` (available, internal).
Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/catalog_status.sql` (executed in tests), `sql/tsql/analytics/catalog_status.sql` (translated, not executed).

- **Question.** How much of the surveillance map is covered?
- **Definition.** Catalog counts by status and domain.
- **Reads.** GenomicCatalog
- **Output columns.** CatalogVersion, Status, NAnalytics
- **How to read it.** Counts of catalog entries by status for every catalog version loaded. The move of entries from needs_input or future_support to available is the 'gap closure' trend.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.CatalogVersion, t.Status, COUNT(*) AS NAnalytics
FROM genomics.GenomicCatalog AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.CatalogVersion, t.Status
ORDER BY t.CatalogVersion, t.Status;
```

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Stacked bar per catalog version.
- **QA checks.** The newest version has every status present or zero.
- **Method and assumptions (catalog).** Operational counts, durations and statuses from run files. Assumptions: Run files are complete. Known biases: Describes the pipeline, not the epidemic.

### sormas_field_map

**Which SORMAS fields each analytic uses**

Answers: `sormas-schema-map` (available, public).
Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/sormas_field_map.sql` (executed in tests), `sql/tsql/analytics/sormas_field_map.sql` (translated, not executed).

- **Question.** Which GenoSuv fields correspond to which SORMAS fields?
- **Definition.** The join columns in the data dictionary.
- **Reads.** GenomicCatalog
- **Output columns.** AnalyticId, Status, SormasFields
- **How to read it.** From the newest catalog version: every analytic that needs SORMAS fields and the fields it names. Use it as the checklist for the SORMAS extract and for what a field change would break.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.AnalyticId, t.Status, t.SormasFields
FROM genomics.GenomicCatalog AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.SormasFields IS NOT NULL
  AND t.CatalogVersion = (SELECT MAX(x.CatalogVersion) FROM genomics.GenomicCatalog AS x WHERE x.IsCurrent = 1 AND x.IsDeleted = 0)
ORDER BY t.AnalyticId;
```

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Matrix of analytics by field (a dot where used).
- **QA checks.** Every listed field exists in your SORMAS table.
- **Method and assumptions (catalog).** Operational counts, durations and statuses from run files. Assumptions: Run files are complete. Known biases: Describes the pipeline, not the epidemic.

### metadata_completeness

**How complete are the clinical and epidemiological fields of the sequenced samples?**

Answers: `sormas-field-coverage` (available, public); `gen-metadata-completeness` (available, public); `dq-completeness-trend` (available, internal).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/metadata_completeness.sql` (executed in tests), `sql/tsql/analytics/metadata_completeness.sql` (translated, not executed).

- **Question.** How complete are the fields we hold?
- **Definition.** Share of sequenced records with a value per field.
- **Reads.** GenomicMetadataCompleteness
- **Output columns.** Field, NRecords, ShareFilled, BelowTarget
- **How to read it.** Per field: records and the record-weighted share filled, summed over current runs. BelowTarget = 1 when under 80 %. Missing fields limit which analytics are honest (for example outcome analyses with 22 % missing outcomes).

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Field, SUM(t.NRecords) AS NRecords,
       ROUND(1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords), 6) AS ShareFilled,
       CASE WHEN 1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords) < 0.8 THEN 1 ELSE 0 END AS BelowTarget
FROM genomics.GenomicMetadataCompleteness AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Field
ORDER BY t.Field;
```

**Pitfalls**

- A high share only says the field is filled, not that it is right.
- Counts are summed over every current run. If a sample can appear in two runs (a re-sequencing), restrict to one RunId or exclude the repeated run, or you count it twice.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Horizontal bars of ShareFilled with a vertical line at 80 %.
- **QA checks.** Fields named here exist in the sample table.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### snp_distance_distribution

**Pairwise SNP distance distribution**

Answers: `tx-snp-distribution` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/snp_distance_distribution.sql` (executed in tests), `sql/tsql/analytics/snp_distance_distribution.sql` (translated, not executed).

- **Question.** How far apart are genomes within and between places?
- **Definition.** Binned pairwise SNP distances per segment and scope.
- **Reads.** GenomicSnpDistanceDistribution
- **Output columns.** Segment, Scope, BinLabel, NPairs, ShareOfScope
- **How to read it.** How many genome pairs fall in each SNP-distance bin, and each bin's share within its scope (all pairs, within a place, between places). A heavy left side means many closely related genomes; it does not by itself say they are linked by transmission.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH b AS (
    SELECT t.Segment, t.Scope, t.BinLabel, MIN(t.BinLow) AS BinLow, SUM(t.NPairs) AS NPairs
    FROM genomics.GenomicSnpDistanceDistribution AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Segment, t.Scope, t.BinLabel
)
SELECT b.Segment, b.Scope, b.BinLabel, b.NPairs,
       ROUND(1.0E0 * b.NPairs / SUM(b.NPairs) OVER (PARTITION BY b.Segment, b.Scope), 6) AS ShareOfScope
FROM b
ORDER BY b.Segment, b.Scope, b.BinLow;
```

**Pitfalls**

- Close genomes can come from a common animal source (Lassa is mostly rodent-to-human): distance is not a transmission link.
- Pairs scale with n squared: compare shapes, not counts, between runs.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Histogram with the bins in order; one panel per scope.
- **QA checks.** Shares within a scope add to 1.
- **Method and assumptions (catalog).** Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals. Assumptions: Alignments and lineage labels are those of this run. Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.

### cluster_sizes

**Cluster sizes (no membership)**

Answers: `tx-clusters` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/cluster_sizes.sql` (executed in tests), `sql/tsql/analytics/cluster_sizes.sql` (translated, not executed).

- **Question.** How big are genomic clusters?
- **Definition.** Genomes and clusters per size band.
- **Reads.** GenomicClusterSummary
- **Output columns.** Segment, SizeBand, NGenomes, NClusters, ShareOfGenomes
- **How to read it.** Clusters of closely related genomes by size band, and the share of genomes in each band. Singletons are genomes with no close relative in the run.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Segment, t.SizeBand, SUM(t.NGenomes) AS NGenomes, SUM(t.NClusters) AS NClusters,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfGenomes
FROM genomics.GenomicClusterSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment, t.SizeBand
ORDER BY t.Segment, t.SizeBand;
```

**Pitfalls**

- Cluster boundaries depend on the SNP threshold and on who was sequenced: more sequencing makes bigger clusters.
- Membership is never shared; do not try to rebuild it.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Bar of genomes by size band.
- **QA checks.** Genomes across bands equal the segment's genomes.
- **Method and assumptions (catalog).** Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference. Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT. Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.

### migration_top_routes

**The best-supported movements between places on the tree**

Answers: `tx-migration` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/migration_top_routes.sql` (executed in tests), `sql/tsql/analytics/migration_top_routes.sql` (translated, not executed).

- **Question.** Between which places do lineages link?
- **Definition.** Expected place changes on the tree.
- **Reads.** GenomicPhylogeographyTransitions
- **Output columns.** RunId, Segment, RankNo, FromPlace, ToPlace, ExpectedChanges
- **How to read it.** The three largest expected numbers of changes of place along the tree, per run and segment. These describe the sequences you have, not the route of spread: places that sequence more are over-represented, and direction depends on the tree root.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH r AS (
    SELECT t.RunId, t.Segment, t.FromPlace, t.ToPlace, t.ExpectedChanges,
           ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Segment ORDER BY t.ExpectedChanges DESC, t.FromPlace, t.ToPlace) AS Rnk
    FROM genomics.GenomicPhylogeographyTransitions AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
)
SELECT r.RunId, r.Segment, r.Rnk AS RankNo, r.FromPlace, r.ToPlace, r.ExpectedChanges
FROM r
WHERE r.Rnk <= 3
ORDER BY r.RunId, r.Segment, r.Rnk;
```

**Pitfalls**

- Never write 'spread from A to B'. Write 'lineages sampled in B are closest to lineages sampled in A'.
- Expected changes are not counts of people moving.

- **Minimum n and suppression.** Routes with fewer than 5 expected changes are descriptive only.
- **Recommended visual.** Ranked table or an arc chart with a mandatory caveat line.
- **QA checks.** Places named exist in GenomicDimPlace.
- **Method and assumptions (catalog).** Parsimony or Bayesian reconstruction on the tree; permutation tests; see the module's caveats. Assumptions: The tree is well supported and the sampled places reflect the lineages' places. Known biases: Sampling bias distorts ancestral locations; places with more sequences look like sources.

### lineage_by_month

**Lineage composition by collection month**

Answers: `spread-cases-lineage` (available, public); `turnover-frequency` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/lineage_by_month.sql` (executed in tests), `sql/tsql/analytics/lineage_by_month.sql` (translated, not executed).

- **Question.** How does the sequenced lineage mix change over time?
- **Definition.** Genomes by month and label.
- **Reads.** GenomicLineageByPeriod
- **Output columns.** Period, Label, NGenomes, PeriodTotal, Share
- **How to read it.** Per month: genomes by label (a lineage when LabelIsLineage is true, otherwise a nearest-reference group) and the label's share of that month's visible genomes. Place is summed out, pooled rows included, so label totals per month are complete.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH x AS (
    SELECT t.Period, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM genomics.GenomicLineageByPeriod AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Period, t.Label
)
SELECT x.Period, x.Label, x.NGenomes,
       SUM(x.NGenomes) OVER (PARTITION BY x.Period) AS PeriodTotal,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.Period), 6) AS Share
FROM x
ORDER BY x.Period, x.Label;
```

**Pitfalls**

- Shares describe the genomes sequenced, not all cases: if sequencing coverage changes (see coverage_share_of_cases) the mix can change without any change in the epidemic.
- Months with few genomes give unstable shares: grey out months with a PeriodTotal under 20.
- Periods are collection months, not onset or report months: compare with SORMAS only after choosing the same date on both sides.
- Withheld (Suppressed) rows are not zero: draw them as hatched or 'withheld', and keep them out of denominators unless the recipe says otherwise.

- **Minimum n and suppression.** Shares only where PeriodTotal >= 20.
- **Recommended visual.** 100 % stacked area or bars by month; order labels by name, not by size; mark months with a total under 20 as low-n.
- **QA checks.** PeriodTotal equals the month's NSequenced in GenomicSequencingByPeriodPlace (visible rows) within the withheld cells.
- **Method and assumptions (catalog).** Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling. Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run. Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.

### lineage_by_zone

**Lineage by geopolitical zone**

Answers: `own-lineage-place` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/lineage_by_zone.sql` (executed in tests), `sql/tsql/analytics/lineage_by_zone.sql` (translated, not executed).

- **Question.** Which lineages circulate where?
- **Definition.** Genomes by month, place and label.
- **Reads.** GenomicLineageByPeriod, GenomicDimPlace
- **Output columns.** Zone, Label, NGenomes
- **How to read it.** Genomes by geopolitical zone and label. Pooled places and places GenoSuv could not map are reported under 'Pooled or unmatched' so they stay visible.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched') AS Zone, t.Label, SUM(t.NGenomes) AS NGenomes
FROM genomics.GenomicLineageByPeriod AS t
LEFT JOIN genomics.vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched'), t.Label
ORDER BY Zone, t.Label;
```

**Pitfalls**

- A zone's mix reflects where sequencing happened: use coverage by place next to it.
- 'Pooled or unmatched' is not a place: do not draw it on a map.

- **Minimum n and suppression.** Zone panels need at least 20 genomes.
- **Recommended visual.** Small multiples by zone; no choropleth of lineage shares for zones with fewer than 20 genomes.
- **QA checks.** Total equals the lineage_by_month total.
- **Method and assumptions (catalog).** Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling. Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run. Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.

### lineage_growth

**Is a lineage growing or shrinking among sequenced genomes?**

Answers: `turnover-growth` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/lineage_growth.sql` (executed in tests), `sql/tsql/analytics/lineage_growth.sql` (translated, not executed).

- **Question.** Which lineages are growing?
- **Definition.** Logistic growth of the share, per year, with interval.
- **Reads.** GenomicGrowthRates
- **Output columns.** Label, GrowthRatePerYear, Lo95, Hi95, NGenomes, Reading
- **How to read it.** GenoSuv's logistic growth rate of the label against the rest (log-odds per year) with its 95 % interval. Reading: 'interval above zero' when Lo95 > 0, 'interval below zero' when Hi95 < 0, otherwise 'interval includes zero'. This is growth in the share of sequenced genomes, not growth in cases.
- **Outside SQL.** Logistic regression is not computed in SQL: use GenomicGrowthRates, or refit with genosuv/davt/reference.py (logistic_growth).

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Label, t.GrowthRatePerYear, t.Lo95, t.Hi95, t.NGenomes,
       CASE WHEN t.Lo95 > 0 THEN 'interval above zero'
            WHEN t.Hi95 < 0 THEN 'interval below zero'
            ELSE 'interval includes zero' END AS Reading
FROM genomics.GenomicGrowthRates AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NGenomes >= t.MinN
ORDER BY t.Label;
```

**Pitfalls**

- Changes in who is sequenced can mimic growth: check coverage by place first.
- Do not fit this again in SQL: the logistic fit belongs in R or Python and GenoSuv already provides it.

- **Minimum n and suppression.** Only labels with NGenomes >= MinN (the table carries it).
- **Recommended visual.** Forest-style dot and interval per label with a zero line.
- **QA checks.** NGenomes >= MinN for every label shown.
- **Method and assumptions (catalog).** Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling. Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run. Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.

### first_detection

**First month each lineage was sequenced, by place**

Answers: `gen-first-detection` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/first_detection.sql` (executed in tests), `sql/tsql/analytics/first_detection.sql` (translated, not executed).

- **Question.** When did each lineage first appear in our data?
- **Definition.** Minimum collection month per label and place in GenomicLineageByPeriod.
- **Reads.** GenomicLineageByPeriod
- **Output columns.** Place, Label, FirstPeriod
- **How to read it.** The first collection month in which a label appears in a place. It is a detection date in the sequenced data, not an introduction date.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Place, t.Label, MIN(t.Period) AS FirstPeriod
FROM genomics.GenomicLineageByPeriod AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND t.NGenomes > 0
GROUP BY t.Place, t.Label
ORDER BY t.Place, t.Label;
```

**Pitfalls**

- Absence of earlier sequencing is not absence of the lineage: a place sequenced for the first time will show everything as 'new'.
- Pooled places are excluded because they mix places.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Dot per place and label at the first month, ordered by date.
- **QA checks.** No pooled place in the output.
- **Method and assumptions (catalog).** Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals. Assumptions: Alignments and lineage labels are those of this run. Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.

### rt_latest

**Latest reproduction-number estimate per place and basis**

Answers: `rt-sequenced` (available, public); `rt-table` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/rt_latest.sql` (executed in tests), `sql/tsql/analytics/rt_latest.sql` (translated, not executed).

- **Question.** Is transmission growing among sequenced samples?
- **Definition.** Rt on sequenced-sample onsets.
- **Reads.** GenomicRtEstimates
- **Output columns.** Place, Basis, WindowEnd, Rt, RtLo95, RtHi95, Provisional, Reading
- **How to read it.** The most recent window per place and basis. Reading: 'interval above 1' when RtLo95 > 1, 'interval below 1' when RtHi95 < 1, otherwise 'interval includes 1'. Basis = sample_table means the estimate comes from sequenced samples only (not incidence); case_counts means reported incidence.
- **Outside SQL.** Rt is estimated outside SQL (renewal-equation methods). For Rt from SORMAS incidence see rt_incidence_input and genosuv/davt/reference.py (rt_cori).

T-SQL (SQL Server), translated and not executed here:

```sql
WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Place, t.Basis ORDER BY t.WindowEnd DESC) AS rn
    FROM genomics.GenomicRtEstimates AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
)
SELECT r.Place, r.Basis, r.WindowEnd, r.Rt, r.RtLo95, r.RtHi95, r.Provisional,
       CASE WHEN r.RtLo95 > 1 THEN 'interval above 1'
            WHEN r.RtHi95 < 1 THEN 'interval below 1'
            ELSE 'interval includes 1' END AS Reading
FROM r
WHERE r.rn = 1
ORDER BY r.Place, r.Basis;
```

**Pitfalls**

- Provisional windows use incomplete recent data and tend to read low.
- A sample-based Rt reflects sequencing effort as much as transmission: never publish it as the national Rt.
- The serial interval behind Rt is a placeholder unless the run set it: read the Caveat in the payload.

- **Minimum n and suppression.** Hide places with fewer than 20 cases in the window.
- **Recommended visual.** Dot and interval per place with a reference line at 1; hatch provisional windows.
- **QA checks.** WindowEnd is week-level.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### ews_signals

**Early-warning weeks flagged by GenoSuv**

Answers: `ews-aberration` (available, public); `ews-active` (available, public); `ews-history` (available, internal).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/ews_signals.sql` (executed in tests), `sql/tsql/analytics/ews_signals.sql` (translated, not executed).

- **Question.** Is anything unusual in the genomic data?
- **Definition.** Weeks flagged by the weekly limits.
- **Reads.** GenomicEarlyWarningSignals
- **Output columns.** Place, WeekStart, Method, Observed, UpperLimit, Signal
- **How to read it.** Every week GenoSuv evaluated, newest first, with the observed count, the upper limit of the expected range and whether the week exceeded it. 'Active' = Signal is 1 in the latest weeks.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Place, t.WeekStart, t.Method, t.Observed, t.UpperLimit, t.Signal
FROM genomics.GenomicEarlyWarningSignals AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
ORDER BY t.WeekStart DESC, t.Place, t.Method;
```

**Pitfalls**

- A flag is a prompt to look, not an outbreak: about 5 % of normal weeks exceed a 95 % limit by chance.
- The observed count is cases or sequenced samples: read the Caveat in the payload.

- **Minimum n and suppression.** Never flag weeks with fewer than 5 observed.
- **Recommended visual.** Weekly line with the limit as a band and flagged weeks as filled dots.
- **QA checks.** WeekStart is a Monday (ISO) or a Sunday, as stated by the payload.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### demographics_age_sex

**Age and sex of sequenced cases**

Answers: `equity-age` (available, public); `gen-age-sex-lineage` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/demographics_age_sex.sql` (executed in tests), `sql/tsql/analytics/demographics_age_sex.sql` (translated, not executed).

- **Question.** Who is being sequenced by age and sex?
- **Definition.** Sequenced samples by age band and sex.
- **Reads.** GenomicSequencedDemographics
- **Output columns.** AgeBand, Sex, NSequenced, Share
- **How to read it.** Sequenced cases by age band and sex with each cell's share of all sequenced cases. Compare with SORMAS cases (cov_representativeness) before reading it as 'who gets Lassa'.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.AgeBand, t.Sex, SUM(t.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(t.NSequenced) / SUM(SUM(t.NSequenced)) OVER (), 6) AS Share
FROM genomics.GenomicSequencedDemographics AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.AgeBand, t.Sex
ORDER BY t.AgeBand, t.Sex;
```

**Pitfalls**

- This is who was sequenced: age and sex differences may come from who is tested and referred.
- Cells below k = 5 are pooled or withheld by GenoSuv; a share built from visible cells can differ from the true share. Say 'among visible cells' on the chart.

- **Minimum n and suppression.** Show a band only if its count is visible.
- **Recommended visual.** Population pyramid (counts) with a single colour per sex and shares on hover.
- **QA checks.** Shares add to 1 over visible cells.
- **Method and assumptions (catalog).** Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness. Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period. Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.

### variant_frequency

**Amino-acid substitution frequency by quarter**

Answers: `escape-baseline` (available, public); `escape-log` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/variant_frequency.sql` (executed in tests), `sql/tsql/analytics/variant_frequency.sql` (translated, not executed).

- **Question.** What is the baseline frequency of antigen changes?
- **Definition.** Carriers / genomes per variant and quarter.
- **Reads.** GenomicVariantFrequencyByPeriod
- **Output columns.** Period, Variant, NGenomes, NCarriers, Frequency, Lo95, Hi95
- **How to read it.** For each substitution and quarter: genomes with the change over genomes sequenced, with the Wilson 95 % interval. Read it as a baseline of what circulates, not as evidence of immune escape.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Period, t.Variant, SUM(t.NGenomes) AS NGenomes, SUM(t.NCarriers) AS NCarriers,
       ROUND(1.0E0 * SUM(t.NCarriers) / SUM(t.NGenomes), 6) AS Frequency,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) - 1.96E0 * SQRT((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS Lo95,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) + 1.96E0 * SQRT((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS Hi95
FROM genomics.GenomicVariantFrequencyByPeriod AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NGenomes > 0
GROUP BY t.Period, t.Variant
ORDER BY t.Variant, t.Period;
```

**Pitfalls**

- Lassa has no licensed vaccine: there is nothing to escape yet, so this is a pre-rollout baseline only.
- A rising frequency can follow a lineage shift: show it next to lineage_by_month.
- Numbering follows the 'ProteinNumbering' column: do not mix numberings.

- **Minimum n and suppression.** Show a point only if NGenomes >= 20.
- **Recommended visual.** Line per substitution with interval bands; direct labels.
- **QA checks.** NCarriers <= NGenomes.
- **Method and assumptions (catalog).** Frequency of amino-acid changes among sequenced genomes by quarter. Assumptions: The reference protein numbering is fixed (see ProteinNumbering). Known biases: Frequency among sequenced samples is not a population frequency; not a measure of escape.

### diversity_divergence

**Diversity and divergence by group**

Answers: `own-diversity` (available, public); `gen-divergence` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/diversity_divergence.sql` (executed in tests), `sql/tsql/analytics/diversity_divergence.sql` (translated, not executed).

- **Question.** How diverse are the genomes?
- **Definition.** Pi per site and Tajima's D per group.
- **Reads.** GenomicDiversityByGroup, GenomicDivergenceFromReference
- **Output columns.** Segment, GroupLabel, NGenomes, PiPerSite, TajimasD, MedianContainment
- **How to read it.** Nucleotide diversity (pi per site) and Tajima's D by group, next to how much of each genome the nearest reference contains. Low containment means the genome is far from anything in the reference panel.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT d.Segment, d.GroupLabel, d.NGenomes, d.PiPerSite, d.TajimasD, v.MedianContainment
FROM genomics.GenomicDiversityByGroup AS d
LEFT JOIN genomics.GenomicDivergenceFromReference AS v
       ON v.RunId = d.RunId AND v.Segment = d.Segment AND v.Label = d.GroupLabel AND v.IsCurrent = 1 AND v.IsDeleted = 0
WHERE d.IsCurrent = 1 AND d.IsDeleted = 0 AND d.Suppressed = 0
ORDER BY d.Segment, d.GroupLabel;
```

**Pitfalls**

- Tajima's D with few genomes is noise: do not interpret it below 20 genomes.
- Diversity depends on sampling: more places sampled means higher diversity without any change in the virus.

- **Minimum n and suppression.** Interpret D only for NGenomes >= 20.
- **Recommended visual.** Small table; do not rank groups by Tajima's D.
- **QA checks.** Groups exist in GenomicDimLineage.
- **Method and assumptions (catalog).** Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals. Assumptions: Alignments and lineage labels are those of this run. Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.

### outcomes_by_lineage

**Outcome among sequenced cases by lineage (descriptive)**

Answers: `own-outcomes` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/outcomes_by_lineage.sql` (executed in tests), `sql/tsql/analytics/outcomes_by_lineage.sql` (translated, not executed).

- **Question.** How do outcomes differ by lineage (descriptive)?
- **Definition.** Outcome counts by label with unknown share.
- **Reads.** GenomicOutcomeByLineage
- **Output columns.** Label, NKnown, NDied, DiedShare, DiedLo, DiedHi, UnknownShare
- **How to read it.** For each label: sequenced cases with a known outcome, how many died, the died share with its Wilson interval, and the share whose outcome is unknown. This is 'outcome among sequenced test-positives', not a case-fatality rate.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH o AS (
    SELECT t.Label,
           SUM(CASE WHEN t.Outcome <> 'Unknown' THEN t.NGenomes END) AS NKnown,
           COALESCE(SUM(CASE WHEN t.Outcome = 'Died' THEN t.NGenomes END), 0) AS NDied,
           COALESCE(SUM(CASE WHEN t.Outcome = 'Unknown' THEN t.NGenomes END), 0) AS NUnknown,
           SUM(t.NGenomes) AS NAll
    FROM genomics.GenomicOutcomeByLineage AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Label
)
SELECT o.Label, o.NKnown, o.NDied,
       ROUND(1.0E0 * o.NDied / o.NKnown, 6) AS DiedShare,
       ROUND((CASE WHEN (o.NKnown) > 0 THEN (((1.0E0 * (o.NDied) / (o.NKnown)) + 3.8416E0 / (2.0E0 * (o.NKnown))) - 1.96E0 * SQRT((1.0E0 * (o.NDied) / (o.NKnown)) * (1 - (1.0E0 * (o.NDied) / (o.NKnown))) / (o.NKnown) + 3.8416E0 / (4.0E0 * (o.NKnown) * (o.NKnown)))) / (1 + 3.8416E0 / (o.NKnown)) END), 6) AS DiedLo,
       ROUND((CASE WHEN (o.NKnown) > 0 THEN (((1.0E0 * (o.NDied) / (o.NKnown)) + 3.8416E0 / (2.0E0 * (o.NKnown))) + 1.96E0 * SQRT((1.0E0 * (o.NDied) / (o.NKnown)) * (1 - (1.0E0 * (o.NDied) / (o.NKnown))) / (o.NKnown) + 3.8416E0 / (4.0E0 * (o.NKnown) * (o.NKnown)))) / (1 + 3.8416E0 / (o.NKnown)) END), 6) AS DiedHi,
       ROUND(1.0E0 * o.NUnknown / o.NAll, 6) AS UnknownShare
FROM o
WHERE o.NKnown > 0
ORDER BY o.Label;
```

**Pitfalls**

- Never call it CFR: sequencing, testing and reporting are selective.
- A high unknown share means the died share can move a lot: show UnknownShare next to every bar.
- No tests of difference between lineages are given: small numbers and confounding by age and place make them misleading.

- **Minimum n and suppression.** Hide a label with NKnown < 20.
- **Recommended visual.** Dot and interval per label; unknown share as a thin grey bar under each dot; mandatory caveat text.
- **QA checks.** NKnown = NDied + NSurvived.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### negatives_summary

**PCR-negative cohort: what sequencing found**

Answers: `own-negatives` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/negatives_summary.sql` (executed in tests), `sql/tsql/analytics/negatives_summary.sql` (translated, not executed).

- **Question.** Were PCR-negative cases missed by the assay?
- **Definition.** Counts of PCR-negative samples by sequencing evidence call.
- **Reads.** GenomicNegativesAuditSummary
- **Output columns.** Call, NSamples, ControlPresent
- **How to read it.** Counts of PCR-negative samples by sequencing evidence call. Without a negative control on the run, every 'candidate' is uncontrolled and cannot be called a detection.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Call, SUM(t.NSamples) AS NSamples, MAX(CAST(t.ControlPresent AS INT)) AS ControlPresent
FROM genomics.GenomicNegativesAuditSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Call
ORDER BY t.Call;
```

**Pitfalls**

- 'Candidate' is not 'false negative'. Read ControlPresent first.
- Withheld (Suppressed) rows are not zero: draw them as hatched or 'withheld', and keep them out of denominators unless the recipe says otherwise.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Bars with a banner when ControlPresent is false.
- **QA checks.** ControlPresent is 1 on every row you publish as a finding.
- **Method and assumptions (catalog).** Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling. Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run. Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.

### evolution_screens

**Reassortment and recombination screens (counts)**

Answers: `gen-evolution-screens` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/evolution_screens.sql` (executed in tests), `sql/tsql/analytics/evolution_screens.sql` (translated, not executed).

- **Question.** How many genomes trip the reassortment or recombination screen?
- **Definition.** Counts of each flag value per screen.
- **Reads.** GenomicEvolutionScreenSummary
- **Output columns.** Screen, Result, NTested, NResult, Share
- **How to read it.** How many samples were screened and how many were screen hits. A hit is a lead for read-level validation, never a confirmed reassortant or recombinant.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Screen, t.Result, SUM(t.NTested) AS NTested, SUM(t.NResult) AS NResult,
       ROUND(1.0E0 * SUM(t.NResult) / SUM(t.NTested), 6) AS Share
FROM genomics.GenomicEvolutionScreenSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NTested > 0
GROUP BY t.Screen, t.Result
ORDER BY t.Screen, t.Result;
```

**Pitfalls**

- Screens have false positives (low depth, mixed infection, contamination).
- Never name a sample 'reassortant' from this table.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Two numbers per screen, no chart.
- **QA checks.** NResult <= NTested.
- **Method and assumptions (catalog).** Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals. Assumptions: Alignments and lineage labels are those of this run. Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.

### ct_by_lineage

**Ct (viral load proxy) by lineage**

Answers: `gen-ct-by-lineage` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/ct_by_lineage.sql` (executed in tests), `sql/tsql/analytics/ct_by_lineage.sql` (translated, not executed).

- **Question.** Are some lineages found at lower viral load?
- **Definition.** Genomes by Ct band and label for each PCR target.
- **Reads.** GenomicCtBandByLineage
- **Output columns.** Target, Label, CtBand, NGenomes, ShareOfLabel
- **How to read it.** Genomes by Ct band within each label. A lower Ct means more virus. Compare labels only within one target.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Target, t.Label, t.CtBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Target, t.Label), 6) AS ShareOfLabel
FROM genomics.GenomicCtBandByLineage AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Target, t.Label, t.CtBand
ORDER BY t.Target, t.Label, t.CtBand;
```

**Pitfalls**

- Ct is not comparable across assays or laboratories, and it depends on the day of illness at sampling.
- Cells below k = 5 are pooled or withheld by GenoSuv; a share built from visible cells can differ from the true share. Say 'among visible cells' on the chart.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** 100 % stacked bar per label, bands as a sequential palette from low to high Ct.
- **QA checks.** Bands add to the label's genomes.
- **Method and assumptions (catalog).** Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals. Assumptions: Alignments and lineage labels are those of this run. Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.

### turnaround_end_to_end

**Time from onset to a sequenced genome (by stage)**

Answers: `time-end-to-end` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/turnaround_end_to_end.sql` (executed in tests), `sql/tsql/analytics/turnaround_end_to_end.sql` (translated, not executed).

- **Question.** How long from onset to a sequenced genome?
- **Definition.** Median and P90 of (sequencing date - onset date) per collection month (GenomicTurnaroundStages, stage onset_to_sequencing).
- **Reads.** GenomicTurnaroundStages
- **Output columns.** Stage, NMonths, TotalSamples, ApproxMedianDays, MaxP90Days
- **How to read it.** For each stage, the sample-weighted mean of the monthly medians (APPROXIMATE: medians cannot be combined exactly), the total samples and the largest monthly 90th percentile. For a month-by-month view read GenomicTurnaroundStages directly.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.Stage, COUNT(*) AS NMonths, SUM(t.NSamples) AS TotalSamples,
       ROUND(1.0E0 * SUM(t.NSamples * t.MedianDays) / SUM(t.NSamples), 6) AS ApproxMedianDays,
       MAX(t.P90Days) AS MaxP90Days
FROM genomics.GenomicTurnaroundStages AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NSamples > 0
GROUP BY t.Stage
ORDER BY t.Stage;
```

**Pitfalls**

- Never subtract medians to get another stage's median: use the stage that GenoSuv measured.
- Only samples with both dates are counted: a stage can describe a selected subset.

- **Minimum n and suppression.** Months with fewer than 10 samples are greyed.
- **Recommended visual.** Month-by-month line of median with a band to the 90th percentile; one panel per stage.
- **QA checks.** onset_to_sequencing is roughly the sum of the two shorter stages.
- **Method and assumptions (catalog).** Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit. Assumptions: Dates are correct and in one time zone; a missing date is missing at random. Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.

### seasonality_sequenced

**Sequenced samples in the assumed high-transmission season versus the rest**

Answers: `season-sequenced-by-month` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/seasonality_sequenced.sql` (executed in tests), `sql/tsql/analytics/seasonality_sequenced.sql` (translated, not executed).

- **Question.** Is there a season in the samples we sequence?
- **Definition.** Sequenced samples by calendar month, years overlaid (GenomicSequencingByPeriodPlace joined to GenomicDimDate.Month).
- **Reads.** GenomicSequencingByPeriodPlace, GenomicDimDate
- **Output columns.** SeasonFlag, NMonths, NSequenced, MeanPerMonth
- **How to read it.** Sequenced samples in months flagged as the assumed high-transmission season (a setting, default December to March) against the other months, with the mean per month. The season is an assumption written into the date table, not a finding.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH m AS (
    SELECT t.Period, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Period
),
s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM genomics.GenomicDimDate AS d
    WHERE d.IsCurrent = 1 AND d.IsDeleted = 0
    GROUP BY d.Month
)
SELECT s.SeasonFlag, COUNT(*) AS NMonths, SUM(m.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(m.NSequenced) / COUNT(*), 6) AS MeanPerMonth
FROM m JOIN s ON s.Month = m.Period
GROUP BY s.SeasonFlag
ORDER BY s.SeasonFlag;
```

**Pitfalls**

- Sequencing capacity can follow the season (more samples, more runs): this is not an incidence curve.
- With under two years of data one season is one observation.

- **Minimum n and suppression.** Do not interpret with fewer than 12 months.
- **Recommended visual.** Month-of-year bars with the season shaded; say 'assumed season' in the legend.
- **QA checks.** Every month in the data has a SeasonFlag.
- **Method and assumptions (catalog).** Counts or shares by calendar month across years; seasonal flag from an assumed month list. Assumptions: The season months are an assumption, not a finding. Known biases: Sampling effort is seasonal too.

### seasonality_lineage

**Lineage mix in the assumed season versus the rest**

Answers: `season-lineage` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/seasonality_lineage.sql` (executed in tests), `sql/tsql/analytics/seasonality_lineage.sql` (translated, not executed).

- **Question.** Does the lineage mix change with the season?
- **Definition.** Share of each label in season months against other months (GenomicDimDate.SeasonFlag).
- **Reads.** GenomicLineageByPeriod, GenomicDimDate
- **Output columns.** SeasonFlag, Label, NGenomes, ShareInSeason
- **How to read it.** Genomes by label in season and out of season, with each label's share within its season group.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM genomics.GenomicDimDate AS d
    WHERE d.IsCurrent = 1 AND d.IsDeleted = 0
    GROUP BY d.Month
),
x AS (
    SELECT s.SeasonFlag, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM genomics.GenomicLineageByPeriod AS t
    JOIN s ON s.Month = t.Period
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY s.SeasonFlag, t.Label
)
SELECT x.SeasonFlag, x.Label, x.NGenomes,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.SeasonFlag), 6) AS ShareInSeason
FROM x
ORDER BY x.SeasonFlag, x.Label;
```

**Pitfalls**

- A lineage that rose over time looks 'seasonal' if the season months come late in the data: look at lineage_by_month first.
- Cells below k = 5 are pooled or withheld by GenoSuv; a share built from visible cells can differ from the true share. Say 'among visible cells' on the chart.

- **Minimum n and suppression.** Interpret only with at least 20 genomes in each group.
- **Recommended visual.** Two 100 % bars (season, off-season).
- **QA checks.** Shares within a season group add to 1.
- **Method and assumptions (catalog).** Counts or shares by calendar month across years; seasonal flag from an assumed month list. Assumptions: The season months are an assumption, not a finding. Known biases: Sampling effort is seasonal too.

### dq_reconciliation

**Reconciliation: do the tables agree with each other?**

Answers: `dq-reconciliation` (available, public).
Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/dq_reconciliation.sql` (executed in tests), `sql/tsql/analytics/dq_reconciliation.sql` (translated, not executed).

- **Question.** Do the tables add up?
- **Definition.** Pass or fail for each reconciliation check in GenomicDataQualityChecks.
- **Reads.** GenomicDataQualityChecks, GenomicLineageByPeriod, GenomicSequencingByPeriodPlace
- **Output columns.** CheckKind, Detail, Value
- **How to read it.** Two parts. (1) GenoSuv's own checks that did not pass. (2) An independent recomputation by DAVT: per month, the genomes in GenomicLineageByPeriod against the sequenced samples in GenomicSequencingByPeriodPlace (visible rows); the difference should be zero except for withheld cells. Trust, but verify.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT 'failed_check' AS CheckKind, q.CheckId AS Detail, 1 AS Value
FROM genomics.GenomicDataQualityChecks AS q
WHERE q.IsCurrent = 1 AND q.IsDeleted = 0 AND q.Result = 'fail'
UNION ALL
SELECT 'month_difference', l.Period, l.NLineage - s.NSeq
FROM (SELECT t.Period, SUM(t.NGenomes) AS NLineage
      FROM genomics.GenomicLineageByPeriod AS t WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 GROUP BY t.Period) AS l
JOIN (SELECT t.Period, SUM(t.NSequenced) AS NSeq
      FROM genomics.GenomicSequencingByPeriodPlace AS t WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 GROUP BY t.Period) AS s ON s.Period = l.Period
WHERE l.NLineage <> s.NSeq
ORDER BY 1, 2;
```

**Pitfalls**

- A non-zero difference is not always an error: a withheld cell removes counts from one table and not the other. Read it with the suppression report.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Status list: green when the Value is 0.
- **QA checks.** No 'failed_check' rows on a payload you publish.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### suppression_transparency

**What was pooled or withheld, and how much**

Answers: `dq-suppression-transparency` (available, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/suppression_transparency.sql` (executed in tests), `sql/tsql/analytics/suppression_transparency.sql` (translated, not executed).

- **Question.** How much was withheld to protect people?
- **Definition.** Cells pooled and cells withheld per table (GenomicSuppressionReport).
- **Reads.** GenomicSuppressionReport
- **Output columns.** TableName, Rule, NCellsPooled, NCellsSuppressed, KAnonymity
- **How to read it.** Per table and rule: how many cells GenoSuv pooled into 'Other' and how many it withheld, and the k that applied. Publish it: it tells readers how much is hidden.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.TableName, t.[Rule], SUM(t.NCellsPooled) AS NCellsPooled, SUM(t.NCellsSuppressed) AS NCellsSuppressed, MAX(t.KAnonymity) AS KAnonymity
FROM genomics.GenomicSuppressionReport AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.TableName, t.[Rule]
ORDER BY t.TableName, t.[Rule];
```

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Table; no chart.
- **QA checks.** k is the same on every row of a payload.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### unmatched_places

**Places that do not line up between GenoSuv and SORMAS**

Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/unmatched_places.sql` (executed in tests), `sql/tsql/analytics/unmatched_places.sql` (translated, not executed).

- **Reads.** vw_UnmatchedPlaces
- **Output columns.** Issue, Place, NCases
- **How to read it.** The view vw_UnmatchedPlaces as a report: fix every genomic_unmatched place in the mapping and decide how to report sormas_without_genomic (a coverage gap).

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT u.Issue, u.Place, u.NCases
FROM genomics.vw_UnmatchedPlaces AS u
ORDER BY u.Issue, u.Place;
```

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Table.
- **QA checks.** No genomic_unmatched rows before publishing a map.

### qc_failed_log

**Failed genomes by month and lineage (restricted)**

Answers: `qc-failed-log` (available, restricted).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/qc_failed_log.sql` (executed in tests), `sql/tsql/analytics/qc_failed_log.sql` (translated, not executed).

- **Question.** Which samples failed and why (for the laboratory)?
- **Definition.** Case-level list of non-passing samples with status.
- **Reads.** GenomicCaseResults
- **Output columns.** CollectionMonth, Lineage, NFailed
- **How to read it.** Counts of genomes with status FAIL by collection month and lineage, from the restricted table. Counts only: the log of individual failures stays with the laboratory.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT g.CollectionMonth, COALESCE(g.Lineage, 'none') AS Lineage, COUNT(*) AS NFailed
FROM genomics_restricted.GenomicCaseResults AS g
WHERE g.IsCurrent = 1 AND g.IsDeleted = 0 AND g.GenomeStatus = 'FAIL'
GROUP BY g.CollectionMonth, COALESCE(g.Lineage, 'none')
ORDER BY g.CollectionMonth, Lineage;
```

**Pitfalls**

- Restricted tier: do not publish. Aggregate with the public QC failure reasons when you need a public number.

- **Minimum n and suppression.** Internal.
- **Recommended visual.** Heat map month by lineage, internal only.
- **QA checks.** Counts add to the public QC failure total.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### coverage_share_of_cases

**Share of reported cases that were sequenced, by month and place**

Answers: `spread-share-of-cases` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/coverage_share_of_cases.sql` (executed in tests), `sql/tsql/analytics/coverage_share_of_cases.sql` (translated, not executed).

- **Question.** What share of reported cases are sequenced?
- **Definition.** Sequenced / reported cases by month and place.
- **Reads.** GenomicSequencingByPeriodPlace, vw_GenomicPlaceMap, vw_SormasLassaCases; SORMAS fields: EpidNumber, DateOfOnset, DateOfReport, ResponsibleRegion, CaseClassification
- **Output columns.** Period, Place, NSequenced, NCases, Coverage, CoverageLo, CoverageHi
- **How to read it.** Per month and place: genomes sequenced (visible cells only) over reported cases, with the Wilson 95 % interval. This is the denominator for every other genomic result: a lineage share means something only where coverage is known. Rows exist only where the genomic cell is visible and the place maps to a SORMAS region.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH seq AS (
    SELECT t.Period, pm.SormasKey, MAX(t.Place) AS Place, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    JOIN genomics.vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND pm.SormasKey IS NOT NULL
    GROUP BY t.Period, pm.SormasKey
),
cs AS (
    SELECT CONVERT(char(7), c.EpiDate, 23) AS Period, LOWER(c.ResponsibleRegion) AS SormasKey, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY CONVERT(char(7), c.EpiDate, 23), LOWER(c.ResponsibleRegion)
)
SELECT seq.Period, seq.Place, seq.NSequenced, cs.NCases,
       ROUND(1.0E0 * seq.NSequenced / cs.NCases, 6) AS Coverage,
       ROUND((CASE WHEN (cs.NCases) > 0 THEN (((1.0E0 * (seq.NSequenced) / (cs.NCases)) + 3.8416E0 / (2.0E0 * (cs.NCases))) - 1.96E0 * SQRT((1.0E0 * (seq.NSequenced) / (cs.NCases)) * (1 - (1.0E0 * (seq.NSequenced) / (cs.NCases))) / (cs.NCases) + 3.8416E0 / (4.0E0 * (cs.NCases) * (cs.NCases)))) / (1 + 3.8416E0 / (cs.NCases)) END), 6) AS CoverageLo,
       ROUND((CASE WHEN (cs.NCases) > 0 THEN (((1.0E0 * (seq.NSequenced) / (cs.NCases)) + 3.8416E0 / (2.0E0 * (cs.NCases))) + 1.96E0 * SQRT((1.0E0 * (seq.NSequenced) / (cs.NCases)) * (1 - (1.0E0 * (seq.NSequenced) / (cs.NCases))) / (cs.NCases) + 3.8416E0 / (4.0E0 * (cs.NCases) * (cs.NCases)))) / (1 + 3.8416E0 / (cs.NCases)) END), 6) AS CoverageHi
FROM seq
JOIN cs ON cs.Period = seq.Period AND cs.SormasKey = seq.SormasKey
WHERE cs.NCases >= 5
ORDER BY seq.Period, seq.Place;
```

**Pitfalls**

- Pooled ('Other') and withheld cells are not allocated to a place, so coverage is a LOWER BOUND for places whose small months are pooled.
- The numerator is by collection month and the denominator by onset month (EpiDate): a case sampled in the next month falls in a different row. Use quarters when months are small.
- Coverage above 1 means the two sides count different things (check the case definition and the place mapping), never 'more than everyone'.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Only cells with NCases >= 5 are published.
- **Recommended visual.** Heat map of place by month (sequential single hue) with the value printed; hatch cells with no visible genomic data; caption 'lower bound where small months are pooled'.
- **QA checks.** Coverage is between 0 and 1. Sum over places of NSequenced is below or equal to the month's total in funnel_by_month.
- **Method and assumptions (catalog).** Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness. Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period. Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.

### equity_sequencing_place

**Sequencing equity: coverage by SORMAS place over the whole period**

Answers: `equity-sequencing` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/equity_sequencing_place.sql` (executed in tests), `sql/tsql/analytics/equity_sequencing_place.sql` (translated, not executed).

- **Question.** Is sequencing equitable across places and ages?
- **Definition.** Sequenced share per stratum.
- **Reads.** GenomicSequencingByPeriodPlace, vw_GenomicPlaceMap, vw_SormasLassaCases; SORMAS fields: ResponsibleRegion, CaseClassification, DateOfOnset, DateOfReport
- **Output columns.** Place, NCases, NSequencedVisible, CoverageLowerBound, Status
- **How to read it.** Per SORMAS place: reported cases, genomes visible in genomic cells for that place, and the coverage they give (a lower bound). Status 'no genomes sequenced' means GenoSuv has no genomic place that maps to this SORMAS place at all: a true coverage gap. 'lower bound' means some sequencing may be hidden in pooled cells.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH seq AS (
    SELECT pm.SormasKey, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    JOIN genomics.vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND pm.SormasKey IS NOT NULL
    GROUP BY pm.SormasKey
),
cs AS (
    SELECT LOWER(c.ResponsibleRegion) AS SormasKey, MAX(c.ResponsibleRegion) AS Place, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY LOWER(c.ResponsibleRegion)
)
SELECT cs.Place, cs.NCases, COALESCE(seq.NSequenced, 0) AS NSequencedVisible,
       ROUND(1.0E0 * COALESCE(seq.NSequenced, 0) / cs.NCases, 6) AS CoverageLowerBound,
       CASE WHEN EXISTS (SELECT 1 FROM genomics.vw_GenomicPlaceMap AS p WHERE p.SormasKey = cs.SormasKey) THEN 'lower bound' ELSE 'no genomes sequenced' END AS Status
FROM cs
LEFT JOIN seq ON seq.SormasKey = cs.SormasKey
ORDER BY cs.Place;
```

**Pitfalls**

- A place with a low number may simply have many small months pooled: do not call it 'neglected' without checking the pooled total.
- Equity of sequencing is about who gets sequenced, not who has the disease.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Places with fewer than 5 cases are shown as 'too few'.
- **Recommended visual.** Dot plot of coverage by place sorted ascending, with the status as a symbol; no map unless every place has a visible value.
- **QA checks.** Every SORMAS place with cases appears.
- **Method and assumptions (catalog).** Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness. Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period. Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.

### cov_representativeness

**Are sequenced cases like all reported cases? (age and sex)**

Answers: `cov-representativeness` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/cov_representativeness.sql` (executed in tests), `sql/tsql/analytics/cov_representativeness.sql` (translated, not executed).

- **Question.** Do sequenced cases look like all cases?
- **Definition.** Standardised difference in age group, sex, place and outcome between sequenced cases (GenoSuv tables) and all reported cases (SORMAS).
- **Reads.** GenomicSequencedDemographics, vw_SormasLassaCases; SORMAS fields: AgeGroup, Sex, CaseClassification
- **Output columns.** AgeBand, Sex, NSequenced, ShareSequenced, NCases, ShareCases, DiffPoints
- **How to read it.** Share of sequenced cases and of all reported cases in each age band and sex, and the difference in percentage points. A band with a large positive difference is over-sequenced, a negative one under-sequenced. Sex is compared on its first letter, upper or lower case, so 'M', 'Male' and 'MALE' agree.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH g AS (
    SELECT t.AgeBand, LOWER(LEFT(t.Sex, 1)) AS SexKey, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencedDemographics AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.AgeBand, LOWER(LEFT(t.Sex, 1))
),
cs AS (
    SELECT c.AgeGroup AS AgeBand, LOWER(LEFT(c.Sex, 1)) AS SexKey, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY c.AgeGroup, LOWER(LEFT(c.Sex, 1))
)
SELECT g.AgeBand, g.SexKey AS Sex, g.NSequenced,
       ROUND(1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER (), 6) AS ShareSequenced,
       cs.NCases,
       ROUND(1.0E0 * cs.NCases / SUM(cs.NCases) OVER (), 6) AS ShareCases,
       ROUND(100.0E0 * (1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER () - 1.0E0 * cs.NCases / SUM(cs.NCases) OVER ()), 6) AS DiffPoints
FROM g
JOIN cs ON cs.AgeBand = g.AgeBand AND cs.SexKey = g.SexKey
WHERE cs.NCases >= 5
ORDER BY g.AgeBand, g.SexKey;
```

**Pitfalls**

- Age bands and sex codes must be mapped between GenoSuv and SORMAS (they are written alike in the self-check bundle; check yours).
- Shares add to 1 inside each source; do not compare counts.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Show a band only when NCases >= 5 and the sequenced cell is visible.
- **Recommended visual.** Paired bars (sequenced vs all cases) per band, or a dumbbell plot of the difference.
- **QA checks.** Shares add to 1 in each source.
- **Method and assumptions (catalog).** Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness. Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period. Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.

### cov_by_outcome_class

**Sequencing coverage by case classification and outcome**

Answers: `cov-by-outcome-class` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/cov_by_outcome_class.sql` (executed in tests), `sql/tsql/analytics/cov_by_outcome_class.sql` (translated, not executed).

- **Question.** Are severe or fatal cases more likely to be sequenced?
- **Definition.** Sequenced cases / reported cases per outcome and classification stratum; reported counts from SORMAS (CaseOutcome, CaseClassification).
- **Reads.** vw_SormasLassaCases, vw_CaseGenomeLink; SORMAS fields: CaseClassification, CaseOutcome, CaseId, EpidNumber
- **Output columns.** CaseClassification, CaseOutcome, NCases, NSequenced, Coverage
- **How to read it.** For each classification and outcome of reported cases: how many were sequenced (matched to a genomic result) and the share. Shows whether sequencing favours some kinds of case.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH x AS (
    SELECT c.CaseClassification, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
)
SELECT x.CaseClassification, x.CaseOutcome, COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced,
       ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
GROUP BY x.CaseClassification, x.CaseOutcome
HAVING COUNT(*) >= 5
ORDER BY x.CaseClassification, x.CaseOutcome;
```

**Pitfalls**

- Uses the restricted link: publish only the aggregate below, with small groups removed.
- Deaths are often sampled late or not at all: low coverage among deaths is a sampling fact, not a lineage fact.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Rows with NCases < 5 are dropped.
- **Recommended visual.** Table with coverage and interval; no per-case display.
- **QA checks.** NSequenced <= NCases.
- **Method and assumptions (catalog).** Descriptive counts by outcome; no tests and no odds ratios in the public tier. Assumptions: Recorded outcome is final and unknown outcome is shown as its own category. Known biases: Survivorship, referral and reporting bias; sequenced is not representative of all cases.

### cov_by_onset_delay

**Does sequencing favour early or late presentation?**

Answers: `cov-by-onset-delay` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/cov_by_onset_delay.sql` (executed in tests), `sql/tsql/analytics/cov_by_onset_delay.sql` (translated, not executed).

- **Question.** Does sequencing favour cases seen early or late?
- **Definition.** Sequenced share by days from onset to sample collection (bands), all cases from SORMAS.
- **Reads.** vw_SormasLassaCases, vw_CaseGenomeLink; SORMAS fields: DateOfOnset, DateSampleCollected, CaseId
- **Output columns.** DelayBand, NCases, NSequenced, Coverage
- **How to read it.** Among cases with a sample, coverage by days from onset to sample collection (0-3, 4-6, 7 or more). A falling coverage with delay suggests late samples are less likely to be sequenced (often lower viral load).

T-SQL (SQL Server), translated and not executed here:

```sql
WITH x AS (
    SELECT c.CaseId, DATEDIFF(day, c.DateOfOnset, c.DateSampleCollected) AS Delay,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
)
SELECT CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END AS DelayBand,
       COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced, ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
WHERE x.Delay >= 0
GROUP BY CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END
HAVING COUNT(*) >= 5
ORDER BY DelayBand;
```

**Pitfalls**

- Cases without a sample date are left out: say how many in the chart caption.
- Delay and Ct are linked: do not read this as a laboratory preference without looking at Ct.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Bands with fewer than 5 cases are dropped.
- **Recommended visual.** Bars of coverage by band with intervals.
- **QA checks.** Bands cover every case with both dates and a non-negative delay.
- **Method and assumptions (catalog).** Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness. Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period. Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.

### cov_by_lab

**Sequencing coverage by submitting laboratory**

Answers: `cov-by-lab` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/cov_by_lab.sql` (executed in tests), `sql/tsql/analytics/cov_by_lab.sql` (translated, not executed).

- **Question.** Which laboratories cases are sequenced?
- **Definition.** Sequenced cases / reported cases by submitting laboratory (LabFacility) and month.
- **Reads.** vw_SormasLassaCases, vw_SormasLabResults, vw_CaseGenomeLink; SORMAS fields: LabFacility, Result, CaseId, PathogenTestResult
- **Output columns.** LabFacility, NPositiveCases, NSequenced, Coverage, CoverageLo, CoverageHi
- **How to read it.** For each laboratory that reported the latest result of a PCR-positive case: how many of those cases were sequenced, with a Wilson interval. A laboratory with a low coverage may send fewer samples to sequencing or lose them in transport.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH x AS (
    SELECT lr.LabFacility,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
    JOIN genomics.vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.PathogenTestResult = 'POSITIVE'
)
SELECT x.LabFacility, COUNT(*) AS NPositiveCases, SUM(x.Seq) AS NSequenced,
       ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) - 1.96E0 * SQRT((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(x.Seq)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS CoverageLo,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) + 1.96E0 * SQRT((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(x.Seq)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS CoverageHi
FROM x
GROUP BY x.LabFacility
HAVING COUNT(*) >= 5
ORDER BY x.LabFacility;
```

**Pitfalls**

- Laboratory names are free text in SORMAS: map spelling variants first.
- Do not rank laboratories publicly from a single period: small numbers and different case mixes distort it.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Laboratories with fewer than 5 positive cases are dropped.
- **Recommended visual.** Dot and interval per laboratory, sorted; internal use.
- **QA checks.** A laboratory name appears once.
- **Method and assumptions (catalog).** Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard). Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS. Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.

### desc_sequenced_vs_unsequenced

**Sequenced against unsequenced reported cases: who is missing?**

Answers: `desc-sequenced-vs-unsequenced` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/desc_sequenced_vs_unsequenced.sql` (executed in tests), `sql/tsql/analytics/desc_sequenced_vs_unsequenced.sql` (translated, not executed).

- **Question.** How do sequenced cases differ from the rest?
- **Definition.** Table of age group, sex, outcome, place, onset month and exposure for sequenced against unsequenced cases, with standardised differences.
- **Reads.** vw_SormasLassaCases, vw_CaseGenomeLink; SORMAS fields: AgeGroup, Sex, CaseOutcome, CaseId
- **Output columns.** Dimension, Level, NSequenced, NNotSequenced, ShareSequenced, ShareNotSequenced
- **How to read it.** Age group, sex and outcome profile of sequenced and unsequenced reported cases side by side. Where the two shares differ a lot, genomic results describe a selected part of the epidemic.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH x AS (
    SELECT c.CaseId, c.AgeGroup, c.Sex, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
),
u AS (
    SELECT 'AgeGroup' AS Dimension, x.AgeGroup AS Level, x.Seq FROM x
    UNION ALL SELECT 'Sex', x.Sex, x.Seq FROM x
    UNION ALL SELECT 'CaseOutcome', x.CaseOutcome, x.Seq FROM x
),
g AS (
    SELECT u.Dimension, u.Level, SUM(u.Seq) AS NSequenced, SUM(1 - u.Seq) AS NNotSequenced
    FROM u GROUP BY u.Dimension, u.Level
)
SELECT g.Dimension, g.Level, g.NSequenced, g.NNotSequenced,
       ROUND(1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER (PARTITION BY g.Dimension), 6) AS ShareSequenced,
       ROUND(1.0E0 * g.NNotSequenced / SUM(g.NNotSequenced) OVER (PARTITION BY g.Dimension), 6) AS ShareNotSequenced
FROM g
WHERE g.NSequenced >= 5 AND g.NNotSequenced >= 5
ORDER BY g.Dimension, g.Level;
```

**Pitfalls**

- This is the selection-bias check: read it before any genomic conclusion about severity or age.
- Outcome is incomplete for recent cases.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Levels with fewer than 5 cases in either group are dropped.
- **Recommended visual.** Dumbbell plot per level; one panel per dimension.
- **QA checks.** Shares add to 1 within a dimension and group.
- **Method and assumptions (catalog).** Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness. Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period. Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.

### own_rodent_exposure

**Rodent exposure of sequenced and unsequenced cases**

Answers: `own-rodent-exposure` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/own_rodent_exposure.sql` (executed in tests), `sql/tsql/analytics/own_rodent_exposure.sql` (translated, not executed).

- **Question.** Is rodent exposure recorded for sequenced cases?
- **Definition.** Share with each exposure field.
- **Reads.** vw_SormasLassaCases, vw_CaseGenomeLink; SORMAS fields: RodentsAroundHouse, CaseId
- **Output columns.** Group, RodentsAroundHouse, NCases, Share
- **How to read it.** Share of cases reporting rodents around the house, among sequenced and among unsequenced cases. Self-reported and often missing: read 'UNKNOWN' as its own category.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH x AS (
    SELECT c.RodentsAroundHouse,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 'sequenced' ELSE 'not sequenced' END AS GrpName
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.RodentsAroundHouse IS NOT NULL
),
g AS (
    SELECT x.GrpName AS GroupName, x.RodentsAroundHouse, COUNT(*) AS NCases FROM x GROUP BY x.GrpName, x.RodentsAroundHouse
)
SELECT g.GroupName AS "Group", g.RodentsAroundHouse, g.NCases,
       ROUND(1.0E0 * g.NCases / SUM(g.NCases) OVER (PARTITION BY g.GroupName), 6) AS Share
FROM g
WHERE g.NCases >= 5
ORDER BY g.GroupName, g.RodentsAroundHouse;
```

**Pitfalls**

- Self-reported exposure is subject to recall and to what the interviewer asked: it does not identify the source of infection.
- Do not infer 'rodent versus human transmission' from this table.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Cells with fewer than 5 cases are dropped.
- **Recommended visual.** Two 100 % bars (sequenced, unsequenced) with 'unknown' in grey.
- **QA checks.** Shares add to 1 within a group.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### own_sormas_outcome

**Outcome of sequenced cases by lineage, from SORMAS (restricted)**

Answers: `own-sormas-outcome` (needs_sormas, restricted).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/own_sormas_outcome.sql` (executed in tests), `sql/tsql/analytics/own_sormas_outcome.sql` (translated, not executed).

- **Question.** What happened to the sequenced cases?
- **Definition.** SORMAS outcome and classification joined to genomes.
- **Reads.** vw_CaseGenomeLink, vw_SormasLassaCases; SORMAS fields: CaseOutcome, CaseId, EpidNumber
- **Output columns.** Lineage, CaseOutcome, NCases
- **How to read it.** Counts of SORMAS outcomes among sequenced cases by lineage, joined at case level. Unlike the public outcome table, the outcome here is SORMAS's own and can be updated as outcomes become known.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.CaseOutcome, COUNT(*) AS NCases
FROM genomics_restricted.vw_CaseGenomeLink AS l
JOIN genomics.vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
GROUP BY COALESCE(l.Lineage, l.RefGroup, 'none'), c.CaseOutcome
HAVING COUNT(*) >= 5
ORDER BY Lineage, c.CaseOutcome;
```

**Pitfalls**

- Descriptive only: no tests, no 'CFR'.
- An outcome not yet recorded is 'UNKNOWN', not 'survived'.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Cells with fewer than 5 cases are dropped.
- **Recommended visual.** Internal table; if published, aggregate to lineage level with intervals as in outcomes_by_lineage.
- **QA checks.** Totals equal the matched genomes in vw_KeyMatchRate.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### clin_symptoms_by_label

**Symptom profile by lineage (descriptive)**

Answers: `clin-symptoms-by-label` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/clin_symptoms_by_label.sql` (executed in tests), `sql/tsql/analytics/clin_symptoms_by_label.sql` (translated, not executed).

- **Question.** Do symptom profiles differ by lineage?
- **Definition.** Share of cases with each symptom per label (SORMAS symptom fields joined to lineage).
- **Reads.** vw_CaseGenomeLink, vw_SormasLassaCases; SORMAS fields: Fever, Headache, Bleeding, Vomiting, SoreThroat, CaseId
- **Output columns.** Symptom, Lineage, NCases, NYes, ShareYes
- **How to read it.** For five symptoms: among sequenced cases of each lineage, how many report it. Descriptive only.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH j AS (
    SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.Fever, c.Headache, c.Bleeding, c.Vomiting, c.SoreThroat
    FROM genomics_restricted.vw_CaseGenomeLink AS l
    JOIN genomics.vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
),
u AS (
    SELECT 'Fever' AS Symptom, j.Lineage, j.Fever AS V FROM j
    UNION ALL SELECT 'Headache', j.Lineage, j.Headache FROM j
    UNION ALL SELECT 'Bleeding', j.Lineage, j.Bleeding FROM j
    UNION ALL SELECT 'Vomiting', j.Lineage, j.Vomiting FROM j
    UNION ALL SELECT 'SoreThroat', j.Lineage, j.SoreThroat FROM j
)
SELECT u.Symptom, u.Lineage, COUNT(*) AS NCases, SUM(CASE WHEN u.V = 'YES' THEN 1 ELSE 0 END) AS NYes,
       ROUND(1.0E0 * SUM(CASE WHEN u.V = 'YES' THEN 1 ELSE 0 END) / COUNT(*), 6) AS ShareYes
FROM u
GROUP BY u.Symptom, u.Lineage
HAVING COUNT(*) >= 5
ORDER BY u.Symptom, u.Lineage;
```

**Pitfalls**

- Symptoms are recorded at different times and by different interviewers: differences between lineages are weak evidence of anything.
- Many comparisons with small groups produce false patterns: do not report a difference without a test and a correction, which this recipe does not do.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Lineage groups with fewer than 5 cases are dropped.
- **Recommended visual.** Dot plot per symptom, one dot per lineage; intervals on request.
- **QA checks.** NYes <= NCases.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### own_case_results

**Genomic result next to its SORMAS case (restricted list)**

Answers: `own-case-results` (needs_sormas, restricted).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/own_case_results.sql` (executed in tests), `sql/tsql/analytics/own_case_results.sql` (translated, not executed).

- **Question.** What are the genomic results for each case?
- **Definition.** One row per sequenced sample keyed by EpidNumber/CaseId.
- **Reads.** vw_CaseGenomeLink; SORMAS fields: EpidNumber, CaseId
- **Output columns.** RunId, CaseKey, MatchedCaseId, GenomeStatus, Lineage
- **How to read it.** One row per genomic result with the SORMAS case it matched (or NULL). This is the list the SORMAS record is updated from, on DAVT's secure side only.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT l.RunId, l.CaseKey, l.MatchedCaseId, l.GenomeStatus, l.Lineage
FROM genomics_restricted.vw_CaseGenomeLink AS l
ORDER BY l.RunId, l.CaseKey;
```

**Pitfalls**

- Never publish or export this list. Write results back to SORMAS only through SORMAS's own interfaces and its own permissions.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Not applicable (case level).
- **Recommended visual.** No chart: a secured table.
- **QA checks.** Every row has a CaseKey; unmatched rows are listed, not hidden.
- **Method and assumptions (catalog).** Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling. Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run. Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.

### dq_sormas_id_match

**Share of genomic results that matched a SORMAS case**

Answers: `dq-sormas-id-match` (needs_sormas, internal).
Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/dq_sormas_id_match.sql` (executed in tests), `sql/tsql/analytics/dq_sormas_id_match.sql` (translated, not executed).

- **Question.** How many sequenced samples find their SORMAS case?
- **Definition.** Matched samples / sequenced samples on EpidNumber, CaseId, FieldSampleNumber or SampleUuid.
- **Reads.** vw_KeyMatchRate
- **Output columns.** RunId, CaseKeyKind, NResults, NMatched, ShareMatched, MatchLo, MatchHi
- **How to read it.** Per run and key kind: results, matched, share and Wilson interval. Unmatched results usually mean a wrong or missing key at the laboratory, a case not yet entered in SORMAS, or a case deleted in SORMAS.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT m.RunId, m.CaseKeyKind, m.NResults, m.NMatched,
       ROUND(m.ShareMatched, 6) AS ShareMatched,
       ROUND((CASE WHEN (m.NResults) > 0 THEN (((1.0E0 * (m.NMatched) / (m.NResults)) + 3.8416E0 / (2.0E0 * (m.NResults))) - 1.96E0 * SQRT((1.0E0 * (m.NMatched) / (m.NResults)) * (1 - (1.0E0 * (m.NMatched) / (m.NResults))) / (m.NResults) + 3.8416E0 / (4.0E0 * (m.NResults) * (m.NResults)))) / (1 + 3.8416E0 / (m.NResults)) END), 6) AS MatchLo,
       ROUND((CASE WHEN (m.NResults) > 0 THEN (((1.0E0 * (m.NMatched) / (m.NResults)) + 3.8416E0 / (2.0E0 * (m.NResults))) + 1.96E0 * SQRT((1.0E0 * (m.NMatched) / (m.NResults)) * (1 - (1.0E0 * (m.NMatched) / (m.NResults))) / (m.NResults) + 3.8416E0 / (4.0E0 * (m.NResults) * (m.NResults)))) / (1 + 3.8416E0 / (m.NResults)) END), 6) AS MatchHi
FROM genomics_restricted.vw_KeyMatchRate AS m
ORDER BY m.RunId, m.CaseKeyKind;
```

**Pitfalls**

- Do not drop unmatched genomes from analyses silently: report the share next to every case-level result.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Single number per run with the interval.
- **QA checks.** ShareMatched >= 0.9 before any case-level analysis.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### time_onset_to_sample

**Delay from symptom onset to sample collection**

Answers: `time-onset-to-sample` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/time_onset_to_sample.sql` (executed in tests), `sql/tsql/analytics/time_onset_to_sample.sql` (translated, not executed).

- **Question.** How quickly are patients sampled after onset?
- **Definition.** Median and P90 of DateSampleCollected - DateOfOnset per month; all cases from SORMAS, sequenced cases from GenomicTurnaroundStages.
- **Reads.** vw_SormasLassaCases; SORMAS fields: DateOfOnset, DateSampleCollected
- **Output columns.** Period, Metric, N, MedianDays, P90Days
- **How to read it.** Per onset month: the median and 90th percentile of days from onset to sample collection (nearest rank). Late sampling lowers detection and delays response.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH v AS (
SELECT CONVERT(char(7), c.DateOfOnset, 23) AS Grp, 'onset_to_sample' AS Metric, DATEDIFF(day, c.DateOfOnset, c.DateSampleCollected) AS Val
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val,
           ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn,
           COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
)
SELECT r.Grp AS Period, r.Metric, MAX(r.n) AS N,
       MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays,
       MIN(CASE WHEN r.rn >= (90 * r.n + 99) / 100 THEN r.Val END) AS P90Days
FROM r
GROUP BY r.Grp, r.Metric
HAVING MAX(r.n) >= 5
ORDER BY r.Grp, r.Metric;
```

**Pitfalls**

- Right truncation: recent cases that are not yet sampled or reported are missing, so recent months look faster than they are. Leave out the latest months, or show them as provisional.
- Medians of different groups cannot be pooled: compute the percentile on the combined values (as this recipe does), never average medians.
- Negative delays are errors in the source and are excluded here; the count is in dq_date_consistency.
- Only cases with both dates count: say what share that is.

- **Minimum n and suppression.** Months with fewer than 5 cases are not reported.
- **Recommended visual.** Line of the median with a band to the 90th percentile by onset month; recent months drawn dashed.
- **QA checks.** No month with fewer than 5 cases.
- **Method and assumptions (catalog).** Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit. Assumptions: Dates are correct and in one time zone; a missing date is missing at random. Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.

### time_notification_delay

**Delay from symptom onset to report in SORMAS**

Answers: `time-notification-delay` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/time_notification_delay.sql` (executed in tests), `sql/tsql/analytics/time_notification_delay.sql` (translated, not executed).

- **Question.** How late are cases notified?
- **Definition.** Median and P90 of DateOfReport - DateOfOnset per month and region (SORMAS only).
- **Reads.** vw_SormasLassaCases; SORMAS fields: DateOfOnset, DateOfReport
- **Output columns.** Period, Metric, N, MedianDays, P90Days
- **How to read it.** Per onset month: median and 90th percentile of days from onset to the report date. This is the reporting delay that makes recent weeks incomplete.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH v AS (
SELECT CONVERT(char(7), c.DateOfOnset, 23) AS Grp, 'onset_to_report' AS Metric, DATEDIFF(day, c.DateOfOnset, c.DateOfReport) AS Val
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val,
           ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn,
           COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
)
SELECT r.Grp AS Period, r.Metric, MAX(r.n) AS N,
       MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays,
       MIN(CASE WHEN r.rn >= (90 * r.n + 99) / 100 THEN r.Val END) AS P90Days
FROM r
GROUP BY r.Grp, r.Metric
HAVING MAX(r.n) >= 5
ORDER BY r.Grp, r.Metric;
```

**Pitfalls**

- Right truncation: recent cases that are not yet sampled or reported are missing, so recent months look faster than they are. Leave out the latest months, or show them as provisional.
- Medians of different groups cannot be pooled: compute the percentile on the combined values (as this recipe does), never average medians.
- Negative delays are errors in the source and are excluded here; the count is in dq_date_consistency.

- **Minimum n and suppression.** Months with fewer than 5 cases are not reported.
- **Recommended visual.** Line with band by onset month.
- **QA checks.** Median is below the 90th percentile.
- **Method and assumptions (catalog).** Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit. Assumptions: Dates are correct and in one time zone; a missing date is missing at random. Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.

### lab_turnaround

**Laboratory turnaround: collection to receipt to result**

Answers: `lab-turnaround` (needs_sormas, public); `time-sample-to-result` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/lab_turnaround.sql` (executed in tests), `sql/tsql/analytics/lab_turnaround.sql` (translated, not executed).

- **Question.** How fast is each laboratory?
- **Definition.** Median and P90 collection-to-result.
- **Reads.** vw_SormasLassaCases, vw_SormasLabResults; SORMAS fields: LabFacility, DateSampleCollected, DateSentToLaboratory, DateReceivedInTheLaboratory, PathogenTestDateResultReleased
- **Output columns.** LabFacility, Metric, N, MedianDays, P90Days
- **How to read it.** Per laboratory, three intervals in days: collection to receipt, receipt to result released, and collection to result. Receipt delay is mostly transport; result delay is mostly laboratory workload. Percentiles use the nearest-rank rule and are computed on all values of the laboratory, never by averaging monthly medians.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH v AS (
SELECT lr.LabFacility AS Grp, 'collection_to_receipt' AS Metric, DATEDIFF(day, c.DateSampleCollected, c.DateReceivedInTheLaboratory) AS Val
    FROM genomics.vw_SormasLassaCases AS c JOIN genomics.vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateSampleCollected IS NOT NULL AND c.DateReceivedInTheLaboratory IS NOT NULL
    UNION ALL
    SELECT lr.LabFacility, 'receipt_to_result', DATEDIFF(day, c.DateReceivedInTheLaboratory, c.PathogenTestDateResultReleased)
    FROM genomics.vw_SormasLassaCases AS c JOIN genomics.vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateReceivedInTheLaboratory IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
    UNION ALL
    SELECT lr.LabFacility, 'collection_to_result', DATEDIFF(day, c.DateSampleCollected, c.PathogenTestDateResultReleased)
    FROM genomics.vw_SormasLassaCases AS c JOIN genomics.vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateSampleCollected IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val,
           ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn,
           COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
)
SELECT r.Grp AS LabFacility, r.Metric, MAX(r.n) AS N,
       MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays,
       MIN(CASE WHEN r.rn >= (90 * r.n + 99) / 100 THEN r.Val END) AS P90Days
FROM r
GROUP BY r.Grp, r.Metric
HAVING MAX(r.n) >= 5
ORDER BY r.Grp, r.Metric;
```

**Pitfalls**

- Right truncation: recent cases that are not yet sampled or reported are missing, so recent months look faster than they are. Leave out the latest months, or show them as provisional.
- Medians of different groups cannot be pooled: compute the percentile on the combined values (as this recipe does), never average medians.
- Negative delays are errors in the source and are excluded here; the count is in dq_date_consistency.
- Laboratory names are free text: map spelling variants before comparing laboratories.
- Do not publish a league table: different laboratories handle different case mixes and distances.

- **Minimum n and suppression.** A laboratory needs at least 5 values per interval.
- **Recommended visual.** Dot plot per laboratory for the 90th percentile of collection to result; label medians.
- **QA checks.** Collection to result is at least the receipt delay for the same laboratory.
- **Method and assumptions (catalog).** Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard). Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS. Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.

### time_end_to_end_side_by_side

**Onset to result to genome: the delays side by side, by collection month**

Answers: `life-latency` (needs_sormas, restricted); `time-result-to-sequence` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/time_end_to_end_side_by_side.sql` (executed in tests), `sql/tsql/analytics/time_end_to_end_side_by_side.sql` (translated, not executed).

- **Question.** How long does a sample take from collection to result?
- **Definition.** Median and P90 of (result date - collection date) per month and laboratory; SORMAS dates joined on sample.
- **Reads.** vw_SormasLassaCases, GenomicTurnaroundStages; SORMAS fields: DateOfOnset, DateSampleCollected, PathogenTestDateResultReleased
- **Output columns.** Period, Source, Metric, N, MedianDays
- **How to read it.** Per collection month, the median of each measured interval: SORMAS's onset to collection and collection to result, and GenoSuv's collection to sequencing. They are shown side by side and NOT subtracted: a result-to-sequencing median cannot be obtained by subtracting medians. For an exact interval you need case-level dates on both sides (restricted tier).

T-SQL (SQL Server), translated and not executed here:

```sql
WITH v AS (
    SELECT CONVERT(char(7), c.DateSampleCollected, 23) AS Grp, 'onset_to_collection' AS Metric, DATEDIFF(day, c.DateOfOnset, c.DateSampleCollected) AS Val
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
    UNION ALL
    SELECT CONVERT(char(7), c.DateSampleCollected, 23), 'collection_to_result', DATEDIFF(day, c.DateSampleCollected, c.PathogenTestDateResultReleased)
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateSampleCollected IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val, ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn, COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
),
s AS (
    SELECT r.Grp AS Period, 'sormas' AS Source, r.Metric, MAX(r.n) AS N,
           MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays
    FROM r GROUP BY r.Grp, r.Metric HAVING MAX(r.n) >= 5
)
SELECT s.Period, s.Source, s.Metric, s.N, s.MedianDays FROM s
UNION ALL
SELECT t.Period, 'genosuv', t.Stage, t.NSamples, t.MedianDays
FROM genomics.GenomicTurnaroundStages AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Stage = 'collection_to_sequencing'
ORDER BY 1, 2, 3;
```

**Pitfalls**

- Right truncation: recent cases that are not yet sampled or reported are missing, so recent months look faster than they are. Leave out the latest months, or show them as provisional.
- Medians of different groups cannot be pooled: compute the percentile on the combined values (as this recipe does), never average medians.
- Negative delays are errors in the source and are excluded here; the count is in dq_date_consistency.
- The three sources describe different subsets (all tested cases vs the sequenced ones).

- **Minimum n and suppression.** Months with fewer than 5 values are not reported.
- **Recommended visual.** Three lines or a small multiple per interval; recent months dashed.
- **QA checks.** Same months on every line.
- **Method and assumptions (catalog).** Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit. Assumptions: Dates are correct and in one time zone; a missing date is missing at random. Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.

### reporting_delay_cdf

**How quickly cases are reported: share reported within d days of onset**

Answers: `time-reporting-completeness` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/reporting_delay_cdf.sql` (executed in tests), `sql/tsql/analytics/reporting_delay_cdf.sql` (translated, not executed).

- **Question.** How many recent cases are still missing from the counts?
- **Definition.** Expected final count / observed count for the latest weeks using the empirical onset-to-report delay.
- **Reads.** vw_SormasLassaCases; SORMAS fields: DateOfOnset, DateOfReport
- **Output columns.** WithinDays, NReportedWithin, NAll, Share
- **How to read it.** The empirical share of cases reported within 0 to 14 days of onset. It is the input of a nowcast: if 70 % of cases are reported within a week, the count for the latest week is only about 70 % complete. The nowcast itself (correcting recent counts) belongs in R or Python: see genosuv/davt/reference.py (nowcast_counts).
- **Outside SQL.** Nowcasting (dividing recent counts by the reported share and adding uncertainty) is implemented in genosuv/davt/reference.py: nowcast_counts.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH d AS (
    SELECT DATEDIFF(day, c.DateOfOnset, c.DateOfReport) AS Delay
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND DATEDIFF(day, c.DateOfOnset, c.DateOfReport) >= 0
),
days AS (
    SELECT 0 AS D UNION ALL SELECT 1 UNION ALL SELECT 2 UNION ALL SELECT 3 UNION ALL SELECT 4 UNION ALL SELECT 5 UNION ALL SELECT 6 UNION ALL SELECT 7
    UNION ALL SELECT 8 UNION ALL SELECT 9 UNION ALL SELECT 10 UNION ALL SELECT 11 UNION ALL SELECT 12 UNION ALL SELECT 13 UNION ALL SELECT 14
)
SELECT days.D AS WithinDays,
       SUM(CASE WHEN d.Delay <= days.D THEN 1 ELSE 0 END) AS NReportedWithin,
       COUNT(*) AS NAll,
       ROUND(1.0E0 * SUM(CASE WHEN d.Delay <= days.D THEN 1 ELSE 0 END) / COUNT(*), 6) AS Share
FROM days CROSS JOIN d
GROUP BY days.D
ORDER BY days.D;
```

**Pitfalls**

- The delay distribution changes with workload, holidays and reporting rules: re-estimate it often and do not reuse an old one.
- This describes cases that were eventually reported; cases never reported are invisible.
- Right truncation: recent cases that are not yet sampled or reported are missing, so recent months look faster than they are. Leave out the latest months, or show them as provisional.

- **Minimum n and suppression.** At least 50 cases with both dates before using it for a nowcast.
- **Recommended visual.** Step curve of share by days with the 50 / 80 / 95 % reference lines.
- **QA checks.** Share is non-decreasing in days.
- **Method and assumptions (catalog).** Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit. Assumptions: Dates are correct and in one time zone; a missing date is missing at random. Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.

### lab_performance

**Laboratory workload and positivity**

Answers: `lab-performance` (needs_sormas, public); `lab-positive-rate` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/lab_performance.sql` (executed in tests), `sql/tsql/analytics/lab_performance.sql` (translated, not executed).

- **Question.** How does each laboratory perform?
- **Definition.** Positive share, turnaround and genome yield per laboratory.
- **Reads.** vw_SormasLassaCases; SORMAS fields: LabFacility, Result, CaseId
- **Output columns.** LabFacility, NTests, NPositive, PositiveShare, PositiveLo, PositiveHi, NIndeterminate
- **How to read it.** Per laboratory: tests on current Lassa cases, how many were positive, the positive share with a Wilson interval and the number of indeterminate results.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT t.LabFacility, COUNT(*) AS NTests,
       SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END) AS NPositive,
       ROUND(1.0E0 * SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END) / COUNT(*), 6) AS PositiveShare,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) - 1.96E0 * SQRT((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS PositiveLo,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) + 1.96E0 * SQRT((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS PositiveHi,
       SUM(CASE WHEN t.Result = 'INDETERMINATE' THEN 1 ELSE 0 END) AS NIndeterminate
FROM dbo.SORMASCasesTestResults AS t
JOIN genomics.vw_SormasLassaCases AS c ON c.CaseId = t.CaseId
GROUP BY t.LabFacility
HAVING COUNT(*) >= 5
ORDER BY t.LabFacility;
```

**Pitfalls**

- Positivity depends on who is tested (a laboratory receiving suspected cases only will show a higher share): it is not a quality measure.
- Repeat tests on one case are counted as tests, not as cases.

- **Minimum n and suppression.** Laboratories with fewer than 5 tests are dropped.
- **Recommended visual.** Table with a dot-and-interval column; no ranking.
- **QA checks.** NPositive + NIndeterminate <= NTests.
- **Method and assumptions (catalog).** Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard). Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS. Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.

### lab_concordance_pcr_seq

**PCR result against sequencing outcome**

Answers: `lab-concordance-pcr-seq` (needs_sormas, public).
Tier: **restricted**. Refresh: per payload. Files: `sql/ansi/analytics/lab_concordance_pcr_seq.sql` (executed in tests), `sql/tsql/analytics/lab_concordance_pcr_seq.sql` (translated, not executed).

- **Question.** Do PCR and sequencing agree?
- **Definition.** Cross-tabulation of PCR result against genome status (pass, partial, fail) by Ct band.
- **Reads.** vw_SormasLassaCases, vw_CaseGenomeLink; SORMAS fields: PathogenTestResult, PathogenTestType, CaseId
- **Output columns.** PathogenTestResult, SequencingStatus, NCases
- **How to read it.** Counts of reported cases by PCR result and sequencing outcome (PASS, PARTIAL, FAIL, or not sequenced). A positive PCR that fails sequencing usually means low viral load; a negative PCR that is sequenced would be a surprise to investigate.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED') AS SequencingStatus, COUNT(*) AS NCases
FROM genomics.vw_SormasLassaCases AS c
LEFT JOIN genomics_restricted.vw_CaseGenomeLink AS l ON l.MatchedCaseId = c.CaseId
WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.PathogenTestResult IS NOT NULL
GROUP BY c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED')
HAVING COUNT(*) >= 5
ORDER BY c.PathogenTestResult, SequencingStatus;
```

**Pitfalls**

- Sequencing is only attempted on a selected subset: 'not sequenced' is not 'failed'.
- Ct is the better explanatory variable for failure; use gen-ct-by-lineage next to this.
- The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.
- Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here.

- **Minimum n and suppression.** Cells with fewer than 5 cases are dropped.
- **Recommended visual.** Cross-tab as a table with counts, or a mosaic.
- **QA checks.** Totals equal the reported cases.
- **Method and assumptions (catalog).** Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard). Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS. Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.

### incidence_series

**Weekly reported incidence: the input of Rt, nowcast and early-warning methods**

Answers: `rt-incidence` (needs_sormas, public); `rt-nowcast-incidence` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/incidence_series.sql` (executed in tests), `sql/tsql/analytics/incidence_series.sql` (translated, not executed).

- **Question.** Is incidence growing or shrinking?
- **Definition.** Rt on SORMAS case counts.
- **Reads.** vw_SormasWeeklyIncidence, vw_GenomicDateMap; SORMAS fields: DateOfOnset, DateOfReport, ResponsibleRegion, CaseClassification, IsDeleted
- **Output columns.** IsoWeek, IsoWeekStart, NCases
- **How to read it.** A complete weekly national series of reported Lassa cases (zero weeks filled in) by the ISO week of EpiDate. Feed it to a renewal-equation method for Rt (genosuv/davt/reference.py: rt_cori) and to a nowcast. Rt is NOT computed in SQL: the method needs a serial-interval distribution and a Bayesian or likelihood fit.
- **Outside SQL.** Rt: genosuv/davt/reference.py rt_cori (Cori-type sliding-window gamma posterior with an explicit serial interval). Nowcast: nowcast_counts.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM genomics.vw_GenomicDateMap AS d
    GROUP BY d.IsoWeek
),
inc AS (
    SELECT i.IsoWeek, SUM(i.NCases) AS NCases
    FROM genomics.vw_SormasWeeklyIncidence AS i
    GROUP BY i.IsoWeek
)
SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(inc.NCases, 0) AS NCases
FROM wk
LEFT JOIN inc ON inc.IsoWeek = wk.IsoWeek
ORDER BY wk.IsoWeekStart;
```

**Pitfalls**

- The last weeks are incomplete (reporting delay): estimate Rt only up to the last complete week, or nowcast first.
- The serial interval for Lassa is uncertain (and person-to-person chains are a minority of cases): state it and its source next to any published Rt.
- National Rt hides place differences; compute it per place only where weekly counts are large enough (about 20 cases per window).

- **Minimum n and suppression.** Do not estimate Rt with fewer than 20 cases in the window.
- **Recommended visual.** Bar chart of weekly cases with the incomplete weeks hatched; Rt as a separate line chart with a reference line at 1.
- **QA checks.** The series has no gaps. The sum equals the number of reported cases with a date in the data range.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### phase_by_place

**Epidemic phase indicator by place (rule based)**

Answers: `phase-by-lga` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/phase_by_place.sql` (executed in tests), `sql/tsql/analytics/phase_by_place.sql` (translated, not executed).

- **Question.** Which places are in growth, plateau or decline?
- **Definition.** Phase from Rt and recent counts per place.
- **Reads.** vw_SormasWeeklyIncidence, vw_GenomicDateMap; SORMAS fields: DateOfOnset, ResponsibleRegion, CaseClassification
- **Output columns.** Place, NRecent, NPrior, Ratio, Phase
- **How to read it.** For each place: cases in the four most recent complete weeks against the four weeks before (the latest two weeks are left out as incomplete). Ratio >= 1.25 reads 'growing', <= 0.8 'declining', otherwise 'plateau'; fewer than 10 cases in total reads 'too few'. The thresholds are operational defaults, not validated.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM genomics.vw_GenomicDateMap AS d GROUP BY d.IsoWeek
),
rk AS (
    SELECT wk.IsoWeek, ROW_NUMBER() OVER (ORDER BY wk.IsoWeekStart) AS WeekNo FROM wk
),
mx AS (SELECT MAX(rk.WeekNo) AS Last FROM rk),
p AS (
    SELECT i.ResponsibleRegion AS Place,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 5 AND mx.Last - 2 THEN i.NCases ELSE 0 END) AS NRecent,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 9 AND mx.Last - 6 THEN i.NCases ELSE 0 END) AS NPrior
    FROM genomics.vw_SormasWeeklyIncidence AS i
    JOIN rk ON rk.IsoWeek = i.IsoWeek
    CROSS JOIN mx
    GROUP BY i.ResponsibleRegion
)
SELECT p.Place, p.NRecent, p.NPrior,
       ROUND(1.0E0 * p.NRecent / NULLIF(p.NPrior, 0), 6) AS Ratio,
       CASE WHEN p.NRecent + p.NPrior < 10 THEN 'too few'
            WHEN p.NPrior = 0 THEN 'growing'
            WHEN 1.0E0 * p.NRecent / p.NPrior >= 1.25 THEN 'growing'
            WHEN 1.0E0 * p.NRecent / p.NPrior <= 0.8 THEN 'declining'
            ELSE 'plateau' END AS Phase
FROM p
ORDER BY p.Place;
```

**Pitfalls**

- A rule on four weeks of counts is a prompt to look, not a forecast.
- Places with few cases flip phase on one or two cases: the 'too few' rule exists for that.
- The two excluded weeks are a reporting-delay guard: change it to match your delay (reporting_delay_cdf).

- **Minimum n and suppression.** At least 10 cases in the eight weeks.
- **Recommended visual.** One row per place with a three-state symbol and the two counts; never colour by phase alone.
- **QA checks.** Every place with cases has a row.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### ews_sormas_rules

**Early-warning rule on reported weekly cases (EARS C2 style)**

Answers: `ews-weekly-rules` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/ews_sormas_rules.sql` (executed in tests), `sql/tsql/analytics/ews_sormas_rules.sql` (translated, not executed).

- **Question.** Is this weeks count unusual?
- **Definition.** Observed weekly count against the Farrington-style or EARS C2 upper limit, from SORMAS counts.
- **Reads.** vw_SormasWeeklyIncidence, vw_GenomicDateMap; SORMAS fields: DateOfReport, DateOfOnset, ResponsibleRegion, CaseClassification
- **Output columns.** IsoWeek, NCases, BaselineMean, Threshold, Signal
- **How to read it.** For each week with a full baseline: the mean of the seven weeks ending three weeks earlier, a threshold of mean + 3 x the larger of the baseline standard deviation and the Poisson standard deviation (square root of max(mean, 1)), and a Signal when cases exceed it and number at least 5. The two-week guard keeps the last weeks out of the baseline. The standard deviation here is the population one.
- **Outside SQL.** Exact Poisson and negative-binomial upper limits: genosuv/davt/reference.py poisson_upper.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH inc AS (
    SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(s.NCases, 0) AS NCases
    FROM (SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart FROM genomics.vw_GenomicDateMap AS d GROUP BY d.IsoWeek) AS wk
    LEFT JOIN (SELECT i.IsoWeek, SUM(i.NCases) AS NCases FROM genomics.vw_SormasWeeklyIncidence AS i GROUP BY i.IsoWeek) AS s ON s.IsoWeek = wk.IsoWeek
),
b AS (
    SELECT inc.IsoWeek, inc.IsoWeekStart, inc.NCases,
           COUNT(*) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS NB,
           AVG(1.0E0 * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M,
           AVG(1.0E0 * inc.NCases * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M2
    FROM inc
),
t AS (
    SELECT b.IsoWeek, b.IsoWeekStart, b.NCases, b.M,
           CASE WHEN b.M2 - b.M * b.M > 0 THEN SQRT(b.M2 - b.M * b.M) ELSE 0.0E0 END AS Sd,
           SQRT(CASE WHEN b.M > 1 THEN b.M ELSE 1.0E0 END) AS PoisSd
    FROM b WHERE b.NB = 7
)
SELECT t.IsoWeek, t.NCases, ROUND(t.M, 6) AS BaselineMean,
       ROUND(t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END, 6) AS Threshold,
       CASE WHEN t.NCases >= 5 AND t.NCases > t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END THEN 1 ELSE 0 END AS Signal
FROM t
ORDER BY t.IsoWeekStart;
```

**Pitfalls**

- A signal is a prompt to look: with weekly checks a 95 % style rule flags about one normal week in twenty.
- Seasonal rises trigger the rule every year: compare with the same weeks of earlier years before alarming.
- For counts that are rare (a few per week) a Poisson or negative-binomial rule is better than a normal-based one; those belong in R or Python (reference.py: poisson_upper).

- **Minimum n and suppression.** A week needs at least 5 cases to signal.
- **Recommended visual.** Weekly line with the threshold as a step line and flagged weeks as filled dots.
- **QA checks.** No signal in the first 10 weeks (no baseline).
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### ews_lead_time

**Lead time of the genomic signal over the reported-cases signal**

Answers: `ews-lead-time` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/ews_lead_time.sql` (executed in tests), `sql/tsql/analytics/ews_lead_time.sql` (translated, not executed).

- **Question.** Did genomics warn earlier than reports?
- **Definition.** Genomic signal date minus first report date.
- **Reads.** GenomicEarlyWarningSignals, ews_sormas_rules; SORMAS fields: DateOfReport, DateOfOnset
- **Output columns.** FirstGenomicSignalWeek, FirstReportedSignalWeek, LeadDays
- **How to read it.** The first week GenoSuv flagged an early-warning signal against the first week the reported-cases rule signalled (ews_sormas_rules). LeadDays is positive when the genomic signal came first. One pair of dates is an anecdote, not a performance measure: collect many signal episodes before claiming a lead time.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH inc AS (
    SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(s.NCases, 0) AS NCases
    FROM (SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart FROM genomics.vw_GenomicDateMap AS d GROUP BY d.IsoWeek) AS wk
    LEFT JOIN (SELECT i.IsoWeek, SUM(i.NCases) AS NCases FROM genomics.vw_SormasWeeklyIncidence AS i GROUP BY i.IsoWeek) AS s ON s.IsoWeek = wk.IsoWeek
),
b AS (
    SELECT inc.IsoWeek, inc.IsoWeekStart, inc.NCases,
           COUNT(*) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS NB,
           AVG(1.0E0 * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M,
           AVG(1.0E0 * inc.NCases * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M2
    FROM inc
),
t AS (
    SELECT b.IsoWeekStart, b.NCases, b.M,
           CASE WHEN b.M2 - b.M * b.M > 0 THEN SQRT(b.M2 - b.M * b.M) ELSE 0.0E0 END AS Sd,
           SQRT(CASE WHEN b.M > 1 THEN b.M ELSE 1.0E0 END) AS PoisSd
    FROM b WHERE b.NB = 7
),
rep AS (
    SELECT MIN(t.IsoWeekStart) AS FirstReported
    FROM t
    WHERE t.NCases >= 5 AND t.NCases > t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END
),
gen AS (
    SELECT MIN(g.WeekStart) AS FirstGenomic
    FROM genomics.GenomicEarlyWarningSignals AS g
    WHERE g.IsCurrent = 1 AND g.IsDeleted = 0 AND g.Suppressed = 0 AND g.Signal = 1
)
SELECT gen.FirstGenomic AS FirstGenomicSignalWeek, rep.FirstReported AS FirstReportedSignalWeek,
       DATEDIFF(day, gen.FirstGenomic, rep.FirstReported) AS LeadDays
FROM gen CROSS JOIN rep
WHERE gen.FirstGenomic IS NOT NULL AND rep.FirstReported IS NOT NULL;
```

**Pitfalls**

- The two signals may describe different things (sequenced samples versus all cases): compare them with the same place and the same week definition.
- Never report a mean lead time from fewer than five episodes.

- **Minimum n and suppression.** At least five episodes.
- **Recommended visual.** Timeline with the two first signals as markers.
- **QA checks.** Both dates exist.
- **Method and assumptions (catalog).** Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats. Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort. Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.

### season_incidence_overlay

**Seasonal incidence of reported cases with the sequencing overlay**

Answers: `season-incidence-overlay` (needs_sormas, public).
Tier: **public**. Refresh: per payload. Files: `sql/ansi/analytics/season_incidence_overlay.sql` (executed in tests), `sql/tsql/analytics/season_incidence_overlay.sql` (translated, not executed).

- **Question.** Does incidence peak in the assumed season?
- **Definition.** Reported cases by month (SORMAS) with GenomicDimDate.SeasonFlag shading and sequenced counts overlaid.
- **Reads.** vw_SormasLassaCases, vw_GenomicDateMap, GenomicSequencingByPeriodPlace; SORMAS fields: DateOfOnset, DateOfReport, CaseClassification, IsDeleted
- **Output columns.** MonthOfYear, SeasonFlag, NCases, NSequenced
- **How to read it.** By calendar month (all years together): reported cases, sequenced samples and whether the month is in the assumed high-transmission season. Compare the shape, not the totals.

T-SQL (SQL Server), translated and not executed here:

```sql
WITH cs AS (
    SELECT MONTH(c.EpiDate) AS MonthOfYear, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY MONTH(c.EpiDate)
),
sq AS (
    SELECT CAST(RIGHT(t.Period, 2) AS INT) AS MonthOfYear, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY CAST(RIGHT(t.Period, 2) AS INT)
),
sf AS (
    SELECT MONTH(d.DateKey) AS MonthOfYear, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM genomics.vw_GenomicDateMap AS d
    GROUP BY MONTH(d.DateKey)
)
SELECT cs.MonthOfYear, sf.SeasonFlag, cs.NCases, COALESCE(sq.NSequenced, 0) AS NSequenced
FROM cs
LEFT JOIN sq ON sq.MonthOfYear = cs.MonthOfYear
LEFT JOIN sf ON sf.MonthOfYear = cs.MonthOfYear
ORDER BY cs.MonthOfYear;
```

**Pitfalls**

- With one or two years of data a single outbreak can look like a season.
- The season months are a setting, not a finding.
- Months present in only some years are over- or under-represented: show the number of years per month.

- **Minimum n and suppression.** Do not state a season from fewer than two years.
- **Recommended visual.** Calendar-month bars for cases with sequencing as a line; season shaded.
- **QA checks.** Twelve rows when the data cover a full year.
- **Method and assumptions (catalog).** Counts or shares by calendar month across years; seasonal flag from an assumed month list. Assumptions: The season months are an assumption, not a finding. Known biases: Sampling effort is seasonal too.

### dq_date_consistency

**Date logic across SORMAS: what is impossible?**

Answers: `dq-date-consistency` (needs_sormas, internal).
Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/dq_date_consistency.sql` (executed in tests), `sql/tsql/analytics/dq_date_consistency.sql` (translated, not executed).

- **Question.** Are the dates logically ordered?
- **Definition.** Share of cases where onset <= sample <= received <= result and none lies in the future.
- **Reads.** vw_SormasLassaCases; SORMAS fields: DateOfOnset, DateOfReport, DateSampleCollected, DateSentToLaboratory, DateReceivedInTheLaboratory, PathogenTestDateResultReleased
- **Output columns.** RuleName, NViolations, NChecked
- **How to read it.** Counts of current Lassa cases that break a basic date rule: onset after report, sample before onset, sample sent before collection, received before sent, result before receipt. Every violation is a data-entry error to correct at source.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT 'onset_after_report' AS RuleName, SUM(CASE WHEN c.DateOfOnset > c.DateOfReport THEN 1 ELSE 0 END) AS NViolations, COUNT(*) AS NChecked
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateOfReport IS NOT NULL
UNION ALL
SELECT 'sample_before_onset', SUM(CASE WHEN c.DateSampleCollected < c.DateOfOnset THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
UNION ALL
SELECT 'sent_before_collected', SUM(CASE WHEN c.DateSentToLaboratory < c.DateSampleCollected THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateSampleCollected IS NOT NULL AND c.DateSentToLaboratory IS NOT NULL
UNION ALL
SELECT 'received_before_sent', SUM(CASE WHEN c.DateReceivedInTheLaboratory < c.DateSentToLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateSentToLaboratory IS NOT NULL AND c.DateReceivedInTheLaboratory IS NOT NULL
UNION ALL
SELECT 'result_before_received', SUM(CASE WHEN c.PathogenTestDateResultReleased < c.DateReceivedInTheLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateReceivedInTheLaboratory IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL;
```

**Pitfalls**

- Negative delays are excluded from every timeliness recipe: this is where they are counted.
- A high count in one facility points to a data-entry problem there, not to a delay.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** Table of rules with counts; red when above zero.
- **QA checks.** The rules count only current, not-deleted Lassa cases.
- **Method and assumptions (catalog).** Counts, proportions and reconciliation rules between tables. Assumptions: The sample table reflects the run completely. Known biases: Fields filled only for sequenced samples overstate completeness of all cases.

### dq_incidence_date_coverage

**Cases whose date falls outside the genomic date range**

Tier: **internal**. Refresh: per payload. Files: `sql/ansi/analytics/dq_incidence_date_coverage.sql` (executed in tests), `sql/tsql/analytics/dq_incidence_date_coverage.sql` (translated, not executed).

- **Reads.** vw_SormasLassaCases, vw_GenomicDateMap; SORMAS fields: DateOfOnset, DateOfReport
- **Output columns.** NCases, NInRange, NOutOfRange
- **How to read it.** Cases whose EpiDate is not in vw_GenomicDateMap (the days covered by the loaded payloads) are silently dropped by the weekly views. Run this before publishing weekly incidence: it counts them.

T-SQL (SQL Server), translated and not executed here:

```sql
SELECT COUNT(*) AS NCases,
       SUM(CASE WHEN d.DateKey IS NOT NULL THEN 1 ELSE 0 END) AS NInRange,
       SUM(CASE WHEN d.DateKey IS NULL THEN 1 ELSE 0 END) AS NOutOfRange
FROM genomics.vw_SormasLassaCases AS c
LEFT JOIN genomics.vw_GenomicDateMap AS d ON d.DateKey = CAST(c.EpiDate AS DATE)
WHERE c.CaseClassification <> 'NOT_A_CASE';
```

**Pitfalls**

- Load payloads that cover the whole period you publish, or extend the date table.

- **Minimum n and suppression.** Not applicable.
- **Recommended visual.** One line of text.
- **QA checks.** NOutOfRange is zero for the period you publish.

## Reproduction number (Rt), nowcast and early-warning limits: what to do outside SQL

Some methods need a fit or a distribution that SQL does not have. DAVT should compute them in R or Python from the **weekly incidence series** that SQL provides
(recipe `incidence_series`) and GenoSuv already ships results for the sequenced samples (`GenomicRtEstimates`, `GenomicGrowthRates`, `GenomicEarlyWarningSignals`).
A tested reference implementation is in `genosuv/davt/reference_sormas.py`; it has no dependencies, so DAVT can read it, port it, or call it as a check on its own tool.

**Rt from SORMAS counts (Cori-type, `rt_cori`).**
1. Take weekly counts `I(t)` from `incidence_series` up to the last *complete* week (see `reporting_delay_cdf` for how many weeks are incomplete).
2. Choose a serial interval distribution `w(s)` and write its source next to every published number. The reference uses a gamma distribution with mean 8 and standard deviation 4 days
   as a **placeholder**, not an estimate for Lassa fever; a serial interval from your own contact tracing or the literature must replace it. Lassa is mostly rodent-to-human, so a
   renewal-equation Rt describes the part of transmission that looks like person-to-person chains and says little about spillover.
3. Infectiousness `L(t) = sum over s of w(s) * I(t - s)`. For a window of the last `tau` weeks the posterior of `R` is gamma with shape `a + sum I` and rate `1/b + sum L`
   (prior shape `a` = 1, scale `b` = 5). Report the median and the 2.5 % and 97.5 % quantiles. The reference uses windows of 4 weeks.
4. Publish only where the window holds about 20 cases or more; hatch the most recent window as provisional; never present a sample-based Rt (from `GenomicRtEstimates` with
   `Basis = sample_table`) as the Rt of the outbreak.

**Nowcast (`nowcast_counts`).** Divide the count of each recent week by the share of cases already reported for that age of week (the cumulative distribution from
`reporting_delay_cdf`, converted to weeks). The result is a point estimate; an honest interval needs a count model (negative binomial) and belongs in R or Python.
Report the nowcast next to the raw count and label it 'estimated'.

**Early-warning limits beyond the normal rule (`poisson_upper`).** For weekly counts of a few cases, the normal-based rule in `ews_sormas_rules` is too tolerant of random
spikes; use the exact Poisson upper limit of the expected range (`poisson_upper(mean)` returns the smallest integer exceeded with probability at most 5 %) or a negative-binomial limit
when counts are over-dispersed. A Farrington-flexible model (regression with trend and seasonality, reweighting past outbreaks) is the standard in surveillance and lives in the R package
`surveillance`; do not rebuild it in SQL.

**Logistic growth of a lineage.** Use GenoSuv's `GenomicGrowthRates` (logistic regression of the label against the rest by month, with a 95 % interval). If DAVT refits it with its own
coverage corrections, state the model and compare the interval.

## Appendix A. Analytics shown from a GenoSuv page or file (no SQL)

### internal_pipeline_dag

**Pipeline stages and what each produced (DAG)** (answers `pipe-dag`, tier internal)

Source: GenoSuv's run folder (pipeline_info/ and stage_plan.tsv) and the run report. It is a picture of one run's steps, drawn by GenoSuv. DAVT does not need it: link to the run report from an operations page and show the software table (recipe pipeline_versions) next to it.

### internal_stage_latency

**Pipeline stage duration (median, 95th percentile)** (answers `pipe-stage-latency`, tier internal)

Source: pipeline_info/trace.txt of each run (Nextflow's trace). It describes compute time of pipeline steps, not the epidemic. If DAVT's data engineers want it, load trace.txt into a table of their own; GenoSuv does not send it because it identifies nothing and adds nothing to public analytics.

### internal_auspice_export

**Auspice export produced for this run** (answers `ns-auspice-export`, tier internal)

Source: 18_auspice/ in the run folder (an Auspice JSON for a Nextstrain-style view). It is a file for a tree viewer, not a table, and it can carry sample names: it stays inside the laboratory unless the data-sharing review releases it. DAVT's public layer should not host it.

### internal_field_mapping

**Sample field mapping between GenoSuv and SORMAS** (answers `sormas-field-mapping`, tier internal)

The mapping is documented, not computed: docs/davt_sormas_extract.sql lists the SORMAS columns that matter and docs/davt_data_dictionary.md lists, per payload table, the SORMAS columns it is designed to join with. The recipe sormas_field_map prints the fields every analytic needs; mapping_checklist in docs/davt/02_sormas_joins.md walks through verifying them in your database.

### internal_ethics_blocked

**Sequences blocked from release and why** (answers `ethics-blocked`, tier restricted)

Source: the validation report of the submission package (28_submission/validation_report.tsv) and its withheld report. It names samples and the missing consent or fields, so it is restricted: the laboratory's data steward reads it in GenoSuv. DAVT never receives it. For a public number use only the counts in GenomicSuppressionReport.

## Appendix B. Blocked or future analytics

Not computed by any recipe because the data are not available yet. The catalog says exactly what is missing.

| Id | Status | Why | Needs |
|---|---|---|---|
| pipe-reproducibility | needs_input | Two runs of the same input to compare; GenoSuv records settings and versions (ParamsHash) but does not repeat runs. |  |
| life-inflight | not_possible | GenoSuv sees finished runs only; in-flight tracking needs a laboratory information system that nobody feeds into GenoSuv. |  |
| ns-build-freshness | needs_input | GenoSuv writes an Auspice file (18_auspice) but does not run or track Nextstrain builds; a build log would have to be supplied. |  |
| sormas-lineage-latency | needs_input | GenoSuv does not write back to SORMAS; the latency can only be measured once a write-back (for example into VirusStrain) exists and its timestamps are logged. |  |
| dep-status | needs_input | GenoSuv builds submission packages but does not upload; accession numbers returned by a repository must be recorded in a file for status to be shown. Pathoplexus has no Lassa organism (checked 2026-11-13). |  |
| dep-accession-latency | needs_input | Accession dates recorded by the user. |  |
| dep-ethics | needs_input | Only the consent statement (confirm_release) is recorded; ethics approvals and ABS agreements need a register. |  |
| dep-detail | needs_input | As for deposition status; the submission package's validation report lists what was blocked. |  |
| ops-ccp | not_possible | An operations monitoring system; not part of the genomic outputs. |  |
| ops-alerts | not_possible | Alert history from a monitoring system; GenoSuv writes run logs, not alerts. |  |
| ops-dhis2 | needs_input | GenoSuv writes DHIS2 line-list files (13_exports) but does not receive confirmation from DHIS2. |  |
| ops-backup | not_possible | Storage operations; not part of the genomic outputs. Payload archives are hash-checked (MANIFEST.json). |  |
| dec-top8 | not_possible | A decision list is a human judgement; GenoSuv supplies the evidence panels, not the recommendations. |  |
| tx-network | future_support | Contact tracing data are being added to SORMAS. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
| tx-concordance | future_support | Contact tracing data are being added to SORMAS. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
| tx-pairs | future_support | Contact tracing data are being added to SORMAS. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
| tx-serial-interval | future_support | Contact tracing data are being added to SORMAS. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
| tx-trees | needs_input | Switch on --run_transmission with a dated tree; hypothesis-generating only (Lassa is mostly rodent-to-human). Contact data would let the result be checked against recorded links. |  |
| tx-lga-timeline | needs_input | BEAST discrete-trait run (--run_beast with a place trait) for dated introductions; the parsimony transitions are available now. |  |
| tx-route-bf | needs_input | BEAST discrete-trait run with BSSVS (--run_beast, trait setting). |  |
| tx-first-detection | needs_input | BEAST discrete-trait dating plus the first sequenced collection month (available). |  |
| rt-by-lineage | not_possible | Lineage-specific Rt needs lineage on most cases; only sequenced samples carry it, so the result would describe sampling. Not offered. |  |
| turnover-verdict | not_possible | A verdict is a judgement; rates with intervals are shown instead. |  |
| equity-vaccination | not_possible | There is no licensed Lassa vaccine to record; the SORMAS immunisation table holds other diseases' vaccines. |  |
| lab-rejection | not_possible | The SORMAS schema given has no rejection reason field (Result and Received only). |  |
| xb-context | needs_input | A reference panel of public sequences labelled by country (fetch-refs can download accessions); other countries' unpublished data are not available. |  |
| xb-importation | not_possible | Needs travel destinations and other countries' genomes; SORMAS holds only a yes or no for travel. |  |
| xb-incidence | not_possible | Other countries' case data are not collected here. |  |
| env-wastewater | not_possible | No environmental or wastewater sequencing is collected. |  |
| env-coverage | not_possible | No environmental sampling programme feeds GenoSuv. |  |
| env-leadtime | not_possible | No environmental data. |  |
| qa-accuracy | needs_input | A second lineage caller's results (CLASV) or reference calls to compare with; Nextclade calls alone cannot measure accuracy. |  |
| qa-disagreement | needs_input | As above; GenoSuv has the lineage-concordance command when both result sets exist. |  |
| ethics-gates | needs_input | Only the consent statement is recorded (confirm_release); ethics and data-use decisions need a register. |  |
| ethics-latency | needs_input | Deposition dates recorded by the user. |  |
| escape-post-rollout | not_possible | There is no vaccine rollout to compare with yet. |  |
| wf-cycle | not_possible | An organisational process, not an analytic; the refresh cadence of each analytic is in this catalog. |  |
| wf-roles | not_possible | An organisational decision for DAVT. |  |
| own-assay-mismatch | needs_input | The assay table (setting assays); GenoSuv bundles no primer sequences. |  |
| assay-3prime-share | needs_input | The assay table (setting assays): GenoSuv bundles no primer or probe sequences. |  |
| assay-ct-vs-mismatch | needs_input | The assay table and Ct values for both targets. |  |
| assay-gpc-l-discordance | needs_input | The assay table and both targets' Ct. |  |
| assay-negatives-with-reads | needs_input | PCR result in the metadata; a negative-template control for any call. |  |
| gen-tmrca | needs_input | BEAST run (--run_beast) with enough dated samples. |  |
| gen-skygrid-vs-cases | needs_input | BEAST run plus SORMAS case counts; Ne is not the number of cases. |  |
| gov-consent-register | needs_input | A register of consent scope and data-use terms; GenoSuv records only the release confirmation. |  |
| contact-superspreading | future_support | Contact tracing data are being added to SORMAS. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
| contact-linked-share | future_support | Contact tracing data are being added to SORMAS. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
| contact-chain-vs-cluster | future_support | Contact tracing data are being added to SORMAS. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
| contact-followup-completeness | future_support | SORMAS contact follow-up data only; listed because it limits every contact-linked analytic. | Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |
