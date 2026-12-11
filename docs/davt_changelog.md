# DAVT schema changelog

Versions follow semver. The endpoint path carries the major version (`/v1/payloads`).

## 1.8.0 (2026-12-11) - additive: place-name check against SORMAS, disease map
- `GenomicDiseaseMap` (public, run x profile x SORMAS disease): which DAVT disease name(s) the run's pathogen profile maps to, with indicator code, display name and how it matched (exact, alias, fuzzy at 80 percent or more, none; none is `NOT LISTED`).
- `GenomicGeoValidation` (public, run x field): for state, LGA and ward, how many Nigerian rows were checked and how many matched exactly, matched by fuzzy match (80 percent), were unknown or were blank. Counts of 1 to k-1 are null.
- `GenomicDimPlace` in LGA mode now matches against the SORMAS LGA list.
- Sample sheets: state, LGA and ward are checked against SORMAS (37 states, 796 LGAs, 9283 wards) for Nigerian rows only; other countries are ignored; blank is allowed. `genosuv check-places SHEET` lists what to correct.
- Reference lists extracted read-only from `SecureNigeria` by `tools/extract_davt_reference.py` (connection string from env `GENOSUV_DAVT_DB`, never stored).
- Client: the reply is read in camelCase or PascalCase; tables the receiver does not store are reported, not counted as failures.
- Receiver finding: DAVT stores fewer rows than sent for tables that hold withheld (NULL) cells or `Suppressed` rows, and does not yet store the two new tables.

## 1.7.0 (2026-12-10) - additive: who sent the payload, and how it was made
- Two optional envelope blocks, in both tiers and never inside a table: `Submitter` (Name, Email, Organisation, Role optional, ConsentToShare always true, RecordedAt) and `RunInfo` (Interface: command line, web interface or pipeline; OperatingSystem; PythonVersion; Settings: the few run settings that shape the numbers). A 1.6.x receiver ignores both.
- The sender types their own contact details; sharing is on by default and can be switched off (then no block is built). The role is optional. They never carry a patient's data, a path or a secret. They are not part of `ParamsHash`.
- `davt-push --send` refuses a payload that has no `Submitter`. The library call `push.push` does not, unless `require_submitter=True`.
- The reference receiver answers 422 for a malformed `Submitter` and lists only `HasSubmitter` and `SubmitterOrganisation`, never the email.
- DAVT side: `IngestLog` gains nullable `SubmitterName`, `SubmitterEmail`, `SubmitterOrganisation`, `SubmitterRole`, `SubmitterConsentAt`, `RunInfoJson`; both load procedures fill them. The generated permissions deny `genomics_analyst` SELECT on the name and email columns.

## 1.6.0 (2026-12-10) - additive: coverage track
- `GenomicCoverageTrack` (public, segment x 100 bp bin): median depth and number of genomes with mean depth of at least 10, over the genomes mapped to one named reference per segment. A segment with fewer than k genomes on its reference is not listed; a covered count that is 1 to k-1, or whose complement is, is null.
- Needs a pipeline that writes `04_consensus/<sample>.coverage_windows.bed.gz` (the mapping step now does). Runs made before this have no such file and the table is skipped with the reason.
- No existing table or column changed.

## 1.5.0 (2026-12-10) - additive: lab performance, lineage dating, introductions, public tree, One Health
- `GenomicCaseResults` (restricted, `TableVersion` 1.5.0) gains nullable `SequencingLab`, `ReferralLab`, `ExtractionBatch`, `SequencingRun` (batch and run are opaque hashes) and `TreeTipId` (the tip of this case in `GenomicTreeNodes`).
- `GenomicLabPerformance` (public, month x laboratory): results, usable genomes, failures, median turnaround in whole months, median Ct. Laboratories under k are pooled as "Other laboratories"; a count of 1 to k-1 is null.
- `GenomicLineageTmrca` (public, segment x lineage): TMRCA month with 95 percent interval, clock rate, genome count, method, temporal signal verdict. Needs the TreeTime stage (`--run_treetime`). Lineages under k genomes are not listed.
- `GenomicIntroductionsByLineage` (public): introductions from place to place per lineage (inferred origin), singletons, method and minimum posterior. Counts of 1 to k-1 are withheld with complementary suppression.
- `GenomicTreeNodes` and `GenomicTreeInfo` (public): genome-level tree as a node table with opaque tip ids, branch lengths in substitutions per site, tips of places under k collapsed into their parent, month withheld when the place and month hold fewer than k genomes, method stated.
- `GenomicOneHealthSamples` and `GenomicOneHealthLineage` (public): non-human samples by month, place and host group, kept apart from every human table. Small host groups are pooled. Per-sample animal rows are not sent.
- Non-human samples no longer count in any human table.
- Missing laboratory names alert and never stop the run.

## 1.4.0 (2026-12-10) - additive: link coverage, cluster rule summary, close pairs, case-result extras
- `GenomicLinkCoverage` (public, month x place): how many sequenced cases carry an EPID number and a lab number. Counts only; the gate for every case-linked analysis. Built only when the sample table has the columns.
- `GenomicClusterRuleSummary` (public, segment): pairs the chain rule supports, rules out, finds uninformative or closer than the clock. Needs `link_rate` (substitutions per site per year, pathogen-specific, no default) in the run parameters. A pair count of 1 to k-1 is null.
- `GenomicContactLinkConcordance` (restricted) is now **filled**: pairs of cases with an EPID number each whose genomes are plausibly close (defaults: at most 10 SNPs and 180 days apart, run parameters `pair_max_snps`, `pair_max_days`; at most 20000 pairs per segment, closest first). `ContactLinked` and `ContactCategory` stay null until SORMAS contact data is supplied. A pair with a `SampleRef` side is not sent. No column changed.
- `GenomicCaseResults` (restricted, `TableVersion` 1.2.0) gains nullable `IsPrimaryLibrary`, `NLibraries`, `CtGpc`, `CtL`, `SequencingMonth`. One row per case: repeat libraries are not rows of their own; the same EPID number on two different cases never merges them (the second becomes a `SampleRef`).
- A restricted payload still contains only `GenomicCaseResults` and `GenomicContactLinkConcordance`.

## 1.3.0 (2026-12-10) - additive: lab number on the restricted case table
- `GenomicCaseResults` (restricted) gains one nullable column, `LabNumber`: the laboratory number written on the sample sheet. `TableVersion` is now `1.1.0`.
- `CaseKey` is now the EPID number the laboratory writes on the sheet (`CaseKeyKind = EpidNumber`, `Joinable = true`). Rows without one still carry an anonymous sample label (`SampleRef`, `Joinable = false`).
- No public table changed; the EPID number and lab number never appear in a public payload.

## 1.2.0 (2026-12-10) — additive: national roll-up, variants by lineage over time, lineage distance
- `GenomicLineageNational` (month x label): country-wide counts with their own disclosure control (small labels pooled and topped up; a month under k is one withheld row). Do not subtract it from the place tables.
- `GenomicVariantByLineagePeriod` (quarter x label x variant): withheld quarters of one lineage-variant pair are topped up until their total genomes, carriers and non-carriers are each 0 or at least k, so `GenomicVariantByLineage` minus the shown quarters recovers nothing.
- `GenomicLineageDistance` (segment x label pair): median and quartiles of pairwise SNP distance between lineages, and within each lineage, for lineages with at least k genomes. DAVT draws a collapsed lineage tree from it; no genome-level tree is sent.
- All three are built only when their inputs exist; `TableVersion` is `1.2.0`.
- Fixes found by running the generated T-SQL on SQL Server: the load procedure used one temporary table name for every table and did not compile (now `#r0`, `#r1`, ...); `GenomicSequencingByPeriodPlace` no longer marks a row `Suppressed` when only `NPassQc` is withheld (`NSequenced` stays; the `Caveat` says so).

## 1.1.0 (2026-12-10) — additive: per-lineage variants, drug-target markers
- New public table `GenomicVariantByLineage` (label x gene x variant): the amino-acid changes of `GenomicVariantFrequencyByPeriod`, split by lineage over the whole run. A variant is listed for a lineage only if at least k of its genomes carry it; the row is withheld when the carriers or the non-carriers of that lineage number fewer than k.
- New public table `GenomicResistanceMarkerSummary` (target x marker): carriers over readable genomes for each marker in the supplied drug-target table, with a Wilson 95 percent interval and, when no carrier was seen, the highest share still consistent with the genomes read. Fewer than 10 readable genomes: no estimate. Carriers or non-carriers between 1 and k-1: withheld. Variation is not resistance.
- Both tables are built only when their inputs exist (`10_gpc/gpc_mutations.tsv`; `30_amr/amr_status.json` and `amr_sites.tsv`), so a payload from a run without them is unchanged. No existing table or column changed; a 1.0.x receiver ignores both. Their `TableVersion` is `1.1.0`.
- `GenomicAssayMismatchSummary` (oligo identifiers only, no sequences) is not new; it has been in the contract since 1.0.0.

## 1.0.0 (2026-11-14) — first version
- Envelope with `SchemaVersion`, `PayloadKind`, `PayloadId`, `BatchId`, `Supersedes`, `GeneratedAt`, `DataCutoff`, `GenosuvVersion`, `PathogenProfile`, `RunId`, `ParamsHash`, `KAnonymity`, `GeoLevel`, `Tables`.
- Dimension tables: GenomicDimPlace, GenomicDimDate, GenomicDimLineage, GenomicDimSegment, GenomicDimLab, GenomicDimAssay.
- Public fact tables: GenomicRunSummary, GenomicSegmentSummary, GenomicSampleFunnel, GenomicSequencingByPeriodPlace, GenomicLineageByPeriod, GenomicLineageByWeekPlace, GenomicCompletenessByPeriod, GenomicQcFailureReasons, GenomicTurnaroundStages, GenomicCtBandByLineage, GenomicAgeSexBandByLineage, GenomicSequencedDemographics, GenomicOutcomeByLineage, GenomicVariantFrequencyByPeriod, GenomicClusterSummary, GenomicSnpDistanceDistribution, GenomicGrowthRates, GenomicDivergenceFromReference, GenomicDiversityByGroup, GenomicDepthBands, GenomicAssayMismatchSummary, GenomicNegativesAuditSummary, GenomicEvolutionScreenSummary, GenomicPhylogeographyTransitions, GenomicTmrcaSkygrid, GenomicRtEstimates, GenomicEarlyWarningSignals.
- Report and provenance tables: GenomicMetadataCompleteness, GenomicPipelineVersions, GenomicCatalog (with the structured depth fields), GenomicSuppressionReport, GenomicDataQualityChecks.
- Data dictionary (`davt_data_dictionary.md`, `data_dictionary.json`) generated from the specs and archived with every payload.
- Restricted table: GenomicCaseResults.
- Reserved (no rows until a SORMAS contact extract exists): GenomicClusterConcordanceSummary (public), GenomicContactLinkConcordance (restricted).
- Catalog statuses: available, needs_sormas, needs_input, future_support, not_possible. `GenomicCatalog.FutureSupportNeeds` lists the expected SORMAS contact fields (placeholder names).

## Compatibility rules
- **Minor** (1.1.0, ...): new table, new nullable column, new allowed value of an enum column. A receiver must ignore what it does not know.
- **Major** (2.0.0): remove, rename or retype a column; change a key or the meaning of a value. New path `/v2/payloads`, new schema folder; `/v1/` keeps working while DAVT migrates.
- A table's own `TableVersion` follows the same rules; its major must match the contract's.

## When filling the reserved contact tables
Adding rows to `GenomicClusterConcordanceSummary` and `GenomicContactLinkConcordance` is a **minor** change: bump the minor version (1.5.0 after the 1.1.0 to 1.4.0 additions) and add the contact extract reader. No existing column changes.

## Cookbook 1.0.0 and catalog 1.2.0 (2026-11-14): no schema change
The payload schema stays at **1.0.0**. What was added around it:
- `docs/davt/` (README, ingestion, SORMAS joins, analytics cookbook, governance and disclosure), `sql/ansi/` (executed in tests) and `sql/tsql/` (translated, not executed): 61 analytic recipes, 8 conformed views, generated DDL, load procedures, permissions and monitoring queries.
- Catalog **1.2.0**: every analytic has `cookbook_ref` (recipe ids) and `cookbook_doc`; 82 `available` or `needs_sormas` entries point at a recipe (or at an appendix entry for the five that live in a GenoSuv page or file); the rest point at the blocked appendix. `GenomicCatalog` in the payload is unchanged (adding a `CookbookRef` column would be a minor schema bump, deferred).
- New commands: `genosuv davt-ddl`, `genosuv davt-selfcheck`, `genosuv davt-cookbook`.
- Reference implementation and test vectors: `genosuv/davt/reference.py`, `reference_sormas.py`, `genosuv/davt/selfcheck.py`, `docs/davt/testdata/` (expected results and a manifest; the bundle itself is regenerated).

Found while building the recipes (documented, not changed; a change would be a new version):
- `GenomicSuppressionReport.Rule` is a T-SQL reserved word (bracket it; rename in a future major version).
- `Sex` and `AgeBand` code sets are not defined by the contract.
- `Period` is a collection month; SORMAS counts are best placed by onset month.
- The contract's `Supersedes` is per run and kind; the load procedure supersedes by run and `GeneratedAt`, which also handles a payload that arrives late.
