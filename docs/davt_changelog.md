# DAVT schema changelog

Versions follow semver. The endpoint path carries the major version (`/v1/payloads`).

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
Adding rows to `GenomicClusterConcordanceSummary` and `GenomicContactLinkConcordance` is a **minor** change: bump to 1.1.0 and add the contact extract reader. No existing column changes.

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
