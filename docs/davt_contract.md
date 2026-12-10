# DAVT data contract (schema 1.4.0)

How GenoSuv shares its output with DAVT (public data visualisation, which already holds SORMAS data in SQL Server database `SecureNigeria`).

## The decision: a JSON envelope to a versioned endpoint

**Canonical format: one JSON envelope per payload, POSTed to `/v1/payloads`.** Each table inside it is an array of flat row objects, so SQL Server can load a table with `OPENJSON`. A CSV file per table is written next to it for audit and manual bulk load, but CSV is **not** the API contract.

Why JSON, not CSV-to-endpoint:

1. **Consistency.** A payload has about 15 linked tables. CSV means one call per table, so a failure part-way leaves DAVT half updated. One envelope is one request, applied or not.
2. **Typed nulls.** In JSON `null` (no value), `0` and a withheld small cell are different. An empty CSV cell cannot tell them apart. (The CSV copies use the explicit token `\N` for NULL, documented in `MANIFEST.json`.)
3. **Versions travel with the data.** Schema version, payload id, what it replaces and the settings hash are inside the body, not in a file name.
4. **One payload = one immutable batch.** It is archived under its id and can be replayed byte for byte.

## Envelope

| Field | Meaning |
|---|---|
| `SchemaVersion` | semver of this contract (`1.4.0`). Additive change = minor; breaking change = major. The endpoint path carries only the major (`/v1/`). |
| `PayloadKind` | `PublicAggregate` or `RestrictedCaseLevel` |
| `PayloadId` | uuid4; also sent as the `Idempotency-Key` header |
| `BatchId` | run id plus a generation counter (`run#3`) |
| `Supersedes` | `PayloadId` this one replaces (same run and kind), or null |
| `GeneratedAt`, `DataCutoff` | UTC build time; latest collection month in the data (`YYYY-MM`) |
| `GenosuvVersion`, `PathogenProfile`, `RunId` | provenance |
| `ParamsHash` | sha256 of `params_used.json` without secrets (anything named salt, token, secret, password, key) |
| `KAnonymity`, `GeoLevel` | smallest group shown; `state` or `lga` |
| `Tables` | `{ "<Table>": { "TableVersion": "1.0.0", "Rows": [ ... ] } }` |

Every row also carries `PayloadId` and `RunId`, so rows stay self-describing once loaded. Column names are PascalCase and table names start with `Genomic`, following the SecureNigeria convention. JSON Schemas (draft 2020-12) are in `genosuv/data/davt/schema/v1/` (`envelope.json` and one per table); they are generated from `genosuv/davt/contract.py` and a test keeps them in step.

## Versions and compatibility

- Additive changes (new table, new nullable column, new enum value for `Status`) are minor versions. Receivers must ignore tables and columns they do not know: the schemas are tolerant readers (`additionalProperties` is true), and a v1.x sender never removes or retypes a column. A payload is checked against the required columns of the schema version it declares.
- Renaming, removing or retyping a column, changing a key or a meaning is a major version, a new path (`/v2/`) and a new schema folder. Both can run side by side.
- `docs/davt_changelog.md` records every schema version. `<results>/davt/CHANGELOG.tsv` records every payload built.
- Every payload is archived **immutably** in `<results>/davt/payloads/<PayloadId>/`: `envelope.json`, one CSV per table, `MANIFEST.json` (sha256 and size of every file), plus `NOTES.tsv` (tables not built and why). Files are read-only and an existing `PayloadId` is never overwritten. `latest_PublicAggregate.json` and `latest_RestrictedCaseLevel.json` point at the newest.

### Recommended DAVT-side columns
Add to each loaded table: `PayloadId` (already in the rows), `IngestedAt`, `IsCurrent` (set false on the rows of the payload named in `Supersedes`) and `IsDeleted`, mirroring the SORMAS tables' `IngestedAt`/`IsDeleted`.

### Idempotency
Sending the same `PayloadId` again must change nothing: answer `200` with `Status: duplicate`. `genosuv davt-mock-server` is a reference receiver that does exactly this.

## Tiers

- **Public** (default): aggregates only. State level unless the run used LGA detail. Small cells follow the repository's k-anonymity rules: categories below k are pooled and the pool is topped up so a hidden cell cannot be recovered by subtraction (`dashboard.common.pool_small`); a cell that must be withheld has `Suppressed = true` and null counts, never a small number. Variants carried by fewer than k genomes are not listed. `GenomicSuppressionReport` gives the counts of pooled and withheld cells. A label is a lineage only when `LabelIsLineage = true`; otherwise it is a nearest-reference group.
- **Restricted**: `GenomicCaseResults` (and the reserved `GenomicContactLinkConcordance`), case level, keyed by the EPID number (`EpidNumber`; or `CaseId` from the older `sormas_key` column) taken from the `epid_number` column of the laboratory's sample table; without that column rows are keyed by the anonymous sample label and `Joinable = false`. It is built only with `--tier restricted --confirm-restricted`, goes only to an authenticated endpoint on DAVT's secure side (separate environment variables, see below) and is never combined with public tables in one payload (the validator rejects that).

## Data minimisation (what GenoSuv reads from SORMAS)
GenoSuv never ingests SORMAS direct identifiers. The SORMAS side exports a minimal, whitelisted extract (`docs/davt_sormas_extract.sql`); a reader of that extract must keep only the whitelisted columns and drop `FirstName`, `LastName`, `Nickname`, `PhoneNumber`, `CareGiverPhoneNumber`, `Address`, `Street`, `HouseNumber`, `GpsLat`, `GpsLong`, `BirthDay`, `BirthMonth`, `PersonId` and `PersonUuid`. Dates in public tables are month level (week level for epi-model windows), never a case's exact date.

## Sending
The pipeline only **builds** (`genosuv davt-export`, or the `DAVT_EXPORT` workflow step). Posting is a separate command, `genosuv davt-push`, dry run by default (`--send` required):

- Endpoint and token come from environment variables, or from a file named by `<NAME>_FILE` (mode 0600). Public: `GENOSUV_DAVT_URL`, `GENOSUV_DAVT_TOKEN`. Restricted: `GENOSUV_DAVT_RESTRICTED_URL`, `GENOSUV_DAVT_RESTRICTED_TOKEN` (token required). They are never accepted on the command line and never written into a payload, a log or a state file.
- https is required (plain http only for localhost, for tests); TLS is verified; redirects are not followed.
- 5xx, timeouts and network errors are retried with backoff. 4xx are not, except 408, 425 and 429 ("try later"). `push_log.tsv` records every attempt without credentials.
- The reply must confirm the `PayloadId`, a `Status` of `accepted` or `duplicate`, and the same row counts; anything else is reported as **not delivered**.

Request: `POST {base}/v1/payloads`, `Content-Type: application/json`, optional `Content-Encoding: gzip`, `Idempotency-Key: <PayloadId>`, `Authorization: Bearer <token>`. Reply: `201 {"PayloadId", "Status": "accepted", "RowCounts"}`, `200 ... "duplicate"`, `400`, `401`, `403` (restricted payload without authentication), `413`, `422 {"Errors": [...]}`.

## Where the SORMAS joins happen
DAVT already holds SORMAS (database SecureNigeria), so **the joins are done on DAVT's side, in SQL**; SORMAS data never needs to leave DAVT. That is the data-minimisation-preferred path. GenoSuv therefore ships everything DAVT needs to join and to compute robustly: dimension tables with the exact strings and the matching rules, fact tables at stated grains, and (restricted tier only) a case-level key. A GenoSuv-side join from a CSV extract (`docs/davt_sormas_extract.sql`) is optional convenience, never required.

The columns each table is designed to join with are listed per table in the data dictionary ("SORMAS join guide"): for example `Period` and `IsoWeek` with `DateOfOnset`, `DateSampleCollected` or `DateOfReport` (through `GenomicDimDate`), `Place` with `ResponsibleRegion` / `ResponsibleDistrict` (through `GenomicDimPlace.SormasName`), `Outcome` with `CaseOutcome`, `AgeBand` with `AgeGroup`, and `CaseKey` with `EpidNumber` / `CaseId` / `FieldSampleNumber`.

## Tables (schema 1.4.0)
The authoritative description of every table and column is the **data dictionary**, generated from the table specs: `docs/davt_data_dictionary.md` (for people; includes a relationship diagram, units, allowed values, NULL semantics, the minimum-n rule and the SORMAS join columns of every table) and `genosuv/data/davt/data_dictionary.json` (for programs; a copy, `DATA_DICTIONARY.json`, is inside every archived payload). Nothing in them is copied by hand.

**Dimension tables** (no counts): `GenomicDimPlace` (exact place strings, state to SORMAS name mapping rule, geopolitical zone, unmatched places listed with `MatchStatus = unmatched`, never coordinates), `GenomicDimDate` (one row per day with ISO week, Sunday-start epidemiological week, month, quarter, year, season flag), `GenomicDimLineage` (label, whether it is a curated lineage, definition), `GenomicDimSegment`, `GenomicDimLab`, `GenomicDimAssay` (oligo identifiers only, never sequences).

**Fact tables** (each only when its inputs exist; grain and minimum-n rule in the dictionary): `GenomicRunSummary`, `GenomicSegmentSummary`, `GenomicSampleFunnel`, `GenomicSequencingByPeriodPlace`, `GenomicLineageByPeriod`, `GenomicLineageByWeekPlace`, `GenomicCompletenessByPeriod`, `GenomicQcFailureReasons`, `GenomicTurnaroundStages`, `GenomicCtBandByLineage`, `GenomicAgeSexBandByLineage`, `GenomicSequencedDemographics`, `GenomicOutcomeByLineage`, `GenomicVariantFrequencyByPeriod`, `GenomicClusterSummary`, `GenomicSnpDistanceDistribution`, `GenomicGrowthRates`, `GenomicDivergenceFromReference`, `GenomicDiversityByGroup`, `GenomicDepthBands`, `GenomicAssayMismatchSummary`, `GenomicNegativesAuditSummary`, `GenomicEvolutionScreenSummary`, `GenomicPhylogeographyTransitions`, `GenomicTmrcaSkygrid`, `GenomicRtEstimates`, `GenomicEarlyWarningSignals`, and the reserved `GenomicClusterConcordanceSummary`.

**Added in 1.1.0** (public, additive): `GenomicVariantByLineage`, `GenomicResistanceMarkerSummary`.

**Added in 1.2.0** (public, additive): `GenomicLineageNational`, `GenomicVariantByLineagePeriod`, `GenomicLineageDistance`.

**Added in 1.4.0** (public, additive): `GenomicLinkCoverage`, `GenomicClusterRuleSummary`; restricted: `GenomicContactLinkConcordance` is now filled with plausibly close pairs.

**Report and provenance tables**: `GenomicMetadataCompleteness`, `GenomicPipelineVersions`, `GenomicCatalog`, `GenomicSuppressionReport` (counts of cells only), `GenomicDataQualityChecks` (every reconciliation check the exporter ran: counts add up per month with the remainder 0 or at least k, no negative count, no count between 1 and k-1, dates plausible, every place and label is in its dimension, no restricted table in a public payload; a failing check is reported, never hidden, and does not stop the export).

**Restricted tier**: `GenomicCaseResults`, and the reserved `GenomicContactLinkConcordance`.

Every fact table states: the grain, a description and unit for every column, what NULL means (`NULL = not applicable or not available`; `Suppressed = true` = withheld by disclosure control; the two are distinct) and the minimum-n rule. Weekly **and** monthly lineage tables exist because weekly counts are small and mostly pooled.

**Week definitions.** Week-level fact tables use **ISO-8601 weeks** (Monday start, `YYYY-Www`). `GenomicDimDate` also carries the **Sunday-start (MMWR / WHO style)** week (`YYYY-SWww`, week 1 = first week with at least four days in the year) so that SORMAS or NCDC reports using that definition can be regrouped; check which definition a given report uses before comparing.

**Reserved tables.** SORMAS is being extended with contact tracing. `GenomicClusterConcordanceSummary` (public) and `GenomicContactLinkConcordance` (restricted) are defined from 1.0.0 and carry no rows until a contact extract is supplied, so filling them later is additive. The contact field names used in the catalog and in `davt_sormas_extract.sql` are placeholders until DAVT confirms the real SORMAS contact schema.

## Analytics catalog
`genosuv/data/davt/catalog.json` (rendered in `docs/analytics_catalog.md`, also shipped as table `GenomicCatalog`) lists 132 analytics. For each: the question it answers, its definition and grain, the DAVT tables and columns it needs, the SORMAS fields it needs, the minimum n, the statistical method, assumptions, known biases, disclosure rules, a recommended visual, the owner role, QA checks and pitfalls, and a status: `available`, `needs_sormas`, `needs_input`, `future_support` or `not_possible`. Nothing is marked available unless a GenoSuv output supports it today.
