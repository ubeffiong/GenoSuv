# DAVT cookbook: from a GenoSuv payload to a public chart

This folder is for the people who build analytics on DAVT (SQL Server, database `SecureNigeria`, which already holds SORMAS) from the data GenoSuv shares. It is written by a small team of
experts so each reader finds what they need: a **genomic epidemiologist** (what a lineage or cluster can and cannot say), a **biostatistician** (intervals, minimum n, why medians are not averaged),
a **laboratory QA specialist** (quality gates and turnaround), a **surveillance epidemiologist** (denominators, case definitions, reporting delay), a **data engineer** (loading, keys, views, refresh)
and a **privacy and ethics officer** (small cells, tiers, wording).

## What was executed, and what was not

Be sure which claim you are relying on.

| Part | Status |
|---|---|
| The ANSI/SQLite version of every analytic recipe and conformed view (`sql/ansi/`) | **Executed** in the tests against a synthetic bundle. Each result equals an independent pure-Python reference exactly. |
| The generated ANSI DDL (`sql/ansi/ddl/`) and a Python mirror of the load procedure | **Executed** in the tests (SQLite). |
| The T-SQL version of every recipe and view (`sql/tsql/analytics`, `sql/tsql/views`) | **Translated, not executed.** No SQL Server was available. Generated from the same source as the ANSI file; checked only textually. |
| The T-SQL DDL, load procedure, permissions and monitoring queries (`sql/tsql/ingest/`) | **Generated and reviewed, not executed.** |
| Rt, nowcast, Poisson limits (`genosuv/davt/reference_sormas.py`) | **Executed** and tested against planted truth; not part of SQL. |

Before you trust a number, run the self-check on your database: load `docs/davt/testdata` (regenerate it with `genosuv davt-selfcheck --out DIR`), run each T-SQL recipe and compare with `expected/`.

## The flow

```
GenoSuv run
   |  genosuv davt-export          (builds a versioned payload, never sends)
   v
payload (JSON envelope + CSV copies)  --genosuv davt-push (explicit, separate)-->  DAVT endpoint
   |                                                                          |
   |                                                       genomics.usp_LoadPayload   (01_ingestion.md)
   |                                                                          v
   |                                              genomics.* tables (history kept, IsCurrent marks the newest)
   |                                                                          |
   |                       conformed views: current SORMAS Lassa cases, labs, places, dates (02_sormas_joins.md)
   |                                                                          v
   |                                          analytic recipes, one per catalog entry (03_analytics_cookbook.md)
   |                                                                          v
   |                              disclosure control and wording (04_governance_disclosure.md)  -->  public visual
```

## Who reads what

| You are | Start with | Then |
|---|---|---|
| Data engineer or DBA | `01_ingestion.md` | `02_sormas_joins.md`, monitoring queries |
| Analyst building visuals | `03_analytics_cookbook.md` | the catalog (`docs/analytics_catalog.md`), `04_governance_disclosure.md` |
| Genomic or surveillance epidemiologist | the *Pitfalls* of each recipe you publish | `02_sormas_joins.md` (which date to use) |
| Biostatistician | the recipe notes on intervals and `reference_sormas.py` | `docs/davt_contract.md` |
| Privacy and ethics officer | `04_governance_disclosure.md` | the restricted-tier rules in `docs/davt_contract.md` |
| DAVT team (already building on 1.0.x) | `06_schema_1_1_handover.md`, `07_schema_1_2_update.md`, `08_sending_to_davt.md`, `09_restricted_tier_enabled.md`, `10_epid_lab_number_linking.md`, `11_beyond_surveillance_plan.md`, `12_schema_1_4_update.md` | `05_implementation_plan.md`, `docs/davt_changelog.md` |
| Laboratory QA | the laboratory and quality recipes | the data dictionary |

## Commands

| Command | What it does |
|---|---|
| `genosuv davt-ddl --dialect tsql --out sql/tsql/ingest` | Generate the DDL, load procedure, permissions and monitoring queries from the data dictionary (also `--dialect ansi`). |
| `genosuv davt-cookbook --sql-out sql --catalog --docs-dir docs/davt` | Render every recipe to both dialects, write `cookbook_ref` into the catalog, regenerate the joins and cookbook documents. |
| `genosuv davt-catalog --markdown docs/analytics_catalog.md` | Regenerate the catalog document. |
| `genosuv davt-selfcheck --out DIR --verify` | Write the synthetic test bundle and run every ANSI recipe against the reference. |
| `genosuv davt-mock-server` | A reference receiver for payloads (conformance target). |

A test (`tests/test_davt_reference.py`) fails if a committed SQL file, document or manifest is out of date with its source.

## Versions and compatibility

Four things are versioned and they move independently.

| Thing | Where | Rule |
|---|---|---|
| **Payload schema** | `SchemaVersion` in the envelope (1.0.0) | Additive change = minor (new table, new nullable column, new allowed value). Breaking = major, a new `/v2/` path, a new schema folder. A receiver must ignore tables and columns it does not know. |
| **Catalog** | `catalog_version` in `catalog.json` (1.2.0) | Which analytics exist and their status. Minor when entries or fields are added. |
| **Cookbook** | `cookbook_version` (1.0.0) | The recipes and SQL. A recipe whose output columns change gets a new minor version and a line in `docs/davt_changelog.md`. |
| **Each payload** | `PayloadId`, `BatchId`, `Supersedes`, `ParamsHash` | One immutable batch. Cite the PayloadId and the first 12 characters of ParamsHash in every published chart (recipe `provenance_footer`). |

DAVT keeps **every** payload's rows (history) and marks the newest of each run `IsCurrent`. Never delete a superseded payload to save space: it is how a published number is reproduced later.

## Glossary

| Term | Meaning |
|---|---|
| **Payload** | One JSON envelope from GenoSuv: metadata plus several tables, built from one run. |
| **Tier** | *Public* = aggregates safe for a public visualisation. *Restricted* = case level, for DAVT's secure side only. *Internal* = a GenoSuv page or file, never sent. |
| **Suppressed** | A cell withheld because it was too small. Its counts are NULL. It is **not zero**. |
| **Pooled** | A row standing for several small categories ('Other'). Not additive with the rows it absorbed. |
| **k** | The smallest count that may be shown (default 5). |
| **Nearest rank** | The percentile rule used everywhere in the cookbook, so both SQL dialects give identical numbers. |
| **Wilson interval** | A 95 % confidence interval for a proportion that behaves for small n and stays inside 0 to 1. |
| **EpiDate** | `COALESCE(DateOfOnset, DateOfReport)`: the date that places a SORMAS case in time. |
| **Lineage** | A curated designation (II, III, ...). A label that is only the nearest reference is *not* a lineage (`LabelIsLineage = false`). |
| **Coverage** | Genomes sequenced divided by reported cases. The denominator for every genomic result. |
| **Right truncation** | Recent cases are missing because they are not yet sampled or reported: recent weeks look lower than they are. |

## Notes found while writing the cookbook (no contract change)

These were found by building real queries on the contract and are documented, not changed (a change would be a new minor or major version).

- `GenomicSuppressionReport` has a column named `Rule`, which is a reserved word in T-SQL. The generated DDL and the recipes bracket it (`[Rule]`); a future major version should rename it.
- The contract does not say which codes `Sex` and `AgeBand` use: GenoSuv sends what the laboratory's sample table holds. The recipes compare the first letter of `Sex` in lower case and expect `AgeBand` to equal SORMAS `AgeGroup`; check yours (`02_sormas_joins.md`).
- `Period` in the genomic tables is the *collection* month. SORMAS counts are best placed by onset month. The coverage recipes say where the two differ.
- SQL Server forbids a subquery inside an aggregate: `SUM(CASE WHEN EXISTS (...))` fails with error 130. The recipes compute the flag in a CTE first. A test keeps it that way.
- Every payload carries the whole `GenomicCatalog` (132 rows of text, around 100 KB). It is harmless, but DAVT may keep only the newest catalog version.
