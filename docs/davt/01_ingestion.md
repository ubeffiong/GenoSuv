# Loading GenoSuv payloads into DAVT

For the data engineer and DBA. The SQL files are generated from the data dictionary by `genosuv davt-ddl`; do not edit them by hand, regenerate them when the contract's minor version changes.

**Status of the SQL in this document:** the ANSI/SQLite DDL is executed in tests, together with a Python mirror of the load procedure, so the *logic* (idempotency, superseding, quarantine) is proven. The **T-SQL
is generated and reviewed, not executed**: no SQL Server was available. Run it in a test database first, then run the self-check bundle through it (`docs/davt/testdata`).

## 1. What you create

| Object | File | Purpose |
|---|---|---|
| Schemas `genomics`, `genomics_restricted`; roles | `sql/tsql/ingest/00_permissions.sql` | Public aggregates and the ingest log in one schema, case-level results in another, separate roles. |
| `IngestLog`, `IngestTableCounts`, `IngestQuarantine` | `01_ingest_tables.sql` | One row per payload received; row counts per table; rows refused on load. |
| One table per public payload table (39 tables) | `02_payload_tables.sql` | Columns exactly as in the data dictionary, plus `RowId`, `IngestedAt`, `IsCurrent`, `IsDeleted`. |
| Restricted tables | `03_restricted_tables.sql` | `GenomicCaseResults` and the reserved `GenomicContactLinkConcordance`, in `genomics_restricted`. |
| `genomics.usp_LoadPayload` | `04_load_procedure.sql` | Loads one public payload. |
| `genomics_restricted.usp_LoadRestrictedPayload` | `05_load_restricted_procedure.sql` | Loads one restricted payload; never reachable from the public endpoint. |
| Monitoring queries M1 to M5 | `06_monitoring.sql` | Late payload, version drift, row-count anomalies, failed checks, quarantined rows. |

Order: permissions (schemas and roles), ingest tables, payload tables, restricted tables, procedures. Types are faithful: strings are `NVARCHAR` (key columns `NVARCHAR(128)`, `PayloadId` `CHAR(36)`),
counts `INT`, estimates `FLOAT`, booleans `BIT`, dates `DATE`, months `CHAR(7)`. Every column name is bracketed (`[Rule]` is a T-SQL reserved word).

## 2. History, not overwrite

Every table keeps the rows of **every** payload. `IsCurrent = 1` marks the rows of the newest payload of each run (newest by `GeneratedAt`). A unique index on `(PayloadId` + the table's key`)` makes a re-load
of the same payload impossible to duplicate. Dimension tables are loaded the same way ("type 1 with `PayloadId` history"): the current rows define the meaning, the older rows stay for audit.
`IsDeleted` is for you: set it to 1 to take a bad payload's rows out of every query without deleting them.

All recipes read `IsCurrent = 1 AND IsDeleted = 0`. A query that forgets it silently double counts every superseded payload.

## 3. The load procedure

`EXEC genomics.usp_LoadPayload @Json = @body, @IdempotencyKey = @key`, where `@body` is the request body exactly as received and `@key` is the `Idempotency-Key` header.

| Step | What it does |
|---|---|
| Validate | The body is JSON; `PayloadId`, `RunId`, `PayloadKind`, `SchemaVersion` exist; the kind matches the procedure; the **major** version is 1; the idempotency key equals the `PayloadId`; `KAnonymity` is at least 2. Each failure `THROW`s a numbered error (50001 to 50006). |
| Idempotent | If the `PayloadId` is already `loaded`, return `duplicate` and change nothing. |
| One transaction | `SET XACT_ABORT ON`; a payload is loaded completely or not at all. |
| Typed load | For each table in the envelope: `OPENJSON(@Json, '$.Tables.<T>.Rows')` with a typed `WITH` clause (types generated from the dictionary). Tables this procedure does not know are ignored (a later minor version may add some). |
| Quarantine | Rows that break a basic safety rule are **not loaded**: a negative count, a `Suppressed` row that carries a number, or a count between 1 and k-1 shown without being pooled or suppressed. They are written to `IngestQuarantine` with the reason, and counted. This is a defence in depth behind GenoSuv's own disclosure control. |
| Supersede | If this payload is the newest of its run, rows of older payloads of the same run are set to `IsCurrent = 0`. A payload that arrives late and is older than the one already loaded is stored with `IsCurrent = 0`. |
| Reply | `accepted` (with the number quarantined) or `duplicate`. |

### Mapping to the HTTP contract (`docs/davt_contract.md`)

| Procedure outcome | HTTP |
|---|---|
| Returns `accepted` | 201 `{"PayloadId", "Status": "accepted", "RowCounts"}` (take the counts from `IngestTableCounts`) |
| Returns `duplicate` | 200 with `"Status": "duplicate"` |
| `THROW` 50001, 50002, 50005, 50006 | 400 |
| `THROW` 50003 | 403 for a restricted payload sent to the public endpoint, otherwise 400 |
| `THROW` 50004 | 422 with the message (unsupported major version) |
| Schema validation failure before calling the procedure | 422 with `{"Errors": [...]}` (validate against the JSON Schemas in `genosuv/data/davt/schema/v1/`) |

The endpoint itself (authentication, TLS, size limits, gzip) is yours to build; `genosuv davt-mock-server` is a reference receiver that validates against the same schemas, stores payloads and answers duplicates.
The restricted endpoint must authenticate separately and use a different account from the public one.

## 4. Monitoring (06_monitoring.sql)

| Query | Reads | Act when |
|---|---|---|
| M1 late payload | newest payload per run | no payload for a run for more than your cadence (35 days by default). Close finished runs so they stop alerting. |
| M2 version drift | schema versions seen | a stale sender still uses an older minor version, or a sender jumped a major version |
| M3 row-count anomaly | row counts against the previous payload of the run | any table moved by more than half: read the data cut-off first |
| M4 failed checks | `GenomicDataQualityChecks` | any row that is not `pass` on the newest payload |
| M5 quarantine | `IngestQuarantine` | any row: a sender or a mapping problem needs a person |

The ANSI versions of these queries run in tests; the T-SQL ones are translated.

## 5. Rollback and retention

- **Bad payload, not yet published.** Set `IsDeleted = 1` on its rows in every table, and `IsCurrent = 1` on the rows of the previous payload of the run (find it with `Supersedes` in `IngestLog`). Both are `UPDATE`s on
  `PayloadId`; do them in one transaction. Never `DELETE`.
- **Published numbers must stay reproducible.** Keep every payload's rows and its envelope (`docs/davt_contract.md` explains the archive GenoSuv keeps) for at least as long as a chart that used it is online. A
  published chart cites its PayloadId.
- **Quarantine** rows are kept until a person has looked at them, then archived.
- **Restricted tables** follow the retention rule of the consent that covered them; ask the data steward. When in doubt, keep less.

## 6. Evolving with minor versions

A minor version only adds. To adopt it: regenerate the DDL (`genosuv davt-ddl --dialect tsql --out sql/tsql/ingest`), diff it against what you run, `ALTER TABLE ... ADD` the new nullable columns, `CREATE` the new tables,
and re-create the load procedure (`CREATE OR ALTER`). Until you do, the current procedure keeps working: it ignores tables and columns it does not know, and the schemas are tolerant readers. A **major** version
changes the endpoint path (`/v2/`), the schema folder and the procedure name; run both in parallel while you migrate. After any change, load the self-check bundle and compare with `expected/`.
