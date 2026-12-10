# GenoSuv to DAVT: update note, schema 1.4.0 (reply to DAVT's restricted-tier note)

Written for the DAVT team. It follows DAVT's reply on the restricted tier, EPID number and lab number, and closes what that reply asked for. Schema **1.4.0** is additive.

## 1. What changed in GenoSuv because of your reply
| Your point | What GenoSuv now does |
|---|---|
| A restricted payload may contain only `GenomicCaseResults` and `GenomicContactLinkConcordance` | We built no other restricted table. A draft `GenomicCasePairs` table was **removed** before release; close pairs go in `GenomicContactLinkConcordance` |
| Send plausibly close pairs (about 10 SNPs, 180 days), `PairKeyKind` EpidNumber or CaseId, `SampleRef` pairs are ignored | `GenomicContactLinkConcordance` is filled with exactly that: pairs of cases that each carry an EPID number, at most 10 SNPs and 180 days apart (run settings `pair_max_snps`, `pair_max_days`), closest first, at most 20000 pairs per segment. A pair with a `SampleRef` side is not sent. `ContactLinked` and `ContactCategory` are null |
| Your defaults are 3 SNPs and 42 days | Inside what we send, so you can tighten without asking. For a Lassa-specific threshold, `GenomicClusterRuleSummary` (public) gives clock-based counts for the substitution rate the laboratory sets; we do not claim a validated Lassa threshold |
| Restricted token always required; `/v1/health` lists the restricted kind only for it; own IP list | `davt-health --restricted` and `davt-push --restricted` use `GENOSUV_DAVT_RESTRICTED_URL` and `GENOSUV_DAVT_RESTRICTED_TOKEN`; the token is mandatory on our side too |
| Approval reference after the first payload; retention 365 days | After a restricted payload is accepted, `davt-push` prints a reminder to send the approval reference to the DAVT administrator, with the PayloadId and the retention rule |
| `LabNumber` matched to `FieldSampleNumber` after EPID | Our SQL recipes use the same order (EPID first, then lab number, ambiguous lab numbers not used) |
| Genome-level trees or pairwise distances beyond the pair table | Not built, because the restricted tier has no room for another table. The pair table plus the public `GenomicLineageDistance` (lineage-to-lineage distances, a collapsed tree) cover it. Tell us if you want a different shape |
| Contact tracing not available | `ContactLinked` stays null; nothing else depends on it |

## 2. New and changed tables (1.4.0)
- **`GenomicLinkCoverage`** (public): month x place. `NSequenced`, `NWithEpid`, `NWithLabNumber`, `Suppressed`, `Pooled`, `Caveat`. Places below k are pooled into Other places; `NWithEpid` or `NWithLabNumber` is null when its with or without count is 1 to k-1. It is the share the laboratory supplied, not the share you matched.
- **`GenomicClusterRuleSummary`** (public): segment. `NSamples`, `NPairsTested`, `NRuledOut`, `NSupported`, `NUninformative`, `NCloserThanClock`, `RatePerSitePerYear`, `SlackDays`, `MedianPairSnps`. Built only when the run sets `link_rate`; a pair count of 1 to k-1 is null. The rate is a setting, not a finding.
- **`GenomicContactLinkConcordance`** (restricted): now carries rows (section 1). Columns unchanged.
- **`GenomicCaseResults`** (restricted, `TableVersion` 1.2.0): new nullable columns `IsPrimaryLibrary`, `NLibraries`, `CtGpc`, `CtL`, `SequencingMonth`. One row per case: a repeat library is no longer a row of its own; the same EPID number on two different cases never merges them (the second is sent as a `SampleRef`).

## 3. What DAVT must do to load 1.4.0
Your restricted table does not have the five new columns yet, and the two public tables are new. Run the regenerated DDL, or for an existing database:
`ALTER TABLE genomics_restricted.GenomicCaseResults ADD IsPrimaryLibrary BIT NULL, NLibraries INT NULL, CtGpc FLOAT NULL, CtL FLOAT NULL, SequencingMonth CHAR(7) NULL;` then re-apply `04_load_procedure.sql` and `05_load_restricted_procedure.sql` (both `CREATE OR ALTER`) and `02_payload_tables.sql` for the two new public tables. Check the column types against the regenerated `03_restricted_tables.sql`. **Until this is done, send 1.3.0-shaped payloads only if you tell us; a 1.4.0 payload with the new columns may be refused by a strict loader.** Please confirm whether your loader ignores unknown columns.

## 4. SQL for the secure side (`sql/tsql/restricted/`)
`00_linked_cases.sql` creates `genomics_restricted.vw_LinkedCases` (EPID first, then lab number against `FieldSampleNumber`, ambiguous lab numbers not used). `01_link_match_rate.sql`, `02_reconciliation_exceptions.sql` (the list to return to the laboratory), `03_outcome_by_lineage_adjusted.sql` (Mantel-Haenszel by age group x sex, Publishable flag) and `04_sequenced_vs_all_cases.sql` (who gets sequenced). They were executed on SQL Server 2025 (LocalDB) against a mock `SORMASIndividualCases` built from your extract's column names, with planted problems and a planted association, and compared with an independent Python calculation (`tests/test_restricted_recipes_tsql.py`). Not run on your data: edit the outcome and classification value lists to your SORMAS values.

## 5. Run settings the laboratory or GenoSuv operator may set
`link_rate` (substitutions per site per year, no default), `link_slack_days` (default 30), `pair_max_snps` (default 10), `pair_max_days` (default 180).

## 6. Still open on your side
Confirm `FieldSampleNumber`; give the EPID format if fixed; name the laboratory contact for unmatched numbers; confirm the loader behaviour in section 3; the contact extract (phase 3 of `11_beyond_surveillance_plan.md`).
