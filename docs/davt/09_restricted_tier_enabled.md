# Restricted tier enabled (GenoSuv to DAVT)

Decision: the restriction on sending the restricted, case-level tier to DAVT is lifted. DAVT will limit access to named users. This note says what GenoSuv has built and tested, what is **not** changed (the schema), and what DAVT must do and confirm. It follows `07_schema_1_2_update.md` and `08_sending_to_davt.md`.

## 1. Schema: no change
The restricted table `GenomicCaseResults` has been in the contract since 1.0.0. Schema 1.3.0 adds one nullable column to it, `LabNumber` (see `10_epid_lab_number_linking.md`). `GenomicContactLinkConcordance` (restricted) stays reserved and empty until DAVT supplies a contact extract with final field names. A restricted payload has `PayloadKind = RestrictedCaseLevel` and contains only restricted tables, never public ones.

`GenomicCaseResults`: one row per sequenced sample. Key `RunId, CaseKey`. `CaseKey` is the SORMAS `EpidNumber` or `CaseId` when the laboratory's sample sheet carries an EPID number (`epid_number`) (`Joinable = true`, `CaseKeyKind` says which), otherwise an anonymous sample label (`SampleRef`, `Joinable = false`). Columns: `GenomeStatus`, `CompletenessS`, `CompletenessL`, `CompletenessPrimary`, `Lineage`, `RefGroup`, `NextcladeClade`, `ClusterLabel`, `GpcVariants`, `CollectionMonth` (month, never a full date). No names, no exact dates, no places finer than the sample sheet already coded, no sequences.

## 2. What GenoSuv built and tested
- Export: `genosuv davt-export RESULTS --out davt_out --tier restricted --confirm-restricted`. It refuses without the confirmation flag.
- Push: `genosuv davt-push davt_out --restricted --confirm-restricted` (dry run) then `--send`. It uses **its own settings, never the public ones**: `GENOSUV_DAVT_RESTRICTED_URL` (site root) and `GENOSUV_DAVT_RESTRICTED_TOKEN` or `_FILE`. **The token is required** for the restricted tier, even though it is optional for the public tier. The two tiers are never mixed in one payload, and a restricted payload is never sent to the public address.
- Check: `genosuv davt-health --restricted` sends the restricted token and requires `acceptsKinds` to list `RestrictedCaseLevel`. A wrong or missing token, or an endpoint that does not list the tier, stops the send.
- Tests: restricted export refused without confirmation, push refused without the restricted address or token, delivered to an authenticated receiver, refused by an unauthenticated one, restricted health. On SQL Server (LocalDB 17.0.4025) a 120-row restricted payload loaded through `genomics_restricted.usp_LoadRestrictedPayload`, and a resend returned `duplicate`; zero rows quarantined.

## 3. What DAVT must do (access is DAVT's side)
1. Limit the restricted tables to the named users: `genomics_restricted` is readable only by role `genomics_restricted_reader` (`sql/tsql/ingest/00_permissions.sql`); keep the analyst and public-reader roles denied, and the public site must have no view over these tables. Review the role membership every quarter and when someone changes job.
2. Give the restricted endpoint its own credential and a different service account from the public one; a restricted payload on the public path stays a 403.
3. Do the join to SORMAS inside the secure side and aggregate immediately; keep no intermediate case-level extract (rule 10 of `04_governance_disclosure.md`).
4. Log every read of `genomics_restricted`; set the retention period from the approval that covers the data, and delete when it ends.

## 4. What DAVT should confirm to GenoSuv before the first restricted send
- The restricted endpoint address and whether it is the same `/v1/payloads` route (GenoSuv assumes yes, on the same site, authenticated by the restricted token).
- That `/v1/health` lists `RestrictedCaseLevel` for a caller with the restricted token.
- Who holds the token, and the date the access list was approved.
- The approval (consent scope) that covers sending case-level results, so we record it next to the PayloadId.

## 5. What this does not do
It does not make GenoSuv join to SORMAS: it keys rows by the join key the sample sheet carries. Without an EPID number the rows are anonymous sample labels and cannot be joined. The contact-concordance tables stay empty until contact data and field names exist.
