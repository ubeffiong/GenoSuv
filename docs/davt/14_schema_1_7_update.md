# GenoSuv to DAVT: update note, schema 1.7.0 (who sent the payload, and how it was made)

Written for the DAVT developers. You asked for the GenoSuv user's details with every package. Schema **1.7.0** adds them. It is additive: a loader on 1.6.x that ignores unknown envelope fields keeps working, but you will not see the details until you apply the DDL change in section 4.

## 1. What is in the envelope
Two optional top-level blocks, next to `GenosuvVersion` and `RunId`. They are in public and restricted payloads, and never inside a table.

```json
"Submitter": {"Name": "Ada Obi", "Email": "ada.obi@lab.example.org", "Organisation": "Example Reference Laboratory",
              "Role": "Scientist", "ConsentToShare": true, "RecordedAt": "2026-12-10T09:30:00Z"},
"RunInfo":   {"Interface": "web interface", "OperatingSystem": "Windows", "PythonVersion": "3.14.0",
              "Settings": {"pathogen": "lassa", "k_anonymity": 5, "geo_level": "state", "min_depth": 10}}
```
| Field | Rule |
|---|---|
| `Submitter.Name`, `Email`, `Organisation` | required when the block is present; Name 2 to 200 characters, Email a valid address up to 254, Organisation up to 200; no control characters |
| `Submitter.Role` | **optional**: absent or null is valid, and GenoSuv never requires it. Up to 100 characters |
| `Submitter.ConsentToShare` | always `true` when the block is present. Sharing is **on by default**; a sender who switches it off gets no block at all (never a block with `false`) |
| `Submitter.RecordedAt` | UTC time the payload was built |
| `RunInfo.Interface` | `command line`, `web interface` or `pipeline` |
| `RunInfo.Settings` | only `pathogen`, `k_anonymity`, `geo_level`, `min_depth`, `read_platform`, `run_treetime`, `run_phylogeo`, `run_beast`, `mafft_mode`, `iqtree_model`, and only when present. Never a path, token, salt, name or address |

These are the sender's own contact details, to ask about a payload. They are never a patient's, and never go into `ParamsHash` (so the hash does not change with the person).

## 2. How GenoSuv collects them
- **Command line.** `genosuv davt-submitter set --name ... --email ... --organisation ... [--role ...]` saves them on the sender's computer (`show`, `clear` also exist). Name, email and organisation are required; the role is not. Sharing is on; `--no-consent` saves the details but keeps them out of payloads. `davt-export` takes them from the flags `--submitter-name`, `--submitter-email`, `--organisation`, `--submitter-role` (and `--no-submitter-consent`), then from `GENOSUV_SUBMITTER_NAME`, `_EMAIL`, `_ORGANISATION`, `_ROLE` (`_CONSENT=no` switches sharing off), then from the saved profile.
- **Web interface.** A page "Send to DAVT" holds the same form. The box "Send these details to DAVT with every payload" is ticked by default and the role is marked optional. It writes the same saved profile, and has buttons to build, check and send.
- **Pipeline.** The settings `submitter_name`, `submitter_email`, `submitter_organisation`, `submitter_role` and `submitter_consent` (default true) are read when the pipeline builds the payload (`Interface = pipeline`).
- **Sending.** `davt-push --send` refuses a payload without `Submitter`, and says how to add it. A dry run is allowed. Details are not editable in a built payload: the archive is immutable, so build the payload again.
- An export without details, or with sharing switched off, is not stopped: it succeeds, the payload carries no `Submitter`, and an alert says so.

## 3. What your receiver should do
1. Accept payloads with and without the blocks (older senders omit them).
2. When `Submitter` is present, check it as the generated `envelope.json` schema does: required fields, a valid email, `ConsentToShare = true`. The reference receiver answers `422` for a malformed block.
3. Treat the email and name as personal data: keep them only in `IngestLog`, do not copy them to analytic tables or views, do not show them on a public page, and apply your retention rule.
4. Do not echo them in a list endpoint. The reference receiver lists only `HasSubmitter` and `SubmitterOrganisation`.

## 4. What DAVT must do to load 1.7.0
For a new database, apply the regenerated `01_ingest_tables.sql`, `04_load_procedure.sql`, `05_load_restricted_procedure.sql` and `00_permissions.sql`. For an existing one:
```sql
ALTER TABLE genomics.IngestLog ADD SubmitterName NVARCHAR(200) NULL, SubmitterEmail NVARCHAR(254) NULL, SubmitterOrganisation NVARCHAR(200) NULL,
    SubmitterRole NVARCHAR(100) NULL, SubmitterConsentAt DATETIME2(0) NULL, RunInfoJson NVARCHAR(MAX) NULL;
DENY SELECT (SubmitterName, SubmitterEmail) ON genomics.IngestLog TO genomics_analyst;
```
then re-apply both load procedures (`CREATE OR ALTER`). The load procedures read `$.Submitter.*` with `JSON_VALUE` and `$.RunInfo` with `JSON_QUERY`.

## 5. Tested, and not
The generated T-SQL (tables, both load procedures, permissions) was run on SQL Server LocalDB: a payload with a submitter loaded and the six columns held the values. Not run: your production SQL Server and your endpoint code. The web page was tested through its endpoints and a script syntax check, not in a browser by a person.

## 6. Open items
- Retention of `Submitter*` columns is yours to set; GenoSuv sends no deletion request.
- If you want a phone number, we recommend not: it is not needed to ask about a payload.
- Still open from the 1.5.0 note: the `TreeTipId` approval, the state columns and the other asks in your reply, which we have not yet been able to read.
