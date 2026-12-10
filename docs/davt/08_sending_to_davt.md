# Sending a payload to DAVT (schema 1.2.0)

For the person at the GenoSuv side who runs the send. DAVT's own note gives the addresses and the response codes; this is the procedure and what GenoSuv checks for you. Sending is always a deliberate step: the pipeline never posts, and `davt-push` is a dry run until you add `--send`.

## 1. Settings (environment only, never on the command line)
| Variable | Value |
|---|---|
| `GENOSUV_DAVT_URL` | Site root only. Production `https://ncdcdavt.org.ng/`, development `https://localhost:5001/` (plain `http://localhost:5000/` is allowed for localhost only). GenoSuv appends `/v1/payloads`. |
| `GENOSUV_DAVT_TOKEN` or `GENOSUV_DAVT_TOKEN_FILE` | Optional while DAVT does not require a token. If DAVT switches `Ingest.RequireToken` on, set it (a different token per environment). A wrong token is refused even when tokens are optional. |
| `GENOSUV_DAVT_CA_BUNDLE` | Optional path to a PEM file, for a self-signed development certificate (or run `dotnet dev-certs https --trust`). TLS verification is never switched off. |
The restricted tier is now enabled; its settings (`GENOSUV_DAVT_RESTRICTED_URL`, `GENOSUV_DAVT_RESTRICTED_TOKEN`) and conditions are in `09_restricted_tier_enabled.md`. Do not set them until DAVT has given you the address and token.

## 2. Procedure
1. `genosuv davt-export RESULTS --out davt_out` builds the payload and its archive (never sends).
2. `genosuv davt-health` asks `GET /v1/health` whether DAVT is up and accepts `PublicAggregate` on a 1.x schema. Stop if it says otherwise.
3. `genosuv davt-push davt_out` is a dry run: it checks the archive against its manifest and the schema, **checks the GenoSuv fingerprint DAVT requires when there is no token** (GenosuvVersion, a 64-hex ParamsHash, RunId, PathogenProfile, DataCutoff, a provenance table, a TableVersion on every table) and lists the rows per table. Nothing is sent.
4. `genosuv davt-push davt_out --send` against **development** first. Success prints "Delivered". The same command again must print "DAVT already had this payload".
5. Read `Quarantined` in the message. Non-zero means DAVT withheld rows it judged unsafe (a visible small cell, or an identifier-like column): report it to the privacy owner and find the cause before sending to production.
6. Repeat with the production address.
Every attempt is appended to `push_log.tsv` (time, PayloadId, attempt, address without credentials, HTTP status, outcome); tokens are scrubbed.

## 3. What happens on each reply
201 accepted, 200 duplicate: success. 429: waits for `Retry-After` (at most 300 s) and retries. 503, 408, 425, network errors: retried with backoff; the same PayloadId is safe to resend. 400, 401, 403, 409, 413, 415, 422: not retried; the message says what to fix (409: new content needs a new PayloadId). A reply whose PayloadId or Status does not match, or whose `RowCounts` differ from what was sent by more than the quarantined rows, is treated as **not delivered**.

## 4. Rehearsal and test vectors
Run against the reference receiver first: `genosuv davt-mock-server --dir store --port 8089`, then `GENOSUV_DAVT_URL=http://localhost:8089`. A rehearsal of the 1.2.0 test fixture from `tests/test_davt_v11.py` (29 tables, 794 rows) gave `sent`, then `duplicate`, quarantined 0.

For DAVT's step "send the test bundle and compare row counts": the synthetic bundle (`genosuv davt-selfcheck --out DIR`, all data invented) writes three public payloads, each passing the fingerprint check:
| Payload file | Tables | Rows |
|---|---|---|
| `A1_PublicAggregate_RUN-2025A.json` | 38 | 774 |
| `A2_PublicAggregate_RUN-2025A.json` (supersedes A1 for the same run) | 38 | 951 |
| `B1_PublicAggregate_RUN-2026B.json` | 38 | 427 |
These are bare envelopes (not archive folders), so post them with the same headers (`Content-Type: application/json`, `Idempotency-Key: <PayloadId>`), or rebuild an archive with `davt-export`. The two restricted payloads (`RA_`, `RB_`) are for the restricted rehearsal only (see `09_restricted_tier_enabled.md`); never to the public address.
