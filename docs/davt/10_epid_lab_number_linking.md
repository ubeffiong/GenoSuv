# EPID number and lab number: sample sheet change and schema 1.3.0

For the DAVT team (what you receive and how to join it) and for the laboratory (what to write on the sheet). Follows `09_restricted_tier_enabled.md`.

## 1. What changed
- The laboratory's sample (metadata) sheet now carries two more columns: **EPID number** and **lab number**. The laboratory fills them in when it prepares the sheet.
- GenoSuv reads them, validates them (section 3) and sends them **only in the restricted tier**: `GenomicCaseResults.CaseKey` is the EPID number, and the new nullable column `LabNumber` carries the lab number. They never appear in a public payload (tested).
- Schema **1.3.0** (additive): one new nullable column, `LabNumber`, on `GenomicCaseResults` (`TableVersion` 1.1.0). Nothing else changed; a receiver that ignores unknown columns is unaffected.

## 2. What the laboratory writes
| Column (any of these headers is recognised) | Content | Rule |
|---|---|---|
| `EPID Number`, `EPID`, `Epid No` | The case's EPID number exactly as in SORMAS | One case, one number. The same number on several rows is fine (repeat samples of one case) if sex and state agree. 4 to 40 characters: letters, digits and `/ _ . -`; no spaces; not a date. Case and spaces around separators are normalised; nothing is invented or padded. |
| `Lab Number`, `Laboratory No.`, `Lab No` | The laboratory's own number for the specimen | One lab number identifies one specimen. A trailing `.0` (a spreadsheet reading 1332 as 1332.0) is removed. |
The existing `Specimen ID` column (GenoSuv's sample id) stays as it is and is not replaced by either. Tip for the sheet: format both columns as **text**, so a spreadsheet cannot turn an EPID number into a date or drop leading zeros.

## 3. How GenoSuv validates it (`genosuv prepare`)
**Missing or invalid values never stop the analysis or the export.** They raise an alert, nothing more: `prepare` prints `ALERT (analysis continues)` and the report shows a warning, `davt-export` prints an alert and still builds every table, and no row is dropped. The alert says why the values matter: they are needed for genomic surveillance, to link each genome to its SORMAS case and specimen; without them the genomes still count in every aggregate result but cannot be linked case by case.
Per row (file `metadata_qc.tsv`, and the "Metadata consistency problems" section of `prepare_report.html`):
- `epid_number_missing` for a POSITIVE specimen without one; `epid_number_invalid: <reason>` for spaces, odd characters, a bad length, or a value that looks like a date.
- `lab_number_missing` for a POSITIVE specimen without one.
Across the sheet (warnings): a lab number on more than one sample id; one EPID number on rows with different sex or state (probably mistyped); an EPID number equal to another row's sample id (the two columns may be swapped).
Against the sequencing run: `link_ids_check.tsv` and the report section "Link identifiers" list, for every sequenced library that matched a metadata row, whether it has a usable EPID number and lab number, and the console prints `link ids: x/n sequenced cases have a usable EPID number, y/n a lab number`. Only the primary library of a case counts. A sheet with neither column gets one clear message, not an error per row.
Rows without a usable EPID number are not dropped: they travel in `GenomicCaseResults` as anonymous sample labels (`CaseKeyKind = SampleRef`, `Joinable = false`) and cannot be linked.

## 4. What DAVT receives and how to join
`GenomicCaseResults` (restricted): `CaseKey` (EPID number when `Joinable = true`, with `CaseKeyKind = EpidNumber`), `LabNumber` (or null), then the genomic columns as before. To join:
- Case-level: `CaseKey` to the SORMAS case's EPID number, only where `Joinable = true`.
- Specimen-level: `LabNumber` to the SORMAS laboratory sample record. **DAVT to confirm which SORMAS column holds the lab number** (we do not know your extract's field name); compare as text, trimmed.
- Report the join rate: `GenomicCaseResults` rows with `Joinable = true`, and of those the share that matched a SORMAS case. A low match share usually means the laboratory typed the number differently; send the unmatched EPID numbers back to the laboratory, not guesses.
Both columns are direct identifiers: keep them in `genomics_restricted`, readable only by the named role, and join and aggregate on the secure side (see `04_governance_disclosure.md`).

## 5. Applying it on DAVT's side
For a database already built from 1.2.0: `ALTER TABLE genomics_restricted.GenomicCaseResults ADD LabNumber NVARCHAR(400) NULL;` then re-apply `sql/tsql/ingest/05_load_restricted_procedure.sql` (it is `CREATE OR ALTER`). For a new database use the regenerated `03_restricted_tables.sql`. Both paths were run on SQL Server 2025 (LocalDB): the upgrade, a 60-row restricted payload (40 with a lab number, 40 joinable) loaded, the same payload resent returned `duplicate`, zero quarantined. The JSON Schema `GenomicCaseResults.json`, the dictionary and `envelope.json` (1.3.0) are regenerated.

## 6. Questions for DAVT
1. The SORMAS field that holds the lab number (section 4).
2. Whether your EPID numbers follow a fixed pattern you want enforced (GenoSuv's check is deliberately lenient because installations differ); tell us the pattern and we tighten it.
3. Who at the laboratory receives the unmatched list.
