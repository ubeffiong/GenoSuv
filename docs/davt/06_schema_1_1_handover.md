# GenoSuv to DAVT: schema 1.1.0 hand-over note

For the DAVT team, who have already started building on schema 1.0.x. This answers the three data needs you raised for the lineage drill-down page. Nothing you have built breaks: 1.1.0 is **additive** (two new public tables, no changed column).

## 1. What changed

| Need | Answer in 1.1.0 |
|---|---|
| Per-lineage detail: variants are not split by lineage | New table `GenomicVariantByLineage` |
| Resistance findings: no drug-target data in the contract | New table `GenomicResistanceMarkerSummary` (so the panel can switch on) |
| Assay mismatches as diagnostic findings | Already in 1.0.0: `GenomicAssayMismatchSummary`. Oligo identifiers only, no sequences. Usage below. |

Envelope `SchemaVersion` is now `1.1.0`; the two new tables carry `TableVersion` `1.1.0`, every other table stays `1.0.0`. Per the compatibility rules a 1.0.x receiver ignores tables it does not know, so you can load a 1.1.0 payload before you build either panel. The JSON Schemas are in `genosuv/data/davt/schema/v1/` (`GenomicVariantByLineage.json`, `GenomicResistanceMarkerSummary.json`), the DDL is regenerated in `sql/tsql/ingest` and `sql/ansi/ddl`, and the dictionary in `docs/davt_data_dictionary.md`. Re-apply the DDL: it only adds two tables.

## 2. `GenomicVariantByLineage` (public)

Grain: one row per **Label x Gene x Variant** for the run. Key: `RunId, Label, Gene, Variant`.

| Column | Meaning |
|---|---|
| `Label`, `LabelIsLineage` | The lineage. If `LabelIsLineage = false` the label is a nearest-reference group, not a lineage; say so in the panel. |
| `Gene`, `Position`, `RefAa`, `AltAa`, `Variant`, `ProteinNumbering` | As in `GenomicVariantFrequencyByPeriod` (1-based position in the reference protein, from the first methionine). |
| `NGenomes` | Genomes of this lineage assessed for the gene. |
| `NCarriers` | Of those, genomes carrying the change. |
| `Suppressed`, `Pooled`, `Caveat` | Standard. |

Disclosure: a variant is listed for a lineage only if at least k genomes of that lineage carry it; a lineage with fewer than k assessed genomes is not listed; if the **non-carriers** number fewer than k the row is `Suppressed = true` with null counts. Never show a withheld row as zero and never recover it by subtraction.

Use it for: the mutation list in the lineage detail drawer (replacing "mutations for the selected window only"), `NCarriers / NGenomes` as the within-lineage share, and "which changes distinguish this lineage from the others" by comparing shares across labels. It is over the whole run: for a time-window view keep using `GenomicVariantFrequencyByPeriod` (quarter, all lineages). There is no lineage x period variant table; at the sizes Lassa produces it would be almost all withheld.

Pitfalls: a share among sequenced samples is not prevalence; a change common in a lineage is not thereby lineage-defining; a variant absent from the table may be below k, not absent.

## 3. `GenomicResistanceMarkerSummary` (public): the proposal, now implemented

Grain: one row per **TargetId x MarkerId** (a marker is one entry of the marker table supplied to GenoSuv; GenoSuv does not invent markers). Key: `RunId, TargetId, MarkerId`.

| Column | Meaning |
|---|---|
| `TargetId`, `MarkerId`, `Position` | Drug target (gene or protein), the marker, and its 1-based position in the target. |
| `Drug`, `ReportedEffect`, `Evidence`, `Source` | Text carried from the marker table: the drug, the effect reported in the literature, the evidence grade, a short citation. Display as supplied; do not reinterpret. |
| `NReadable` | Genomes in which the marker position could be **read**. Unreadable genomes are not counted as reference. |
| `NCarriers` | Readable genomes carrying the listed change. |
| `ShareLo95`, `ShareHi95` | Wilson 95 percent interval for `NCarriers / NReadable` (proportions 0 to 1). |
| `UpperBoundIfNone` | Only when `NCarriers = 0`: the highest share (95 percent) still consistent with the genomes read. A zero is not absence; show this beside it. |

Disclosure and states, in the order to test them:
1. `NReadable < 10`: listed with `NReadable` and **no estimate** (`NCarriers`, intervals null, `Suppressed = false`). Show "too few readable genomes".
2. Carriers between 1 and k-1, or non-carriers between 1 and k-1: `Suppressed = true`, every count null. Show "withheld".
3. Zero carriers with enough readable genomes: shown exactly (`NCarriers = 0`) together with `UpperBoundIfNone`.
4. Otherwise: counts and interval.

**The panel switch.** The table appears in a payload only when the run had a drug-target screen. Implement the panel as: *if the current payload has rows in `GenomicResistanceMarkerSummary`, render the panel; otherwise show "not supported by the current data release"*. No flag, no version check: a payload without the table, or from an older GenoSuv, falls into the second branch and the first payload that has rows turns it on. An empty table is treated like an absent one.

Wording rules (non-negotiable, they are in the `Caveat` column): a marker present says nothing about whether a drug would work, since that needs a laboratory measurement; variation is not resistance; do not colour a marker "resistant". Use "carries a listed change" and the `Evidence` text as given.

## 4. Assay mismatches (already in 1.0.0): how to present them

Table `GenomicAssayMismatchSummary`, grain **assay x oligo**: `AssayName, OligoId, OligoRole (F/R/P), Segment, NGenomes, NWithMismatch, NWith3PrimeMismatch`, plus `Suppressed, Pooled, Caveat`. **Oligo identifiers only; GenoSuv never sends sequences**, and you should not try to reconstruct them. Present it as a *diagnostic finding*, not a result about patients:
- Row label: assay and oligo id; value: `NWithMismatch / NGenomes`, and `NWith3PrimeMismatch` called out (3-prime end mismatches matter most).
- Wording: "a mismatch is a hypothesis about assay performance, not proof of a false negative." Confirmation needs the laboratory.
- Withheld cells (`Suppressed = true`) are shown as withheld, not zero.
- Place it on the diagnostics/quality page next to `GenomicNegativesAuditSummary`; it needs no SORMAS join.

## 5. How to test

- Regenerate the synthetic bundle (`genosuv davt-selfcheck --out DIR`); the committed manifest in `docs/davt/testdata` is current for 1.1.0.
- `tests/test_davt_v11.py` plants known truth: a variant in 40 of 60 genomes (shown), one in 2 (not listed), one with 3 non-carriers (withheld); markers with 20/60 carriers (interval), 2 carriers (withheld), none (exact zero with bound), 5 readable genomes (no estimate). Your loader should reproduce the same four resistance states from the JSON.
- Run with a 1.0.0 payload and a 1.1.0 payload to check that your reader ignores or uses the new tables as described.

## 6. Open items from the first note: closed in schema 1.2.0

See `07_schema_1_2_update.md`: national roll-up, variants by lineage over time, and the collapsed lineage tree are now tables, and the generated T-SQL has been run on SQL Server.
