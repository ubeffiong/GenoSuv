# GenoSuv to DAVT: update note, schema 1.2.0

Follows `06_schema_1_1_handover.md`. All four items left open there are closed. 1.2.0 is **additive**: three new public tables, no changed column, nothing you have built on 1.0.x or 1.1.0 breaks. The envelope `SchemaVersion` is `1.2.0`; the new tables carry `TableVersion` `1.2.0`. A receiver that ignores unknown tables can load 1.2.0 payloads today.

What to take: `genosuv/data/davt/schema/v1/` (three new JSON Schemas, new `envelope.json`), regenerated DDL and load procedure in `sql/tsql/ingest` (**re-apply `04_load_procedure.sql` and `02_payload_tables.sql`; see section 5, the load procedure changed**), the dictionary `docs/davt_data_dictionary.md`.

## 1. National roll-up: `GenomicLineageNational`
Grain: month x label, country-wide. `Period, Label, LabelIsLineage, NGenomes, Suppressed, Pooled, Caveat`.
- Its own disclosure control: labels below k in a month are pooled into `Other` (topped up so the pool is 0 or at least k); a month with fewer than k genomes is a single withheld row (`Label = Withheld`, `Suppressed = true`, null counts).
- **Use this for the national totals and the national lineage trend. Do not sum the place cubes for that, and do not subtract this table from the place tables**: the two have separate disclosure control and a difference can reveal a small cell.
- It is sequenced samples, not cases. For a share of reported cases join SORMAS yourself.

## 2. Variants by lineage over time: `GenomicVariantByLineagePeriod`
Grain: quarter x label x variant. `Period, Label, LabelIsLineage, Gene, Position, RefAa, AltAa, Variant, NGenomes, NCarriers, Suppressed, Pooled, Caveat`.
- Listed only for a lineage-variant pair carried by at least k genomes in the whole run.
- A quarter is withheld when its genomes, carriers or non-carriers are fewer than k. Further quarters of the same pair are also withheld until the withheld total of each is 0 or at least k. So `GenomicVariantByLineage` minus the shown quarters never recovers a small cell. Expect many withheld quarters for small lineages; render them hatched, never as zero, and tell the user that a hatched quarter may be hiding a quarter that is itself large enough to show.
- For the whole run use `GenomicVariantByLineage`.

## 3. Collapsed lineage tree: `GenomicLineageDistance`
Decision taken: **we do not send a tree of genomes.** A tree with a branch per genome is case-level information. We send the distances between lineages instead, from which a collapsed tree is drawn.
Grain: segment x label pair. `Segment, LabelA, LabelB, LabelIsLineage, NGenomesA, NGenomesB, NPairs, MedianSnp, Q25Snp, Q75Snp, Suppressed, Pooled, Caveat`.
- `LabelA = LabelB` is the spread inside one lineage. Pairs are stored once, `LabelA` alphabetically first.
- Only lineages with at least k genomes in the alignment are listed (a count of the small ones is in `GenomicSuppressionReport`). Aggregates only: no distance between two named genomes.
- How to draw it: per segment, build the symmetric matrix of `MedianSnp` over the listed labels and cluster it (UPGMA or neighbour joining) in your charting layer. Label the result "distance between lineage medians, not a phylogeny": branch lengths are SNPs, there is no time axis, and a lineage that is not monophyletic still appears as one node.
- Choose the segment deliberately (for Lassa, S and L differ); never mix segments in one tree.

## 4. Place on the dashboard
National card/summary: `GenomicLineageNational`. Lineage drawer, "mutations by quarter": `GenomicVariantByLineagePeriod`; "mutations in this lineage": `GenomicVariantByLineage`. Lineage relationships panel: `GenomicLineageDistance`. Resistance panel: unchanged from the 1.1.0 note (shown when `GenomicResistanceMarkerSummary` has rows).

## 5. T-SQL: now run on SQL Server, and a bug found
We ran the generated DDL and load procedure on SQL Server 2025 (LocalDB, build 17.0.4025) in a scratch database: all tables created, a full 1.2.0 payload loaded, the same payload resent returned `duplicate`, zero rows quarantined, and every new table filled with the expected row counts. This found two defects, now fixed:
1. **Load procedure did not compile** (`There is already an object named '#r'`): every table inserted through the same temporary table name. Each table now uses its own (`#r0`, `#r1`, ...). **If you generated the procedures from 1.0.x or 1.1.0 you must regenerate; the old text will not compile on SQL Server.** (If yours compiled, you had already changed it; keep your version and check it against `sql/tsql/ingest/04_load_procedure.sql`.)
2. `GenomicSequencingByPeriodPlace` marked a row `Suppressed = true` while keeping `NSequenced`; the loader correctly quarantines such a row (a withheld cell must be null). Now only `NPassQc` is null on such a row, `Suppressed` is false and the `Caveat` says `NPassQc` is withheld. Treat null `NPassQc` with that caveat as withheld, not zero.

Still not run: the 61 analytic recipes and the 8 views on SQL Server (the ANSI forms are tested against the reference; the T-SQL translations are not). That remains your Phase 0 self-check.
`00_permissions.sql` is not re-runnable (`CREATE ROLE` fails if the role exists); run it once per database.

## 6. Test vectors
`tests/test_davt_v11.py` plants the cases: a country-wide month with a rare lineage that must be pooled, lineage-variant quarters where withheld totals are 0 or at least k, and two lineages 10 SNPs apart (within-lineage median at most 2, between about 10, 60 x 60 pairs). Your loader and charts should reproduce these.
