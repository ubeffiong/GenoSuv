# Schema 1.8.0: place names and disease map

Written for: DAVT developers.

## What changed
- Two public tables, both additive: `GenomicDiseaseMap` and `GenomicGeoValidation` (columns in `docs/davt_data_dictionary.md`).
- `GenomicDimPlace` (LGA mode) uses SORMAS spelling.

## Place names
GenoSuv checks state, LGA and ward in each sample sheet against the SORMAS lists (`genosuv/data/geo/ng_admin.tsv`). Only Nigerian rows are checked. A name at 80 percent or more similarity is corrected to the SORMAS spelling; below that it is reported as unknown and the user is asked to correct it or leave it blank. Blank is allowed.

## Diseases
`genosuv/data/davt/davt_diseases.tsv` holds the 34 SORMAS disease names with indicator code and display name. Each run profile is mapped to them; `NOT LISTED` means DAVT has no matching name.

## Receiver finding (please check)
Sending 90 mock runs (15 profiles x 6 runs, 2026) gave 201 for each. DAVT stored fewer rows than sent for tables with NULL or `Suppressed` rows (LabPerformance, LineageByWeekPlace, SampleFunnel, OutcomeByLineage, SequencingByPeriodPlace, MetadataCompleteness) and did not store the two new tables. Per the contract a withheld cell is NULL and the row must be kept.
