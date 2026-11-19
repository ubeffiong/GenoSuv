# Antiviral drug-target catalogue for sars-cov-2

- Source: Stanford Coronavirus Antiviral Resistance Database (CoV-RDB) (https://github.com/hivdb/covid-drdb-payload)
- Licence: CC BY-SA 4.0 (hivdb/covid-drdb-payload); attribution and share-alike required
- Covers: substitutions selected in vitro under a named antiviral compound, in the gene the study reported them in
- Fetched: 2026-11-19
- Rows: 107 (all written as `draft`)
- Redistribution: permitted by the licence above, with its attribution terms

Only the in-vitro selection tables are read. The database also records fold changes for whole isolates, which carry many substitutions at once: attributing an isolate's fold change to one of them would be inventing a claim the source does not make. Antibody data are left alone, since this screen is for antiviral target sites.

Every row carries its citation. Rows stay `draft` until a person checks them against the source and sets `reviewed`;
the dashboard shows draft rows with a badge and keeps them out of any headline.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
