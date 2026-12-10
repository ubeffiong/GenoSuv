# Antiviral drug-target catalogue for poliovirus

- Source: 1 open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py poliovirus`.
  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns.
  - PMC8593553: Lanko et al. Comparative analysis of the molecular mechanism of resistance to vapendavir across a panel of picornavirus species. Antiviral Research 2021. PMID 34517053, doi:10.1016/j.antiviral.2021.105177 (CC BY-NC-ND 4.0 (non-commercial) (article text))

- Rows: 1, all `draft`. Every row has its sentence(s) in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim in
  its paper or does not contain the substitution. A marker named by two or more papers keeps the strongest evidence tier and lists them all.
- Numbering: as stated in each paper and recorded in each row's `source` (it differs between papers and between strains; check it before comparing positions).
- Covers only what these papers state. It is NOT a complete catalogue: positions and combinations they do not mention are missing,
  and a review's list is secondary evidence.
- Evidence tiers are the paper's own: `clinical` (seen in treated patients or by genotypic analysis), `in_vitro_phenotype` (a phenotype assay),
  `structural_inference` (a binding calculation), `catalogue_listed` (named as drug-associated, or 'may reduce susceptibility', without data of its own).
- Rows marked as a companion, a background or part of a combination are not standalone calls; read `effect`.
- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; a non-commercial licence is shown in the row's `licence`.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
