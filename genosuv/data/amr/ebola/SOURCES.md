# Antiviral drug-target catalogue for ebola

- Source: 2 open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py ebola`.
  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns.
  - PMC10375381: Rayaprolu et al. Structure of the Inmazeb cocktail and resistance to Ebola virus escape. Cell host & microbe 2023. PMID 36708708, doi:10.1016/j.chom.2023.01.002 (CC BY-NC-ND 4.0 (non-commercial) (article text))
  - PMC7604432: Lo et al. Remdesivir targets a structurally analogous region of the Ebola virus and SARS-CoV-2 polymerases. Proceedings of the National Academy of Sciences of the United States of America 2020. PMID 33028676, doi:10.1073/pnas.2012294117 (CC BY 4.0 (article text))

- Rows: 3, all `draft`. Every row has its sentence(s) in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim in
  its paper or does not contain the substitution. A marker named by two or more papers keeps the strongest evidence tier and lists them all.
- Numbering: as stated in each paper and recorded in each row's `source` (it differs between papers and between strains; check it before comparing positions).
- Covers only what these papers state. It is NOT a complete catalogue: positions and combinations they do not mention are missing,
  and a review's list is secondary evidence.
- Evidence tiers are the paper's own: `clinical` (seen in treated patients or by genotypic analysis), `in_vitro_phenotype` (a phenotype assay),
  `structural_inference` (a binding calculation), `catalogue_listed` (named as drug-associated, or 'may reduce susceptibility', without data of its own).
- Rows marked as a companion, a background or part of a combination are not standalone calls; read `effect`.
- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; a non-commercial licence is shown in the row's `licence`.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
