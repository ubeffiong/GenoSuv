# Antiviral drug-target catalogue for rsv

- Source: 6 open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py rsv`.
  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns.
  - PMC10356750: Ahani et al. Molecular and phenotypic characteristics of RSV infections in infants during two nirsevimab randomized clinical trials. Nature Communications 2023. PMID 37468530, doi:10.1038/s41467-023-40057-8 (CC BY 4.0 (article text))
  - PMC11841640: Levene et al. EDP-938 Has a High Barrier to Resistance in Healthy Adults Experimentally Infected with Respiratory Syncytial Virus. The Journal of Infectious Diseases 2025. PMID 39441691, doi:10.1093/infdis/jiae471 (CC BY-NC-ND 4.0 (non-commercial) (article text))
  - PMC12282093: Simonich et al. RSV F evolution escapes some monoclonal antibodies but does not strongly erode neutralization by human polyclonal sera. Journal of Virology 2025. PMID 40607811, doi:10.1128/jvi.00531-25 (CC BY 4.0 (article text))
  - PMC12863690: Yan et al. Molecular mechanism of ziresovir targeting the fusion glycoprotein of respiratory syncytial virus. PLOS Pathogens 2026. PMID 41576151, doi:10.1371/journal.ppat.1013864 (CC BY 4.0 (article text))
  - PMC7993833: Rhodin et al. EDP-938, a novel nucleoprotein inhibitor of respiratory syncytial virus, demonstrates potent antiviral activities in vitro and in a non-human primate model. PLoS Pathogens 2021. PMID 33720995, doi:10.1371/journal.ppat.1009428 (CC BY 4.0 (article text))
  - PMC8475503: Tang et al. Mechanism of Cross-Resistance to Fusion Inhibitors Conferred by the K394R Mutation in Respiratory Syncytial Virus Fusion Protein. Journal of Virology 2021. PMID 34379500, doi:10.1128/JVI.01205-21 (CC BY 4.0 (article text))

- Rows: 21, all `draft`. Every row has its sentence(s) in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim in
  its paper or does not contain the substitution. A marker named by two or more papers keeps the strongest evidence tier and lists them all.
- Numbering: as stated in each paper and recorded in each row's `source` (it differs between papers and between strains; check it before comparing positions).
- Covers only what these papers state. It is NOT a complete catalogue: positions and combinations they do not mention are missing,
  and a review's list is secondary evidence.
- Evidence tiers are the paper's own: `clinical` (seen in treated patients or by genotypic analysis), `in_vitro_phenotype` (a phenotype assay),
  `structural_inference` (a binding calculation), `catalogue_listed` (named as drug-associated, or 'may reduce susceptibility', without data of its own).
- Rows marked as a companion, a background or part of a combination are not standalone calls; read `effect`.
- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; a non-commercial licence is shown in the row's `licence`.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
