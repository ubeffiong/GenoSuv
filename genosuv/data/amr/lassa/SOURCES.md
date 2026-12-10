# Antiviral drug-target catalogue for lassa

- Source: 3 open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py lassa`.
  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns.
  - PMC12282416: Peng et al. Coadministration of ribavirin and arenaviral entry inhibitor LHF-535 enhances antiviral benefit against authentic lassa virus. Virologica Sinica 2025. PMID 40228742, doi:10.1016/j.virs.2025.04.003 (CC BY-NC-ND 4.0 (non-commercial) (article text))
  - PMC6322784: Madu et al. A potent Lassa virus antiviral targets an arenavirus virulence determinant. PLoS Pathogens 2018. PMID 30576397, doi:10.1371/journal.ppat.1007439 (CC BY 4.0 (article text))
  - PMC8103687: Liu et al. Screening of Botanical Drugs against Lassa Virus Entry. Journal of Virology 2021. PMID 33536168, doi:10.1128/JVI.02429-20 (CC BY 4.0 (article text))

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
