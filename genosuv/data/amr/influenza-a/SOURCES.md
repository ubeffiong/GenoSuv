# Antiviral drug-target catalogue for influenza-a

- Source: 4 open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py influenza-a`.
  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns.
  - PMC10786730: Taniguchi et al. The impact of PA/I38 substitutions and PA polymorphisms on the susceptibility of zoonotic influenza A viruses to baloxavir. Archives of Virology 2024. PMID 38216710, doi:10.1007/s00705-023-05958-5 (CC BY 4.0 (article text))
  - PMC6071225: Pokorná et al. Kinetic, Thermodynamic, and Structural Analysis of Drug Resistance Mutations in Neuraminidase from the 2009 Pandemic Influenza Virus. Viruses 2018. PMID 29933553, doi:10.3390/v10070339 (CC BY 4.0 (article text))
  - PMC6440584: Takashita et al. Influenza A(H3N2) virus exhibiting reduced susceptibility to baloxavir due to a polymerase acidic subunit I38T substitution detected from a hospitalised child without prior baloxavir treatment, Japan, January 2019. Eurosurveillance 2019. PMID 30914078, doi:10.2807/1560-7917.ES.2019.24.12.1900170 (CC BY 4.0 (article text))
  - PMC9254721: Govorkova et al. Global update on the susceptibilities of human influenza viruses to neuraminidase inhibitors and the cap-dependent endonuclease inhibitor baloxavir, 2018–2020. Antiviral research 2022. PMID 35292289, doi:10.1016/j.antiviral.2022.105281 (CC BY 4.0 (article text))

- Rows: 11, all `draft`. Every row has its sentence(s) in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim in
  its paper or does not contain the substitution. A marker named by two or more papers keeps the strongest evidence tier and lists them all.
- Numbering: as stated in each paper and recorded in each row's `source` (it differs between papers and between strains; check it before comparing positions).
- Covers only what these papers state. It is NOT a complete catalogue: positions and combinations they do not mention are missing,
  and a review's list is secondary evidence.
- Evidence tiers are the paper's own: `clinical` (seen in treated patients or by genotypic analysis), `in_vitro_phenotype` (a phenotype assay),
  `structural_inference` (a binding calculation), `catalogue_listed` (named as drug-associated, or 'may reduce susceptibility', without data of its own).
- Rows marked as a companion, a background or part of a combination are not standalone calls; read `effect`.
- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; a non-commercial licence is shown in the row's `licence`.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
