# Antiviral drug-target catalogue for mpox

- Source: 8 open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py mpox`.
  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns.
  - PMC10683816: Contag et al. Treatment of Mpox with Suspected Tecovirimat Resistance in Immunocompromised Patient, United States, 2022. Emerging Infectious Diseases 2023. PMID 37856215, doi:10.3201/eid2912.230849 (CC BY 4.0 (article text))
  - PMC10683829: Smith et al. Tecovirimat Resistance in Mpox Patients, United States, 2022–2023. Emerging Infectious Diseases 2023. PMID 37856204, doi:10.3201/eid2912.231146 (CC BY 4.0 (article text))
  - PMC11452800: Griffith et al. Mpox Recurrence and Tecovirimat Resistance in a Patient With Advanced Human Immunodeficiency Virus Disease. Open Forum Infectious Diseases 2024. PMID 39371365, doi:10.1093/ofid/ofae549 (CC BY-NC-ND 4.0 (non-commercial) (article text))
  - PMC11769280: Witwit et al. Repurposing Drugs for Synergistic Combination Therapies to Counteract Monkeypox Virus Tecovirimat Resistance. Viruses 2025. PMID 39861882, doi:10.3390/v17010092 (CC BY 4.0 (article text))
  - PMC11879855: Vernuccio et al. Structural insights into tecovirimat antiviral activity and poxvirus resistance. Nature Microbiology 2025. PMID 39939832, doi:10.1038/s41564-025-01936-6 (CC BY 4.0 (article text))
  - PMC12396559: Higashi-Kuwata et al. Tecovirimat is active against various MPXV strains, while cidofovir, brincidofovir, trifluridine, and gemcitabine have no detectable MPXV-specific antiviral activity. Virus Research 2025. PMID 40812450, doi:10.1016/j.virusres.2025.199615 (CC BY 4.0 (article text))
  - PMC12751290: Wang et al. Structural and dynamic insights into F13L variations in monkeypox virus and their impact on tecovirimat resistance. Virology Journal 2025. PMID 41462260, doi:10.1186/s12985-025-03024-x (CC BY-NC-ND 4.0 (non-commercial) (article text))
  - PMC13119303: Chertow et al. MPXV replication and drug resistance in CNS of advanced HIV case at autopsy. Research Square 2026. PMID 42052235, doi:10.21203/rs.3.rs-9282876/v1 (CC BY 4.0 (article text))

- Rows: 14, all `draft`. Every row has its sentence(s) in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim in
  its paper or does not contain the substitution. A marker named by two or more papers keeps the strongest evidence tier and lists them all.
- Numbering: as stated in each paper and recorded in each row's `source` (it differs between papers and between strains; check it before comparing positions).
- Covers only what these papers state. It is NOT a complete catalogue: positions and combinations they do not mention are missing,
  and a review's list is secondary evidence.
- Evidence tiers are the paper's own: `clinical` (seen in treated patients or by genotypic analysis), `in_vitro_phenotype` (a phenotype assay),
  `structural_inference` (a binding calculation), `catalogue_listed` (named as drug-associated, or 'may reduce susceptibility', without data of its own).
- Rows marked as a companion, a background or part of a combination are not standalone calls; read `effect`.
- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; a non-commercial licence is shown in the row's `licence`.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
