# Antiviral drug-target catalogue for hbv

- Sources: 18 open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py hbv`.
  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns.
  - PMC2820545: Walsh et al. Mechanistic Characterization and Molecular Modeling of Hepatitis B Virus Polymerase Resistance to Entecavir. PLoS ONE 2010. PMID 20169198, doi:10.1371/journal.pone.0009195 (CC BY 4.0 (article text))
  - PMC3933355: Liu et al. rtM204Q May Serve as a Novel Lamivudine-Resistance-Associated Mutation of Hepatitis B Virus. PLoS ONE 2014. PMID 24586482, doi:10.1371/journal.pone.0089015 (CC BY 4.0 (article text))
  - PMC4152281: van Hemert et al. Differential Binding of Tenofovir and Adefovir to Reverse Transcriptase of Hepatitis B Virus. PLoS ONE 2014. PMID 25180507, doi:10.1371/journal.pone.0106324 (CC BY 4.0 (article text))
  - PMC4231392: Lei et al. Profile of hepatitis B virus resistance mutations against nucleoside/nucleotide analogue treatment in Chinese patients with chronic hepatitis B. Virology Journal 2013. PMID 24160943, doi:10.1186/1743-422X-10-313 (CC BY 2.0 (article text))
  - PMC4379075: Xu et al. Pre-Existing Mutations in Reverse Transcriptase of Hepatitis B Virus in Treatment-Naive Chinese Patients with Chronic Hepatitis B. PLoS ONE 2015. PMID 25821965, doi:10.1371/journal.pone.0117429 (CC BY 4.0 (article text))
  - PMC4556173: Ahn et al. Substitution at rt269 in Hepatitis B Virus Polymerase Is a Compensatory Mutation Associated with Multi-Drug Resistance. PLoS ONE 2015. PMID 26322642, doi:10.1371/journal.pone.0136728 (CC BY 4.0 (article text))
  - PMC4722087: Sarin et al. Asian-Pacific clinical practice guidelines on the management of hepatitis B: a 2015 update. Hepatology International 2015. PMID 26563120, doi:10.1007/s12072-015-9675-4 (CC BY 4.0 (article text))
  - PMC5342551: Zhang et al. Pre-existing mutations related to tenofovir in chronic hepatitis B patients with long-term nucleos(t)ide analogue drugs treatment by ultra-deep pyrosequencing. Oncotarget 2016. PMID 27602500, doi:10.18632/oncotarget.11840 (CC BY 3.0 (article text))
  - PMC5580456: Xu et al. HBV Drug Resistance Substitutions Existed before the Clinical Approval of Nucleos(t)ide Analogues: A Bioinformatic Analysis by GenBank Data Mining. Viruses 2017. PMID 28749433, doi:10.3390/v9080199 (CC BY 4.0 (article text))
  - PMC6095632: Mokaya et al. A systematic review of hepatitis B virus (HBV) drug and vaccine escape mutations in Africa: A call for urgent action. PLoS Neglected Tropical Diseases 2018. PMID 30080852, doi:10.1371/journal.pntd.0006629 (CC BY 4.0 (article text))
  - PMC6128232: Rose et al. Discovery of the Novel Entecavir‐Resistant Hepatitis B Virus Reverse Transcriptase A181C Substitution From an Integrated Genotypic Analysis. Hepatology Communications 2018. PMID 30202825, doi:10.1002/hep4.1231 (CC BY-NC 4.0 (non-commercial) (article text))
  - PMC6257723: Kim et al. Discovery and Development of Anti-HBV Agents and Their Resistance. Molecules 2010. PMID 20802402, doi:10.3390/molecules15095878 (CC BY 3.0 (article text))
  - PMC6455135: Liu et al. Hepatitis B virus mutation pattern rtL180M+A181C+M204V may contribute to entecavir resistance in clinical practice. Emerging Microbes & Infections 2019. PMID 30866789, doi:10.1080/22221751.2019.1584018 (CC BY 4.0 (article text))
  - PMC7605321: Fu et al. Mutational characterization of HBV reverse transcriptase gene and the genotype-phenotype correlation of antiviral resistance among Chinese chronic hepatitis B patients. Emerging Microbes & Infections 2020. PMID 33124952, doi:10.1080/22221751.2020.1835446 (CC BY 4.0 (article text))
  - PMC7914950: Lee et al. Distinctive HBV Replication Capacity and Susceptibility to Tenofovir Induced by a Polymerase Point Mutation in Hepatoma Cell Lines and Primary Human Hepatocytes. International Journal of Molecular Sciences 2021. PMID 33562603, doi:10.3390/ijms22041606 (CC BY 4.0 (article text))
  - PMC8033640: Mokaya et al. Hepatitis B virus resistance to tenofovir: fact or fiction? A systematic literature review and structural analysis of drug resistance mechanisms. Wellcome Open Research 2020. PMID 33869791, doi:10.21956/wellcomeopenres.17540.r41653 (CC BY 4.0 (article text))
  - PMC8868672: Kim et al. Identification and Characterization of Besifovir-Resistant Hepatitis B Virus Isolated from a Chronic Hepatitis B Patient. Biomedicines 2022. PMID 35203489, doi:10.3390/biomedicines10020282 (CC BY 4.0 (article text))
  - PMC9312910: Won et al. Susceptibility of Drug Resistant Hepatitis B Virus Mutants to Besifovir. Biomedicines 2022. PMID 35884942, doi:10.3390/biomedicines10071637 (CC BY 4.0 (article text))

- Rows: 76, all `draft`. Every row has its sentence(s) in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim in
  its paper or does not contain the substitution. A marker named by two or more papers keeps the strongest evidence tier and lists them all.
- Numbering: as stated in the papers (HBV: reverse-transcriptase `rt` numbering).
- Covers only what these papers state. It is NOT a complete catalogue: positions and combinations they do not mention are missing,
  and a review's list is secondary evidence.
- Evidence tiers are the paper's own: `clinical` (seen in treated patients or by genotypic analysis), `in_vitro_phenotype` (a phenotype assay),
  `structural_inference` (a binding calculation), `catalogue_listed` (named as drug-associated, or 'may reduce susceptibility', without data of its own).
- Rows marked as a companion, a background or part of a combination are not standalone calls; read `effect`.
- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; a non-commercial licence is shown in the row's `licence`.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
