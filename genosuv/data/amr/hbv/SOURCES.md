# Antiviral drug-target catalogue for hbv

- Sources: four open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py hbv`.
  Citation and licence are read from each article's own metadata (they appear in every row's `source` and `licence` columns).
  - PMC2820545, Walsh et al., PLoS ONE 2010 (CC BY 4.0)
  - PMC6257723, "Discovery and Development of Anti-HBV Agents and Their Resistance", review, 2010 (CC BY 3.0)
  - PMC5342551, "Pre-existing mutations related to tenofovir in chronic hepatitis B patients with long-term ..." 2016 (CC BY 3.0)
  - PMC6128232, Rose et al., Hepatology Communications 2018 (CC BY-NC 4.0, non-commercial): the only source for the three A181C rows
- Rows: 39, all `draft`. Every row has the sentence(s) it came from in `evidence_quotes.tsv`; the build stops if a quote is not found
  verbatim in its paper or does not contain the substitution. A marker named by two papers keeps the stronger evidence tier and lists both.
- Numbering: HBV reverse-transcriptase (rt) numbering as used in the papers.
- Covers entecavir, lamivudine, adefovir, telbivudine, clevudine and tenofovir, but only what those papers state. It is NOT a full
  HBV resistance catalogue: many positions and combinations are missing, and a review's list is secondary evidence.
- Evidence tiers are the paper's own: `clinical` where it says the substitution was seen in treated patients or by genotypic analysis,
  `in_vitro_phenotype` where it reports a phenotype assay, `catalogue_listed` where it names a substitution as drug-associated
  without data of its own ("may reduce susceptibility" is listed that way).
- Entecavir resistance needs lamivudine-resistance substitutions as well; companions are marked as such in `effect` and must not be
  read as standalone calls.
- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; only the three A181C rows depend on a
  non-commercial one.

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
