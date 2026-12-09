# Antiviral drug-target catalogue for hbv

- Sources: two open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py hbv`
  - Walsh AW, Langley DR, Colonno RJ, et al. PLoS ONE 2010, PMID 20169198 (PMC2820545), CC BY 4.0
  - Rose RE, Hernandez D, Falk P, et al. Hepatology Communications 2018, PMID 30202825 (PMC6128232), CC BY-NC 4.0 (non-commercial)
- Rows: 23, all `draft`. Every row has the sentence it came from in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim
  in the paper or does not contain the substitution.
- Numbering: HBV reverse-transcriptase (rt) numbering as used in the papers.
- Covers only what those two papers state: entecavir (T184, S202, M250 and A181C, each on a lamivudine-resistant background),
  lamivudine (M204V/I, L180M), adefovir (A181V/T, N236T) and telbivudine (A181C cross-resistance). It is NOT a full HBV resistance
  catalogue: tenofovir, other adefovir/telbivudine positions and many entecavir combinations are missing because these papers do not list them.
- Evidence tiers are the paper's own: `clinical` where it says the substitution was observed in treated patients, `in_vitro_phenotype`
  where it reports a phenotype assay, `catalogue_listed` where it names a substitution as drug-associated without data of its own.
- Entecavir resistance needs the lamivudine-resistance substitutions as well; a row for a single position says so in `effect`
  and must not be read as a standalone call.
- Licence: the rows are facts with citations; the quoted sentences keep their papers' licences (one is non-commercial).

Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.
