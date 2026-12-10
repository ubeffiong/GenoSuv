# Coverage of the genomic-surveillance analytics checklist

Each row is an analytic from the surveillance checklist, the question an epidemiologist asks, the GenoSuv command that answers it, and an honest status.
"Built" means the code exists and has tests. It does not mean validated on real outbreaks; `docs/MODEL_VALIDATION.md` and the validation ledger say what has been checked.

Scope. GenoSuv is a **viral** surveillance toolkit (30 profiles, Lassa first). Bacterial typing (7-gene MLST, cgMLST/wgMLST, in silico MLVA, bacterial
source attribution) is **out of scope** and is not claimed. `amrfinder-summary` reads AMRFinder output for bacterial context only. "DAVT" in this repository
is the data-warehouse hand-off layer (`genosuv/davt/`), not a separate analytics package.

| Analytic | Question answered | Command(s) | Status |
|---|---|---|---|
| Read QC, assembly, mapping, coverage | Is this genome reliable enough to act on? | `consensus-qc`, `sample-stats`, `run-yield`, `partial-genome`, `denovo-*`, `consensus-iupac` | built |
| Lineage / clade assignment | What is it; known variant of concern? | `lineage`, `nextclade-merge`, `lineage-merge`, `lineage-concordance` | built (Pangolin not wired; Lassa lineages need a curated panel) |
| SNP distances and clustering | Are these cases linked? | `cluster`, cluster-growth panel | built |
| **Cluster rule-in / rule-out against a clock** | Are these two cases close enough, for the days between them, to be one chain, and is that closeness rare here? | `cluster-link` | **new** |
| **Reference-free distance (split k-mer, SKA-style)** | How different are these isolates with no good reference or alignment? | `cluster-kmer` | **new** |
| In-silico AMR / target screening | Does it carry resistance or escape markers? | `amr`, `amrfinder-summary`, `posmap`, `fetch-catalogue` | built (catalogues for HIV-1, SARS-CoV-2, HBV only) |
| Descriptive phylogenetics, dashboards | What is circulating, how does it relate to history? | `auspice`, `dashboard`, `tree-input`, `report` | built |
| Dated trees, clock | When did it start; is there a clock? | `clock-signal`, `treetime-summary` | built |
| Bayesian phylodynamics, birth-death | Rt, origin date, growth from sequences | `beast-run`, `bdsky`, `beast-summary` | built; needs BEAST2 installed |
| Rt with delay and serial-interval uncertainty, nowcast, anomaly, SEIR | How fast is it spreading; is a signal real? | `epi-models`, `epi-rt`, `epi-nowcast`, `epi-anomaly`, `epi-seir` | built |
| Transmission tree reconstruction | Who infected whom? | `transmission-run` | built (hypothesis only; needs R) |
| **Superspreading** | Do a few cases cause most onward spread? | `transmission-superspread` | **new** |
| Phylogeography, discrete traits, continuous dispersal | Where from; which places are sources? | `phylogeo`, `beast-run` (DTA), dispersal panel | built |
| **Importation counting** | How many separate introductions into this place, how big, how much is local spread? | `epi-importation` | **new** |
| Adaptive sampling | Where should the next sequencing capacity go? | `epi-sampling-plan` | **new** |
| **Sampling completeness / unseen diversity** | How much circulating diversity have we missed; what share of cases is sequenced? | `epi-completeness`, `partial-genome` | **new** |
| Wastewater deconvolution | Which lineages are in the community, without clinical bias? | `wastewater-deconvolve`, `wastewater-check` | built |
| **Fusion with outside signals** | Does a syndromic, mobility, search, wastewater or animal series lead the genomic one, and by how long? | `epi-signal-lag` | **new** |
| Immune-escape / phenotype prediction | Will this change affect antibodies, vaccine match or T-cell epitopes? | `vaccine-match`, `epitope-predict`, `glyco-scan`, `dn-ds`, variant-scoring panel | built; language-model scores are a ranking, not evidence |
| Lineage growth advantage | Which lineage is gaining share? | growth panel | built; a share of what was sequenced, not a growth rate |
| Forecasting | What next? | `forecast` | built; compared with a naive baseline |
| Data hand-off | Join with case data and publish | `davt-export`, `fhir-export`, `submit-package` | built |

## Not covered, on purpose

- Bacterial typing: 7-gene MLST, cgMLST, wgMLST, hqSNP against a bacterial reference, in silico MLVA, probabilistic source attribution for foodborne outbreaks.
  A viral toolkit does not hold these schemes or databases.
- Joint Bayesian phylodynamics on a laptop (Delphy) and graph-neural phylogeny-to-epidemiology inference (STEPHY): external research tools, not reimplemented.
- Pangolin and Freyja themselves: GenoSuv has its own k-mer lineage screen and wastewater deconvolver and does not claim equivalence.

## Caveats that apply to the new commands

Each new command states in its output what it does not know. None has been validated on real outbreak data; all are tested against planted truth
(`tests/test_coverage_analytics.py`). The substitution rate for `cluster-link` has no default on purpose. `epi-sampling-plan` weights are settings, not
fitted, and nothing yet shows the plan finds variants sooner than proportional sampling.
