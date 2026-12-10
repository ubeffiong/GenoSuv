# GenoSuv gap analysis and enhancement plan

Date: 2026-12-09. Scope: the whole repository, compared with 10 standard tools, 12 public pipelines and 20 publications that each cover one
or more things GenoSuv does.

## 0. How to read this, and how much to trust it

| Evidence level | Meaning |
|---|---|
| **V-repo** | I opened the file or ran the grep myself in this session. |
| **A-repo** | Reported by a read-only inventory agent (grep and reading, no pipeline run). Treat as a lead until re-checked. |
| **PMID** | The paper's title, journal and year were looked up in PubMed in this session. |
| **K** | Named from general knowledge of the tool. Its features here are summarised at a high level and were **not re-read** in this session. Check the tool's own documentation before quoting a comparison. |

Nothing here was benchmarked head to head. "Gap" means GenoSuv has no equivalent, has one that is not wired in, or has one that is not
validated; it is not a claim that GenoSuv is worse than the tool.

## 1. What GenoSuv is today (A-repo unless marked)

- About 41k lines of Python in about 130 modules, 127 CLI subcommands, a Nextflow workflow (`main.nf` plus 12 module files), a local
  dashboard (14 Python files, 12 JS packs) and 2,495 collected tests (142 files). Version 0.1.0, Alpha.
- 30 pathogen profiles (29 viruses and `other`). Every profile has reference accessions only; no sequences ship.
- Lassa-first. Real-read validation (research_plan Addendum 31) covers whole genomes for Lassa, DENV2/3, Ebola Makona, HCV, mumps G,
  rabies, RSV and influenza B; partial or low for nipah, polio, Sudan ebolavirus, CCHFV, norovirus and zika; targeted data only for mpox,
  West Nile and yellow fever; too little organism for HBV, HIV-1, MERS-CoV and HEV; no suitable run for marburg, rubella, RVFV, influenza A
  and chikungunya.
- Antiviral catalogues ship for three pathogens: HIV-1, SARS-CoV-2 and HBV (HBV added in this session: 76 draft rows, **V-repo**).
  None ships for Lassa, the primary pathogen.

## 2. The 10 standard tools

| Tool | Does | GenoSuv equivalent | Gap or risk | Basis |
|---|---|---|---|---|
| fastp | Read trimming and QC | `FASTP` process | Its outputs are not shown in the dashboard outside MultiQC (A-repo) | PMID 30423086 |
| minimap2 | Read mapping | `MAP_CONSENSUS` | Consensus caller is `bcftools call -mv -A`; the dashboard itself calls it unvalidated at low frequency; no IUPAC calling, no duplicate marking (A-repo) | PMID 29750242 |
| iVar | Amplicon primer trimming, consensus and intra-host variant calling | `samtools ampliconclip`, `ISNV`, `isnvmodel.py` | No ARTIC or iVar-style amplicon workflow; no head-to-head against iVar's iSNV calls | PMID 30621750 |
| Kraken 2 | Taxonomic read classification | `KRAKEN2`, `PATHOGEN_CALL`, `codetect` | Kraken outputs not shown outside `pathogen_calls.tsv`; never run on real reads at the Addendum 17 date (A-repo) | K |
| IQ-TREE 2 | Maximum-likelihood trees, ancestral states | `ALIGN_TREE`; pure-Python NJ fallback | Auspice tree is NJ not time-scaled when IQ-TREE is absent; tests skip without it (A-repo) | K |
| TreeTime | Dated trees, clock | `TREETIME`, `clock-signal` | Off by default; real-read run not shown (A-repo) | PMID 29340210 |
| HyPhy | Selection (FEL, MEME and more) | `GPC_SELECTION`, `selection.py` | RELAX, BUSTED, aBSREL, GARD planned in the model plan, not built; recombination confirmation is manual (A-repo) | PMID 31504749 |
| Nextclade | Clade assignment, mutation calls, QC | `NEXTCLADE_AUTO`, `NEXTCLADE`, `nextclade-merge` | Datasets exist for only some pathogens; no Nextclade QC fields in sample QC (model D1 unbuilt) | K |
| Pangolin | Lineage assignment | `lineagecall.py` k-mer screen; mentioned only | Not wired as a process; Lassa lineage I-VII depends on a user-curated panel; CLASV not wired (A-repo) | PMID 34527285 |
| MultiQC | One report across tools | `MULTIQC` process | Only part of the tool output reaches the dashboard (A-repo) | PMID 27312411 |

## 3. The 12 public pipelines

All entries are **K** unless a paper is cited. The point is the design feature each one has that GenoSuv lacks or has not proven.

| Pipeline | Notable features | GenoSuv status | Gap |
|---|---|---|---|
| nf-core/viralrecon | Illumina and Nanopore amplicon and metagenomic viral workflows, community-maintained, per-release CI on test data | Illumina reads only | No nanopore path; no continuous run of Nextflow in CI (`tests.yml` says "this workflow has never run", **V-repo**) |
| ncov2019-artic-nf | ARTIC primer-scheme workflow, nanopore and Illumina | Primer clipping with a BED | No ARTIC scheme handling, no nanopore |
| V-pipe (PMID 33471068) | Viral diversity, haplotype and low-frequency variant workflow, Snakemake | `ISNV`, `isnvmodel.py` | No local haplotype reconstruction; no cross-validation against V-pipe |
| IRMA (PMID 27737640 is its erratum entry) | Iterative assembly for variable viruses, influenza focus | Reference-guided consensus plus optional de novo | Reference-guided only for most paths; influenza A not validated on real reads |
| INSaFLU (PMID 29954441) | Web suite for influenza surveillance from reads | Profiles for influenza A and B | Influenza A has no suitable real run; no influenza-specific resistance reporting beyond the HCV/flu parser in `amrcatalog.py` |
| Genome Detective (PMID 30124794) | Automated virus identification and typing, web service | Kraken-based calls, Nextclade | No typing service; no automated novel-virus discovery |
| CZ ID (IDseq, PMID 33057676) | Cloud metagenomic detection and monitoring | `KRAKEN2`, negative-control audit | No cloud batch profile; no wastewater or One Health module (A-repo) |
| ViralFlow (PMID 35215811) | SARS-CoV-2 assembly, lineage assignment, intra-host variants | SARS-CoV-2 profile | Lineage assignment not wired; no like-for-like comparison |
| Nextstrain / Augur / Auspice (PMID 29790939) | Standard build, dating, export and visualisation | `AUSPICE_EXPORT` | Time-scaled tree only with TreeTime on; not compared with an Augur build |
| Bactopia (PMID 32753501) | Pipeline design reference: wide tool set, per-sample outputs, containers per tool | `AMRFINDER` for bacteria as context | Not a viral pipeline; useful as a model for per-tool containers and a "bring your own data" test set |
| civet (COG-UK) | Cluster investigation and report generation for local outbreak teams | `CLUSTERS`, cluster cards | No report that places a new local sample into global context automatically |
| TheiaCoV / Theiagen (PHA4GE-aligned) | Public-health workflows with submission-ready outputs | `SUBMISSION_PACKAGE` (ENA, Pathoplexus) | GISAID and GenBank/BioSample not covered (A-repo) |

## 4. The 20 publications

All verified in PubMed this session.

| # | Reference (PMID) | Relevant to | What it implies for GenoSuv |
|---|---|---|---|
| 1 | Cori et al., Am J Epidemiol 2013 (24043437) | Rt | `rt_cori` in `epimodels.py` follows it. Gap: no uncertainty from the serial interval; no Bayesian alternative (model D5) |
| 2 | Gostic et al., PLoS Comput Biol 2020 (33301457) | Rt practice | Calls for delay-adjusted, nowcast-aware Rt. GenoSuv has a nowcast but no joint check that Rt inputs were delay-adjusted |
| 3 | Campbell et al., BMC Bioinformatics 2018 (30343663) | outbreaker2 | Wrapped as an R script, labelled hypothesis only. No simulate-and-recover validation yet |
| 4 | Kosakovsky Pond et al., Mol Biol Evol 2018 (29401317) | HIV-TRACE clusters | Threshold-based clustering exists. Gap: no cluster growth and stability reporting across thresholds (model B8 unbuilt) |
| 5 | Andersen et al., Cell 2015 (26276630) | Lassa genomics | The Lassa reference study. Gap: lineage I-VII calls rely on a user-curated panel |
| 6 | Siddle et al., N Engl J Med 2018 (30332564) | Lassa Nigeria 2018 | Nigeria surveillance baseline. GenoSuv has no reproduction of its main findings as a regression test |
| 7 | Kafetzopoulou et al., Science 2019 (30606844) | Lassa Nigeria 2018 | Same. Metagenomic path (Kraken) not tested against this dataset |
| 8 | Inzaule et al., Lancet Infect Dis 2021 (33587898) | African genomic surveillance | Lists capacity and sharing barriers: offline and low-bandwidth operation, data sharing rules. GenoSuv has an offline profile; no cloud profile |
| 9 | Chen et al., Bioinformatics 2022 (34954792) | CoV-Spectrum | Interactive variant and lineage query on shared data. GenoSuv's lineage pack is the nearest equivalent, but only on local data |
| 10 | Tzou et al., Viruses 2020 (32916958) | CoV-RDB | Source GenoSuv already parses for SARS-CoV-2 |
| 11 | Turakhia et al., Nat Genet 2021 (33972780) | UShER placement | Placing new genomes onto a large reference tree. GenoSuv rebuilds trees from scratch each run; no incremental placement |
| 12 | Sanderson, eLife 2022 (36377483) | Taxonium | Browser tree view at scale. GenoSuv's tree panel is not benchmarked on large trees |
| 13 | Shu & McCauley, Euro Surveill 2017 (28382917) | GISAID | Data-sharing norm. Not covered by `submission_pkg.py` (A-repo) |
| 14 | Suchard et al., Virus Evol 2018 (29942656) | BEAST 1.10 | Skygrid and DTA implemented. Bayes factor for DTA not implemented (`beast_dta.py`, A-repo) |
| 15 | Bouckaert et al., PLoS Comput Biol 2019 (30958812) | BEAST 2 | BDSKY support added in this session; XML not run against BEAST2 (V-repo) |
| 16 | Quick et al., Nat Protoc 2017 (28538739) | Multiplex amplicon method | The basis of the ARTIC schemes. No scheme handling |
| 17 | Di Tommaso et al., Nat Biotechnol 2017 (28398311) | Nextflow | GenoSuv relies on it. Its guidance on resumability and pinned images is not fully followed: no image digest pinned (A-repo) |
| 18 | Ewels et al., Nat Biotechnol 2020 (32055031) | nf-core | Standards GenoSuv does not meet: schema-validated parameters, per-release CI, published test profile that runs in CI |
| 19 | Mölder et al., F1000Res 2021 (34035898) | Snakemake | Reproducibility norms: lock files and environment pinning. GenoSuv has no Python lock file (A-repo) |
| 20 | Grubaugh et al., Genome Biol 2019 (30621750) | PrimalSeq and iVar | Amplicon sequencing with replicate-based variant calling. GenoSuv has no replicate-based iSNV filter |

## 5. Findings inside the repository

### 5.1 Verified here (V-repo)

- **Wheel install cannot run the workflow.** `pyproject.toml` ships only `processes.nf` and `extras.nf` from `workflows/modules/` and only
  `Params.groovy` from `workflows/lib/`, while `main.nf` includes `amr.nf`, `amrfinder.nf`, `assembly.nf`, `dashboard.nf`, `davt.nf`,
  `epimodels.nf`, `phylodyn.nf`, `posmap.nf`, `publish.nf` and `study.nf`. A non-editable install therefore cannot resolve the includes.
- **CI has never run.** `.github/workflows/tests.yml` says so in its header and covers pytest only, not Nextflow or containers.
- **Documents disagree with the code.** `README.md` says about 290 fast tests (2,495 collected) and that only Lassa has run on real data
  (Addendum 31 says many pathogens have).
- **Ten separate Wilson-interval functions** under `genosuv/` (`def wilson` / `def _wilson`).
- **Two disclosure floors.** `export.py` sets `MIN_K = 3`; the A-repo report says the dashboard floor is 2. A person exporting and
  a person viewing the dashboard are held to different limits.
- **No catalogue for Lassa.** Catalogues ship only for hbv, hiv-1 and sars-cov-2.

### 5.2 Reported by the inventory (A-repo, re-check before acting)

- **CLI features with no workflow process:** epi-rt, epi-nowcast, epi-seir, epi-anomaly, bdsky*, beast-input/xml/summary,
  transmission-prepare/summary, serial-interval, variant-outcome, cohort, lineage-concordance, fhir-export, submission-table,
  vaccine-match, fetch-catalogue and others. Some run indirectly inside a wrapper command; check `pipeline_steps.py` and `stepmap.py`.
- **Workflow output with no dashboard panel:** `06_nextclade`, `12_surveillance`, `13_exports`, `17_assay_targets`, `18_auspice`,
  `25_denovo`, `27_quarto`, `28_submission`.
- **A dashboard fallback reads `01_demux/demux_stats.tsv`** while the workflow publishes `01_fastq`.
- **Duplicated logic.** Newick parsing in five places, TSV readers in nine, TSV writers in nine, date parsing in about eleven, SNP distance
  in four, k-anonymity in four with different thresholds.
- **Lassa coupling.** 63 modules mention Lassa; the workflow still names `lasv_refs` and `ref_gpc`; the default pathogen is `lassa`;
  outcome, negatives and AMR panels assume the Lassa pilot's metadata (Ct, PCR result, outcome).
- **Optional tools with no fallback:** IQ-TREE/mafft, TreeTime, HyPhy, BEAST/BEAGLE, R, SPAdes/MEGAHIT, mhcflurry, AMRFinder. Tests skip
  when absent; failure behaviour in a real run is unverified.
- **Config in several places:** `nextflow.config` (about 241 assignments), `Params.validateBooleans`, `tool_params.py`, `workflowreq.py`,
  generated JSON, `configs/params_261031.json`, `stepmap.py`, generated `help.json`.
- **Hard "not implemented":** DTA Bayes factor, IUPAC and duplicate marking in the consensus, image digests and Python lock file,
  Undetermined FASTQ in demux, CLASV retraining, an `/api/browse` that accepts any path, transmission timing settings that are placeholders.
- **No code found for:** wastewater or One Health, nanopore, GISAID or GenBank submission, cloud-batch profile, PDF export beyond Quarto.
- **Real-data tests skip on any machine without the Lassa pilot folder**, including CI.

## 6. Gap register

Priority: **P0** breaks a user or misleads, **P1** blocks credibility or reuse, **P2** missing capability, **P3** science depth.

| ID | Gap | Evidence | Priority |
|---|---|---|---|
| G1 | Wheel install cannot run the workflow | V-repo | P0 |
| G2 | README and docs state wrong test count and validation scope | V-repo | P0 |
| G3 | Two different k-anonymity floors | V-repo / A-repo | P0 |
| G4 | `/api/browse` accepts any path | A-repo | P0 |
| G5 | CI has never run and covers no Nextflow, no container, no real-data smoke | V-repo | P1 |
| G6 | No image digests, no Python lock file | A-repo | P1 |
| G7 | Duplicated primitives (Wilson, Newick, dates, TSV, distance) | V-repo (Wilson) / A-repo | P1 |
| G8 | CLI features with no workflow process, and workflow outputs with no dashboard consumer | A-repo | P1 |
| G9 | No head-to-head benchmark against any reference pipeline | none found | P1 |
| G10 | Real-read validation missing or partial for roughly 18 profiles (count from Addendum 31 as the agent read it) | A-repo | P1 |
| G11 | No Lassa antiviral catalogue; 11 pathogens have no sourced rows | V-repo | P2 |
| G12 | No Pangolin, CLASV or Nextclade-QC wiring | A-repo | P2 |
| G13 | No amplicon-scheme (ARTIC) or nanopore path | A-repo | P2 |
| G14 | No GISAID or GenBank submission package | A-repo | P2 |
| G15 | No cloud-batch profile; hpc output never run on a cluster | A-repo | P2 |
| G16 | No wastewater or One Health module | A-repo | P2 |
| G17 | No incremental tree placement (UShER-like) | publication 11 | P2 |
| G18 | No replicate-based iSNV filtering or haplotype reconstruction | iVar, V-pipe | P2 |
| G19 | Consensus caller unvalidated at low frequency; no IUPAC calling or duplicate marking | A-repo | P2 |
| G20 | Selection suite beyond FEL/MEME, recombination breakpoints, DTA Bayes factor, BDSKY run check | A-repo / V-repo | P3 |
| G21 | Transmission-tree and Rt models not validated by simulate-and-recover | A-repo | P3 |
| G22 | Lassa-specific names and defaults hard-coded across the workflow | A-repo | P2 |

## 7. Enhancement plan

Each item lists the gap it closes (G#), what to build, and how to know it is done.

### Phase 0: stop misleading people (days)

1. **Fix wheel packaging (G1).** Ship every `workflows/modules/*.nf` and `workflows/lib/*.groovy`. Done when a test installs the built wheel
   into a clean directory and `nextflow -preview` resolves every include.
2. **Correct the documents (G2).** Generate the test count and the per-pathogen validation table from Addendum 31's data instead of typing
   them; fail a test if README and `docs/` disagree with the generated values.
3. **One disclosure floor (G3).** Move `MIN_K`, `pool_small`, `mask` into one module used by export, dashboard and DAVT; the
   floor becomes a single constant. Done when a test proves identical suppression for the same table through all three paths.
4. **Restrict `/api/browse` (G4).** Allow only the run root and user-chosen roots; test path traversal.

### Phase 1: make it reproducible and single-sourced (weeks)

5. **CI that runs (G5).** Run the workflow's test profile under Nextflow on a tiny synthetic input, build and smoke-test the container,
   run the dashboard checks (`check_dashboard.js`, `ui_smoke.py`). Fix the "never run" header once it has run.
6. **Pin what runs (G6).** Container digests, a Python lock file, tool versions recorded in `params_used.json`.
7. **Core primitives package (G7).** One `genosuv/core/` with Wilson, Newick, dates, TSV and SNP distance; each existing copy becomes an import.
   Done when a grep for the duplicated function names finds one definition and the tests still pass.
8. **Close the silos (G8).** For each CLI-only feature either add a Nextflow process, mark it "interactive only" in the stage registry,
   or delete it. For each published directory without a consumer, add a panel or a download link. Drive the dashboard's list of
   directories from the stage registry, not a hard-coded set.

### Phase 2: prove it against others (weeks)

9. **Benchmark harness (G9).** One public dataset per class (Illumina amplicon SARS-CoV-2, Lassa Nigeria reads from the 2018 papers,
   influenza, a segmented virus). Run GenoSuv and the closest reference pipeline (viralrecon, V-pipe, INSaFLU, ViralFlow), then report
   consensus agreement, variant concordance, lineage concordance and runtime in one table. Keep any result that disagrees visible.
10. **Real-read validation for the weak profiles (G10).** Extend the Addendum 31 harness so a pathogen moves from "profile only" to
    "validated" only when it passes fixed criteria (completeness, lineage concordance, a negative control). Publish the status in the profile JSON.

### Phase 3: capability gaps (months)

11. **Lineage tools (G12).** Wire Pangolin for SARS-CoV-2, CLASV or a documented Lassa panel for Lassa, and Nextclade QC fields in sample QC.
12. **Amplicon and nanopore (G13, G18, G19).** ARTIC-style scheme handling and a nanopore branch; replicate-aware iSNV filtering; IUPAC
    calling and duplicate marking; benchmark the consensus caller against iVar and the reference pipelines at low frequency.
13. **Submission (G14).** GISAID and GenBank/BioSample metadata packages beside the existing ENA and Pathoplexus ones; never upload.
14. **Scale and cloud (G15, G17).** An AWS Batch or Google Batch profile, a cluster run recorded as a test, and an incremental tree placement step.
15. **Wastewater and One Health (G16).** Start with a documented design: lineage deconvolution inputs, normalisation, metadata. Build only
    after the design is reviewed, since the repo has nothing to extend.
16. **Decouple from Lassa (G22).** Rename `lasv_refs` and `ref_gpc` to pathogen-neutral parameters with deprecation aliases; make the outcome,
    negatives and AMR panels read a declared metadata schema rather than assuming the Lassa pilot's fields.
17. **Lassa and other antiviral catalogues (G11).** For Lassa, build from sources you supply; HBV is the template. The builder
    (`tools/build_literature_catalogue.py`) already enforces quotes. Search for the others is blocked in this environment, so these need
    files or PMC IDs supplied by you.

### Phase 4: science depth (months)

18. **Selection and recombination (G20).** RELAX, BUSTED, aBSREL, GARD; DTA Bayes factors; run the BDSKY XML against BEAST2 and record the result.
19. **Validate the transmission and Rt models (G21).** Simulate-and-recover tests with planted truth for outbreaker2 and TransPhylo wrappers
    and for `rt_cori`, with calibration checks, before any output loses the "hypothesis only" label.

### Order and dependencies

P0 items are independent and can start now. Items 5 and 6 should finish before items 9 and 10, so the benchmarks are reproducible. Item 7
should finish before items 8 and 16, because both touch the same code. Item 17 depends on you supplying sources.

## 8. What I would not claim

- That GenoSuv is better or worse than any tool listed; no comparison was run.
- That the tool and pipeline feature descriptions marked K are current. They are summaries from general knowledge.
- That every A-repo item is true. The inventory agent did not run the pipeline; confirm each item when you pick it up.

### G11 status (2026-12-10)

Sourced draft antiviral drug-target catalogues now ship, built by `tools/build_literature_catalogue.py` from open-access PMC full text (NCBI E-utilities; no search tool refused any topic). Every row carries a verbatim quote that the build checks against the paper. All rows are `draft`; none is reviewed. Rows: lassa 3, mpox 14, rsv 21, hev 3, ebola 3, mers-cov 7, rvfv 9, poliovirus 1, influenza-a 11 (hbv 76 unchanged). Lassa is thin because the open literature names few substitutions with a stated drug effect (LHF-535, casticin). Not covered, nothing found in open full text that states a substitution with a drug effect: marburg, cchfv, nipah, influenza-b. Poliovirus has one row read from a table. These are where-to-look lists with numbering that differs by paper, not interpretation tables.

## 9. Status of the gap register (2026-12-10)

Read this with section 0: "closed" means the code and a test exist and the test passed in a targeted run. It does not mean the pipeline was
run on real data, or that anything ran on GitHub Actions or a cloud account. A single clean run of the whole test suite after all of these
changes had **not** been completed when this table was written; do not read any row as covered by one.

| Gap | Status | Evidence and what is still missing |
|---|---|---|
| G1 wheel install | Closed | `[tool.setuptools.packages.find]` plus package data; `tests/test_packaging.py` (fast regression test, slow wheel test, data-folder guard). A subpackage bug was found and fixed. |
| G2 wrong test counts and validation scope | Closed | `tools/gen_facts.py` writes the README facts; `tests/test_docs_facts.py`; validation tiers come from `genosuv/data/validation_records.json`. |
| G3 two k floors | Closed | One rule in `genosuv/disclosure.py`; `tests/test_disclosure.py`. |
| G4 `/api/browse` any path | Closed | `genosuv/pathguard.py`, used by the web endpoints; `tests/test_pathguard.py` (13 pass, 2 skipped). |
| G5 CI never ran | Partly closed | Slow wheel test step, browser job and workflow smoke job added to `.github/workflows/tests.yml`. **None has run on GitHub.** |
| G6 no image digests or lock file | Partly closed | Handled by another session (`genosuv repro`, lock file). Not reviewed or verified by me; image digests not confirmed. |
| G7 duplicated primitives | Partly closed | Wilson and TSV reading are single-sourced (`genosuv/core/tsv.py`, `tests/test_core_primitives.py`, `tests/test_one_wilson.py`). Newick, ISO-date and pairwise-distance helpers are now audited: one Newick parser (`genosuv/core/newick.py`, re-exported by `phylo`), one ISO date reader (`core/dates.py`, five wrappers) and one ACGT pairwise distance (`core/distance.py`, used by `genomes` and `evolution`). A guard in `tests/test_core_primitives.py` fails on a new copy. **Kept on purpose, with reasons in the test's allowlists:** `studyio.parse_newick` (lossless dict reader that keeps raw labels and lengths and raises `StudyInputError`), the date readers in `context.py` (partial dates), `dashboard/outcomes.py` (four formats), `metadata.py` (day-first, Excel serials, notes), the independent `davt/reference.py`, and `distances.py` (a vectorised numpy form, not a copy). Not unified: inline `fromisoformat(x[:10])` calls inside larger functions (`serialint`, `export`, `vaccinematch`, `outcomes`) and the NEXUS-tree extractors in `studyio` and `transmission`, which differ in what they return. |
| G8 silos | Partly closed | `tests/test_no_silos.py` checks published folders against readers with a reasoned allowlist. The reverse direction is now tested: every command from `commandcatalog.build()` is either called by a workflow process (`genosuv <command>` in `workflows/*.nf`) or listed in `CLI_ONLY` with a reason. Interactive and operational commands, harnesses, DAVT tooling, human-in-the-loop curation and commands wrapped by a stage command (`beast-run`, `transmission-run`, `denovo-run`, `epi-models`) are legitimately CLI-only. **CLI-only analysis commands with no workflow process that remain:** bdsky, bdsky-prepare, bdsky-summarise, codetect, cohort, ct-mismatch, epitope-summary, federated-summary, fhir-export, haplotype-check, lineage-concordance, lineage-regions, serial-interval, submission-table, training-table, variant-outcome, vaccine-match. No Nextflow process was added for them. The README's "workflow output with no dashboard panel" list was not re-checked. |
| G9 no head-to-head benchmark | Partly closed | Harness, dataset definitions and `docs/BENCHMARKING.md`, plus a first real comparison (2026-12-10) on public SRA reads: SARS-CoV-2 against nf-core/viralrecon 3.0.0 (4 samples, identity 0.9999 after projection, Nextclade label agrees 4 of 4) and Lassa against a reference-style workflow that shares tools with GenoSuv (weak evidence). Only the QC stages of GenoSuv ran, not the whole pipeline; viralrecon was not run on Lassa; V-pipe, INSaFLU and ViralFlow were not run; there is no truth set, so this is concordance, not accuracy. |
| Partial-genome report and low-depth sensitivity (`partial-genome`), run yield (`run-yield`) | Built | Reads the mapping statistics, changes no gate. On the Lassa run 261031 a lower depth gate would not rescue the data. |
| Input auto-repair (`repair`), plain-language file errors, pasted-path cleanup | Built | Lossless fixes go to a corrected copy with a log; ambiguous problems are reported, never guessed. Tested on synthetic files only. |
| G10 real-read validation | Blocked | Needs real reads and truth sets that were not supplied. Nothing is `validated`. |
| G10 real-read validation (third pass, 2026-12-10) | Measurable now; still not validated | Lineage labels now come from the lineage tool (Pangolin / CLASV) with a `label_source`, falling back to the group label only when no tool ran. "Agree" is exact match (gated); parent/child compatibility is reported separately and never gates. On 7 public SARS-CoV-2 ARTIC runs the repo's own code gives tier `reads_pass`, written to `validation_records.json`: whole genome met, exact lineage agreement 6 of 7 (86%, below 90%; parent/child 7 of 7), negative control clean but marked external (another lab). Missing: more labelled runs or a lower miss rate, a same-run no-template control, an independent truth set. |
| Real Nextflow runs of the new stages (2026-12-10) | Partly run | On Nextflow without containers: MAP_CONSENSUS with duplicate marking, HAPLOTYPE_LINK (contig and BAM assumptions held; no sample had two minority sites, so no pair was tested), Pangolin and CLASV, and every non-Docker stage on public Lassa and SARS-CoV-2 runs. Two real bugs found and fixed: no `isnv_calls.tsv` when there are no minority alleles; one NaN panel crashed the dashboard. Not run: PLACE, docker/apptainer profiles, cloud profiles; TreeTime, BEAST, TransPhylo and phylogeography ran but had no dates or places to analyse. |
| G16 wastewater deconvolution (revision 3) | Validated on simulation only | Three earlier runs failed (coverage 0.893, 0.667; kept in the record history). Revision 3 chose a two-stage bootstrap on development seeds 100-199 by a rule fixed in advance, then ran once on a fresh hold-out seed (31337): all criteria met, coverage 0.975, false positives 0.026. Conservative interval; simulator's own error model; a novel lineage carrying signature alleles still produces false positives (64% of replicates in that unsimulated-by-gate scenario). No real wastewater data yet. |
| G11 antiviral catalogues | Partly closed | Draft sourced rows for HBV and nine more pathogens, every row with a quote verified against open-access full text. All rows are `draft`, none reviewed. No rows for marburg, cchfv, nipah or influenza-b. The poliovirus row came from a table and needs a human check. |
| G12 Pangolin, CLASV, Nextclade QC | Partly closed | Nextclade per-rule QC is wired through to the dashboard (`tests/test_nextclade_rules.py`). Pangolin and CLASV were not added. |
| G13 ARTIC and nanopore | Partly closed | Primer-scheme loader checked against real ARTIC scheme files; nanopore read filter and a `map-ont` mapping path tested on **synthetic reads only**. No consensus caller for nanopore, no real nanopore data. |
| G14 submission packages | Partly closed | NCBI BioSample and GenBank files from documented columns (`genosuv/submission_ncbi.py`). GISAID columns could not be read and are **not** implemented. Never uploads. |
| G15 cloud profiles | Partly closed | Settings checked against Nextflow's published docs (`docs/CLOUD.md`). **Never run on a cloud account.** |
| G16 wastewater | Partly built, validation failed on simulation | `genosuv/wastewater.py`, `genosuv wastewater-deconvolve`. Interval method revised after the second failure (error-corrected parametric bootstrap over reads); the re-run with seed 777 FAILED coverage again (0.667 vs 0.90, worse). Revision 3 (two-stage bootstrap interval chosen on development seeds 100-199, one hold-out run on seed 31337) PASSED all criteria C1-C7 on simulation (coverage 0.975, false positives 0.026); status validated_on_simulation, not validated on real data. Failed three times before it: false positives 0.054 (original gates), then after a `min_reads` gate revision coverage 0.893 vs 0.90. No real data, no normalisation, no sample metadata, no pack. See `docs/design_wastewater.md`. |
| G17 incremental placement | Partly closed | Parsimony placement (`genosuv/placement.py`) tested against an independent oracle and on simulated data. The Nextflow process `PLACE` has never run. It is not UShER and not likelihood. |
| G18 replicate iSNV filter, haplotypes | Partly closed | Replicate filter done (`tests/test_isnv_replicates.py`). Read-backed linkage of minority variants added (`genosuv/haplotype.py`, `genosuv haplotype-link`, default-off `HAPLOTYPE_LINK` step, evolution-pack panel; `tests/test_haplotype.py`): linked, exclusive or untestable pairs, validated on simulation only (`haplotype_linkage` in `genosuv/data/model_validation.json`). **Not haplotype assembly**; the process has never run in Nextflow and nothing was run on real reads. |
| G19 IUPAC calling, duplicate marking | Open | Not started: it changes the shell consensus step, which cannot be run here. |
| G20 selection suite, recombination, DTA Bayes factors, BDSKY | Partly closed | BUSTED, aBSREL, RELAX and GARD parsers and a default-off process. HyPhy field names are **unverified** against a real run; DTA Bayes factors skipped; BDSKY XML never run through BEAST2. |
| G21 Rt and transmission validation | Partly closed | `rt_cori` validated on simulation only (`genosuv/data/model_validation.json`). outbreaker2 and TransPhylo wrappers are `not_run`. |
| G22 Lassa names hard-coded | Partly closed | `ref_gpc` renamed to `ref_protein` with a deprecation alias (`tests/test_param_aliases.py`). Audited: 87 source files name Lassa, LASV, GPC or CLASV; each is listed with a reason in `tests/test_no_lassa_hardcoding.py`, and a new file that names them fails the test. **Fixed to follow the profile (Lassa output unchanged):** the PCR-negative pack's visible text now uses the profile's short name instead of "LASV" (call codes untouched); the quarto report title for `10_gpc` and the transmission caveat no longer say GPC or Lassa for another pathogen; `variant-outcome`, `lineage-concordance` and the outcomes panel used segment "S" as the risk-set or comparison segment, which dropped every genome of a single-segment pathogen (segment "G"), and now use the profile's primary segment. **Remaining, not fixed:** the sample table's `ct_gpc` and `ct_l` columns and the Ct-target panels, audit and DAVT contract that assume them; the PCR-negative pack's JavaScript axis labels and its interpretation text (still say LASV); `lineagecall` default clinical region "GPC"; the `GPC*` process names, `10_gpc` and `gpc_*.tsv` file names; `--lasv_refs`/`refs/lasv_refs.fasta` as the wizard's and `study.nf`'s internal name; the "LASV references (S and L)" step text and the main.nf header comment; `gpc` as a command name. |

Things that need your input or a real run, in order of value: real sequencing reads with truth for G10; a cloud account for G15; a nanopore
run for G13; a human review of the draft catalogue rows for G11; a push to GitHub to see whether the CI jobs in G5 pass.

### G10 with the Lassa run 261031 (2026-12-10)

The run on this computer (193 samples, 391 FASTQ files) was read to see whether it could add real-read evidence for Lassa. It cannot, and the
reason is in the data, not in the pipeline. `genosuv run-yield` on its results reports: 2,354,996 reads in total (median 8,438 per sample), every
sample under 100,000 reads, a median of 0.00% of reads mapping to the Lassa panel (9 samples reach 1%), and no sample with a segment at 90% of
positions covered at 10x. The demultiplexer's own progress file shows 1,964,753 reads for the whole run. So genome QC gives FAIL for every
sample on S and for most on L, which is what the data supports. Three of the four conditions for the `validated` tier are therefore not met by
this run: no whole-genome PASS, no negative control (the negatives audit says "no_negative_control_available"), and no external lineage label
(Nextclade has no Lassa dataset in its current index; CLASV was not run). `genosuv/data/validation_records.json` is therefore unchanged and the
Lassa label stays at "whole genomes recovered from real reads; lineage and negative control not yet checked", which rests on the earlier public-read
runs, not on this one. What would help: a run (or re-sequencing) with enough reads per sample, a no-template control on the plate, and a lineage
caller that accepts Lassa (CLASV). Why the run is so small was not investigated (a short run, low-titre collections, a capture problem and a
copy of only part of the BCL data look the same from the results).
