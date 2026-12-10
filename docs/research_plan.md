# Lassa Fever Run 261031 (NS500300_0008) — Bioinformatics Research Plan

## Context
IHVN sequenced a Lassa fever (LF) batch and wants every relevant bioinformatics research avenue, plus an honest view of which of the field's named gaps (the two pasted analyses) this dataset can actually address. I inspected the run folder read-only; the plan below is grounded in what is really there, not generic.

## What the data actually is (verified from the folder)
- **Raw run only**: BCL (`.bcl.bgzf`) + InterOp, **no FASTQs/BAMs/consensus yet**. Step 0 is demultiplexing.
- NextSeq 500 (NS500300), flowcell HV7NWBGY2, 2x145 + 2x10 UDI, completed as planned; cluster density 317 K/mm², 69.6% PF, ~175 Gb yield.
- **Library prep: "ILMN Rapid RNA Prep with Enrichment"** (probe-capture). Consequence: good for LASV consensus genomes and for any pathogen *on the capture panel*; **not** unbiased metagenomics and **not** a host transcriptome. Panel identity must be confirmed (Illumina VSP / custom LASV / other).
- Metadata (`Lassa_Seq_metadata.xlsx`, 190 unique samples): **136 PCR-positive, 54 PCR-negative**; states Bauchi 140, Taraba 34, Gombe 11, Plateau 5; 31 LGAs (Toro 53, Bauchi 30, Ganjuwa 16, Tafawa Balewa 12, Kirfi 12, Jalingo 10); collections Nov 2021 – Mar 2026 (IDs ATBU/MOGID/LF/21–26); age/sex mostly complete.
- Positives: GPC Ct 17.6–33.2 (median 23.0), L Ct 15.5–36.0 → mostly high-titre, favourable for full genomes. Ct recorded only for positives.
- Outcome: positives Dead 39 / Alive 15 / Unknown 82; **negatives Dead 28 / Alive 26** (outcome known for all 54; 52% fatal — a striking, unexplained signal).
- Dates: onset present for 130/190 (29 of the 54 negatives); collection 173/190.

## Data-quality issues to fix before analysis (blockers)
1. **SampleSheet cycle mismatch**: `OverrideCycles Y151;I10;I10;Y151` vs run actually 145 cycles → must be `Y145;I10;I10;Y145` or BCL Convert will fail/mis-trim.
2. **ID reconciliation**: sample sheet has ~196 unique IDs (truncated to the numeric tail, e.g. `54`, `057`, `1332_A`) vs 190 in metadata; ~8 metadata IDs absent from the sheet and ~6 sheet IDs absent from metadata (e.g. `60`, `4277`, `3285`, `3990`, `751`); one duplicate metadata ID (`…/25/8250`); the sheet contains two data blocks (BCLConvert + a cloud/second section). Build a validated sample-ID crosswalk (sheet ↔ metadata ↔ lab ID).
3. Confirm negatives have no negative-control/ NTC wells (none identifiable in the sheet) — needed for any "detected" call.
4. Missing metadata: 82 positives with unknown outcome, ~60 missing onset, no Ct for negatives, no treatment (ribavirin), HCW/exposure, residence ward, clinical features of the negatives.

## Which pasted-gap claims this data can / cannot address
| Gap | Verdict | Why |
|---|---|---|
| Geographic blind spots (7 countries w/o data) | **No** | Nigeria-only. But **sub-national** blind spot **Yes**: Bauchi/Taraba/Gombe/Plateau (NE/N-central) are far less represented than Edo/Ondo/Ebonyi. |
| Under-characterised lineages I & VI | **Possible, uncertain** | Lineage I is historically Jos/Plateau (5 Plateau samples = candidate lineage I, check first). Lineage VI is rodent-linked in the south — unlikely here. Bauchi/Taraba/Gombe lineage unknown until called; expect II/III, possibly divergent sublineages. |
| Cross-lineage epitope/GPC mutational maps | **Partial** | Large, well-metadata'd Nigerian GPC set from the NE → strong for lineages present; cannot give *pan-lineage* maps alone; combine with public sequences. In-silico coverage vs vaccine inserts/mAb epitopes only (no wet-lab escape data). |
| Host–pathogen multi-omics (transcriptomics/proteomics) | **No (largely)** | Capture enrichment removes the host transcriptome; no proteomics. Only host-genetics if re-consented. Don't claim it. |
| Aetiology of LASV-negative febrile illness | **Partial** | 54 negatives are real; but capture panel limits to panel targets. Re-prep (total RNA mNGS) needed for open-ended discovery. |
| Diagnostic assay vs circulating diversity | **Yes (strongest)** | Positives with Ct (GPC+L) + genomes → primer/probe mismatch vs Ct; negatives to check false-negative possibility. |
| Burden, therapeutics, CoP, vaccine acceptance, sequelae | **No** | Need serosurveys/trials/social science. |

## Research workstreams (ordered by value/feasibility)
**A. Genomic characterisation & lineage (foundation)** — demux → fastp → host depletion → map to multi-lineage LASV refs (S+L) → iVar/ivar-free capture-aware consensus (depth≥10×) → Nextclade LASV S/L/GPC datasets + CLASV → MAFFT → IQ-TREE2 → TreeTime. Output: lineage/sublineage per sample, completeness table, novel/divergent clusters, first NE-Nigeria genomic baseline (pre-vaccine).

**B. Diagnostic-gap / in-silico assay evaluation (highest translational value)** — map primers/probes of assays used in NCDC network (Altona RealStar, GPC/L assays used at ATBU — the metadata names *GPC* and *L* targets) onto consensus genomes; mismatch counts/positions (3′-weighted); regress mismatch burden vs GPC/L Ct and GPC–L Ct discordance; flag samples with GPC vs L Ct divergence as probable mismatch cases; re-examine negatives with LASV reads.

**C. Negative-cohort analysis (54 samples)** — (1) LASV read recovery in negatives (low-level/divergent LASV missed by PCR); (2) detection of other panel pathogens with pre-registered thresholds (RPM, breadth, control-adjusted) — requires NTC/extraction blanks; (3) describe the 28 deaths vs 26 survivors among negatives (hospital referral bias; flag, don't over-interpret); (4) decide on re-prep with unbiased mNGS for unresolved negatives.

**D. Phylogeography & transmission** — BEAST X discrete trait (LGA/state), tMRCA, skygrid; spillover vs human-to-human using onset/collection dates (Toro, Bauchi, Ganjuwa clusters, year clusters 2022/2024). Needs onset dates (only 130/190) + contact data for serial-interval claims → framed as hypothesis-generating.

**E. Immunoinformatics / vaccine-coverage baseline** — GPC substitutions vs rVSVΔG-LASV-GPC (lineage IV) and ChAdOx1 inserts, mAb epitope classes (37.7H, 12.1F, 8.9F, arevirumab), N-glycan site gain/loss, HLA-agnostic T-cell conservation. Frame as pre-rollout coverage assessment.

**F. Intrahost diversity, reassortment, recombination** — only with both segments at adequate depth; capture bias acceptable for iSNV with caveats (≥100×, ≥3%, strand filter); S vs L tanglegram; validate recombination reads. Exploratory.

**G. Outcome associations (pilot)** — viral load (Ct), lineage/sublineage, GPC variants vs fatal outcome among the 54 positives with known outcome (small n → descriptive/Firth logistic, adjust age/sex/state; note survivorship/reporting bias).

**H. Infrastructure & data sharing** — containerised Nextflow pipeline (FASTQ→consensus→QC→lineage→primer-mismatch table), Nextstrain build for NE Nigeria, push lineage calls to the NCDC/SORMAS/DHIS2 line list, deposit in ENA/GenBank/Pathoplexus after ethics/ABS check.

## Complete catalogue of genomic-surveillance research possible with this data
Legend: ✅ doable now · ⚠️ doable with extra metadata/data · ❌ not with this data.

**1. Pathogen characterisation**
- ✅ Lineage/sublineage assignment (I–VII) per sample; novel/divergent cluster detection
- ✅ Full-genome S + L segment (GPC, NP, Z, L) variant catalogue; per-gene dN/dS, site-specific selection (FEL/MEME/FUBAR/BUSTED)
- ✅ Genome completeness/coverage vs Ct (viral-load–sequenceability relationship)
- ✅ Amino-acid substitution mapping, N-glycosylation sites, conserved/variable regions
- ⚠️ Intrahost iSNVs, minority variants, bottlenecks (capture data, needs depth)
- ⚠️ Reassortment (S vs L discordance) and recombination (needs both segments at good depth)
- ✅ Comparison with public sequences (NCBI/ENA/Pathoplexus) — context tree

**2. Molecular epidemiology / phylogenetics**
- ✅ ML and time-scaled trees; root-to-tip temporal signal; substitution rate; tMRCA per cluster
- ✅ Cluster definition by SNP-distance thresholds; transmission-cluster size/duration
- ✅ Phylogeography: state/LGA introductions, movement between Bauchi–Taraba–Gombe–Plateau (BEAST X/ discrete traits, TreeTime mugration)
- ✅ Phylodynamics: effective population size (skygrid), seasonality of lineages across 2021–2026
- ⚠️ Spillover vs human-to-human ratio (needs onset dates/contacts; 130/190 onset available)
- ⚠️ Serial interval/generation time bounds (needs tight epi linkage)
- ✅ Genomic-geographic risk mapping by LGA (hotspots: Toro, Bauchi, Ganjuwa, Kirfi, Tafawa Balewa, Jalingo); genetic-vs-geographic distance (Mantel test, isolation-by-distance)
- ✅ Temporal lineage turnover and persistence/endemicity (multi-year circulation within same LGA)

**3. Clinical / host–pathogen (descriptive)**
- ✅ Viral load (Ct) vs outcome, age, sex, state
- ✅ Genotype/lineage/GPC variant vs fatality (pilot, n≈54 with outcome)
- ✅ Age/sex-specific distribution (children vs adults — many paediatric cases)
- ⚠️ Delay onset→hospitalisation→collection and outcome (date-based)
- ❌ Host transcriptomics/proteomics (capture library); ⚠️ host genetics only with new consent

**4. Diagnostics & laboratory surveillance**
- ✅ In-silico primer/probe mismatch of all circulating assays vs consensus genomes
- ✅ GPC vs L Ct discordance as signal of target-site variation
- ✅ Detection of LASV reads in PCR-negatives (false-negative audit)
- ✅ Capture efficiency, on-target %, per-batch QC, library-prep/lab performance benchmarking
- ⚠️ Contamination/index-hopping and carry-over surveillance (needs NTCs)

**5. Differential diagnosis / co-infection surveillance (negatives, and positives)**
- ✅ Panel-limited detection of other viral/bacterial pathogens in 54 symptomatic negatives (and co-infections in positives)
- ⚠️ Open-ended pathogen discovery (needs unbiased mNGS libraries)
- ✅ Outcome comparison in negatives (28 dead/26 alive) as an under-recognised mortality signal

**6. Countermeasure surveillance**
- ✅ GPC coverage vs vaccine inserts (rVSVΔG-LASV-GPC, ChAdOx1) and mAb epitopes
- ✅ Antiviral/target-site variation (L polymerase — ribavirin/favipiravir-relevant residues, Z, NP exonuclease sites)
- ✅ T-cell epitope conservation/HLA-agnostic and common-Nigerian-HLA coverage
- ⚠️ Pre-/post-vaccine rollout baseline (the key time-bounded value)

**7. One Health**
- ⚠️ Human–rodent paired phylogenetics (needs rodent/environment sequences)
- ✅ Comparison of human genomes against public Mastomys/rodent LASV genomes to infer likely reservoir lineages

**8. Surveillance systems / public-health informatics**
- ✅ Sequencing turnaround-time and metadata-completeness audit (onset→collection→sequencing)
- ✅ Nextstrain NE-Nigeria build; auto-generated lineage/QC report to NCDC/state epidemiologists
- ✅ Integration of genomic results into SORMAS/DHIS2/line list
- ✅ Equity/capacity: Nigerian-led output, local pipeline capacity building
- ❌ True incidence/burden, serosurvey, therapeutics trials, vaccine acceptance

## Pipeline specification — covers all common bioinformatics steps
Nextflow (DSL2) + containers (Docker/Singularity), nf-core style, sample-sheet + metadata-driven, config for local/WSL/HPC. Every module versioned, logs + MultiQC.

| Stage | Module (tools) | Output |
|---|---|---|
| 0 Run QC | InterOp summary (Illumina `interop`), SampleSheet validator (cycles/indices/IDs) | run_qc.html, validated sheet |
| 1 Demux | BCL Convert 4.0.3 | FASTQ, index-hopping/undetermined report |
| 2 Read QC | FastQC, fastp (adapter/quality trim, dedup optional), MultiQC | trimmed FASTQ, QC |
| 3 Contamination/host | Kraken2/Bracken or KrakenUniq, human read depletion (minimap2/Bowtie2 vs T2T-CHM13), rRNA removal | host %, taxonomic profile |
| 4 Pathogen screen | Kraken2 + CZ-ID-style rule; mapping to panel references; DIAMOND/BLASTx on unclassified | per-sample pathogen table (RPM, breadth, control-adjusted) |
| 5 LASV mapping | BWA-MEM2/minimap2 → samtools/Picard (MarkDuplicates, flagstat, mosdepth), per-segment coverage/depth, on-target % | BAM, coverage plots |
| 6 Consensus | iVar/bcftools consensus + low-coverage masking (N<10×) with primer-clip n/a (capture); optional de novo (SPAdes/MEGAHIT/Trinity) for divergent samples | FASTA per sample, completeness |
| 7 Variant calling | LoFreq/iVar (iSNV), bcftools, snpEff/SnpSift custom annotation on LASV GFF | VCF + annotated tables |
| 8 Lineage & QC | Nextclade (LASV S/L/GPC), CLASV, Pangolin-style custom | lineage table, Nextclade QC |
| 9 Alignment & trees | MAFFT/Augur align, trimAl, IQ-TREE2 (ModelFinder, UFboot, SH-aLRT), TreeTime (clock, mugration), per-segment + concatenated trees | trees, clock report |
| 10 Phylodynamics | BEAST X/BEAST 2 XML templates (clock/coalescent/discrete-trait), Tracer/LogCombiner summaries | time trees, skygrid |
| 11 Selection/recomb | HyPhy (FEL, MEME, BUSTED, aBSREL), GARD/RDP5, Tanglegram/discordance test | selection/recomb tables |
| 12 Clusters/transmission | SNP-distance matrix (snp-dists), clustering (e.g., cutoff-based), TransPhylo/outbreaker2 (if dates), ggtree | cluster table, transmission trees |
| 13 Diagnostics | Primer/probe mismatch module (seqkit/Biopython, thermodynamic via primer3), Ct correlation | assay-coverage table |
| 14 Immunoinformatics | GPC mutation map on structure (PDB mapping, PyMOL/ChimeraX scripts), NetNGlyc/ glycan scan, epitope mapping, NetMHCpan/IEDB | epitope/vaccine-coverage report |
| 15 Statistics | R/Python (tidyverse, lme4/glm, survival), Ct/outcome models, Mantel, PERMANOVA, Fisher/Firth | stats tables, figures |
| 16 Geospatial/time | LGA maps (sf/geopandas), epi curves, Nextstrain/Auspice export | dashboard JSON |
| 17 Reporting | Quarto/Rmd automated per-run and per-sample reports; MultiQC; provenance (software versions, ref hashes) | PDF/HTML reports |
| 18 Data release | ENA/GenBank/Pathoplexus submission table generator, metadata anonymisation/date generalisation checks, FAIR manifest | submission-ready files |
| 19 Integration | SORMAS/DHIS2 export (CSV/FHIR-ready) and NCDC line-list join | linked results |
| 20 Optional modules | Host RNA-seq (STAR/salmon/DESeq2) [only if total RNA], metagenomic assembly/MAGs, AMR/virulence (AMRFinderPlus) for bacterial hits, haplotype/minority-variant tracking | add-ons |

Design principles: reproducible (pinned containers, ref hashes), restartable (Nextflow resume), unit-tested on a 5-sample subset and a synthetic LASV truth set, same pipeline runs on future batches (surveillance-ready), and every stage emits tidy tables for the Nextstrain/R layer.

## Phased timeline
- **Weeks 0–2**: fix SampleSheet, demultiplex (BCL Convert 4.0.3), InterOp QC, ID crosswalk, confirm panel + controls.
- **Weeks 2–6**: reads QC, consensus, completeness audit, lineage calls (A).
- **Weeks 4–10**: phylogenetics + assay mismatch (A, B) in parallel.
- **Weeks 8–16**: negative-cohort analysis (C), phylogeography (D), immunoinformatics (E).
- **Month 4+**: F, G, pipeline (H), manuscripts; re-prep of negatives if C is inconclusive.

## Expected outputs
1. NE-Nigeria pre-vaccine LASV genomic baseline (descriptive genomic epi).
2. Assay-performance / diagnostic-gap paper (strongest).
3. Lassa-negative febrile illness (panel-limited) paper — upgradeable if mNGS re-prep done.
4. GPC/vaccine-coverage paper; pipeline methods paper.

## What we need (inputs to request)
- Confirm: enrichment panel name/targets; whether S and L segments both captured; extraction/NTC/positive controls on the run.
- Corrected SampleSheet + final ID crosswalk; resolve the duplicate and unmatched IDs.
- Metadata: onset dates, ward/community, HCW/exposure, ribavirin, outcome for the 82 unknown, clinical features and differential tests (malaria, typhoid, etc.) for negatives.
- Ethics/consent scope for secondary analyses; NCDC/ATBU/CDC agreement on authorship + data release; ABS/MTA.
- Compute: ~175 Gb raw → server/WSL with ≥32 GB RAM; reference databases (LASV S/L all lineages, NCBI, panel pathogen refs).
- Optional additions: unbiased mNGS or total RNA libraries for negatives; rodent/environmental samples for One Health pairing; separate consent for host genetics.

## Verification (once approved)
- Demux yields: reads/sample, % undetermined, index-hopping (UDI) check; compare to InterOp.
- Per-sample genome completeness vs Ct (expect monotonic); positives all ≥ threshold, negatives LASV-read-free or explained.
- Re-derive Nextclade lineage with CLASV (concordance check) and phylogenetic placement with bootstrap ≥95/UFboot.
- Reconcile all counts against metadata (136 pos / 54 neg) in a final QC table.

## Decision note
This is a planning deliverable (no code in the repo changes). On approval, first execution steps are Workstream A prerequisites: fix SampleSheet and demultiplex.

---

# Addendum (2026-11-11): coverage audit and extended roadmap

Audit of the built toolkit/pipeline against the literature-derived project list
(Siddle 2018, Ehichioya 2019, Ashcroft 2022, metagenomic febrile-illness study 2023, recombination 2024, GWAS 2023).
Status: ✅ built+tested · 🟡 partial/planned · ❌ missing.

| Topic | Status | Gap to close |
|---|---|---|
| Lineage and genomic diversity | ✅/🟡 | Add nucleotide diversity (π), segregating sites, per-gene diversity |
| Diagnostic mismatch | ✅/🟡 | Wire mismatch burden vs Ct analysis; mismatch = hypothesis, not proof |
| Negative-sample audit | 🟡 | "Was Lassa missed?" report: LASV reads in negatives, Ct/onset timing, independent-assay field |
| Other causes / co-infections | 🟡 | Co-detection summary by outcome/symptoms; "detected is not causal" caveat in report |
| Severity vs variant | 🟡 | GPC-variant vs outcome test; adjusted model (age, Ct, care timing) |
| Within-host diversity | ❌ | iSNV module with depth/error controls |
| Reassortment / recombination | ❌ | S-vs-L tree discordance, recombination screen (read-level validation) |
| Selection, TreeTime, BEAST | ❌ | HyPhy and TreeTime processes (tools already in container); BEAST XML templates |
| Public comparator data | ❌ | Reference-panel builder (GenBank / CVSB / Nigerian refs) with lineage annotation |
| Extra clinical fields | ❌ | Metadata schema: symptoms, malaria/other tests, treatment, sample timing vs treatment |
| Nextstrain/Auspice export | ❌ | Auspice JSON export |
| Simulation and learning | 🟡 | Outbreak/evolution simulator with known truth; tutorial notebooks |
| Host GWAS (LARGE) | out of scope | Needs genotyping + separate consent |

## Added workstreams (ordered)
1. **Negatives audit + Ct-vs-mismatch** (small, high value): per-negative LASV read/breadth check, Ct/onset/collection timing, repeat/independent assay columns; regression of Ct on mismatch burden.
2. **Diversity + variant-outcome**: π, S, per-gene diversity; GPC variant vs outcome (Fisher/Firth), adjusted logistic.
3. **Evolution module**: S-vs-L discordance (tanglegram/tree-distance), recombination screen, HyPhy selection, TreeTime clock.
4. **Intrahost variation**: iSNV calling (>=100x, >=3%, strand filter), exclude/flag ribavirin-exposed.
5. **Data layer**: reference-panel builder, extended clinical schema, Auspice export.
6. **Simulation and learning**: simulator (coalescent tree -> S/L sequences with lineages, mismatches, clusters, Ct, outcomes, reads), tutorial notebooks, each analysis validated against known truth.

## Principles carried forward
Detection of a pathogen is not causation; a primer mismatch is not proof of a false negative; phylogenetic closeness is not proof of transmission; outcome analyses are associations on a non-random subset.

---

# Addendum 2: third literature comparison

New workstreams:
7. **Conserved-region and assay-design module**: per-position conservation across Nigerian genomes (plus public refs), candidate RT-qPCR/RT-LAMP target windows ranked by conservation and entropy, with in-silico specificity checks against the other panel pathogens. Output is candidate regions for wet-lab validation only.
8. **Pipeline benchmarking**: run the pipeline on simulator data with known truth (lineage, consensus errors, mismatches, clusters) and report accuracy, sensitivity and runtime; optional comparison with alternative tools.
9. **Exploratory forecasting** (low priority): simple count-based or renewal models on monthly case counts per state. Reported as exploratory only, since about 190 samples across 4 states cannot support a credible forecast.

Existing items to finish: GPC structural mapping (PDB residue mapping and ChimeraX/PyMOL scripts); a contribution to CLASV validation/retraining once curated lineage calls exist; richer severity metadata (symptom duration and grading).

Constraint (explicit): host transcriptomic/proteomic biomarker and ML-classifier work is NOT supported by run 261031. The library is probe-capture (host transcripts depleted), there are no healthy controls and no proteomics. Treat it as a conditional future protocol requiring total-RNA libraries, outcome-linked metadata and controls. Similarly, open-ended pathogen discovery in negatives needs unbiased mNGS re-prep; the current data supports only panel-limited detection.

Out of reach for this dataset: regional geographic blind spots outside Nigeria, and a complete seven-lineage GPC map.

---

# Addendum 3: implementation status (2026-11-11)

All workstreams from addenda 1 and 2 are implemented in the toolkit and tested on simulated truth
(`genosuv benchmark`: 31 checks, passing on seeds 11, 5 and 23). Pipeline processes for them are in
`workflows/modules/extras.nf` (written, not executed).

| Workstream | Implemented as | Not done / limits |
|---|---|---|
| 1 Negatives audit + Ct-vs-mismatch | `negatives-audit`, `ct-mismatch`, `codetect` | needs NTC on the real run; mapping stats come from the pipeline |
| 2 Diversity + variant-outcome | `diversity`, `variant-outcome` | ridge logistic, not Firth; small-n warning |
| 3 Evolution module | `discordance`, `recomb`, TreeTime + HyPhy processes | screens only; RDP5/GARD confirmation is manual |
| 4 iSNV | `isnv` + VCF step in MAP_CONSENSUS | capture bias; no amplicon primer clipping |
| 5 Data layer | `build-refs`, `fetch-refs`, `auspice`, extended metadata schema | NCBI fetch untested (network); lineage labels must be curated; Auspice tree is NJ, not time-scaled |
| 6 Simulation and learning | `simulate`, `benchmark`, `docs/tutorial.md` | tutorial is markdown, not notebooks |
| 7 Conservation / assay design | `conservation` | candidates only; needs Primer3 + wet-lab validation |
| 8 Pipeline benchmarking | `benchmark` (accuracy, runtime) | no head-to-head with other tools |
| 9 Forecasting | `forecast` (backtested vs naive) | exploratory |
| GPC structure mapping | `structure` (ChimeraX/PyMOL scripts) | needs PDB id and residue offset from the user |
| CLASV retraining | not done | needs curated lineage calls first |
| Host omics, GWAS, forecasting beyond exploratory | out of scope for this run | see Addendum 2 |


---

# Addendum 4: outstanding items built (2026-11-11)

| Item | Status |
|---|---|
| Firth regression for variant-outcome (replaces ridge; finite under separation) | done, tested |
| Amplicon primer-site masking for iSNV (`isnv --primer-bed`) | done, tested |
| Lineage concordance vs Nextclade/CLASV + curated-label training table | done, tested (retraining itself still needs curated labels + CLASV code) |
| `fetch-refs` | tested with a mocked network (parsing, batching, no identifier sent unless `--email`); real NCBI call still unexercised |
| Runnable notebook (`docs/tutorial.ipynb`) | done; all 8 code cells executed |
| Nextflow static linter (`tools/nf_lint.py`) | done, included in the test-suite; fixed a DSL2 ternary-call in `main.nf` |
| Nextflow runtime test, Docker image build, BCL Convert on the real run | NOT done: no runtime available / not permitted here |
| Time-scaled Auspice, head-to-head benchmark vs other tools | NOT done: need TreeTime/other tools installed |
| Verified primer, epitope and reference sequences | NOT supplied: user-curated by design |


---

# Addendum 5: pipeline executed (2026-11-11)

Nextflow 26.10.5 and Docker were installed (Nextflow inside WSL2: it does not run on native Windows) and the pipeline was run
end to end on synthetic FASTQs (`tools/smoke_test.sh`, `-profile test,docker`): 41 tasks succeeded. Consensus genomes matched the
simulated truth with 0 mismatches over 91,539 called bases (18 genomes, 96-99% completeness, low-depth sites masked as N).

Real-execution bugs found and fixed (none were visible to unit tests or `-preview`):
1. conda `iqtree` is v3 and ships no `iqtree2` binary -> binary is now auto-selected.
2. `mosdepth --thresholds` requires `--by` -> whole-reference BED added.
3. reference-picking `awk` split idxstats lines on `|`, so every consensus was empty -> tab-aware parse.
4. `bcftools filter` rejected the ambiguous `DP` tag -> explicit `INFO/DP` and `FMT/AD`-based alt fraction.
5. a config boolean was templated as `true` inside Python code -> `True`/`False`.
6. tasks could request more CPUs than the host has -> global `resourceLimits` cap.

Still not done: run on real data (the run is raw BCL; BCL Convert is Illumina-licensed and untested); time-scaled Auspice;
head-to-head comparison with other tools; curated primer/epitope/reference inputs.

## Addendum 6 - web UI (2026-11-12)
`genosuv serve` adds a local, stdlib-only web UI (prepare upload, synthetic demo, run browser, job logs). Tested over HTTP
(demo job, multipart prepare, traversal and cross-origin refusals; 2 tests). Added `python -m genosuv`. Still open: running on
real FASTQs (needs BCL Convert), time-scaled Auspice, tool head-to-head, curated inputs.

## Addendum 7 - real-data pilot (2026-11-12)
- Built `genosuv demux` (open-source BCL demultiplexer; BCL Convert unavailable). Validated on a simulated BCL run with planted
  truth (both i5 orientations) and on the real run: i5 reverse-complement auto-detected; 2 tiles of lane 1 gave 94% assigned clusters.
- `tools/build_lasv_panel.py`: panel from 1,391 GenBank LASV S/L sequences -> 166 S + 172 L representatives in data-driven
  groups (not curated lineage names). Lineage labels still need Nextclade/CLASV or a curated list.
- Pilot pipeline run on real reads (2 tiles of lane 1, ~0.3% of the run): 591 tasks OK, 44 min. 95/192 samples have LASV-mapping
  reads, but depth is far too low for genomes (3 positives >50% of S). It validates the plumbing, not the biology.
- Bugs found on real data: zero-read samples produced 0-byte FASTQs (fixed: valid empty gzip); sample table grew one column
  group per reference (fixed: per-reference stats stay in the mapstats file).
- Open: full demux needs ~170 GB output (F: has ~388 GB free, C: ~45 GB).

## Addendum 8 - faster demux and setup window (2026-11-12)
- Demux rewrite: lazy bgzf index, per-tile work split across all cores (memory-aware), vectorised variant-table index assignment,
  prefetch thread, LUT-based FASTQ assembly. 2-tile pilot 61 s -> 27 s; output identical to the previous implementation on 384 files.
  Real-machine caveats: 15 GB RAM caps workers; background load limits scaling (~2x at 4 workers).
- Setup window (`genosuv serve`): environment check with one-click Java/Nextflow install and image build, folder browser,
  run detection, disk-space estimate, NCBI reference download, live job log/progress/cancel, WSL execution handled automatically.
  API tests cover detect/env/start/job, bad Host header, cross-origin POST. Found and fixed: locked-xlsx read on F: (Win32 CopyFile fallback).

## Addendum 9 - tree, session log, footer console (2026-11-12)
UI gained a lazy working-folder tree, a persistent session log (`runs/.genosuv/`), per-run saved logs, a folder-tree snapshot and a footer mini-console (live output + session log tabs). Wizard is now non-modal so the console stays live while it is open. Tested through the HTTP API (tree, traversal refusal, console, session events, files on disk); layout not visually checked.

## Addendum 10 - resume, copy/reveal, settings (2026-11-12)
- Resume: per-tile demux checkpoints (atomic JSON + file sizes; truncate-and-continue), completion marker keyed by a fingerprint of
  run/sheet/settings, non-destructive merge; `run_state.json` per run; server marks left-running jobs 'interrupted'; Resume / Start over in UI;
  Nextflow `-resume` per-run cache. Tested: simulated crash after a tile -> resume -> output identical to an uninterrupted run.
- Console Copy (with clipboard fallback), Copy selection, Open folder; tree rows have show-in-file-manager (allow-listed to runs/ and chosen run folders).
- 30 user-adjustable settings with validated defaults, saved personal defaults, `params_used.json` per run.
- UI checked in headless Edge at the app-window size (main page, resume card, Options + advanced section) and via DevTools-driven interaction.

## Addendum 11 - Illumina BaseSpace workflow integrated beside the local demultiplexer (2026-11-12)
- `genosuv/basespace.py` + `genosuv basespace`: upload (watchdog, keep-awake, adopt existing run by name or RunInfo id), corrected sheet upload,
  BCL Convert launch/adopt, wait, resumable download, FASTQ renaming. `genosuv demux-compare` compares local vs Illumina (counts, optional read identity).
  Settings (10) in the setup window; consent asked every time and never saved; plan orders: local | basespace | both(+compare).
- Facts from the user's first upload: 117.4 GB, 2,544 files, ~1.6 MB/s (~13 Mbit/s), projected ~20 h; BaseSpace run id seen via read-only listing;
  BCL Convert 4.6.2000 available; its launch options: app-session-name, run_folder, sample_sheet, tiles, exclude_tiles.
- Finding: the sample sheet uploaded with the run has Y151 cycles but the run is 145 cycles, so BCL Convert would fail unless the corrected sheet is supplied (handled by the sheet stage).
- Unverified live: completed-session status strings, download layout, `sample_sheet` option semantics. Tested with a fake `bs` (tests/fake_bs.py).

## Addendum 12 - user-chosen working folder; stale-server fix (2026-11-12)
- `genosuv/workspace.py`: normalise/validate (exists-or-creatable, real write probe, system-folder refusal, drive type via GetDriveType,
  free space, sync-folder / removable / network / path-length / WSL-visibility warnings), per-user config in ~/.genosuv, precedence
  cli > env > saved > default; server holds a Workspace, checked on every request; unavailable folder => 503 with a clear message, no silent fallback;
  switching refused while a run is active; personal defaults moved to ~/.genosuv so they survive a folder change.
- UI: header folder button, folder dialog with live check, unavailable banner with Retry. Checked in headless Edge (dialog, warnings, unplugged-drive refusal).
- "unknown endpoint" in the Working-folder card: a server process started before the tree feature served a page read fresh from disk. Fixed by reading the
  page once per process, an API level + build id in /api/runs, a clear out-of-date banner, and an in-place Restart endpoint (refused while a run is active).

## Addendum 13 - installer, Git panel with change tracking, inline panels (2026-11-12)
- `installer.py`: item catalogue with dependencies (WSL > Docker > image; WSL > Nextflow), admin/restart flags, winget/pip/WSL-script/vendor-download steps,
  plan() that skips installed items, explains blocked ones and stops at a required restart. BaseSpace CLI URLs verified by HEAD request
  (win: amd64-windows/bs.exe, linux: amd64-linux/bs, mac: amd64-osx/bs); download is rejected unless it is really an executable.
- `gitops.py`: status (porcelain v2), diff/show, stage/unstage, commit guard (data/secret/size scan), branches, remotes, push/pull/fetch/clone and GitHub CLI
  actions as job argv lists; no shell, no prompts, tokens redacted, no force-push. Tested against real git with a local bare remote.
- UI: Set-up card first on the page (auto-opens when something required is missing), Git card with a live change-count badge, wizard moved inline with
  Minimise (one-line live status), inline minimisable panels. Checked in headless Edge.
- Not exercised: real winget/WSL/Docker installs (would change this computer; the planner and commands are unit-tested), GitHub sign-in and repository creation.

## Addendum 14 - report parity, full comparison, run reports (2026-11-12)
- Local demux now writes Illumina-format Reports (Demultiplex_Stats, Quality_Metrics, Top_Unknown_Barcodes, Index_Hopping_Counts, summary JSON); verified against planted
  truth (mismatch breakdown, Q30, unknown barcode, hopping) and across crash/resume. FASTQ output unchanged (byte-identical to the earlier version).
- `demuxcompare.full_compare`: 9 checks with thresholds and a verdict; tolerant of missing/empty/truncated Illumina files (an empty file crashed the reader: fixed).
- BaseSpace on the real account: `bs list runs` is a summary (no DateUploadCompleted) so the full record is read; a one-file dataset is returned as an object, not a list;
  'Needs Attention' with a completed upload is not a failure; BCL Convert launch is refused until its license is accepted (explained in plain language, resumable).
  Download filters verified on the real service (`--exclude '*' --include <name>` fetched 1 of 2,548 files).
- Per-run report (`sessionreport.py`): overview, attention list, timeline (attempts, per-step durations, failure reasons), inputs, local/Illumina demux, comparison, pipeline results,
  settings (changed flagged), files; JSON + standalone HTML + collapsible in-page container. Checked in headless Edge.
- Full runs keep Nextflow's work folder in the run folder (chosen working folder), not in WSL's virtual disk on the system drive (35 GB free).
- NOT yet verified: Illumina's real report files (column layouts assumed from the documented BCL Convert format; the parser is defensive) because BCL Convert has not run yet.

## Addendum 15 - BaseSpace troubleshooting, generic apps, account tools (2026-11-12)
- Real-service findings: app-session state lives in ExecutionStatus (Status is empty; the previous wait loop would have waited forever); `bs logs appsession <id>` lists log files and
  `bs download file -i <asnID_fileID>` fetches them; an old failed FASTQ Generation session in the account failed with a NullReferenceException in GetSequencingStatistics (run statistics
  unreadable) - now a catalog entry; `bs launch application -i ID --list -f json` gives each app's option schema (TextBox, Numeric, Select, RadioButton, CheckBox, Run/Project/Sample/File choosers).
- New: bsdoctor (catalog, sheet preflight, health check, session diagnosis), bsapps (any app, FASTQ upload, account, abort, trash), `genosuv bs ...`, /api/bs/*, a BaseSpace panel with
  four tabs, BaseSpace failure details in the run report. 26 new tests against a stricter fake `bs` (ExecutionStatus, summary listings, object-vs-array, logs, kill, schemas, datasets).
- Full local split of the real run hit MemoryError at 53% (ten workers plus a busy desktop on a 15 GB PC; WSL's VM alone holds ~6 GB of commit). Checkpoints preserved all work. Fixes: chunk
  size 262144 -> 65536, retry on failed allocations, worker count from AVAILABLE memory, and a saved worker plan (demux_plan.json) so a resume never invalidates checkpoints.
- A tests bug found by the fake: `re.escape` of a project name is invalid in the CLI's RE2 filter (escaped space): names are now restricted and matched exactly.

## Addendum 16 - any input type, any operating system (2026-11-12)
- Input is no longer BCL-only. `genosuv detect` / `genosuv ingest` and the "Choose your data" step recognise a BCL run folder, FASTQ (.fastq/.fq, gz or plain, paired or single-end,
  Illumina/dotted/SRA mate naming, multi-lane merged by concatenation, Undetermined/index reads ignored) and FASTA (one genome per file, or many per file; S/L chosen from the header or
  length). No sample sheet or demultiplexing is needed for FASTQ/FASTA; a sample-information table (xlsx/csv/tsv) is optional and its columns are mapped on screen (`metadata.guess_mapping`).
- Nextflow: `--fastq_dir` (single-end aware processes), `--fasta_dir` (genome-only branch: no read steps), `--prepared_dir` (skips VALIDATE). Statically linted (`tools/nf_lint.py`);
  real Nextflow smoke runs (tools/smoke_inputs.py) now pass for single-end FASTQ, paired FASTQ + metadata, and FASTA genomes (~75 s / 200 s / 200 s on the synthetic data). They exposed three processes that failed when their input was legitimately empty (FORECAST, TREETIME, NEG_AUDIT with no dates/negatives); their outputs are now optional.
- Environments: `genosuv doctor` (and a card in the setup step) reports Windows / WSL / Linux / macOS (Intel, Apple Silicon), Python kind (system, venv, conda, externally-managed),
  Docker, Java/Nextflow, micromamba and recommends a mode. New setting `exec_mode` = auto | docker | conda. Conda mode runs the pipeline with `-profile local` and the tools from
  `~/.genosuv/envs/genosuv-tools` (created by `tools/setup_conda_env.sh` from `containers/environment.yml` with micromamba; bioconda has no Windows builds, so on Windows it is created inside WSL).
- Install scripts: `install.sh` (Linux/macOS/WSL; venv, falls back to micromamba Python when python3-venv is missing: verified in WSL Ubuntu 24.04), `install.ps1` (Windows),
  `environment.yml` (conda for GenoSuv itself), `tools/setup_nextflow.sh` (user-space JDK 17 + Nextflow, Linux x64/aarch64, macOS).
- Verified here: Windows 11 + WSL2 Ubuntu 24.04 (micromamba download + small environment creation, install.sh fallback). Not verified on real macOS or native Linux hardware; the macOS
  paths are unit-tested by simulation only.

## Addendum 17 - audit rounds 1 and 2: what was fixed, what is still unproven (2026-11-12)

Two independent code audits were run against this plan (first the toolkit as built, then the fixes themselves).
Round 1 fixes are covered by `tests/test_audit_regressions.py`; round 2 by `tests/test_audit_round2.py`.

**Fixed in round 2 (bugs introduced or exposed by the round 1 fixes)**
- Mapping statistics: the stats BAM holds mapped reads only, so flagstat `total == mapped` and every sample looked ~100% mapped, which made the negatives audit's control comparison meaningless. The denominator is now the primary-read count of the unfiltered screening BAM.
- `comm -23` on numerically sorted BED positions aborted the consensus task as soon as positions crossed 99 to 100; replaced by a set lookup that also works with an empty "passed" file.
- Reference choice no longer uses the stats MAPQ cut (`screen_min_mapq`, default 0): near-identical references tie, so the true best reference's reads often have MAPQ 0.
- A run in which too few genomes pass QC for a tree now still produces the sample table, report and exports (it exited 0 with none before).
- Lane merge: manifest quoting fixed; a paired sample with empty R2 is refused instead of being analysed as single-end.
- Firth profile-likelihood: the constrained fit solved the wrong Newton step (LR p ~1e-6 where the right value is ~2e-3). Now solved on the free-coefficient block; checked against a brute-force grid.
- `norm_result` / `norm_outcome` match whole words ("UNDETECTED" was INDETERMINATE; "Not recovered" was Alive, "Not died" was Dead).
- HyPhy site calls use a BH q-value across sites (raw p <= 0.05 would flag ~25 of ~490 GPC codons under neutrality); unrecognised columns are an error, not "no selection". Gene-wide dN/dS is a ratio of means with a seeded pair sample.
- Web: a restarted server keeps the session token; jobs run in their own process group (Cancel signalled the server's own group on POSIX); Cancel's WSL kill is scoped to the job's run folder; dot-folders are no longer served or listed; git fetch/pull/push/clone carry the hostile-config guards.
- BaseSpace: the i5 check records "not verified" (and can be made mandatory with `require_i5_check`) instead of passing silently, and stops when neither orientation matches; `bsdoctor` demands the exact file count like the workflow.

**Still NOT done / unproven**
- None of the changed Nextflow code has been executed by Nextflow (only static lint, text checks and the shell fragments run in bash). A real `-profile test,docker` smoke run (BCL, paired, 4-lane, FASTA) is the next required step, with a rebuilt image.
- Real-data pilot is still 0.3% of the run; BCL Convert, host depletion, Kraken2, Nextclade, TreeTime and HyPhy have never run on real reads.
- Open: consensus has no IUPAC/duplicate marking; optional `fixed_sheet` can skip BCLCONVERT; `-profile conda` does not install GenoSuv; no lock file or image digest; demux has no Undetermined FASTQ, OverrideCycles/UMI handling or v1 sheets; `/api/browse` and `/api/inputs/metadata` accept any path; patient-level files and `lassa_upload/` are still inside the repository tree.
- Missing analyses: BEAST/phylodynamics, TreeTime summary, Mantel, serial interval, CLASV, primer3 thermodynamics, submission tables, a read-level benchmark.

## Addendum 18 - demux gaps, consolidation and tool-free phylogenetic analyses (2026-11-12)

**Demultiplexer** (`genosuv demux`; covered by `tests/test_demux_gaps.py`)
- Undetermined reads are written (`Undetermined_R1/R2.fastq.gz`, observed index in the header, sheet orientation); `--no-undetermined` switches it off.
- OverrideCycles: index masks (`I8N2`) and read trims (`N2Y143`) are applied; UMI cycles (`U`) are refused with a clear message rather than kept as sequence; totals that disagree with RunInfo are an error. An index shorter than its read is masked automatically (logged), a longer one is an error.
- v1 `[Data]` sheets are read; `samplesheet.upgrade_to_v2` / `repair` convert them for BCL Convert. `validate` compares cycles per read, so a valid masked override is no longer reported as a mismatch (and `repair` no longer overwrites it).
- FASTQ header carries the run number (it held the lane); no-calls count as Q2 in the quality metrics.
- Still not done: x:y coordinates in the header (a cluster ordinal is written instead), UMI splitting, adapter trimming, per-lane output files, cbcl (NextSeq 1000/2000, NovaSeq). The read-by-read comparison with BCL Convert still cannot account for adapter trimming.

**Consolidation** (`tests/test_shared_modules.py`)
- One WSL path translator (`paths.translate`; refuses UNC shares and drive-relative paths), one RunInfo parser, one reverse-complement, one TSV reader, version probes through `proc.run`.
- Still duplicated: about ten other subprocess call sites with special needs (streaming, stdin, retry), non-atomic JSON writes in a few modules, per-module float parsers (`_f`/`_num`: their blank/comma handling differs, so they were not merged blindly), stage lists.

**New analyses** (`genosuv/phylo.py`, `tests/test_phylo.py`, `tests/test_submission.py`)
- `clock-signal`: root-to-tip regression with a best-fitting root and a date-randomisation p-value that re-optimises the root each shuffle; checked against a simulated strict-clock tree (rate within 5%, root within 0.3 years, also after exact unrooting) and a shuffled-date null.
- `mantel`: genetic vs geographic (place, or great-circle km with a coordinates file) or sampling-date distance, label-permutation p-value.
- `onset-intervals`: days between onsets of genetically close pairs. Descriptive only, not a serial interval.
- `beast-input`: tip-dated FASTA for BEAST, refused unless enough fully dated tips and temporal signal support it.
- `submission-table`: ENA sample-metadata draft from the anonymised release; refuses without `--confirm-release`; lists mandatory fields still empty. Column names follow the ENA virus checklist as recalled and MUST be validated against the current checklist.
- Not done: BEAST itself (needs the tool and an XML template), TreeTime output parsing (the built-in clock-signal replaces the need for it), CLASV (its command line is not known here; `lineage-concordance` compares its output once supplied), Pathoplexus/GenBank schemas, wiring the new commands into the Nextflow workflow (deliberately left out: that code could not be executed here).

## Addendum 19 - making the new analyses reachable (2026-11-12)

The previous addendum left two analyses unreachable; both were silos of exactly the kind the
audit listed in section 5.

- **dN/dS** (`genosuv/dnds.py`) existed but nothing outside the tests imported it. It now has a
  `dn-ds` command (whole alignment plus optional per-region table, Nei-Gojobori counting with
  the Jukes-Cantor correction, references excluded by default, out-of-frame regions refused)
  and runs inside `GPC_SELECTION`, so a gene-wide ratio is reported from the same codon
  alignment even when HyPhy fails. The two are complementary and are published side by side:
  a gene-wide average cannot detect selection at a few sites, and FEL/MEME can.
- **TreeTime** output was written to a directory no later stage opened. `genosuv/treetime.py`
  parses `molecular_clock.txt` and `dates.tsv` (keeping the date confidence intervals) and
  cross-checks the result against the tool-free `clock-signal`: CHECKED, DISAGREE (rates more
  than twofold apart, or tMRCAs more than two years apart - usually different rooting),
  NO_TEMPORAL_SIGNAL (the estimates come from the model, not the data, and must not be
  reported) or UNCHECKED. Wording differs between TreeTime versions, so an unrecognised file
  says so instead of being read as "no clock".
- **Workflow wiring**: a new `PHYLO_SIGNAL` process runs `clock-signal`, `mantel` and
  `onset-intervals` on every segment and writes `phylo_signal_status.tsv`, in which a check
  that could not run is recorded as FAILED rather than being left as a line in a log. The
  clock results are staged into `TREETIME` so its cross-check can actually find them.
  New parameters: `date_column`, `clock_permutations`, `mantel_permutations`, `geo_coords`.

Still not done: BEAST itself (the XML template), CLASV, Pathoplexus/GenBank submission
schemas, a real SORMAS/DHIS2 schema, and the read-level (ART/Badread-style) simulator that
would replace the circular benchmark. No pipeline stage has been executed on real data.

## Addendum 20 - repository and surveillance-system exports (2026-11-12)

`genosuv/integration.py` + `integration-export` (tests: `tests/test_integration_exports.py`).

- **GenBank** source-modifier table and **Pathoplexus** metadata, both built from the
  anonymised release, so a submission can never be finer-grained than what the team agreed to
  publish (month dates, state level, salted pseudonyms, small cells suppressed). Both refuse
  to run without `--confirm-release`. Sequences whose date was suppressed for privacy are
  reported as a submission problem rather than quietly left blank, and Pathoplexus's required
  authorship fields are left empty with an issue raised instead of being guessed.
- **SORMAS** pathogen-test rows, keyed by the laboratory sample id. This export is
  identifiable by design - it goes back into the system that already holds the case - so it
  needs `--confirm-internal` and carries that warning in its issues file. A failed genome is
  INDETERMINATE, never a positive result, and a nearest-reference group is never written as a
  lineage.
- **DHIS2**: a data element is identified by a UID that exists only in one installation, so
  nothing is guessed. `--system dhis2-mapping` writes a template for the administrator to fill
  in; `--system dhis2` builds events from that mapping, skips and reports any field whose UID
  is still blank, and reports rows with no organisation-unit UID.
- Pipeline: `EXPORT` produces these only when `confirm_release` / `confirm_internal` (and the
  salt or SORMAS laboratory) are given. The default is to produce neither.

Schemas that cannot be verified from here - the GenBank qualifier set, the Pathoplexus field
names, the SORMAS import template for a given server version - are emitted in their best known
form AND listed in the issues file as needing validation against the target system. They are
drafts for a human to check, not files to upload unread.

Still not done: BEAST itself, CLASV, and the read-level simulator that would replace the
circular benchmark. No pipeline stage has been run on real data.

## Addendum 21 - read-level, confounded benchmark (2026-11-12)

`genosuv/readsim.py`, `genosuv/readcohort.py`, `genosuv/readbench.py`, commands `read-sim` and
`read-benchmark`, tests `tests/test_readsim.py`.

The old benchmark handed the analyses hand-written evidence files (consensus genomes, mapping
statistics, VCFs), so it scored the Python on inputs already shaped the way the Python expects.
It could not catch a wrong reference choice, a lost lane, broken mate pairing, a mask that
disagrees with the caller, or a consensus that fills unresolved sites with the reference base -
which is where the real bugs were.

**What the simulator writes.** FASTQ, so every stage has to run. The model is independent of
the analysis code (no shared thresholds, caller or distance function) and includes per-cycle
quality decay with errors drawn at the reported probability, homopolymer-biased indels, host
background and an off-target organism, capture bias with dropout regions, PCR duplicates,
adapter read-through, index hopping between libraries, and library depth driven by Ct.

**What is confounded on purpose.** Ct drives depth, which drives completeness, so sequencing
success is not random with respect to cases. Outcome is generated from Ct and age ONLY - no
genome feature affects it - so a variant-vs-outcome analysis that ignores the confounder will
find "significant" variants, and the criteria require the pipeline not to report any. Group
membership is correlated with state. One geographic cluster has genuinely linked cases, so
there is a real signal to find: a benchmark whose honest answer is "nothing" can be passed by
code that reports nothing.

**Thresholds fixed in advance.** `criteria.json` is written before any analysis runs, and
includes negative criteria (no spurious variant association; the contaminated negative control
must not be called a missed case; unresolved sites must not carry reference bases). A criterion
nothing was eligible for is reported NOT_APPLICABLE, never scored as 100%.

**Running it.** `read-benchmark --mode nextflow` runs the real workflow (the result to quote);
`--mode tools` runs minimap2/samtools/bcftools directly where Nextflow and Docker are not
installed. With neither available the run is SKIPPED with its reason and exits non-zero: a
benchmark that could not run is never a pass. Nothing here has been executed on real data, and
the end-to-end mode has not been run in this environment - the tools are not installed on it.

Still not done: BEAST itself and CLASV.

## Addendum 22 - review against the LASV tooling landscape (2026-11-12)

Reviewed the project against an 11-part landscape of LASV pipeline families and 9 proposed
novel directions. Three things were implementable with the repository and the data actually
held (191 cases, 136 PCR-positive, outcome known for 108; one 0.3% pilot sequencing run; a
338-sequence reference panel), and are now implemented. The rest is listed with what each
would need, because most are blocked by data that does not exist here rather than by code.

**The blocker that mattered most.** `runs/*/refs/lasv_refs.fasta` is labelled SG1-SG9 /
LG1-LG7 - single-linkage groups this project computed, not lineages I-VII. Every
lineage-dependent analysis in the landscape (stratified diversity, vaccine matching,
lineage-vs-outcome, sub-lineage nomenclature) is blocked on that, which is why the audit's
`ref_group` relabelling was a symptom and not the fix. `genosuv curate-panel` now builds a
lineage annotation from a Nextclade run over the panel, leaves uncallable references out
rather than guessing, and reports coverage; `build-refs` then produces a curated panel.

**Implemented**
- `lineage-regions` (landscape 5, novel 7): region-wise lineage calling. Windows need no gene
  annotation (the panel has none); named regions are used when coordinates are supplied. A
  label that changes along one segment is reported as a putative recombinant and the
  whole-segment label is WITHDRAWN, with the GPC call kept as the clinically usable one -
  the documented case where NP and GPC disagree and an antibody panel must follow GPC.
- `vaccine-match` (landscape 9, novel 3): GPC divergence from each immunogen, the status of
  each supplied antibody contact residue, a mismatch index by state and season, and alerts
  that fire only above a minimum stratum size. Immunogen sequences and contact residues are
  user-supplied with their source recorded: writing either from memory would put a wrong
  residue number into a clinical-sounding alert. A contact table whose wild-type residue
  disagrees with the immunogen is reported as a numbering mismatch, and an empty contact table
  reads as "not assessed", never "no escape".
- `fhir-export` (landscape 10): a FHIR R4 transaction bundle (Specimen, genetics Observations,
  MolecularSequence per segment) so results can return to the patient record and the HMIS. No
  Patient resource is written - subjects are referenced by identifier - sequences are included
  only on explicit confirmation, resource ids are stable so re-sending updates rather than
  duplicates, and local codes are listed as needing mapping to the receiving system's guide.

**Already covered before this review**: metagenomic/capture consensus recovery with
diversity-aware reference selection (landscape 1, partially: no de novo assembly), QC and
metadata gates, index-hopping and contamination handling, de-identification and submission
exports (2), Nextclade wiring (3), ML trees, clock signal, TreeTime parsing, BEAST input
gating (4), reassortment and recombination screens (5), iSNV calling and diversity (6),
pathogen screen and co-detection (8), in-silico assay mismatch (9), SORMAS/DHIS2 linkage (10),
Nextflow/container packaging and the read-level benchmark (11).

**Not implementable here, and what each needs**
- Host-read transcriptomics for prognosis (novel 2): the pipeline discards host reads and no
  archived FASTQs with known outcome are in this repository. Needs the depleted fraction
  retained, a human transcriptome reference, and secondary-use approval.
- Dual-genome (host x virus) association (novel 1): needs host genotypes, which do not exist
  here.
- Persistence and sequelae genomics (novel 4), One Health reservoir genomics (landscape 7):
  need survivor compartment samples and rodent sequences respectively; the metadata schema has
  no specimen-type, timepoint or host-species field, so the first step is schema extension.
- Phylodynamic burden reconstruction (novel 5), skyline and structured coalescent (landscape
  4): need BEAST, and sequences from more than one pilot run.
- Landscape genomics for spillover prediction (novel 6): needs rodent population genomics and
  remote-sensed covariates.
- GPC structural modelling (landscape 9): needs AlphaFold/ESMFold.
- CLASV (landscape 3): its command line is not known here; `lineage-concordance` compares its
  output once supplied.

Nothing in this addendum has been run on real sequence data: the project still holds only the
0.3% pilot.

## Addendum 23 - unblocking the rest: schema, readiness, compartments, federation, offline (2026-11-12)

Second pass over the landscape review, implementing everything that did not require data the
project cannot get.

- **Metadata schema extension** (`metadata.COLUMN_MAP`): sequencing_date, specimen_type,
  timepoint, host_species, collection_site, latitude/longitude, differential_diagnosis,
  vaccination_status, pregnancy, hearing_loss. Each one gates a class of analysis, and none can
  be back-filled, which is the whole argument for adding them before the next run rather than
  after. Adding `collection_site` exposed a bug: "Treatment Centre" is a place, but a bare
  /treatment/ pattern had been claiming that header and filing a facility name as a therapy.
- **`genosuv readiness`**: per analysis, READY / PARTIAL / BLOCKED with the share of rows
  carrying each required field and what to do about it. Run against the real 191-case metadata
  it reports six blocked analyses (One Health, compartments, differential diagnosis of the
  PCR-negatives, nosocomial chains, ribavirin confounding, sequelae) and names the single
  missing field in each. 'Unknown' in a cell counts as not recorded.
- **Compartment and longitudinal iSNV tracking** (`isnv.compartment_tracking`, wired into
  `genosuv isnv`): shared and compartment-specific iSNVs between repeat samples of one case,
  plus per-variant trajectories. Where repeat samples exist but specimen_type/timepoint were
  not recorded, the output says exactly that instead of comparing them as if the compartments
  were known.
- **`genosuv federated-summary`**: counts only - no identifiers, no dates finer than a season,
  no sequences - with cells below k suppressed rather than rounded, because a count of one is a
  person. For questions counts cannot answer, the output says the analysis has to run inside
  the jurisdiction and only its parameters leave.
- **`-profile offline`**: one task at a time, 2 GB requests, retries, smaller alignments and
  fewer permutations, `--network=none` so nothing is pulled mid-outbreak, and the image check
  still runs. This is the laptop-in-an-outbreak deployment target the infrastructure section
  calls for.

387 tests pass; nf_lint OK; `genosuv selftest` 32/32.

Still blocked by data, unchanged from addendum 22: host-read transcriptomics, host x virus
association, persistence and reservoir genomics (the schema above is their precondition),
phylodynamic burden reconstruction, landscape genomics, GPC structural modelling, CLASV.

## Addendum 24 - independent review of addenda 19-23 and what it changed (2026-11-12)

Three read-only reviews (pipeline and TreeTime wiring; the read-level benchmark; the exports, lineage
calling and readiness) were run against the code of addenda 19-23. Findings that held up on reading
or reproduction were fixed and are pinned by `tests/test_review_fixes.py`,
`tests/test_treetime_and_dnds_cli.py` and the updated export tests.

**Fixed**
- *Benchmark scorer* (`readbench.score`): it passed when nothing could be compared. A consensus with
  renamed records, a false indel, or no site to test scored as a pass. It now checks that record ids
  match the truth, that lengths match (the simulation has substitutions only), scores both segments,
  reads its thresholds from criteria.json, and fails a control that was not assessed. Criteria that
  were not tested (nothing eligible, step did not run, no scorer implementation: `lineage_assignment`,
  `host_depletion`) carry `evaluated=False` and the CLI reports "N tested criteria met; M NOT tested".
- *TreeTime parsing*: checked against the TreeTime source. With `--confidence` the file has a comment
  line before the header and the interval columns are `lower bound` / `upper bound`; the old parser
  took the comment as the header and looked for a column that does not exist, and its test fixture had
  invented both. `molecular_clock.txt` never contains a root date; the reported value is now labelled
  the time-tree root. The pipeline passes `--confidence`. Per-segment summaries are merged with one
  header and a `segment` column. "Could not be tested" (too few tips) is no longer reported as "no
  temporal signal". The summary carries a `reportable` column.
- *dN/dS*: regions must start on a codon boundary and lie inside the alignment; a non-codon alignment
  no longer aborts the whole selection process; the headline is the ratio of means, with the caveat
  that outbreak genomes measure polymorphism, not divergence.
- *Privacy*: every release path now refuses a salt under 12 characters or k under 3 (the salt can come
  from `GENOSUV_SALT`); `federated-summary` accepts only an allow-list of grouping columns and no longer
  states the number of suppressed genomes (against a known total that number reveals the suppressed
  cells); the FHIR export needs `--confirm-internal` like SORMAS and DHIS2; the pipeline's EXPORT
  publishes release and restricted outputs to separate folders, quotes the salt, and lets an opt-in
  export fail without discarding the main one.
- *FHIR*: S and L completeness observations had the same resource id (a server rejects the bundle or
  the second overwrites the first); the validator now warns that the LOINC/SNOMED codes were not
  verified against a terminology server.
- *Readiness*: READY now requires the content to support the analysis (a second compartment, a repeat
  sample from one person, a non-human host, at least 20 outcomes with 5 per class, at least 3 places)
  judged on the rows the analysis uses (sequenced cases, or PCR-negatives for the differential
  diagnosis). Five rows that all say "blood / human / one LGA" were READY for four analyses.
  **The "six blocked analyses on the real 191-case metadata" in addendum 23 predates this; it was
  re-run in addendum 25 (the correct figure is nine blocked, one partial, two ready).**
- *Lineage calling*: one curated-panel rule (`genomes.panel_is_curated`; an empty or label-less panel is
  not curated); S/L group labels from different namespaces are no longer reported as reassortment; a
  GPC window with an ambiguous margin is no longer an actionable call.
- *Stale image*: `PREFLIGHT_IMAGE` stops the run and is never a `-resume` cache hit. The selftest table
  is generated from the workflow's own calls (`tools/gen_workflow_requirements.py`), matches whole
  flags, and a test fails if the committed file or the CLI drifts from the workflow.

**Corrections to earlier claims**
- Addendum 21: the benchmark uses one seed and 16 samples, never runs the real pipeline in `tools`
  mode (a hand-copied bash chain), has no iSNVs, indels, phylogeny or codon structure in the genomes,
  and generates no adapter read-through (so the trimming test is not exercised). A pass supports
  "the real aligner and caller recover substitution-only consensus genomes"; it does not support
  lineage assignment, host depletion, trimming, or the variant-outcome method.
- Addendum 22: "the whole-segment label is WITHDRAWN" is a statement in the `action` column of
  `lineage_clinical_calls.tsv`; no label in the sample table is removed.
- Addendum 23: "federation" is one local command that writes a counts table; there is no protocol or
  network, and the guarantee is per-cell suppression only.

**Still open (reviewed, not fixed)**
- Export schemas are written from memory and not validated against the current specifications:
  SORMAS field names (`sample.sampleUuid`, `labSampleID`) and enum use, Pathoplexus columns and the
  per-segment submission id, DHIS2 (legacy events payload with an empty `attributeOptionCombo` and a
  `_lab_id` key; the tracker API differs), GenBank (`country` and `geo_loc_name` both emitted, no
  `segment`). Each is flagged as unverified in its issues file; none should be submitted unchecked.
- `lineagecall` compares window k-mers by raw coordinate without alignment, so references shorter than
  the window are over-credited; it duplicates `genomes.lineage_screen` with a different rule and the
  two can disagree on one genome.
- The salt passed through the pipeline still appears in the task's `.command.sh` and Nextflow reports
  (Nextflow secrets were not used because that path could not be executed here): for a release, run
  `genosuv export` yourself with `GENOSUV_SALT` set.
- `PREFLIGHT_IMAGE` runs in parallel with the first tasks; `terminate` stops the run when it fails but
  does not stop tasks already started. `max_memory` is read from the launching host.
- Benchmark: no replicate seeds, `lineage_assignment` and `host_depletion` still unscored, the adapter
  and hopping paths of the read simulator are weak (reviewer findings 1, 4 in the benchmark review).
- Nothing in addenda 19-24 has been run by Nextflow.

## Addendum 25 - redesigned UI, setup validation, reports panel, cloud-synced run folders (2026-11-13)

What changed, and what it does not claim.

- **Pipeline-builder page** (`genosuv/data/wizard.html`, steps from `genosuv/pipeline_steps.py`). The left panel
  lists the 18 workflow steps in four phases; optional steps have a switch (off by default where they need extra
  inputs); each step opens its own settings on the right. The left panel becomes a slide-in drawer on narrow
  screens. The steps are served by `/api/params`, so the page and the pipeline cannot drift apart: a test requires
  that every parameter belongs to exactly one step.
- **One validator for page and server** (`genosuv/setupcheck.py`, `/api/validate`). Errors block a start, warnings
  and notes inform. It checks the run folder (RunInfo, lanes, cycle files, `RTAComplete`), the sample sheet
  (repaired findings are reported once), metadata matching, references, every optional input a switch enables,
  disk space and the computer (UNC and long paths, OneDrive, WSL). `/api/start` refuses with the findings when it
  finds an error, so a hand-made request cannot skip the page's checks. The check-files mode softens sheet
  problems because its job is to list them.
- **Reports panel.** A button in the header opens a slide-over listing the reports each run has, grouped by
  workflow (session report, prepare, MultiQC, consensus QC, tree status, TreeTime, assays, GPC, sample table,
  pipeline report, Nextflow execution report). HTML reports show in a sandboxed frame; tables and text show in
  the panel; each can be opened in a tab or downloaded. The panel can be expanded, its list hidden, and closed with
  Esc; the page behind it is untouched. Reports are still served with the strict CSP (no scripts), now framable by
  the page itself only (`frame-ancestors 'self'`).
- **OneDrive "online-only" run folders** caused `OSError: [Errno 22]` in the demultiplexer (a read of a
  placeholder that is still downloading). Reads and opens now retry with a growing pause and reopen the file;
  `demux` and the validator refuse a run whose files are placeholders, naming the fix ("Always keep on this device").
  `--allow-online-only` overrides. Completed progress is kept and resumes.

Not verified: the page was driven in headless Edge only; the Nextflow changes of earlier addenda remain
unexecuted; the retry behaviour was tested with injected failures, not a real sync client.

Follow-up to addenda 23-24 (2026-11-13):

- **Readiness re-run.** The current check, run on the real 191-case cleaned metadata (output kept outside the
  repository; only these counts are recorded): 9 blocked, 1 partial (outcome association: outcome known for 57%,
  Ct for 71%), 2 ready. Addendum 23's "six blocked" came from the weaker check and is superseded.
- **Lineage regions.** `lineagecall._call_region` now scores the share of the region's k-mers found anywhere in a
  reference (no coordinates, so no alignment is needed and an indel cannot shift a window off its counterpart). The
  old score divided by the smaller k-mer set, which over-credited references shorter than the genome. Test added.
  Still not a substitute for a real alignment where exact boundaries matter.
- **Salt in the pipeline.** `--salt_file` (and `genosuv ... --salt-file`, or `GENOSUV_SALT_FILE`) reads the salt from
  the first line of a file. In the pipeline the file is staged into the `EXPORT` task, so `.command.sh` and the
  Nextflow reports show only its name. `--salt` still works and still leaves the salt visible. Linted, not run by
  Nextflow.
- **Export schemas** (SORMAS, Pathoplexus, DHIS2, GenBank field names) remain unverified against the current
  published specifications; do not submit those files unchecked.
- **Strict-syntax bug found by the first real launch.** Nextflow 26.10 refused the workflow with "`q` is not defined":
  the shell-quoting helper was a closure assigned with `def q = { ... }` inside the `EXPORT` script block, and the
  strict parser does not resolve it. It is now a top-level function (`shellQuote`). `nf_lint` could not catch this;
  `nextflow run ... -preview` (which compiles and wires the workflow without running tasks) now passes with real
  inputs and `--salt_file`. Run that check after any workflow edit.
- **Stale container image.** The first real launch stopped at `PREFLIGHT_IMAGE` ("invalid choice: 'selftest'"): the
  `genosuv:0.1.0` image was built before the code it must run. The pre-flight check was right; the app now prevents
  the situation. The generated `run_pipeline.sh` first checks that Docker is installed and running, compares a
  fingerprint of the pipeline code (`wizard.source_stamp`, stored in the image as label `org.genosuv.src`) with the
  image's, and rebuilds the image when they differ. After a rebuild it starts Nextflow without `-resume`, because
  Nextflow cannot tell the image changed. Edits to the desktop app alone do not change the fingerprint.
- **Per-tool settings.** Every tool in the read-to-tree path now has settings the user can change (`genosuv/tool_params.py`,
  50 settings): fastp (quality, length, N, trimming modes, adapters auto/none/custom, poly-G, complexity, duplicates,
  overlap correction), minimap2 extras for host removal and mapping, Kraken2 (confidence, hit groups, base quality,
  memory mapping), base and variant calling (base quality, depth cap, QUAL, allele share, mapping quality), MAFFT mode,
  IQ-TREE (model, bootstrap, SH-aLRT, seed), TreeTime (clock filter, confidence, rooting, fixed rate), HyPhy (methods,
  p-value) and the k-anonymity level. The page shows them per tool, with drop-downs for closed lists and suggestion lists
  for numbers and text that still accept any value in range; each has its limits shown and a "changed" count. Defaults
  equal the previous fixed options, so an untouched run is unchanged (a test keeps `nextflow.config`, the Groovy fallbacks
  and the schema equal). Free text cannot contain shell characters or an option the pipeline owns (`-o`, `--thread`...), checked on
  the page's server and again in `workflows/lib/ToolArgs.groovy`, which was executed under Nextflow for defaults,
  custom values and rejected inputs. Cross-setting mistakes (custom adapter with no sequence, no branch support, a
  minimum read length longer than the reads) are reported before the run. Not covered: tools whose behaviour is fixed by the
  data rather than a choice (BCL Convert, MultiQC, Nextclade datasets) and the demultiplexer, which has its own settings.

## Addendum 26 - what was taken from the earlier REACH platform (2026-11-13)

Three read-only reviews of `F:\OLD\source\REACH\REACH` (a donor/grants platform with a bioinformatics and modelling layer in
`reach-api/app/analytics/services`), then a read of the sources chosen for porting. Most of REACH is out of scope (donor, grant,
AMR, vaccine, GIS and DAG-orchestrator code; a scraper with built-in fake alerts). Its design documents are AI-written
"complete" reports and several files they name do not exist. Nothing was copied from `.env*` files, deployment guides, user
folders, the 496 MB human VCF or the databases.

Within GenoSuv's scope, one module was adopted:

- **`genosuv/phylogeo.py` and `genosuv phylogeo`** (optional step "Places on the tree", `--run_phylogeo`). From REACH's Fitch and Mk
  code, rewritten: a parsimony score is compared with the same score on shuffled tip labels (permutation test); ancestral
  probabilities come from an inside and an outside pass, so every node, not only the root, is conditioned on all tips (REACH's
  version used the subtree below each node, which is right only at the root; a brute-force test now pins this); transitions are
  expected counts per branch rather than counts of branches where best guesses differ; polytomies are scored exactly (Sankoff);
  places with fewer sequences than a threshold are pooled as "Other". Output states plainly that it describes the sequences, not
  the route or direction of spread. Validated against closed-form and brute-force values, not against BEAST or another tool.
- Already present in GenoSuv, so not ported: Robinson-Foulds (`evolution.rf_distance`), Newick parsing (`phylo.parse_newick`), SNP
  distances and clusters (`distances`, `cluster`), Nei-Gojobori dN/dS (`dnds`).
- Not ported: the amplicon and QC-gate modules (this pipeline maps capture-library reads to a reference; no primer scheme), the
  case-count models (Rt, nowcasting, anomaly detection, spatial statistics, compartmental models) and the 774-LGA name list,
  pending a decision that those belong in a genomic toolkit.

## Addendum 27 - pathogen profiles: one pipeline for more than Lassa virus (2026-11-13)

Question: can the pipeline serve other pathogens, or does each need its own? Answer implemented: one engine, one JSON
profile per organism (`genosuv/data/pathogens/`), chosen in the first step of the page (`--pathogen`, default `lassa`).
Separate pipelines per organism would have meant maintaining six copies of the same mapping, calling, QC, tree and
export logic; the differences are data (segments, lengths, lineage scheme, thresholds), not code.

What moved into the profile: the segment list (Lassa S and L; `G` for one-segment viruses), expected lengths and bounds,
the lineage-designation pattern (so a clustering label is never shown as a lineage, per organism), the PASS/PARTIAL cut-offs,
reference accession and NCBI query, Nextclade dataset names, whether amplicon protocols are typical, which organism-specific
modules apply (the Lassa assay and GPC analyses are Lassa-only and are hidden and skipped otherwise), a status line and
caveats. The workflow reads the same files (`workflows/lib/Pathogen.groovy`), loops over the profile's segments instead of
`S L` (six places), passes the choice to every task as `GENOSUV_PATHOGEN`, and refuses an unknown name at once with the
valid ones. The Python tools take `--pathogen` after any command (or the environment variable).

Added with it: primer clipping for tiled-amplicon protocols (`--primer_bed`: `samtools ampliconclip`, soft clips, with a
per-sample record of what was clipped or why not; applies only when the chosen reference carries the scheme's accession),
`--nextclade_dataset` for single-segment pathogens, `--refs` as the neutral name of `--lasv_refs`, `genosuv fetch-panel` (the
profile's reference genome as a starting panel), a sample-table column `completeness_primary`, pre-run checks (a panel of the
wrong organism, segment tags, primer BED validity), and a Pathogen step in the page with a profile card.

Verified: Lassa is byte-for-byte as before where it can be checked (segment detection compared with the old function over
a grid, lineage rule, lengths, thresholds, the previous test suites). A synthetic single-segment genome (29.9 kb, two
planted clades, 8 samples, paired reads) ran through the whole Docker pipeline under `--pathogen sars-cov-2`: segment `G`
throughout, completeness 99.7 to 99.8%, a tree whose planted split is present, and the sample table, report and exports
written. The Lassa pilot data was run again with no pathogen setting as a regression.

Not done, stated plainly:
- Only Lassa has run on real data. The SARS-CoV-2, Ebola, mpox and measles profiles carry published reference accessions and
  approximate lengths, and each is marked "profile only". None has been validated against known results.
- Measles genotyping uses a 450-base region that many laboratories sequence alone; whole-genome completeness will call such
  samples FAIL or PARTIAL. A region-aware completeness is not built.
- Organism-specific analyses (selection, structure, assays, vaccine match, clinical metadata and the FHIR, DHIS2 and SORMAS
  exports) remain Lassa and Nigeria specific. Gene annotations per organism would be needed to generalise selection.
- Nextclade dataset names are given from memory of current names and change; check `nextclade dataset list`.
- Primer clipping is tested with `samtools ampliconclip` on a toy alignment, not on a real amplicon run, and a primer BED
  designed on a different reference than the panel's is skipped (recorded, not silent).

## Addendum 28 - 29 pathogen profiles, verified; region-aware QC; the gene of interest for any pathogen (2026-11-13)

**Profiles.** Addendum 27 gave the pipeline one profile per organism; five existed. There are now 29 viruses plus a generic one: Lassa; Ebola,
Sudan and Bundibugyo viruses; Marburg; Crimean-Congo haemorrhagic fever; Rift Valley fever; yellow fever; dengue (serotypes 1 to 4); Zika;
chikungunya; West Nile; mpox; measles; rubella; mumps; poliovirus; SARS-CoV-2; MERS-CoV; influenza A and B (eight segments); RSV (A and B);
hepatitis B, C and E; HIV-1; rabies; Nipah; norovirus. Seventeen are marked as priority in Africa. Nothing is bacterial or parasitic: the
pipeline maps reads to a reference genome and the profile concept assumes a small genome of one or a few segments.

**What a profile holds now.** Besides segments, lengths, lineage scheme, QC thresholds, reference, Nextclade names, amplicon notes, status and
caveats: category and regions; genome type and topology (HBV is circular); variants with their own accessions and datasets (dengue 1 to 4,
poliovirus 1 to 3, mpox clades, RSV A or B, influenza subtypes); target regions (measles N450, rubella E1, mumps SH, poliovirus VP1, HIV-1 pol,
dengue E, rabies N, norovirus junction, RSV G, yellow fever prM-E); reference strategy (one reference, a lineage panel, or variant-matched) and
the minimum panel size; reliability flags (high diversity, recombination, reassortment, repeats); the gene of interest with its protein
sequence; the annotation of every CDS and mature peptide; NCBI taxon and organism; ICD-10 and SORMAS disease where known; programmes; and a
record of what NCBI returned when the profile was built.

**Nothing is taken from memory that can be looked up.** `tools/pathogen_registry.py` holds only what cannot be looked up (which reference to
start from, lineage patterns, protocols, caveats). `tools/build_pathogen_profiles.py` takes every accession, length, gene annotation, antigen
protein and taxon from NCBI and refuses an accession NCBI does not return; every Nextclade dataset name is checked against the current index
(`data.clades.nextstrain.org`); reference synonyms are recorded only after the two sequences are compared (MN908947.3 and NC_045512.2 are
identical). `genosuv pathogens check <id>` repeats the check. Corrections this found: the real Lassa S and L RefSeq lengths are 3,402 and 7,279
(the old defaults 3,400 and 7,200 are kept on purpose so Lassa results do not move; the NCBI lengths are recorded); a Marburg RefSeq version
had moved; Zika and chikungunya have no mature-peptide annotation, so no envelope protein is stored for Zika; Ebola, Sudan and Bundibugyo have
Nextclade datasets (the earlier note in Addendum 27 that Ebola had none was wrong); Lassa has none.

**Region-only samples (measles N450 and the like).** A sample whose called bases lie in one window no larger than 1.35 times the largest target
region, at least 90 percent called, and holding at least 80 percent of the smallest region, is `REGION_ONLY`, not FAIL. No coordinates are
needed, so it works whatever reference the sample was mapped to. It is judged on its region for the lineage gate, written (with a margin) to
`region_only.fasta`, and typed with the region's Nextclade dataset when one exists. Not done: region-level trees that put full genomes and
region-only samples together.

**Nextclade.** `--nextclade_auto` downloads the profile's datasets inside the run (the whole-genome one per segment, and the region one) and
merges the calls: the whole-genome call wins, except for a region-only sample, which takes the region dataset's call.

**The gene of interest for any pathogen** (`--run_antigen`, or your own `--ref_gpc`). This replaces the Lassa-only GPC step. Running it on real
genomes exposed two defects that synthetic test genomes had hidden: the ORF search looked at the forward strand only, so **Lassa GPC (annotated
on the complementary strand in the genome-sense RefSeq) was never found in a real sequence**; and a mature protein inside a polyprotein (the
flavivirus envelope) came back as the whole polyprotein. Both are fixed: both strands are searched, and the matching window is cut out. Checked
on real RefSeq genomes: Lassa GPC, SARS-CoV-2 spike, dengue E, measles H and rabies G are recovered exactly (identical to the stored protein).
The assay check now takes its segments from the profile; the FHIR codes, SORMAS disease, DHIS2 labels and submission organism names follow the
active pathogen (and refuse where the profile has no code, rather than guessing). Not generalised: the clinical metadata columns (Ct values,
Nigerian state and LGA), the SNOMED organism code (only Lassa has one; others get a text description), and the selection tests, which need at
least four samples with the gene.

**Primer clipping on real data.** Three public clinical SARS-CoV-2 runs from Nigeria (SRA PRJNA916503: SRR22908532, SRR22908525, SRR22908535;
MiSeq, November and December 2020), the ARTIC V3 primer BED (`nCoV-2019.primer.bed`, contig MN908947.3), the SARS-CoV-2 profile, the reference
fetched with `genosuv fetch-panel`, Nextclade downloaded by the run. Result: two samples PASS (completeness 99.96 and 98.5 percent without
clipping, 99.87 and 97.4 percent with it; both Nextclade clade 20B, QC mediocre and good), the spike gene was extracted from both (1,273 amino
acids, 3 and 5 substitutions against Wuhan-Hu-1), and the third sample had 37 mapped reads (a negative or failed library) and was reported FAIL
without stopping the run. Clipping soft-clipped 49,523 of 100,245 mapped reads in one sample against 19,176 without it. Caveats: the submitters
did not state the scheme (ARTIC V3 is an assumption, supported but not proved by the jump in clipped read starts); there is no ground-truth
consensus to compare with, so this shows the steps work and behave sensibly, not that clipping makes the consensus more accurate; and the
public wastewater runs tried first (PRJEB48985) contained almost no SARS-CoV-2 and so said nothing. Two further defects were found by running
real data and are fixed: the selection step failed the whole run when no sample had the gene, and a published BED names its contig by the GenBank
accession while the panel holds the RefSeq one (now handled through the verified synonym).

**Other results.** A synthetic measles-style dataset (four region-only and four whole-genome samples, the real measles H protein embedded) ran end
to end under `--pathogen measles --nextclade_auto true --run_antigen true`: the four region-only samples were REGION_ONLY (543-base window,
N450), the others PASS, both Nextclade datasets were downloaded and run, the merged table was written, and the H gene was extracted exactly from
each whole-genome sample. (The Nextclade calls on those random genomes are meaningless; what was checked is that the steps run.)

**Still not done.** Only Lassa has been run on real data as a whole pipeline. SARS-CoV-2 now has a real-data run (above); the other profiles have
their reference data checked against NCBI but no run. Gene annotation of the nonstructural genes is stored but not used. Rotavirus and other
multi-segment enteric viruses, bacteria and parasites are not covered. The influenza RefSeq genomes are 1934 and 1940 laboratory strains: a current
panel must be supplied. HIV-1 reference-based consensus is unreliable by nature and is flagged as exploratory.

## Addendum 29 - references that fit influenza and HIV-1, and results checked against known types (2026-11-13)

**Influenza.** The RefSeq genomes (A/Puerto Rico/8/1934 and B/Lee/1940) are laboratory strains and were poor references. Each subtype
now has recent strains taken from GenBank complete sequences: H3N2 A/Darwin/6/2021, H1N1pdm09 A/Victoria/2570/2019, B/Victoria
B/Washington/02/2019. The builder finds the eight segment records of a named strain (`profile_verify.resolve_flu_strain`: complete coding
sequences of plausible length, no clones or partial records, the most recently created record for each segment), tries fallback strains
if one has no complete set, and records which strain and which accessions it used. `genosuv fetch-panel --variant all` writes a
two-subtype panel with every segment tagged. Not done: the B/Yamagata lineage (no complete recent set was found, and it has not been
confirmed in circulation since 2020); and B/Washington/02/2019 is assembled from records of several submissions of the same strain.

**HIV-1.** One reference cannot serve a virus this diverse. The profile now carries a nine-subtype panel (B, A1, C, D, F1, G, J, CRF01_AE,
CRF02_AG) and `fetch-panel` downloads all of it by default (`reference.default_panel`); each sample maps to its nearest reference, and the
labels form a recognised subtype scheme, so the screen reports subtypes. NCBI confirms the accession and length of each reference, and a
subtype in the record title for C, F1 and J only; A1, D, G and the CRFs follow the Los Alamos reference set and are not confirmed by NCBI.
The profile says so. HIV-1 consensus remains reference-based and is still described as exploratory: recombinants and highly divergent
sequences are poorly served.

**Checked against known types, not only against themselves.** Reads were simulated from real GenBank genomes whose type is stated in the
record, and run through the Docker pipeline with the matching pathogen profile:
- Measles: nine samples from six real genomes (genotypes D8, B3 and H1; the record states the genotype). Six were whole genomes (PASS,
  93 to 97.5 percent complete), three were sequenced over the N450 region only (REGION_ONLY). Nextclade, downloaded by the run, called the
  right genotype for all nine: the whole-genome dataset for the six, the N450 dataset for the three region-only samples.
- Influenza A: real A/Perth/16/2009 (H3N2) and A/Michigan/45/2015 (H1N1pdm09), eight segments each, against the two-subtype panel: both
  assigned the correct subtype, all eight segments PASS (96.9 to 100 percent).
- HIV-1: real NL4-3 (B), 21068 (C) and 92UG037 (A1): each assigned its own subtype by the screen, PASS (94.7 to 100 percent).
These are simulated reads of real genomes (0.3 percent errors, no host or adapter content): they test the references, QC, region logic
and typing, not a laboratory's wet-lab noise. They replace the earlier synthetic measles check, whose Nextclade calls meant nothing.

**A defect found by the influenza run:** with `--tree_min_samples 2` IQ-TREE refused two-sequence alignments and the whole run failed.
A segment with fewer than three sequences now gets "no tree" and the run goes on.

**Full test suite.** Run in full: 771 passed, 1 skipped, 1 deselected (it takes about 100 minutes on this machine). One static test that pinned the old text of a workflow line was updated; nothing else failed.

## Addendum 30 - the plan's missing components, built and wired (2026-11-13)

Built as optional steps (all off by default; each has settings in the page, a step in the workflow panel, a Nextflow process, a command and tests):

| Step | What | Verified with | Honest limits |
|---|---|---|---|
| BEAST skygrid (`23_beast`) | BEAST 1.10 GMRF skygrid XML from the segment alignments, run, summarised (HPD, ESS, root date, skygrid trajectory); refuses on too few or too narrow dates | Real BEAST 1.10.4 on a simulated set (truth inside the HPD; the chain was flagged not converged and said so) | Default chain is a starting point; BEAST X 10.5 XML untested; bioconda beagle-lib 4.2.0 crashes on CPUs without AVX-512, pinned to 4.0.1 |
| Transmission trees (`24_transmission`) | TransPhylo (dated tree) or outbreaker2 (alignment + dates) | Real R packages on a TransPhylo-simulated outbreak (30 of 32 high-support links right; outbreaker2 over-confident) | Lassa is mostly spillover: hypothesis only; generation-time defaults are placeholders |
| De novo assembly (`25_denovo`) | SPAdes (rnaviral) or MEGAHIT on samples with low completeness or few mapped reads; contigs placed on the panel; never added to the tree | Real SPAdes 4.3.0 and MEGAHIT 1.2.9 on simulated divergent samples; recovered up to ~15% divergence, reported a gap at 20% | Nucleotide placement stops working near 15-20% divergence |
| Epitope and glycosylation (`26_epitopes`) | MHC class I binding of reference vs sample peptides, sequon changes | Real MHCflurry 2.3.28 (known binder scored as expected) | NetMHCpan and NetNGlyc are licensed (DTU): runners and parsers tested on fixtures only; the default HLA list is not population-matched; binding is not escape |
| Case-count models (`29_epi_models`) | Rt (Cori-style), nowcast, unusual-week signals (Farrington-style, EARS C2), SEIR scenario; from REACH, rewritten | Simulated epidemics with known truth (Rt interval coverage 90-99.5%, false-alarm rates near the stated level, SEIR vs closed form) | Not validated on real data; from the sample table they describe sequenced samples, not incidence; REACH's nowcast, "Farrington" and EARS code were wrong and were not ported as written |
| Quarto report (`27_quarto`) | Pure-markdown `report.qmd` rendered to HTML and Word | Real quarto 1.9.38 | The standard HTML report stays the default |
| ENA / Pathoplexus package (`28_submission`) | One folder per repository from the anonymised release only; never uploads or asks for credentials | ENA and Pathoplexus pages read 2026-11-13; real Nextflow run | Lassa is not a Pathoplexus organism; some Pathoplexus required-field details unverified; collector, authors, accession, terms are never invented |

Wiring: every setting is in `genosuv/tool_params.py` (so the page draws and validates it and `nf_args` passes it), every step is in `genosuv/pipeline_steps.py`, defaults are in `workflows/nextflow.config` (a test keeps them equal), and the pre-run check warns about missing tools, missing prerequisites (TransPhylo needs TreeTime; epitope prediction needs the gene step) and missing consent for a submission package.
The tools are not in the main image: one image per group (`containers/Dockerfile.extras`) or one conda environment per group (`tools/setup_extras.sh`), offered as optional items in Set up this computer. `tools/nf_lint.py` now reads every file in `workflows/modules/`.

## Addendum 31 - real public reads, the NCBI key, and what is still unvalidated (2026-11-14)

**NCBI key.** Settable in the app (Set up this computer -> NCBI access) or through `NCBI_API_KEY`; stored per user, never returned or logged, signed into E-utilities URLs only. It raises the limit from about 3 to 10 requests a second. B/Yamagata now has its own reference and Nextclade dataset.

**Real-read harness** (`tools/validate_real.py`): finds public Illumina runs through NCBI/ENA, rejects runs with reads under 50 bases or too little of the organism (expected depth under 20x), downloads the first 150,000 pairs, and runs the pipeline.

| Result on real reads | Pathogens |
|---|---|
| Whole genome PASS, correct type where Nextclade applies | dengue (DENV2, DENV3), Ebola Makona, HCV, mumps (G), Lassa (S and L), rabies (one run), RSV, influenza B (all 8 segments, B.8) |
| Partial or low | nipah (85-88%), poliovirus (about 73%), Sudan ebolavirus (69-80%), CCHFV (30-53% per segment), norovirus, zika |
| Reads map but few positions covered (targeted or amplicon data, not confirmed as a defect) | mpox, West Nile, yellow fever |
| Too little organism in the run | HBV (SRR30889294, probable 5'RACE amplicon), HIV-1 (SRR39941485, 0.6% of reads map), MERS-CoV, HEV |
| No suitable public run found or run did not complete | marburg, rubella, RVFV, influenza A, chikungunya |

Defect found and fixed: an empty `synonyms` object in a profile crashed MAP_CONSENSUS (HBV, HIV-1).

**Still not validated on real reads:** influenza A, HIV-1, HBV, marburg, rubella, RVFV, chikungunya, B/Yamagata. Their earlier checks use simulated reads of real genomes (Addendum 29). The full test suite passes except the check that wants the Docker image rebuilt.

## Addendum 32 - choosing what runs: studies, ready alignments and trees, example cohorts (2026-11-14)

**Studies.** `--study` picks the question: `full`, `phylo`, `typing`, `genome_qc`, `antigen`, `assays`, `surveillance`; `--stages a,b` runs exactly those; `--skip_stages` drops some. A stage needs other stages (the tree needs the genome quality gate), so prerequisites are added and listed with the reason, never silently. A skipped prerequisite is refused. `genosuv plan` prints the plan without running anything; the run writes it to `stage_plan.tsv`. The rules and data are one file (`genosuv/data/studies.json`) read by `genosuv/studies.py` and `workflows/lib/Stages.groovy`; `tools/smoke_stages.nf` ran 13 cases in Nextflow and both agree.

**Starting points.** Reads, finished genomes (`--fasta_dir`), a ready alignment (`--alignment_dir`, one `<segment>.aln.fasta` per segment) or a ready tree (`--tree_dir`). Inputs are checked by `genosuv import-study` (unequal lengths, repeated names, non-nucleotide characters, a tree whose tips are not in the alignment, a tree with fewer than 3 tips are all refused with the reason). Stages that cannot run for an input say why (a tree alone cannot give clusters or diversity). A reference panel is optional for genome, alignment and tree input; `--refs auto` downloads the pathogen's own reference. `--require_tree true` makes "no tree" an error.

**Example cohort.** `genosuv cohort fetch sars-cov-2-nigeria` downloads public GenBank genomes (spread over time, dated) and a metadata table, with provenance in `cohort.json`. Nothing is bundled.

**Real-data check.** 40 Nigerian SARS-CoV-2 genomes (2020-04 to 2022-09), `--study phylo --run_treetime true`, in Docker: only the tree-based stages ran (no report, surveillance or export), a tree of 40 tips, clock signal TEMPORAL_SIGNAL (r2 0.28, randomisation p 0.01), TreeTime rate 3.9e-4 substitutions per site per year. 31 of the 40 genomes were sampled in one month, so the dated result is weak; treat it as a test that the path works, not as an estimate.

**Limits.** Typing, antigen and other single-analysis studies were exercised by plan tests, not each by a real run. Dates given to the month alone are read as the 15th and flagged.

## Addendum 33 - fetch a chosen isolate by accession, and place it among public genomes (2026-11-14)

Adapted from REACH's contextual-phylogenetics module, cut to GenoSuv's scope (REACH has 93 pipeline kinds and 123 diseases, most of them outside this toolkit: proteomics, metabolomics, scRNA-seq, CRISPR design and so on; none were ported).

**`genosuv fetch <accession>...`** downloads a GenBank genome (MZ123456.1) or a public Illumina run (SRR/ERR/DRR, or a study/experiment that lists runs) with the submitter's date, place, host and strain, and `fetch.json` (provenance). Genomes and reads cannot be mixed in one call; long-read runs, runs with no FASTQ, and unequal read-pair files are refused with the reason; a record of another organism than the chosen pathogen is flagged. `--max-pairs` keeps the first N pairs.

**`genosuv context`** fetches published genomes of the same pathogen, chosen near your samples in time and place (REACH's scoring: temporal closeness, same country, full date, length), with four strategies (closest, temporal_uniform, geographic_weighted, max_diversity), duplicates and genomes over 5 percent ambiguous bases removed, your own accession excluded, and `context.json` with the query, date, every accession and a SHA-256 of the FASTA. In the pipeline: `--context_fasta file` or `--context_auto true`. Context genomes are written as `ACCESSION|context|SEG`: they appear in the tree and its alignment, are never counted as samples, never enter the sample table, and cannot make a tree on their own.

**Page.** The Data step has "Fetch an isolate by accession" and "Fetch context"; both settings are in the settings list.

**Real data.** Fetched MZ021680.1 (GenBank genome) and DRR1229455 (paired run, 20,000 pairs) from the live archives. A search for Nigerian SARS-CoV-2 genomes found 965 candidates, of which only a fraction were usable: 143 of the 168 examined were mostly N and dropped, which is why the pool is searched wide.

**Pipeline run with context.** Nigerian SARS-CoV-2 samples plus 25 fetched public Nigerian genomes (2020 to 2022), `--study phylo --context_fasta ...`, in Docker: a 68-sequence alignment and tree (43 samples + 25 context); the sample table and the clusters held only the 43 samples (no context row); the clock-signal check and TreeTime ran (TreeTime dated 37 tips and filtered the undated context tips). The run had 43 samples, not the 40 intended, because an earlier fetch had left 3 stale genomes in the folder; fetching again now replaces earlier files. The tree step took about 25 minutes (IQ-TREE model search plus 1000 bootstraps on 68 genomes).

**Limits.** Context is chosen by metadata, not by phylogeny, so it can miss the closest relative. For multi-segment pathogens the segments are fetched separately and are not linked to one strain. Influenza strain matching is not done. Outgroup rooting, REACH's saved panels, Nextstrain and GISAID sources, and its frozen datasets were not ported.

## Addendum 34 - help for every page (2026-11-14)
Every page, step, window and dashboard tab now has a help icon that opens a popup, and there is a searchable Help centre (header button or the `?` key).
- **One source.** `genosuv/data/help_src.json` (handwritten topics) is merged by `tools/gen_help.py` with one topic per pipeline step taken from `genosuv/pipeline_steps.py` (so a step's help cannot drift from the step) into `genosuv/data/help.json`: 61 topics (8 getting around, 19 pages, 4 windows and panels, 1 reports and dashboards, 29 pipeline steps). Tests fail when the file is stale, a step has no help, a topic has an empty summary, an HTML tag, an external URL or a missing related topic.
- **How it is attached.** The page is not rewritten: `help.js` adds the icons at run time from a table of selectors (headings, panel titles, dialog titles, the open pipeline step, the open tab of the BaseSpace and Git panels, the console) and watches for content that appears later. The server inlines `help.css`, `help.json` and `help.js` into the page at serve time through one placeholder, so the page works offline and the build id covers the help files.
- **Safety and access.** Help text is built with text nodes, never HTML strings (a test greps for `innerHTML`); the popup is a native dialog (Esc, backdrop click, focus returns to the icon); the icon is a button with `aria-haspopup="dialog"` and an `aria-label`; the popup fits 320 px; a Copy button copies the topic as plain text.
- **Dashboards.** The shared framework adds a heading with a `?` to every tab, populated from the page's own data: what the tab shows (panel titles and captions), how to read it (the pack's rules), what can limit it (live counts of panels not assessed or with too few records and the prerequisites they name), privacy (k, place level, anonymous labels) and tips; plus a global Help button (versions, parameters hash, how suppression works, how to cite). All seven packs get it without changes.
- **Found on the way.** The outcomes pack and the negatives pack both registered a drawing routine named `schematic`, so on a page carrying both, the negatives panel broke; the outcomes one is now `outcome_schematic`.
- **Not done.** Screen-reader testing with a real reader; help for the standalone session-report page; panel-level `?` in dashboards (captions exist).

## Addendum 35 - an interpretation behind every dashboard panel (2026-11-14)
Each panel of every dashboard pack now has a ? button beside its title that opens an interpretation pop-up: what it shows, why the analysis, how it is computed and with which settings (live values, default/changed, "operational default, not validated"), which result files, sample-table columns and pipeline steps the numbers came from, what the values say now, how to read their size, what it can inform and the cautions. Three things are generated, not typed: the data sources (recorded while the panel is built), the settings table (read from the run's own settings) and the "what the values say now" sentences (from the panel's own table, with exact n and 95% intervals). The static text is written per pack by someone who read the pack's builder; panels without an entry still get a complete generic card. Language rules (no "significant", "proves", "caused", "CFR"; intervals and exact n; never causal) and the small-cell rule (a count below k is never spelled out) are enforced by tests. Printing appends a compact block per visible panel; the page-level help downloads every card as markdown. Limits: the generic sentences are table-driven and neutral, so panels with unusual tables read plainly until a pack registers its own sentence; the text has been checked by tests and by reading, not by users; wording for the four packs written by other builders (coverage, negatives, assays, outcomes) is generic until their registries exist.

## Addendum 36 - readiness, cohort and operations pages, and the antiviral target-site workstream (2026-11-15)
Three new dashboard packs and a new optional pipeline step. Status: **tested on simulated truth only, not validated on real data.**

**Overview (`kind=all`, first page).** Built last from the statuses the other packs reported, so it cannot drift from them: a funnel from the sample table to a usable genome, a bar per pack of available / insufficient / not assessed panels, and a ranked list of the missing inputs with the exact setting each one belongs to. It answers "what can this run actually support, and what unlocks the most next".

**Cohort and diagnostics (`kind=cohort`).** Onset-to-collection and onset-to-admission delays (complete cases, median with interquartile range, bootstrap interval at n>=30, dates entered backwards counted as entry issues and masked below k), agreement between the two PCR targets (mean difference, 95% limits of agreement, Spearman with a Fisher-z interval, Deming slope), median Ct per period, positivity per period with Wilson intervals, who has a decided outcome (by state, age band and sex, Wilson intervals, both sides of every comparison must clear k), metadata completeness with pooled missingness patterns, and a limits card written from this run's own counts (events per variable at the current number of decided outcomes).

**Operations (`kind=operations`, internal tier).** Never in `all`, never in a DAVT export, and written only when named: task status, latency and memory per process from the workflow trace (a truncated line is counted as unreadable, never as a task), the stage plan with paths withheld, demultiplexing balance against the even-loading line with a Wilson interval on the undetermined share, read-quality distributions and what the filter removed, the QC gates with each sample counted once at the gate it fails, identifier reconciliation, and the recorded tool versions.

**Antiviral drug-target sites (step `amr`, dashboard `kind=amr`).** The workstream the research plan listed and the code did not have. GenoSuv ships **no resistance catalogue**: the targets, markers, regions and phenotypes are user files and a row without a stated source is rejected with its line number (`genosuv/amr_inputs.py`). The screen (`genosuv/amr.py`, `genosuv amr`) locates each target gene in every genome, reads the marker codon and records one of reference, variant, marker_alt, other_variant, deletion or uncallable. The rules it exists to enforce, each with its own test: **unknown is not reference** (an unreadable residue leaves the denominator and is counted in the loss accounting); a terminal gap is missing sequence, not a deletion; an ambiguous codon is called only when it has a single reading; the reverse strand gives the same answer as the forward strand. Outputs go to `30_amr/` with a status file naming every table read and its checksum. The dashboard reports carriers over readable genomes with Wilson intervals, withholds counts between 1 and k-1 (a zero is shown exactly, since it points at nobody), lists variation inside the target regions that is **not** in the marker table, and shows blocked cards for treatment-emergence (needs exposure and sample timing) and bacterial feasibility (needs a Kraken2 database). No panel calls a genome resistant, and a test greps for the phrases that would.

**Privacy.** The page is public-safe: `dashboard.build` accepts `show_ids` and ignores it, so identifiers never reach any page; the key stays in `dashboard_id_map.tsv`. One row per patient everywhere (`Results.primary()`), so repeat libraries cannot count a person twice.

**Not done yet.** The frozen pre-vaccine baseline, equal-n route stability and the cluster evidence cards. (The reference-anchored position map and relatedness pack shipped as the `posmap` step and the alignment pack; cases-by-period denominators shipped as `common.case_counts` with the two lineage panels that divide by it.)

## Addendum 37 - phylogeography: arrivals, sampling-balance and cluster evidence (2026-11-16)
Three panels added to the phylodynamics pack, all computed from the ML tree and the recorded places, so they work without BEAST and on real data. Status: **tested on planted trees and on the simulated fixture, not validated on real data.**

**How many separate arrivals does each place need?** (`pg_introductions`) Fitch parsimony places the trait on the tree (`genosuv/phylo.py: fitch_states`) and reports, per place with at least k genomes, the genomes sequenced there against the fewest branch changes entering it, plus the place the reconstruction starts in. Many genomes per arrival is consistent with local chains; about one genome per arrival is consistent with repeated introduction. The count is stated as a minimum of one topology, never as a count of events.

**Do the movements survive even sampling?** (`pg_route_stability`) `fitch_subsample` repeats the reconstruction 20 times, each repeat keeping at most the same number of genomes per place, and reports the share of repeats in which each movement and each starting place recurs. This is the equal-n robustness check the plan asked for: a movement that appears in nearly every repeat does not depend on one place being sequenced more; one that appears rarely is as much a sampling artefact as a finding. It is deterministic for a given seed, and a test asserts that.

**Evidence for each group of close genomes** (`pg_cluster_cards`) One card per cluster of at least k genomes with an evidence ladder: dated genomes, onset dates, months spanned, one clade or several, and the arrivals its place needs; then one line of what the pattern is consistent with and one line of what it cannot establish. A place inside a cluster is named only when k of its genomes are there.

**Language.** No panel says a case was infected by another, and none names a source. Tests ban the claim phrases while allowing the explicit denials, and check that no sample identifier reaches the payload. For Lassa fever the cards repeat that most human infections come from rodents.

**Found on the way.** An interpretation card used the phrase the pack itself bans ("recent introduction") without stating the depth rule; it now names the thresholds. The earlier privacy tests matched short numeric sample ids inside unrelated numbers, so they now match on token boundaries.

**Not done.** BEAST-free tMRCA per cluster, onset-based versus collection-based paired estimates, and the focus-locality configuration (`focus_places`): the cards cover every cluster that passes k instead.

## Addendum 38 - comparing runs (2026-11-16)
The cross-run half of the operations workstream, opt-in and internal only.

**One record per run.** `genosuv/runrecord.py` writes `results/pipeline_info/run_record.json` when a job ends (hooked into the server's job-finish path, best-effort: bookkeeping never fails a run). It holds counts and durations only: tasks, failures and retries per process, summed and longest task time, peak memory, samples and usable genomes, which steps ran and where the run stopped, the watched settings, and a fingerprint of all settings. Every string passes `scrub()`, which replaces anything that looks like a path, a share or an address, so a record carries no identifier, no path and no host name. `usable genomes` applies the same gate the dashboard uses, including the rule that the depth gate applies only where the table records a depth.

**Comparing them.** `genosuv dashboard --runs-root FOLDER` (or `runs_root=` to `dashboard.build`) adds a third tab to the internal operations page: every run with how it ended and what it produced, where runs stop, step time per run, and the settings that differ between them with the fingerprint beside them. A run without a record is reconstructed from its folder and labelled "reconstructed", with its durations called lower bounds. Runs are labelled `Run 1..n` in collection order; folder names are withheld because they often name a site, a date or a batch of patients, and a test asserts they never reach the page.

**Why it is off by default.** It reads outside the run being reported on. Without the option the four panels say exactly that, naming the option, and nothing is read.

**Tests.** A fixture builds four runs with a planted interruption at the consensus step, a planted change of `min_depth`, and one run with no record so it must be reconstructed. Tests check each planted fact appears, that the fingerprint changes when a setting does, that folder names and laboratory identifiers never reach the payload, and that every other pack tolerates the new option.

## Addendum 39 - the AMR pieces that were missing, and where a catalogue comes from (2026-11-16)

**Reference proteins for the drug targets.** `fetchref.target_proteins` and `genosuv fetch-ref --what targets` read each target's protein from its own segment's RefSeq record and record the accession. Where a gene name matches two proteins of a record, neither is chosen: both are named so a person picks. Guessing there would put every position in the screen under the wrong protein, and nothing would look wrong.

**Minority variants, honestly mapped.** The screen now records which codon of the extracted gene each marker sits in, and `amr.minority_at_markers` returns a mapping report (rows seen, inside a target, outside). The variant caller reports positions on the mapping reference and the consensus is built on that same reference, so they share coordinates until an indel breaks it; when most rows land outside every target gene the step warns and the panel says the panel is unverified, instead of showing a quietly empty result. Writing that test exposed the real subtlety: the extracted gene can start partway into the reference, so reference and gene positions do not line up.

**Two stubs fixed.** The treatment panel looked for field names the metadata reader does not produce; it now looks for `ribavirin`, `treatment` and `timepoint` with the specification's names as aliases, and says which it found and which are still missing. The bacterial feasibility panel read a folder the pipeline does not write; it now reads `03_taxonomy/pathogen_calls.tsv`, pools organisms seen in fewer than k samples, and takes its read threshold from `amr_bacterial_min_reads` instead of a hard-coded million.

**Where a catalogue comes from.** `genosuv/amrcatalog.py` plus `genosuv fetch-catalogue`. GenoSuv ships **no** marker rows: a marker is a citable claim about a drug and a residue, and a wrong residue behind a clinical-sounding word is the failure this workstream exists to avoid. What ships instead is the machinery: a registry of public sources with URL, licence and coverage (Stanford HIVDB, Stanford CoV-RDB at the time of writing, both checked before being registered); a validator that rejects a row without a citation, with a position outside the protein, an unknown evidence tier, or a duplicate id, each with its line number; a writer that marks every fetched row `draft` and keeps the licence and fetch date with it; and a `load()` that tells each pathogen's page plainly that no sourced catalogue exists for it, which is a blocked question and not a finding of no resistance. A source with no parser in the build says so and gives the URL, rather than returning rows nobody checked. The dashboard gained a panel showing what this run used, what ships, and the registered sources with their licences.

**Status.** Tested on synthetic truth only. Nothing here interprets a patient's result; the HIV-1 profile's stance travels with any catalogue written for it.

## Addendum 40 - the AMR target map (2026-11-16)
The signature figure of the AMR pack, built from the specification in Downloads\AMR: three layers on one residue axis.

**Layer 1, the protein.** Drawn to scale from the fetched reference protein's length, with the supplied regions as blocks above it. Overlapping regions take their own sub-lanes rather than stacking on top of each other, and a block's colour says which kind of region it is (domain, active site, interface, motif), never that a change there matters.

**Layer 2, the markers.** One lollipop per marker at its own position: height is carriers over readable genomes, labelled `x/n`, with a Wilson 95% interval. A count between 1 and k-1 is withheld: the lollipop is drawn hollow and dashed with `<k` in place of the number. Shade is the evidence level in the supplied table, on one hue, never an effect size. A marker with fewer than ten readable genomes carries no interval.

**Layer 3, what could be read.** The share of genomes that called each residue, hatched where nothing was read and shaded where fewer than half could read it. This is the layer that keeps the other two honest: without it a stretch nobody sequenced looks conserved. It comes from a new per-residue aggregate the screen writes (`30_amr/amr_track.tsv`): callable count, variant count and entropy per residue, with no sample identifiers.

**Interaction.** Zoom presets (whole protein, halves, around the markers), hover for drug, reported effect, evidence and source, and click to pin. Pinning emits `amr_marker` on the shared bus and the rest of the pack highlights every row and label naming that marker; clicking again clears it.

**Tests.** The planted marker appears at its position with its planted carrier count and an interval containing the share; the readable band is a share per residue with the planted variant count and non-zero entropy at the marker; at a high k every marker is withheld with no count, no share and no interval; and no sample identifier or codon reaches the payload.

## Addendum 41 - the AMR marker screen (2026-11-16)
Panel 3 of the AMR specification: which markers vary where, with the comparison that is honest at this size.

**The grid.** Rows are markers, columns are groups (place, quarter or lineage, chosen in the setup table), and each cell is carriers over readable genomes in that group, printed `x/n`. Three views come from the same counts, computed once in Python: the share itself, the share rescaled within a marker (so rows with different denominators can be compared in shape), and the group's rank within the row. Switching view therefore cannot change which cells are shown, which a test asserts.

**Three cell states, three looks.** A cell where carriers and non-carriers both clear k, or where nobody carried it, shows its counts. A cell between 1 and k-1 shows `<k` in grey. A group with fewer than ten readable genomes at that marker is drawn dashed and empty, never as zero: too small to assess is not the same as absent.

**The comparison.** The two largest groups are compared marker by marker with Fisher's exact test, Holm-adjusted across the markers shown, and labelled exploratory. Nothing adjusts for place, time or anything else, and the note says so: groups differ in how they were sampled as well as in what they carry. Holm is tested against a hand-worked example and for monotonicity.

**Selection.** Clicking a marker's name pins it, which the target map and every table in the pack follow, and pinning from the map highlights the row here.

**Found on the way.** The rescaled view divided a rounded share by an unrounded maximum, so a row's largest cell read 99.99 instead of 100; and my own hand-worked Holm example in the test was wrong where the code was right.

## Addendum 42 - novel variation across the target regions (2026-11-17)
Panel 4 of the AMR specification: what varies inside the screened regions, including the substitutions nobody listed.

**The landscape.** One bar per residue of the screened regions, showing either how varied it is (Shannon entropy over the genomes that could read it) or how often the reference residue was seen, with a band underneath for how many genomes could read each one. A residue read by fewer than ten genomes is drawn as unread rather than given an entropy of zero, and is left out of the ranking and the region summary: the whole point of the band is that an unsequenced stretch must not read as conserved.

**Opening a residue.** Clicking one shows what was actually seen there as a sequence logo, where letter height is the information at that site, beside a table of residues with their counts and shares. A residue carried by fewer than k genomes is pooled as `other` in Python and never named, so a site can show fewer residues than were seen; the panel says so.

**The ranking.** Substitutions inside the regions that are not in the marker table, ranked by how many genomes carry them, with the reference residue, the readable denominator, the site entropy and the region. A listed marker never appears here, which a test asserts. Each region is summarised separately (readable residues, residues that vary, mean entropy, mean readable share) and only once at least ten residues could be read.

**Fixed on the way.** Region membership was being taken from the rows that record a variant, so only variable residues belonged to a region; it now comes from the region table's own bounds, so every residue inside a region belongs to it whether or not anything varied there.

**Language.** A novel substitution is an observation. The panel, its note and its card all say that it is not evidence the change does anything, least of all to a drug.

## Addendum 43 - minority variants at the marker sites (2026-11-17)
Panel 5 of the AMR specification. Its whole job is to keep two different statements apart: nothing was found, and nothing could be looked at.

**Who could be looked at.** Bars splitting the run into samples deep enough to assess, samples below the depth gate, and samples with no within-host reading at a marker at all. A sample below the gate is not assessable, which is a different claim from no minority variant.

**What was seen.** Frequencies counted into bands per marker, drawn as aggregate segments; a band holding fewer than k readings is withheld and drawn as a grey stub. No reading is ever drawn as its own point, and no per-reading frequency reaches the page. A depth-against-frequency grid gives the same counts the other way round, with small cells withheld.

**What a given depth could have found.** Curves of the chance of seeing at least three supporting reads at each depth, for 1, 2, 5 and 10 per cent alleles, with the configured depth gate marked. This is arithmetic on the binomial and uses no sample data, so it shows even when no within-host table exists: it is the honest answer to "we saw nothing", because at the depth most samples reach a 1 per cent allele is usually invisible. A test checks it against the binomial directly, that deeper never hurts, and that a rarer allele is harder to see.

**Which gate each reading met.** The status and exclusion reasons from the within-host variant step, counted and k-masked, so a strand-excluded reading is reported rather than silently dropped.

**Context and caveats, kept visible.** Treatment or ribavirin exposure is reported only where it was recorded, never inferred from sequence. The mandatory caveats stay on the panel: capture and amplification distort within-host frequencies, the consensus caller rarely reports alleles in the lowest few percent, and absence here is not evidence of absence.

**Fixture.** The synthetic run now plants minority alleles at the marker codon: eight deep enough to assess, six below the depth gate and five the strand gate excluded, each placed through the alignment rather than by assuming reference and gene positions line up.

## Addendum 44 - spread: lineages and how many separate origins (2026-11-17)
Panel 6 of the AMR specification, and the first use of the parsimony code the engine had been carrying unused.

**Lineage distribution.** Carriers over readable genomes in each lineage, with Wilson 95% intervals, shown only where carriers and non-carriers both reach k.

**Carriers against origins.** A dumbbell per marker: how many readable tips carry it, and the fewest separate origins a parsimony reconstruction on the segment's tree needs to explain them, with the ratio. Many carriers from few origins is consistent with one change spreading; about one origin per carrier is consistent with the change arising repeatedly. A marker with fewer than ten readable tips, or fewer carriers than k, carries no count and is listed with the reason instead.

**Wired through.** `genosuv amr --tree` (and the Nextflow process, which now receives the tree) writes `30_amr/amr_origins.tsv`. Clicking a dumbbell pins the marker, which the target map and the marker screen follow.

**Two corrections this exposed.** `amr.origins` had been written, tested and never called, and it treated a tip nobody could read as a non-carrier: it is gone, and the screen uses `phylo.fitch_states`, which lets a tip take no part at all. That function resolved ambiguous ancestors alphabetically, which for carrier-versus-other quietly made "carrier" the ancestral state and turned two scattered origins into one; it now takes a `prefer` state, and the screen passes the non-carrier, so the reconstruction never decides on its own that the ancestor already carried the change.

**Language.** An origin is a change along a branch of one tree. It is not a transmission event, nothing here says one case infected another, and the count is a minimum one topology allows rather than a count of events.

## Addendum 45 - time and place, and the ten panels complete (2026-11-17)
Panel 7, the last of the ten in the AMR specification.

**One marker at a time.** A selector drives the whole panel: a choropleth of the places this run holds, those places ranked with their intervals beside it, the share by quarter underneath, and place crossed with quarter as a table. Selecting a marker pins it, so the target map and the marker screen follow, and pinning elsewhere drives this panel in turn.

**Not shown is not zero.** A place or quarter with fewer than ten readable genomes, or whose carriers or non-carriers number fewer than k, is marked not shown everywhere it appears: grey on the map, listed under the ranking, labelled on the trend. The specification asks for exactly this, and the panel never substitutes a zero.

**The trend waits for four quarters** and reports no trend test, as specified. In the synthetic run every place-by-quarter cell is withheld, which is honest rather than broken: splitting sixty genomes twice leaves too few in each cell, and the panel says so in a line, pointing out that the map and the trend each split the data once and so can be drawn.

**Page size.** Only the states this run actually holds are embedded, so the page does not carry a whole country of outlines for three states of data.

**The ten panels.** Summary, target map, marker screen, novel variation, minority variants, spread, time and place, treatment link, bacterial feasibility and methods are now all present, computed in Python with the disclosure rules applied before anything reaches the page, and each with an interpretation card and planted-truth tests. Status remains: tested on simulated truth only, not validated on real data.

## Addendum 46 - the view in the address, one export, and a size budget (2026-11-16)
The page's hash now carries panel options as well as the pack and tab (`#pack/tab?key=value`), read by one
function on load and on every change, so a link reproduces a view and a link pasted into an open page is
honoured rather than silently ignored. Choices that change the whole page - a pinned AMR marker, a drilled
group - are written there by the bus itself. The header gained **CSV (all tables)**, which writes every pooled
table on the open page into one file, each block headed by its tab, panel and research question. Tables of
eight rows or more are drawn sixty at a time, with the full table still in the export and laid out whole for
printing. `dashboard.write` reports where the bytes go - markup, script, data, and each pack's share - against
a 12 MB budget; over budget is a warning naming the heaviest pack, not a refusal.

## Addendum 47 - reported cases as a denominator (2026-11-16)
`common.case_counts` reads the `case_counts` file once, accepting either delimiter and the usual column names
and, where the file has one, a place column; it reports the rows it could not use instead of halving the file
quietly. The period panel now carries a Wilson interval and withholds the share wherever it withholds the
genome count, because a share beside a visible case count hands that count straight back. A new by-place panel
shows where sequencing is thin against the cases reported there, matching names loosely and naming the places
it could not match rather than counting them as zero. `common.wilson` replaced four identical copies.

## Addendum 48 - a marker catalogue that can actually be fetched (2026-11-16)
`genosuv fetch-catalogue --source hivdb` parses Stanford's own mutation list from `hivdb/hivfacts` (The
Unlicense): the gene, position and amino acid from `drms_hiv1.csv`, the reference residue and protein length
from `genes_hiv1.json`, the class names from `drug-classes_hiv1.json`. A mutation listed for two drug classes
becomes one marker carrying both. The list states no per-row evidence, so rows are written with a new tier,
`catalogue_listed`, added precisely so the fetcher never has to choose between inventing "clinical" and
discarding a real catalogue; they stay `draft` until a person reviews them. `amrcatalog.tier_of` derives A/B/C
from what the build holds - A only when a reviewed row ships - and the CLI listing and the AMR catalogue panel
print it with its reason. A test fetches the live release and checks the format we claim to read is the one
published; it is skipped unless `GENOSUV_NETWORK_TESTS` is set.

## Addendum 49 - the Phase 4 extras (2026-11-16)
**Selection at the drug-target residues.** The AMR pack lays the HyPhy per-site fit beside the marker
positions, but only when `dnds.tsv` names the fitted gene as the gene the targets are in, and only after the
target table's own numbering offset is applied. A codon the fit did not cover is reported as not covered,
which is not the same as not under selection, and neither is a statement about any drug.

**Bacterial resistance elements.** An optional step runs AMRFinderPlus over the de novo contigs and pools the
reports. The denominator is the samples the tool was actually run on: a sample with no assembly was not
searched and is never counted as one without resistance genes. Elements below k samples are withheld, as is
the count of samples carrying any element. Both AMRFinderPlus column spellings are read and a file in neither
is an error rather than an empty result that would read as "nothing found". The panel says in full what a hit
is not: these libraries are probe-captured for a virus, so the bacteria are incidental.

**The gene on its structure.** `genosuv structure --pdb` writes a backbone trace - the alpha carbon of each
residue of one chain, centred, joined to the per-position substitution frequencies, counts below k withheld
and shares kept. `genosuv/pdbio.py` reads PDB and mmCIF, takes ATOM records of the first model and one
position per residue, and reports a residue with an insertion code rather than renumbering it. The dashboard
draws it as a trace the reader turns by dragging, with the view carried in the address: no structure library,
no network, no per-sample data.

**Four readings rewritten.** The generic reading described these panels wrongly - counting the same genomes
once per residue, adding sample counts across elements and dividing by the sum, taking a median of codon
numbers, announcing that four intervals exclude zero. Each now has its own reading built from the numbers that
mean something, including the denominator the panel actually used.

## Addendum 50 - closing the plan's register (2026-11-18)
An audit of the dashboard against the plan found the packs present and most analytics built, with a tail of
named panels that were not. They are now built, and the register itself is a test (`tests/test_plan_register.py`)
so the document and the repository cannot drift apart again: each named panel must exist, sit on a tab, and
carry a research question.

**Coverage and PCR (Appendix B).** Q12 asks where the laboratory found plenty of virus and sequencing still
failed; the reason now comes from the evidence map rather than a guess. Q14 compares each segment with the Ct
of the assay that targets it, which is the only like-for-like way to read the two. Q17 and Q23 ask whether
recovery is a run effect or a time effect, and whether near-identical genomes share a run more often than
chance - a contamination check answered as one permutation test, with runs numbered rather than named. Q22
counts positions where the consensus called a change while reads still read the reference. Q24 reports identity
to the reference by lineage, which is how a reference choice quietly shapes every distance on the page. Q13
adds what the coverage evidence says about the primer and probe windows, leaving the mismatch analysis to the
assay pack. Q19 asks whether a marker's carriers sit closer to each other than to readable non-carriers.

**Elsewhere.** Q29 recomputes the usable-genome count at several QC gates and reports the spread, saying which
rule was actually applied. Q32 replaces "the unknown outcomes could change everything" with the number of
unrecorded cases it would take to level each group difference. Q35 compares within-host diversity across Ct
bands only inside bins of similar depth, since burden follows depth whatever the biology. Appendix G's P7 adds
the onset-versus-collection comparison that says what using the fuller column costs.

**Accessibility (M6 item 6).** One polite live region, written by the controls the framework owns, so paging,
filtering, sorting, pinning and tab switches announce what the page now shows.

Status is unchanged: tested on simulated truth, not validated on real data.

## Addendum 51 - two more catalogue sources, parsed not guessed (2026-11-18)
`genosuv fetch-catalogue` gains parsers for CoV-RDB and the HCV-GLUE geno2pheno rules, each written against
the format the source actually publishes and checked against the live release by a network-gated test.

CoV-RDB is read only where it speaks about a single substitution: the in-vitro selection tables. Its
fold-change tables are about whole isolates carrying many substitutions at once, and attributing one isolate's
fold change to one of its substitutions would be inventing a claim. Gene synonyms are resolved so one gene
does not arrive under three names, and the wildtype residue is taken from the same release. 107 rows at the
time of writing, every one with a reference residue, nothing rejected by validation.

The HCV rule table gives 101 single-substitution markers and 13 rules that are not markers on their own -
combinations, deletions, "any residue at this position" - which are reported as problems with their line
numbers rather than split into something the source never said.

A third parser reads the BU-ISCIII influenza tables: 127 markers across NA, PA, PB2, M2, NP, HA and PB1,
with 196 records reported as problems because they name substitutions seen together rather than independent
markers. The evidence tier comes from each record's own account of how the substitution was observed, and the
inhibition level is passed through as the source's code rather than expanded into words it does not use.

Licences decide what may be shipped rather than merely fetched. HCV-GLUE states none, the influenza tables are
GPL-3.0 whose terms this project has not adopted, so it is fetched to a
folder the user names and refused a place in the shipped catalogue, with the reason given. Nothing is marked
reviewed without a person's sign-off, as before.

## Addendum 52 - the modelling programme, Phase 1 (2026-11-18)
Four models, each built to the programme's contract: a module of pure functions with a `run(inputs, params)`
entry point, a gate that refuses rather than fits noise, uncertainty on every estimate, and a
simulate-and-recover test with a calibration check.

**What a zero rules out.** Most markers in most runs are seen in nobody, and a share of 0% is not what that
means. The exact upper limit now travels with every zero, together with how many readable genomes would be
needed before 1% or 5% could be ruled out. Writing the interval exposed a trap worth recording: the two
Clopper-Pearson limits move in opposite directions, and reading the direction off the sign alone returns a
lower bound of 1.0 for 5 of 100.

**How much of a group difference is real.** A beta-binomial across places, periods or lineages, with the
spread tested against a single common rate and each group pulled toward it by as much as its own count
allows. Where the spread is no more than sampling noise, the panel says so first.

**Where sequencing stops being worth the reagents.** Recovery against Ct with the run held separately, giving
the Ct for an even chance and for four in five. The delta-method interval needed the covariance between the
coefficients: with only their standard errors, the interval on a cut-off of 28 ran from 21 to 36. Both shipped
fixtures refuse the fit honestly, so a panel test plants a known curve to cover the fitted path.

**Where coverage will fail.** Callability against the reference's own sequence features, fitted on the run's
evidence map. The site matrix reports genomes per position and a share, not a raw total over a bin; dividing
the raw total by the per-position count inflates the share by the bin width, which is how the first version
reported a share of 12.3.

Status unchanged: tested on simulated truth, not validated on real data.

## Addendum 53 - the modelling programme, Phase 2 (2026-11-19)
Four more models, same contract: pure functions, a gate that refuses, uncertainty on every estimate, and
planted-truth tests.

**The floor under a minority variant.** The background rate per substitution class, from control libraries,
with a Jeffreys prior so a clean class still gets an upper bound rather than a false certainty. Surfacing it
exposed a mistake worth recording: the variant table holds only the sites the caller nominated, so a rate
computed from it is the average frequency of called variants and came out at 48%. The panel now reports a
measured floor only where per-base control observations exist, keeps the 3% convention otherwise, and says
which of the two it is doing.

**One infection or two.** A one-against-two beta mixture per sample, chosen by BIC. A BIC gain alone is not
enough: two components always fit a noise band slightly better by halving it, and on single-infection noise
that passed, calling a mixture at 3.9%. A second population is now claimed only when it also sits materially
above the noise band, since below that a strain and ordinary within-host diversity are not separable.

**What explains variant burden.** A negative binomial with callable bases as the offset, so the model is
about a rate per readable base. The test that matters plants varying depth and no real effect; without the
offset that is reported as a Ct effect, and with it the interval covers one.

**Whether two markers travel together.** Fisher's statistic with its null replaced: carriers are shuffled
within clades, so shared ancestry is not counted as association. Descent alone gives a naive p of 0 and a
tree-aware p of 1. Getting the clade depth right mattered - descending to single tips makes every permutation
the identity and every p-value 1.

Status unchanged: tested on simulated truth, not validated on real data.

## Addendum 54 - the modelling programme, Phase 3 begins (2026-11-19)
**Bias bounds.** Every estimate on the outcomes page is computed over the patients who were sequenced, which
is not the patients who were infected. Saying so is a caveat and a caveat cannot be checked; the E-value says
how much unmeasured difference it would take, in a number comparable with the differences that were measured.
Death is common among these cases, so an odds ratio overstates a risk ratio and is converted first, which
lowers the bound honestly rather than inflating it. Where an interval already includes no effect the panel
says there is nothing to explain away instead of printing a number.

**Phylogenetic signal.** The same carrier share means two opposite things, and where the carriers sit on the
tree is what separates them. D is scaled between two nulls simulated on that tree, and both p-values are
reported because D alone is a position on a scale with no ends. On the fixture a single-clade marker reads
D = -2.7 against random labelling at p = 0.002 and descent at p = 1.0: clustered, and fully explained by
descent.

Two wiring faults are worth recording, since both fail silently. Tree tips are written `sample|segment` while
the screen keys on the sample, so matching the whole string finds nothing and reads as "no marker could be
tested". And the odds ratios on the outcomes page are carried on a field named `or`, not `value`; reading the
wrong one leaves the panel empty, which looks the same as a run with no associations in it.

## Addendum 55 - lineage share over time, and time to an outcome (2026-11-19)
**Lineage growth.** A multinomial fit of share on quarter against the most common lineage, with intervals and
a test of whether the lineages differ at all. The restraint is the design: it reports slopes and stops. A
share of what was sequenced is not a share of infections, since sequencing follows where the laboratories are
and which outbreaks drew attention, so a rising share can mean a lineage spread or that its places started
sequencing more. No forecast, no doubling time, no wording about transmissibility.

**Survival and the fatality share.** A share computed over resolved cases is biased while cases are still
unresolved, and biased in a direction that reverses during an outbreak. Kaplan-Meier uses every case for as
long as it was observed, censoring rather than dropping the unresolved ones, and the fatality share is
recomputed against the cases that have had time to resolve. Where too few onset-to-outcome times exist to
estimate the delay distribution the adjustment declines and says the complete-case share stands with its
bias - an adjustment resting on three observations is worse than the number it replaces.

Both carry hand-checkable references in their tests: the chi-square tail at its critical values, a
Kaplan-Meier curve on six patients, and a log-rank between two identical groups.

## Addendum 56 - clusters on the map, and what a small count says (2026-11-19)
**The scan.** A choropleth always has a darkest area, so the question is never whether a hotspot exists but
whether this one is more than the map being uneven. Kulldorff's space-time permutation statistic scores every
circle of states by every run of consecutive months against what the place and month totals imply; the months
are then reshuffled across cases and the best window of each shuffle kept, so the observed best window is
judged against the best window chance produces. The test measures the type-I error on random data rather than
asserting it: twelve random runs, at most three called significant. Only the top window carries a p-value, as
testing the ones below it against the same null would be testing what the first already used.

**Structure and smoothing.** Moran's I quoted without a null is a number, not a finding, so the permutation
null is computed alongside it and I is read against its expectation under no structure rather than against
zero. Empirical-Bayes smoothing pulls each area toward its neighbourhood in proportion to how little its own
count carries; the weight is the between-area variance over that variance plus the prior over the area's
exposure, so an area with the same rate behind fifty times less evidence keeps less of itself. Where every
neighbour holds the same rate the weight is zero and the area is described by its neighbours - the estimator
working, not failing, and the test says so in words so the next reader does not file it as a bug.

Two cautions are carried on the panel rather than buried: no population denominator is held, so these are
counts and a large state reports more because more people live there; and neighbouring states can look alike
because they share a reporting system rather than because disease is shared.

## Addendum 57 - once or again, and would it survive another tree (2026-11-19)
**Ancestral states and homoplasy.** Two genomes carrying the same change either inherited it from one
ancestor or acquired it separately, and the alignment cannot tell those apart. The tree can: inheritance
leaves the carriers on one branch, recurrence scatters them. Fitch parsimony counts the fewest changes the
topology needs, and against it sit the fewest any tree would need and the most a site of that composition
could cost, which makes the consistency and retention indices ratios a reader can recompute by hand.

Steps alone would still mislead, which is the part worth recording. A site with four bases costs at least
three steps however cleanly it was inherited, and a site with one odd tip costs one however it arose. So each
site is also shuffled across the tips: a site far below that distribution is structured, one inside it is
not, whatever its raw count. The tests plant the answer rather than assert plausibility - one clade costs one
step, two clades cost two, eight scattered tips cost eight - and the p-value's own type-I error is measured
on shuffled sites rather than assumed.

**Tree-sample uncertainty.** Every result read off a phylogeny is read off one estimate of it, and the
branches it is least certain about are the shallow ones that clusters and transmission claims rest on. A tree
is, for this purpose, its set of splits, and support is how much of a sample of trees holds each one. Two
traps make a support value silently wrong, and both are tested: a split and its mirror image are one claim,
so counting both doubles every grouping; and trivial splits are in every tree, so including them pulls every
summary toward 100%.

Where the tree step wrote branch support, those values are read rather than recomputed - they came from the
full substitution model and nothing here could improve on them. Where it wrote none, a sample is rebuilt by
resampling the alignment's columns and rebuilding neighbour-joining trees, which is a screen for fragility
rather than a re-estimate of the phylogeny; the panel names which of the two it used, because the reader
should not have to guess. On the fixture that separates a clade with forty fixed differences behind it,
which survives every resampling, from the groupings drawn among genomes that differ only by noise, which do
not.

The caution carried on the panel is the one that matters most: support says how stable a grouping is under
resampling, not whether it is right. Every tree in the sample was built the same way, and a shared mistake is
invisible to all of them.

## Addendum 58 - Phase 4 begins: a distance with something to compare it against (2026-11-19)
A segmented genome can swap a whole segment between co-infecting lineages, and when it does the segments
disagree about who is related to whom. The screen already here measured that disagreement as a
Robinson-Foulds distance; what it could not say was whether the disagreement was real, because two trees
built from two halves of the SAME segment also disagree. Each half holds half the evidence, and neighbour
joining resolves what it cannot see by guessing.

So the distance now has an internal control. The baseline is the distance between trees built from two random
halves of one segment's columns: whatever that is, one shared history and sampling noise produced it. The
measured distance is built the same way, a half of one segment against a half of the other, and p is how
often one history produced a distance as large as two segments produced.

The design trap is worth recording because it is invisible once made. Comparing a full-alignment distance
against a half-alignment baseline would make every pair of segments look concordant, since half an alignment
resolves less and disagrees more. A test exists for the fix rather than only for the result: the concordant
case has to land inside the baseline, not far below it. On the planted fixture, segments telling the same
story measure 0.54 against a baseline of 0.65 (p = 0.97), and six of eighteen genomes placed in other company
measure 0.82 against 0.71 at p = 0.03.

What it still cannot do is said on the panel: an assembly chimera, a mixed sample, a contaminated well or a
mapping error produce the same signal, it is a measurement of disagreement rather than a count of events, and
it cannot say which segment moved or when.

## Addendum 59 - growing, or just not sequenced yet (2026-11-19)
A cluster that gained five genomes last quarter and none this one looks like it ended. It looks exactly the
same when the laboratory fell behind, when the samples are still in the freezer, or when the places feeding
it stopped sending. Two fixes carry most of the difference, and both are in the model rather than in the
caption.

**Share, not count.** A cluster's size per quarter is confounded with how much was sequenced that quarter;
its share is not. The fit is a logistic regression of in-this-cluster against quarter, so a cluster can be
seen taking a larger share while its raw count falls - the case a size chart gets exactly backwards. The test
plants that case directly: a cluster whose count quadruples while its share stays at ten per cent must come
back flat with an interval crossing zero.

**The trailing quarter is not data yet.** Sequencing lags collection, so the most recent quarter is always
incomplete and every cluster ends in an artefact. The quarters inside the run's delay are set aside; where
the run supplies no delay, one quarter is dropped and the model says it assumed it. A test plants a cluster
that is still active but absent from the incomplete edge, and it must read as quiet with the edge included
and active with it set aside.

One correction worth recording, because it was mine rather than the model's: the first odds-doubling fixture
was not doubling - 4, 8, 16, 26 of 40 is odds rising by about 2.6 each quarter, and the fit correctly
returned 0.96 rather than log 2. The fixture now uses 10, 18, 30 and 45 of 90, whose odds are exactly 0.125,
0.25, 0.5 and 1.0, and the slope comes back at log 2.

## Addendum 60 - distance along the tree, and whether the trend could have called anything (2026-11-19)
**Continuous phylogeography.** Discrete phylogeography names which sampled place an ancestor was in and can
say nothing about distance. Treating position as a continuous trait asks a different question, and answers
it without a sampler: the standard two-pass Brownian reconstruction puts each ancestor between its
descendants, and the great-circle distances along the branches, over the branch length they were travelled
over, give a speed.

The null matters more here than usual, and the test for it is the one that keeps the panel honest. A tree
with any structure at all puts related tips near each other in space whenever related tips came from the
same place, so a small distance is what the sampling already implies rather than evidence of anything. Only
the comparison against the same coordinates shuffled across the tips separates the two. On the fixture a
tree whose clades each come from one place travels 1,899 km per unit of branch length against 13,698 km
shuffled (p = 0.005), agreeing with the discrete reconstruction already on the page.

Three corrections to my own expectations are worth recording, because each was me being wrong about Brownian
reconstruction rather than the model misbehaving. An ancestral position is informed by the whole tree, not
only by what sits below it, so a clade of eight genomes from one state is estimated nearest that state but
shrunk toward the rest - a reconstruction that planted the node exactly on its descendants would be ignoring
the branch above it. The node above two places does not keep their shared latitude, because the rest of the
tree pulls it. And dropping four tips' coordinates does move the estimate, because there is less evidence;
what the test should guard against is an unpositioned tip entering the average as (0, 0), which is what it
now asserts.

**Forecast scoring.** Every model here that fits a share against time can be extended one period forward,
and none of them should be unless something has checked whether the extension would have been right. The fit
is now walked forward a period at a time and scored by Brier and log score, against two baselines that cost
nothing: carrying the last period forward, and the average so far. Skill is one minus the ratio.

The result on the fixture is the reason the panel exists. The share of the most common lineage scores 0.295
against 0.309 for persistence and 0.243 for climatology: the fit beats doing nothing and loses to assuming
no change, which means the slope above it has no claim on the next quarter. That is printed on the panel.
A planted trending series beats both baselines and a planted wandering one beats neither, so the model can
tell the cases apart.

## Addendum 61 - a season is a claim that something repeats (2026-11-19)
A curve that rises in the dry months and falls in the wet ones looks seasonal. So does a single outbreak
that happened to start in November. The two are indistinguishable inside one year of data, and no statistic
computed within that year separates them, because a season is a claim that the pattern repeats and a repeat
needs more than one chance to happen.

So in this model the gate comes before the fit. Under two years of months the answer is that seasonality
cannot be assessed, with the reason stated - the opposite of the usual failure, where a harmonic is fitted
to fourteen months and reported as a season because the fit converged. The first test plants exactly that
series, a single Gaussian peak in month seven of fourteen, and asserts it is refused.

Past the gate it is a Poisson regression on counts per month with a linear trend and one annual harmonic, a
cosine and a sine that together make a wave of any phase, tested by likelihood ratio against the same fit
without the wave on two degrees of freedom. So the question is whether the wave earns its place over a plain
trend, not whether the wave is non-zero - which is why a rising series with no wave comes back not seasonal
rather than seasonal with a peak wherever the trend is steepest.

The confounder is named on the panel and tested in the suite. Counts of sequenced genomes are counts of
sequencing: a laboratory that works less in December produces a December trough the fit cannot tell from the
pathogen. One test plants a series whose counts rise and fall only because the effort did, and asserts the
season is found without the exposure and gone with it. The panel uses reported cases where a case-count file
exists and says which it used.

On the fixture's own case file, twenty-four months give p = 0.37: no season, which is the right answer for a
file with two years in it and nothing planted.

## Addendum 62 - a language model, kept in its place (2026-11-19)
A protein language model scores every possible substitution in a protein by how unlike the protein family it
is. That is useful here for exactly one thing: putting the substitutions a run found into an order, so the
ones worth opening come first. Three decisions keep it to that.

**The model runs offline, not in the pipeline.** `tools/esm_precompute.py` is run once by a maintainer with
PyTorch installed and writes a table that ships beside the catalogue. Nothing in `genosuv/` imports it, and
the only runtime dependency is still `numpy`. A run stays analysable on a laptop with no GPU, and the scores
are a fixed versioned artefact rather than something that could come out differently on two machines.

**A score is never a marker.** Scores live in their own file and are never merged into `markers.tsv`.
Merging them would manufacture catalogue rows no source ever made, which is the failure the whole catalogue
workstream exists to prevent. A table whose provenance is incomplete has every row rejected: a number from
an unnamed model at an unrecorded version cannot be reproduced, and an unreproducible number has no place in
a catalogue.

**The score has to earn its place on this protein.** A model trained on everything knows nothing in
particular about Lassa GPC, and whether it is informative here has an answer: do the positions the catalogue
already calls drug-associated score above the rest of the protein? That is measured as the probability a
known position outscores a random other one - the rank-based AUC - against a permutation null. Where it
fails, the ranking is withheld rather than shown with a caveat under it, because a list of numbers on a page
gets acted on. The suite asks the model to fail that test as well as pass it.

What the panel says it is not: a high score means unusual for the protein family, which includes everything
the protein needs in order to work and has nothing to do with any drug. The model has no notion of drugs, so
a substitution where nothing binds can score as high as one in a binding pocket. It is the weakest tier the
catalogue has.

This is the first of the AI/ML proposals to be built, and it was chosen because it is the only one whose
data this project holds. The others need paired genome-and-susceptibility results, compound bioactivity, or
climate reanalysis, none of which exists here; and a retrieval-based research assistant would need network
access inside a dashboard whose content security policy permits none, which is the property that lets the
file be emailed.

## Addendum 63 - unlike the rest, and whether that is the genome or the run (2026-11-19)
Every quality threshold in this pipeline looks at one number. A genome passes depth, passes breadth, passes
duplication, and is still unlike every other genome in the run because it is a little low on all of them at
once. That combination is what this model looks for, and it is unsupervised on purpose: there is no label
for "this genome is odd", so inventing one and training on it would be inventing the finding.

Three choices make the distance trustworthy rather than decorative. The centre and spread come from the
median and the median absolute deviation, because one extreme genome inflates a standard deviation enough
to hide itself. Each genome is measured against the others with itself left out, because otherwise it drags
the centre toward itself and looks ordinary. And the correlations between measures are taken into account,
so two measures that always move together are not counted twice - the test plants a genome high on both
depth and read count, which is ordinary, and a genome high on one but not the other, which is not.

**The statistic that looked obvious was wrong.** For "are the flagged genomes concentrated in one batch",
the natural statistic is what share of them came from a single batch. That share is maximised by whichever
batch is biggest: with three unusual genomes in a run of three, against fifty ordinary ones from another
run, almost every shuffle also puts all three flags in one batch, and a real batch effect scored p = 0.9.
The statistic is now the largest standardised excess over batches, observed minus expected over the square
root of expected, where expected is the batch's size times the overall flagged rate. The same fixture now
scores p = 0.001. There is a test for the fix, not only for the result.

**The blind spot is asserted, not hoped about.** A distance is measured against the other genomes, so once
a shifted run is numerous enough its genomes become each other's neighbours and stop being unusual. In
testing, three shifted genomes among fifty are found and twelve are not. A clean result is therefore not a
clean run, and the panel's own reading says so rather than letting silence be read as reassurance.

Ct is deliberately not a feature. A genome that sequenced poorly because little was there is not unusual,
it is expected, and feeding Ct in would make the model rediscover the input concentration instead of the
sequencing. It stays the thing an operator checks once a genome is flagged.

The panel sits on the internal operations pack, which is the one tier where naming a sample is appropriate:
it is for laboratory and pipeline operators, excluded from the default bundle and from public release
exports.


## Addendum 64 - a benchmark harness and measured validation criteria (2026-12-09)
(Numbered 64 because Addendum 34 is already taken by the help pages.) Two gaps from the gap analysis, G9 (no head-to-head benchmark) and G10
(profiles called validated on a free-text say-so), are closed in code, not in evidence.

`genosuv benchmark-plan` writes a reproducible plan, one script per pipeline and a manifest template for a dataset definition, and
`--collect` turns a manifest of explicit file paths into `21_benchmark/pipeline_comparison.{tsv,json}` through `refcompare.compare()`. The
folder is registered with the provenance and quarto report step lists, and the dashboard panel already reads it. Every figure is concordance
between two pipelines; neither is truth.

`tools/validate_real.py` now measures lineage agreement from the run's own outputs (our label against the Nextclade clade, only where the
profile has a lineage scheme and both labels exist; the unpaired count is written into the record note) and a negative control
(`--negative-control`, clean when no genome reaches the profile's partial fraction). A pathogen reaches `validated` only with the
whole-genome result, at least 5 labelled samples at 90% agreement or better, and a clean control.

Not yet run, stated plainly:
- No reference pipeline (viralrecon, V-pipe, INSaFLU, ViralFlow) has been run; the commands are unverified templates and three have none.
- No public benchmark dataset has been downloaded; the shipped definitions list no accessions because none were verified.
- `tools/validate_real.py` has not been run end to end with the new options (it needs Docker, WSL and the network). The measuring functions
  are tested on synthetic rows only.
- No profile record was changed, so no pathogen has moved to `validated`.
- No concordance result exists, and none is claimed.
See `docs/BENCHMARKING.md`.


## Addendum 65 - simulate-and-recover checks for Rt, selection and recombination tests, and an honest BDSKY status (2026-12-10)
Two items from Phase 4 of the gap analysis (18 and 19; G20, G21), built as far as they can be without HyPhy, BEAST2, outbreaker2 or TransPhylo,
none of which were run.

Rt (`rt_cori`). `genosuv/modelcheck.py` simulates renewal epidemics with a planted piecewise-constant R (1.6 then 0.9) and a known gamma
generation time (mean 8, sd 4), optionally with under-ascertainment and a reporting delay, and measures bias and 95% interval coverage of
`rt_cori`. `genosuv model-check [--write]` runs it. Criteria, stated before the run: coverage within 3 binomial standard errors (plus 0.01) of
0.95 and mean relative bias within 5%, over at least 100 evaluated windows. The run of 300 replicates (600 windows, base seed 1000) gave
coverage 0.948 and bias +0.001, so `genosuv/data/model_validation.json` records `rt_cori` as `validated_on_simulation`. Sensitivity runs
(reported, not gated): a generation time that is too short or too long drops coverage to 0.23 and 0.10; a tiny epidemic (about 18 cases per
window) keeps nominal coverage in this run but with intervals about 20 times wider and a +24% bias toward the prior; 30% reporting and a
reporting delay leave coverage near nominal here because the data still follow the renewal model closely. The record, `caveats.txt`, the
epi-models status file, the CLI message and the dashboard panel take their status wording from the record: "Exploratory: validated on
simulation only, not on real data". Nothing here says the model works on real surveillance data.

Transmission trees. Not run. `modelcheck` has a planted-outbreak simulator, the input writer for the outbreaker2 wrapper, a parser for the
wrapper's links table and a scorer (top-1 accuracy, probability on the true infector, calibration bins), all unit-tested on synthetic files.
`tools/validate_transmission.py` drives them for a person with R; `tools/validate_transmission.R` is an unverified TransPhylo skeleton with
an index-mapping step left for a person. outbreaker2 and TransPhylo stay `not_run` and their outputs stay "hypothesis only".

Selection and recombination. `genosuv/selection.py` gains BUSTED, aBSREL, RELAX and GARD parsers and `summarise_tests`, with
`genosuv hyphy-tests`. The JSON field names are from memory and are UNVERIFIED against real HyPhy output (listed in the module docstring);
tests use hand-written JSON. aBSREL rows carry a Benjamini-Hochberg q across branches beside HyPhy's own corrected p. GARD breakpoints withhold
the verdicts of the other tests; absent GARD the rows say recombination was not checked; every row is marked exploratory. A default-off
optional step (`run_hyphy_tests`, `hyphy_tests`; process `GPC_SELECTION_TESTS`, errorStrategy ignore; stage `selection_tests`; pipeline step; setting
group) writes `21_gpc_selection/selection_tests.tsv`, and a new panel `selection_tests` shows it or says it needs the HyPhy tests step. RELAX is
parsed but not run by the pipeline (it needs a labelled tree). The `hyphy` command lines in the process have not been run.

BDSKY. `bdsky_status.json` now always carries `xml_validation: NOT VALIDATED` (the XML was never run through BEAST2). `docs/MODEL_VALIDATION.md`
says how a person validates it; `tools/validate_bdsky.py` is a stub. BEAST2 was not run.

DTA Bayes factors: skipped. No statistic in `genosuv/beast_dta.py` was changed and no Bayes-factor helper was added.

## Addendum 66 - IUPAC consensus calling and duplicate marking, both default off (2026-12-10)

Gap G19. `genosuv/consensus_iupac.py` (new, stdlib and numpy) and `genosuv consensus-iupac` call a consensus from per-position allele counts read from a VCF with FORMAT/AD or a samtools mpileup. A site below the depth gate is N. Otherwise the major allele is kept, and any other allele with frequency of at least `iupac_min_maf` (default 0.2) and at least `iupac_min_minor_depth` reads (default 5) is added; two or three bases give the IUPAC code, four bases or a deletion mixed with a base give N, and a lone deletion is written `-`. An unresolved site is never written as the reference base. Both thresholds are defaults, not validated cutoffs.

Validation is on simulation only: `validate_on_simulation` plants mixtures in simulated reads (uniform independent errors) and reports sensitivity and false positives by depth and variant frequency, with the status string "validated on simulation only". No real mixed sample was tested, and no comparison with iVar or another caller was run. The VCF reader counts SNV alleles only; indel alleles are tallied and skipped. The calling is not wired into the Nextflow workflow, which still uses its majority-rule consensus.

Duplicate marking: `mark_duplicates` (default false) makes MAP_CONSENSUS run `samtools sort -n`, `fixmate -m`, `sort`, `markdup` on each segment BAM before calling, using flags read from the samtools manuals. It marks, it does not remove. It is refused with an error when `primer_bed` is set (amplicons share start and end by design, so nearly every read would be flagged) unless `mark_duplicates_amplicon_override` is true. The new Nextflow lines were never run in Nextflow; `tools/nf_lint.py` passes. See `docs/CONSENSUS.md`.

## Addendum 67 - wastewater lineage deconvolution, built as far as simulation allows (2026-12-10)
Gap G16. `genosuv/wastewater.py` estimates lineage abundances in a mixed sample from per-site allele counts and a signature matrix: Lawson-Hanson NNLS
(written here, no SciPy), sum-to-one, depth-weighted, with an explicit `unassigned` column, a seeded bootstrap over sites, gates that return
`insufficient` with a what-to-add sentence, and a detection limit that is a function of depth and informative sites (nothing is reported
below it). `genosuv wastewater-deconvolve` writes `wastewater_abundance.tsv` and `wastewater_status.json`; `genosuv wastewater-check`
runs `genosuv/wastewater_check.py`. Output is aggregate; per-site counts are opt-in and masked by `genosuv/disclosure.py`; the status file says
whether site-level release is acceptable given the population served. Wording is "estimated abundance", never prevalence.

Validation. Criteria C1-C7 were written in the module before the run. Result recorded in `model_validation.json` as `wastewater_deconvolution`:
**failed**. Bias, coverage (0.902), 1% sensitivity (0.98), unassigned recovery, gates and the detection-limit rule met their criteria; the
false-positive rate for a signature lineage absent from the sample was 0.054 against a criterion of 0.05, so the status stays failed and the
criterion was not relaxed. A novel lineage that carries signature alleles is absorbed by the nearest signature lineage (false positives for absent
lineages in about 60% of replicates; reported, not gated). No pack and no Nextflow step. Not built: sample metadata, flow and PMMoV normalisation,
time series, controls, any real-data validation or comparison with Freyja. Real wastewater data was not used.

Addendum 67, revision (2026-12-10). The first validation failed C3 (false positives 0.054, seed 2026); it is kept in the record's `history`. The
gates were then revised: `min_reads` = 100,000 (mean depth x usable sites), from the failure analysis (false positives came only from the 500 x 50
and other thin cells). Criteria C1-C7 unchanged. Re-run with seed 4242: false positives 0.004 (met) but pooled coverage 0.893 < 0.90, so the
status is `failed` again; bias, sensitivity, unassigned recovery, gates and the detection-limit rule were met. Not tuned further. The novel-lineage
limitation (absorbed by the nearest signature lineage) stays prominent in the docs and the status JSON.

Addendum 67, second revision (2026-12-10). The interval was changed from a bootstrap over sites to an error-corrected parametric bootstrap over reads (rationale
written before the run). Re-run with new base seed 777, criteria C1-C7 unchanged: coverage 0.667 against 0.90 (FAILED, worse than 0.893), false positives 0.004,
1% sensitivity 0.924, bias at most 0.004, unassigned bias +0.0014, gates and detection-limit rule met. Status `failed`; all three records are kept (current entry and
`history`). Not tuned afterwards. The novel-lineage limitation (absorbed by the nearest signature lineage) is unchanged and stays in the status JSON.

Addendum 67, revision 3 (2026-12-10). Protocol written before running: five interval methods compared only on development seeds 100-199, one chosen by a pre-stated rule
(highest development coverage among those meeting C1, C3-C7), then one run on hold-out base seed 31337 with C1-C7 unchanged; the result is recorded whatever it is and
the earlier failed records stay in `history`. Reasoning in `genosuv/wastewater.py` and `docs/WASTEWATER.md`.

Addendum 67, revision 3 result (2026-12-10). Development on seeds 100-199 gave coverage site 0.890, error-corrected parametric 0.647, two-stage 0.973, site basic 0.888, two-stage basic 0.977;
the pre-stated rule chose `two_stage`. One hold-out run on base seed 31337 (231 gated replicates), criteria unchanged: bias at most 0.0016 (E +0.0005), coverage 0.975, false
positives 0.026, 1% sensitivity 0.996, unassigned bias -0.0009, gates and detection-limit rule met. Status `validated_on_simulation`; the three earlier failed runs are kept in `history`.
Simulation only: the interval is conservative, the error model is the simulator's, and the novel-lineage limitation (absorbed by the nearest signature lineage; 64% false positives for absent lineages in the
ungated derived scenario) stands. No real wastewater data.
