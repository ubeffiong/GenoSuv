# Benchmarking against reference pipelines, and the real-read validation criteria

This page says what the benchmark harness does, what has and has not been run, and the fixed criteria behind the validation tiers.

## What the harness does

`genosuv benchmark-plan` plans a head-to-head run and collects the results. It runs no pipeline and downloads no reads.

1. `genosuv benchmark-plan --list` shows the shipped dataset definitions (`genosuv/data/benchmarks/*.json`): one each for Illumina
   amplicon SARS-CoV-2, Lassa from Nigeria, influenza and a segmented virus.
2. `genosuv benchmark-plan DATASET --outdir PLAN_DIR [--set key=value]` writes `plan.md`, one shell script per pipeline that has a
   command, and `manifest.template.json`. Placeholders (reads folder, output folders, primer scheme) become shell variables; a script
   stops with a message if one is unset. Each script prints its wall seconds.
3. You choose and verify the public run accessions, run the pipelines on the same reads and the same machine, and fill the manifest with
   explicit file paths (consensus FASTA, VCF, lineage table, seconds) for GenoSuv and for each reference pipeline.
4. `genosuv benchmark-plan --collect manifest.json --results-dir RESULTS` validates the manifest (every problem listed at once) and
   writes `RESULTS/21_benchmark/pipeline_comparison.tsv` and `.json`. The dashboard panel "GenoSuv beside a reference pipeline" and the
   quarto report read that folder. With several reference pipelines the sample column is prefixed with the pipeline name.

The comparison is `genosuv/refcompare.py`: consensus identity position by position (no alignment), variant overlap, lineage agreement and
runtime. These are concordance between two pipelines. Neither is the truth, so none of it is accuracy, and every disagreement is
written out rather than summarised. No tool's output layout is assumed: a file is used only if the manifest names it.

## What has and has not been run

Run and tested, on synthetic files only: the dataset validation, plan and script generation, manifest validation, the collection into
the comparison tables, and the command line (`tests/test_benchmark_run.py`, `tests/test_refcompare.py`).

Run on real reads (2026-12-10, see "First real comparison" below): GenoSuv's own Nextflow processes (FASTP, MAP_CONSENSUS, SAMPLE_STATS,
GENOME_QC; `--stages qc`, no container) and nf-core/viralrecon 3.0.0 on four public SARS-CoV-2 ARTIC V4.1 runs; GenoSuv against a
reference-style workflow (not a named pipeline) on five public Nigerian Lassa runs and on eight partial genomes from a local, private Lassa run.

Still not run:

- Only one named reference pipeline has been run, viralrecon, and only on SARS-CoV-2. V-pipe, INSaFLU and ViralFlow have not been run (no
  command, manual steps only). viralrecon has not been run on Lassa. The commands in the shipped dataset files remain templates marked
  `command_verified: false`; the commands that were run are recorded, with `command_verified: true`, in the copies under
  `genosuv/data/benchmarks/verified/`, not in the shipped files.
- The whole `workflows/main.nf` has not been run on real reads: only the stages up to genome QC (`--stages qc`), with the tools on the local
  PATH instead of a container (the Windows Docker daemon was not running). The `docker` profile, the later stages and the dashboard panel on
  these results are untested here.
- Only 4 + 5 public runs and 8 private partial genomes were compared; none of the numbers is accuracy (see below). No truth set exists for any of these reads.

## First real comparison (2026-12-10)

Read this first: **concordance is not accuracy.** Two pipelines that agree can both be wrong in the same way, and two that disagree do not
say which is right. There is no truth set here. The two Lassa comparisons are between GenoSuv and a workflow that shares its aligner (minimap2),
its caller (bcftools) and its depth gate (min depth 10) by design, so the agreement there is expected and is weak evidence. The one comparison
against an independent named pipeline (viralrecon) is the SARS-CoV-2 one: 4 samples.

### Machine and software

One laptop-class machine for everything: Windows 11, WSL2 Ubuntu, 6 CPUs, about 7 GB RAM; other jobs were running at the same time (downloads,
conda environment builds), so the wall times below are **not** a speed comparison.

| Tool | Version | Used by |
|---|---|---|
| Nextflow | 26.10.5 | GenoSuv workflow, viralrecon |
| GenoSuv | git commit 282e4b7 (a `git archive` snapshot; the working tree was being edited and did not import), the Nextflow files in `workflows/` unchanged | ours |
| fastp / minimap2 / samtools / bcftools / mosdepth (conda env) | 0.23.4 / 2.28 / 1.20 / 1.20 / 0.3.8 | ours, reference-style |
| nf-core/viralrecon | 3.0.0 (conda via mamba) | reference. Inside it: fastp 1.0.1, bowtie2 2.5.4, ivar 1.4.4, samtools 1.22.1, bcftools 1.22, mosdepth 0.3.11, nextclade 3.11.0 |
| Nextclade (lineage on both consensus files) | 3.8.2, `sars-cov-2` dataset downloaded 2026-12-10 | lineage column |
| SRA Toolkit | 3.4.1 (prefetch, fasterq-dump), from NCBI | download |

### Datasets (all public, all from NCBI SRA; ENA was not needed)

Accessions were found with NCBI E-utilities (`esearch`/`efetch` on db=sra and db=biosample), then each run was downloaded and a seeded
50,000-pair sample was mapped with minimap2 to the reference. The verified definitions, with the metadata and mapping evidence, are in
`genosuv/data/benchmarks/verified/` (copies; the shipped templates are unchanged).

SARS-CoV-2, Illumina MiSeq, paired, BioProject PRJNA625551 (DCLS-NGS). Primer scheme: ARTIC **V4.1**, as stated by the submitter in the SRA
experiment description ("ARTIC PCR-tiling of viral cDNA (V4.1) ... Illumina DNA Flex ... Only reads aligned to SARS-CoV-2 reference
(NC_045512.2) retained"). This is the submitter's statement only; no paper was checked. The BED used was the ARTIC V4.1 `SARS-CoV-2.primer.bed`
from artic-network/primer-schemes (209 primers).

| Run | Pairs used | Subsampled | Reads mapped (sample) |
|---|---|---|---|
| SRR41962030 | 391,790 | no | 100% |
| SRR41962043 | 473,908 | no | 100% |
| SRR41962054 | 409,336 | no | 100% |
| SRR41962064 | 393,982 | no | 100% |

(100% mapped because the submitter kept only reads that aligned to the reference.)

Lassa, Illumina, paired, human blood; country checked from each sample's BioSample `geo_loc_name` (Nigeria):

| Run | BioProject / platform | Pairs used | Subsampled | Reads mapped (sample) | What the mapping showed |
|---|---|---|---|---|---|
| SRR12748307 | PRJNA666664, MiSeq | 1,000,000 | yes, seqtk `-s42` from 1,111,867 | 21.4% | S segment fully covered |
| SRR12748305 | PRJNA666664, MiSeq | 1,000,000 | yes, seqtk `-s42` from 1,373,178 | 9.5% | S segment 99% covered |
| SRR12748303 | PRJNA666664, MiSeq | 1,000,000 | yes, seqtk `-s42` from 1,089,901 | 5.5% | S reference only ~5% covered (a narrow region) |
| SRR24442878 | PRJNA436552, HiSeq 2500 | 1,000,000 | yes, seqtk `-s42` from 1,177,084 | 1.2% | low in virus |
| SRR24442882 | PRJNA436552, HiSeq 2500 | 876,379 | no | 0.6% | low in virus |

Virus abundance is therefore uneven: two runs are rich, one is partial, two are low. Several other runs of PRJNA436552 that were mapped
(SRR24442879, SRR24442881, SRR24424453) were at 0.2 to 1.1% and were not used. SRR12748307, 305 and SRR24442882 reached the PASS fraction on both
segments in GenoSuv's QC (the other two reached it on the L segment only), but that is a read-mapping result on reads capped at 1 million pairs,
not a validation of the Lassa profile.

Private data (not in this repo): eight samples, labelled S01 to S08 here, from a local Lassa run, chosen as the highest in GenoSuv's own
completeness across segments (6,490 to 16,486 read pairs each, mostly partial genomes; none reached whole-genome PASS and the run has no
negative control). The reads and outputs stayed local. Because the samples were picked by GenoSuv's own completeness, this selection favours GenoSuv.

### What was run, exactly

GenoSuv: `nextflow run workflows/main.nf -ansi-log false --pathogen {sars-cov-2|lassa} --fastq_dir READS --prepared_dir STUB --refs PANEL
--skip_image_check true --stages qc --run_dashboard false --min_depth 10 --strict_validation false [--primer_bed artic_v4.1.primer.bed]`, no `-profile`
(processes ran on the local PATH, no container). `--stages qc` ran MERGE_LANES, FASTP, MAP_CONSENSUS, SAMPLE_STATS and GENOME_QC only. **This is not the whole pipeline.**
The panel was NC_045512.2 for SARS-CoV-2 and a 338-sequence Lassa panel (public GenBank sequences). Other settings are the workflow defaults
(call QUAL 30, AF 0.5, base quality 13, fastp `-q 20 -u 40 -l 50 -n 5 --cut_tail`).

viralrecon: `NXF_SYNTAX_PARSER=v1 nextflow run nf-core/viralrecon -r 3.0.0 -profile mamba --platform illumina --protocol amplicon --genome MN908947.3
--primer_set artic --primer_set_version 4.1 --variant_caller ivar --consensus_caller bcftools --skip_variants_quast --skip_kraken2 --skip_assembly
--skip_pangolin --skip_freyja --skip_snpeff` with `process.resourceLimits` 6 CPUs / 6 GB. Everything else is viralrecon's default. Two things had to be
worked around: 3.0.0 ships a `test_full_sispa` config include that does not exist, which Nextflow 26.10's
strict parser refuses (hence `NXF_SYNTAX_PARSER=v1`); the QUAST conda environment came up with Python 3.13 and no `distutils`, so the first run failed at
QUAST after the consensus and variant files were written, and the run was resumed (`-resume`) with `--skip_variants_quast`. MN908947.3 and NC_045512.2 were
checked to be identical sequences. The pipeline's Kraken2 host-removal step was off.

Reference-style workflow (**not a named pipeline, and not viralrecon**), `tools/run_benchmark_wsl.sh`, once per sample and segment: fastp (same options as
GenoSuv's defaults) -> minimap2 `-ax sr` -> keep primary reads with MAPQ >= 20 -> samtools depth mask at depth < 10 -> bcftools mpileup/call (`--ploidy 1`) ->
filter (QUAL >= 30, depth >= 10, AF >= 0.5) -> bcftools consensus. It was given, for each segment, the reference GenoSuv had chosen, so reference
choice is not part of the Lassa comparisons. Unlike GenoSuv it does not mask sites whose variant evidence failed the filters.

Collection: `tools/benchmark_prepare_manifest.py` gathered the files; `genosuv benchmark-plan --collect manifest.json --results-dir RESULTS` wrote
`RESULTS/21_benchmark/pipeline_comparison.{tsv,json}` (run with the working-tree code under Python 3.14; see the findings below for 3.10/3.11). GenoSuv's filtered
VCFs are not workflow outputs, so they were read from the MAP_CONSENSUS work directories. Each VCF record's contig was rewritten to `SAMPLE|SEGMENT`, because
`refcompare` pools variants with no sample column.

### Results

Consensus identity is over positions where both sides call A, C, G or T. Positions where one side has N are counted separately and are not in the identity.

SARS-CoV-2, GenoSuv vs viralrecon 3.0.0 (4 samples, ARTIC V4.1). The two consensus files differ in length (GenoSuv 29,900 to 29,903, viralrecon 29,871
to 29,881; each applied its own indels), and `refcompare` does no alignment, so on the raw files **all four were reported as `length_mismatch` with no
identity**. The numbers below come from projecting both sequences onto the MN908947.3 coordinates with minimap2 `-ax asm5` first (an option of
`tools/benchmark_prepare_manifest.py`: matches and mismatches keep their base, a deletion becomes `-`, an uncovered position becomes `N`). That projection is
a comparison aid, not either pipeline's output.

| Sample | Positions both call a base | Mismatches | Identity | GenoSuv base, viralrecon N | viralrecon base, GenoSuv N | GenoSuv QC completeness |
|---|---|---|---|---|---|---|
| SRR41962030 | 27,860 | 0 | 1.00000 | 38 | 120 | 0.936 |
| SRR41962043 | 29,692 | 5 | 0.99983 | 0 | 2 | 0.997 |
| SRR41962054 | 29,686 | 6 | 0.99980 | 61 | 3 | 0.996 |
| SRR41962064 | 28,512 | 1 | 0.99996 | 0 | 196 | 0.961 |
| Pooled | 115,750 | 12 | 0.99990 | 99 | 321 | |

The 11 mismatches in SRR41962043 and 054 sit at positions 21618 to 21627, 22034 and 23012 (spike gene); the first cluster is next to a region where the
samples carry indels, so some may be differences in how an indel was represented in the projection rather than a base call. They were not checked one by one.

Variant overlap (pooled over the four samples, PASS records; GenoSuv's `bcftools` calls at AF >= 0.5 against viralrecon's iVar calls, each pipeline's own thresholds):
576 vs 592 records, 517 shared, 59 only GenoSuv, 75 only viralrecon (Jaccard 0.79). By type: SNVs 517 shared, 57 only GenoSuv, 38 only viralrecon (Jaccard 0.84); **no
indel is shared** (2 indels only GenoSuv, 37 only viralrecon), which most likely reflects how the two callers write indels (iVar against bcftools) and was not examined further. Of the 75 viralrecon-only records,
59 have an iVar allele frequency of 0.75 or more.

Lineage (Nextclade 3.8.2 run on both consensus files, Pango label): 4 of 4 samples agree (QW.1, XFG.14.1, SV.2, RE.2.2.2). Both consensus files came from the same reads
and are nearly identical, so agreement here is expected.

Lassa, public runs, GenoSuv vs the reference-style workflow (5 runs, 10 sample-segment pairs):

| Measure | Value |
|---|---|
| Positions both call a base | 45,746 |
| Mismatches | 0 (identity 1.00000 in every pair) |
| GenoSuv base, reference-style N | 145 |
| Reference-style base, GenoSuv N | 6 |
| Variants (pooled) | 968 GenoSuv, 965 reference-style, 965 shared, 3 only GenoSuv, 0 only reference-style |
| Lineage | not defined (the reference-style workflow does not assign one) |

Lassa, local private run, 8 partial genomes (16 sample-segment pairs, S01 to S08; no per-sample table is published here):

| Measure | Value |
|---|---|
| Positions both call a base | 11,851 |
| Mismatches | 36 (pooled identity 0.99696; per pair 0.98146 to 1.0; one pair had no jointly called position) |
| GenoSuv base, reference-style N | 4,413 |
| Reference-style base, GenoSuv N | 40 |
| Variants (pooled) | 717 GenoSuv, 490 reference-style, 490 shared, 227 only GenoSuv, 0 only reference-style |

Reads are few (6,490 to 16,486 pairs per sample) and the genomes are mostly N, so these numbers rest on a small number of positions. GenoSuv calls many more
bases than the reference-style workflow here (4,413 vs 40). The reference-style run keeps only MAPQ >= 20 reads, and on a divergent panel many reads fall below that, so the
difference is probably that filter, not a sign that either is right; this was not tested. More GenoSuv bases is not better or worse by itself without a truth set.

Runtime (wall seconds, one shared machine under concurrent load, **not a speed benchmark**): SARS-CoV-2 GenoSuv 989 s (4 samples, 4 CPUs per task, other jobs running) against viralrecon about
3,190 s, of which most was building its conda environments on first use (2,702 s for the first run, which failed at QUAST, plus 490 s for the resume). Public Lassa: GenoSuv 718 s, reference-style 723 s. Private Lassa:
GenoSuv 194 s, reference-style 73 s. GenoSuv's figure includes Nextflow start-up, fastp, mapping, mosdepth, stats and genome QC; the reference-style figure has fewer steps.

### What this shows and does not show

- Where GenoSuv and an independent pipeline both call a base on four ARTIC V4.1 SARS-CoV-2 samples, they agree at 99.99% (12 differences in 115,750 positions), and they agree on the Pango
  label. They differ in what they leave as N (GenoSuv 99 bases the other has as N, the other 321) and in the indels they call. That is concordance. It does not say either is right.
- The Lassa comparisons are weak: the reference-style workflow was built from the same tools, was given GenoSuv's chosen reference, and agrees almost perfectly where both call. They show the
  workflow reproduces a plain minimap2 + bcftools pipeline, not that it is accurate on Lassa. No Lassa truth set exists here.
- Not shown: sensitivity or specificity, behaviour on low-depth or mixed samples against an independent tool, other viral classes (influenza, segmented), V-pipe or INSaFLU or ViralFlow, the Docker route, or the later workflow stages.

### Findings about the harness and the workflow, from running them

1. `refcompare.consensus_agreement` compares equal-length sequences with no alignment. Real consensus FASTAs from two pipelines differ in length as soon as either applies an indel, and on the
   SARS-CoV-2 data every sample was `length_mismatch`. A projection onto reference coordinates (or an alignment) is needed before identity can be reported; this repo has it only as a
   helper script in `tools/`, not in `refcompare`.
2. `refcompare` pools VCF records by (contig, position, ref, alt) with no sample column, so a multi-sample comparison needs the sample put into the contig name first (done in the helper script), and the two
   sides must name the contig the same way.
3. `genosuv/benchmark_run.py` line 94 has an f-string with a backslash inside the expression (`'...tool\'s...'`). That is a SyntaxError on Python 3.10 and 3.11, which `pyproject.toml` allows (`requires-python >= 3.10`); it only imports on 3.12 or later.
   It was not changed in this work. `benchmark-plan --collect` was therefore run with Python 3.14.
4. The GenoSuv workflow's `MAP_CONSENSUS` does not publish its filtered VCF, so a variant comparison has to read it from the Nextflow work directory.
5. Both the `nf-core/viralrecon` 3.0.0 conda route and its Nextflow-26 parsing needed the workarounds above; they are specific to that release and tool set and may not apply to yours.

## Second pass: workflow processes on real reads (2026-12-10, commit f7647d2 plus two uncommitted fixes)

Same machine and reads as above (SARS-CoV-2: 7 ARTIC V4.1 runs, the four above plus SRR41962039, SRR41962014, SRR41962087; Lassa: the 5 public runs). Local-PATH route, no container, Nextflow 26.10.5.
Exit status 0 means the process ran; it does not mean the output is informative.

| Process / stage | Data | Outcome |
|---|---|---|
| MAP_CONSENSUS with `--mark_duplicates true` (SARS-CoV-2 also with the primer BED and `--mark_duplicates_amplicon_override true`) | both | ran and passed. On amplicon reads about half the alignments are flagged duplicate, which is why the workflow refuses this combination without the override |
| `genosuv consensus-iupac` (not a workflow process) | Lassa, VCF and mpileup input | ran; 0 IUPAC calls at the default thresholds. A `bcftools call -mv` VCF holds only variant sites, so every other position reads as "no data" N: use the mpileup input |
| PANGOLIN (pangolin 4.4, installed with mamba) | 7 SARS-CoV-2 | ran and passed; 7 lineages, e.g. QW.1, XFG.14.1, SV.2, RE.2.2.2, PJ.2 |
| NEXTCLADE_AUTO | 7 SARS-CoV-2 | ran and passed |
| CLASV (1.0.6, from PyPI; not on conda) | Lassa | ran and passed; its installer also put `seqkit` in `~/.local/bin` and edited `~/.bash_profile`. Calls on the S segments: lineage II |
| ISNV | both | ran; 0 minority alleles in all 7 SARS-CoV-2 runs at depth >= 99 |
| HAPLOTYPE_LINK | both | **failed on SARS-CoV-2 until fixed** (see below); then ran and passed on both. 0 testable pairs everywhere: at most one minority site per sample |
| ALIGN_TREE, CLUSTERS, SUMMARIZE, SURVEILLANCE, FORECAST, EVOLUTION, NEG_AUDIT, PHYLO_SIGNAL, CONSERVATION, AUSPICE_EXPORT, REPORT, EXPORT, GPC (+ selection, structure, selection tests), MULTIQC | | ran and passed (Lassa all-stages run exit 0; SARS-CoV-2 run exit 0). Tree only for the L segment (fewer than 4 genomes passed QC for S) |
| TREETIME, PHYLOGEO, BEAST_SKYGRID, TRANSMISSION | Lassa | ran, but could not analyse: the stub metadata has no dates or places, so BEAST and TransPhylo refused (0 dated sequences) and TreeTime wrote no output. Not a test of those methods |
| DENOVO (SPAdes, 5 samples), EPI_MODELS, QUARTO_REPORT, DAVT_EXPORT | Lassa | ran and passed (de novo chosen for 3 samples because under 20% of reads mapped) |
| EPITOPE | Lassa | ran, skipped: no predictor (mhcflurry) installed |
| SUBMISSION_PACKAGE | Lassa | ran, built nothing by design (no `confirm_release` or salt) |
| DASHBOARD | Lassa | **crashed until fixed** (see below); after the fix it wrote 919 KB, 75 panels ok, 141 not assessed (no metadata) |
| PLACE | | not run: needs a reference tree and alignment (`--place_tree`, `--place_alignment`, `--place_new`) |
| Cloud profiles (awsbatch, googlebatch), `docker` profile, apptainer | | not run: no cloud account; Docker daemon not running |
| nf-core/viralrecon on Lassa | 2 runs | see below |

Fixes made (both with a test):

1. `genosuv/cli_extra.py` and `genosuv/isnv.py`: `genosuv isnv` wrote no `isnv_calls.tsv` when no sample had a minority allele, and HAPLOTYPE_LINK, which stages that file by name, exited with an error. It now writes a header-only table (`isnv.CALL_COLUMNS`). Test: `tests/test_isnv_replicates.py::test_no_minority_alleles_still_writes_the_calls_table`.
2. `genosuv/dashboard/__init__.py`: the page is written with `allow_nan=False`, and the Mantel panel carried `r = NaN` (no dated samples), so one panel stopped the whole dashboard with `ValueError: Out of range float values`. NaN and infinity are now written as null (`_finite`). Test: `tests/test_dashboard_nan.py`.

Contig names and BAM assumptions of HAPLOTYPE_LINK (flagged as unverified): both held on real data. The BAM header contigs (the reference panel's own names, such as `KM822029.1|SG1|S`) equal the contig names in `isnv_calls.tsv` and in the panel FASTA given to `haplotype-link`: in the Lassa runs with one minority site, that site was found (`sites_used` 1, 154 and 770 fragments covering it) and nothing was dropped. The merged, indexed stats BAM streams through `samtools view -h -F 0x904`; `-F 0x904` does not remove duplicates (0x400), so the duplicates are removed inside `haplotype-link` (its own skip-flag mask), as the code intends (213,878 of 339,601 alignments skipped in one run with duplicate marking on). What could not be tested: an actual linked or exclusive pair, because no sample had two minority sites.

viralrecon on Lassa: partly realistic. viralrecon takes one reference per run, but each Lassa sample's best reference differs (S and L segments). A two-contig FASTA (MH887869.1 S plus KM821926.1 L, both lineage II) with `--protocol metagenomic --fasta ... --variant_caller bcftools --consensus_caller bcftools`, run on SRR12748307 and SRR12748305, completed (1,258 s, conda cache warm). GenoSuv chose the same reference as viralrecon for only one of the four sample-segments (SRR12748307 S, MH887869.1): there the two consensus sequences are identical over all 3,391 positions. The other three cannot be compared position by position because the references differ. This is not a benchmark; it shows that the route works for a single, known reference.

Validation record (G10, third pass), computed by the repo's own `validation` functions on the 7 SARS-CoV-2 runs plus one public negative control, and **written** to `validation_records.json` through `validation.merge_record` (the file accepts a `reads_pass` record; the tier is derived by `evaluate`, not typed):
- Lineage source. The lineage of ours now comes from the pathogen's lineage tool output when one ran (`06_pangolin` for SARS-CoV-2, `06_clasv` for Lassa), else from a curated label, else from a single built-in screen group label. `lineage_pairs` reports a `label_source` count and the record stores it. Here all 7 labels came from `pangolin`; the earlier 0 of 7 came from the group label "SARS-CoV-2", which is not a lineage. A Pangolin lineage is compared with Nextclade's Pango column (`Nextclade_pango`), never with its clade.
- What "agree" means. `agree` is an exact match after strip and lower-casing, and it is the only count the `validated` gate uses. `agree_parent_child` (equal, or one label is a dotted-prefix ancestor or descendant of the other) is reported beside it and never gates; it does no alias resolution. The definitions were written before this data was scored.
- Result: exact **6 of 7 (86%)**, parent/child 7 of 7. The one difference is Pangolin PJ.2 against Nextclade PJ.2.1. The gate needs 90%, so lineage is **not met**.
- Whole genome at the PASS fraction on real reads: met (all 7 PASS). Nextclade's overall QC was "bad" or "mediocre" for 6 of 7 consensus sequences.
- Negative control: SRR11903413 gave no genome and counts clean, and the record marks it `external` (origin PRJNA636446, an ARTIC no-template library from another lab, not a no-template control of the same sequencing run). It shows only that a no-template library gives no genome.
- Tier: `reads_pass`. `validated` is not reached: 6 of 7 is below 90%, and the control is external. The gate has no rule against an external control, so it would have counted if lineage had passed; whether to accept one is a policy question for the maintainers, not decided here. Still missing: at least one more labelled run that makes the exact rate reach 90% (with 7 samples, 7 of 7 would be needed, so more samples would be needed to tolerate one difference), preferably a same-run no-template control, and an independent truth set (agreement with Nextclade is concordance, not accuracy).

## Real-read validation criteria

`genosuv/validation.py` computes a pathogen's tier from a structured record, never from free text.

| Tier | Meaning |
|---|---|
| validated | a whole genome at the profile's PASS fraction on every segment from real reads; lineage agreement with Nextclade of at least 90% on at least 5 labelled samples (skipped only when the profile has no lineage scheme); and a negative control with no genome |
| reads_pass | the whole-genome criterion is met; lineage agreement or the negative control is not recorded |
| partial | real reads were run, but the genome was incomplete or the data was targeted/amplicon |
| not_assessable | no usable public real-read run was found |
| profile_only | no real-read attempt recorded |

`tools/validate_real.py` now measures both extra criteria from the run's own outputs:

- Lineage: pairs of (our label, Nextclade clade) per sample, counted only when the profile has a lineage scheme and the sample has exactly
  one label of ours and a Nextclade clade. Labels are compared exactly after lower-casing, so a different naming scheme appears as
  disagreement in the pairs rather than being dropped; the number of unpaired samples goes into the record note.
- Negative control: `--negative-control RUN_ACCESSION|FASTQ_DIR` (or `--control-id` for a no-template control already among the reads) is
  processed like a sample. It is clean when it gives no genome at or above the profile's partial fraction; a control with no result is not clean.

Nothing is marked validated in `validation_records.json` by hand; a record changes only when the script is run with `--record` on real reads.
The measuring code is tested on synthetic rows (`tests/test_validation.py`); the script itself has not been run end to end in this change.
