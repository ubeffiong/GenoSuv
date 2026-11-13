"""The pipeline as the setup window presents it: ordered steps, which are optional, what each needs and
produces, and which settings belong to it.

This is the single description the left-hand workflow panel is drawn from. Keeping it here (not in the
page) means a test can check that every user-adjustable setting in `wizard.PARAMS` belongs to exactly
one step, so no setting becomes unreachable and no step points at a setting that does not exist.

An optional step is switched on and off through its *gate*: for a step that needs an input file the gate
is that file's setting (blank = off); for TreeTime it is a yes/no setting. The page never invents a new
way to disable a step: turning a step off sets the same setting a command-line user would leave blank.

`applies`: input kinds the step runs for (FASTA genomes skip everything that needs reads).
`modes`:   run modes the step is part of ("check" = validate files only, "pilot" = quick test, "full").
"""
from __future__ import annotations

from . import tool_params

PHASES = [
    ("input", "Input & checks"),
    ("reads", "Reads"),
    ("genomes", "Genomes"),
    ("phylo", "Phylogeny & evolution"),
    ("modules", "Optional modules"),
    ("outputs", "Results"),
]

ALL = ["bcl", "fastq", "fasta"]
READS = ["bcl", "fastq"]
EVERY_MODE = ["check", "pilot", "full"]
RUNS = ["pilot", "full"]

STEPS: list[dict] = [
    dict(id="pathogen", phase="input", title="Pathogen", optional=False, applies=ALL, modes=EVERY_MODE, widget="pathogen", params=[],
         short="Which organism?",
         does="Chooses the pathogen profile: the segments, expected genome lengths, lineage scheme and which organism-specific analyses apply. "
              "Everything after this step follows from it. Lassa is the default and the only profile run on real data in this project.",
         needs=["Nothing: pick the organism you sequenced"],
         makes=["The settings every later step uses, and notes on what to check for this organism"]),
    dict(id="data", phase="input", title="Data", optional=False, applies=ALL, modes=EVERY_MODE, widget="data", params=[],
         short="Choose what to analyse",
         does="Choose the sequencing run folder, a folder of FASTQ reads, or FASTA genomes. GenoSuv recognises which it is, "
              "counts the samples and tells you about anything unusual before anything runs.",
         needs=["A run folder (BCL), a folder of FASTQ files, or FASTA genomes"],
         makes=["Nothing is written: this step only looks"]),
    dict(id="sheet", phase="input", title="Sample sheet & metadata", optional=False, applies=ALL, modes=EVERY_MODE, widget="sheet",
         params=["strict_validation"],
         short="Validate and reconcile sample IDs",
         does="Checks the SampleSheet against the run (cycle counts, indexes, duplicate or unsafe IDs), cleans the metadata table "
              "and matches sample IDs between the sheet and the metadata. For FASTQ or FASTA input no sheet is needed and the "
              "sample information table is optional.",
         needs=["SampleSheet.csv and a metadata workbook (BCL runs)", "or an optional sample information table (FASTQ / FASTA)"],
         makes=["00_prepare: repaired SampleSheet, cleaned metadata, ID crosswalk, check report"]),
    dict(id="demux", phase="reads", title="Split reads by sample", optional=False, applies=["bcl"], modes=RUNS, widget="demux",
         params=["demux_method", "pipeline_fastq", "compare_deep", "mismatches", "i2", "lanes", "pilot_tiles", "workers",
                 "bs_confirm", "bs_experiment_name", "bs_cli", "bs_use_run_sheet", "bs_replace_partial", "bs_download",
                 "bs_subset_n", "bs_tiles", "bs_poll_seconds"],
         short="BCL → one FASTQ pair per sample",
         does="Turns the raw sequencer output into one pair of FASTQ files per sample, plus reads that matched no sample. Do it on "
              "this computer (private, resumable) or with Illumina's BCL Convert in BaseSpace (the run is uploaded), or both and compare.",
         needs=["The run folder and a valid SampleSheet", "BaseSpace only: the CLI, an account and your confirmation"],
         makes=["01_fastq: <sample>_R1/R2.fastq.gz, Undetermined reads, demultiplexing reports"]),
    dict(id="qc", phase="reads", title="Read QC & trimming", optional=False, applies=READS, modes=RUNS, widget=None, params=[],
         short="fastp + MultiQC",
         does="Removes adapters and low-quality ends with fastp and summarises read quality across samples. Reads are merged across "
              "lanes first, so no lane is lost.",
         needs=["FASTQ reads"], makes=["02_qc: per-sample fastp reports and a MultiQC summary"]),
    dict(id="host", phase="reads", title="Host read removal", optional=True, applies=READS, modes=RUNS, widget=None,
         params=["host_ref"], gate=dict(param="host_ref", kind="path"),
         short="Drop human reads before analysis",
         does="Aligns reads to a human reference and keeps only the reads that do not match, so human sequence is not carried into "
              "later steps. Off by default; the capture library already enriches for virus.",
         needs=["A human reference genome (FASTA)"], makes=["Host-depleted FASTQ used by every later read step"]),
    dict(id="screen", phase="reads", title="Other-pathogen screen", optional=True, applies=READS, modes=RUNS, widget=None,
         params=["kraken_db", "kraken_targets", "ntc_ids", "min_reads", "min_rpm", "ntc_fold"],
         gate=dict(param="kraken_db", kind="path"),
         short="Kraken2 co-detection",
         does="Classifies reads against a Kraken2 database and calls other pathogens that meet your thresholds, adjusted against "
              "the negative controls. A detection is not causation: confirm with another test.",
         needs=["A Kraken2 database folder", "Optional: a list of target taxa and the negative-control sample IDs"],
         makes=["03_taxonomy: pathogen calls per sample"]),
    dict(id="refs", phase="genomes", title="Reference panel", optional=False, applies=READS, modes=RUNS, widget="refs", params=[],
         short="LASV references (S and L)",
         does="The panel of Lassa virus reference genomes reads are mapped to. Each read set picks its best reference per segment. "
              "A downloaded panel has data-driven groups; they are not curated lineage names.",
         needs=["A multi-FASTA with ids accession|lineage|segment, or download one from NCBI (needs internet)"],
         makes=["Used by mapping, lineage and trees"]),
    dict(id="consensus", phase="genomes", title="Mapping & consensus", optional=False, applies=READS, modes=RUNS, widget=None,
         params=["min_depth"],
         short="Best reference, consensus, depth mask",
         does="Maps each sample to its best reference per segment and writes a consensus genome. Positions with too little depth, or "
              "with unresolved variants, are N - never the reference base.",
         needs=["FASTQ reads", "The reference panel"],
         makes=["04_consensus: consensus FASTA, BAM, coverage and mapping statistics"]),
    dict(id="qcgenome", phase="genomes", title="Genome QC & lineage", optional=False, applies=ALL, modes=RUNS, widget=None, params=[],
         short="Completeness, PASS/PARTIAL/FAIL, nearest reference",
         does="Scores each genome's completeness per segment and assigns the nearest reference group. A genome that is too incomplete "
              "gets no label at all, and a group label is only called a lineage when the panel carries curated lineages.",
         needs=["Consensus genomes (made in the previous steps, or your FASTA)"],
         makes=["Genome QC table and nearest-reference calls"]),
    dict(id="isnv", phase="genomes", title="Within-host variants", optional=False, applies=READS, modes=RUNS, widget=None,
         params=["isnv_min_depth", "isnv_min_af"],
         short="Minority variants (iSNV)",
         does="Calls minority variants within each sample where depth allows. With probe-capture data this is exploratory: read "
              "errors and capture bias look like low-frequency variants.",
         needs=["Mapped reads"], makes=["Per-sample iSNV table and summary"]),
    dict(id="tree", phase="phylo", title="Alignment, tree & clusters", optional=False, applies=ALL, modes=RUNS, widget=None,
         params=["cluster_snps", "include_refs_in_tree"],
         short="MAFFT + IQ-TREE, SNP clusters",
         does="Aligns the genomes that passed QC per segment, builds a maximum-likelihood tree and groups genomes within a SNP "
              "distance. A tree is only built when enough of your samples pass QC; references are context, never a substitute.",
         needs=["At least 4 sample genomes that passed QC for a segment"],
         makes=["07_phylo: alignments and trees", "08_clusters: cluster labels"]),
    dict(id="evolution", phase="phylo", title="Evolution & diversity", optional=False, applies=ALL, modes=RUNS, widget=None, params=[],
         short="Reassortment, recombination, diversity, clock",
         does="Screens for S-versus-L discordance and recombination, measures nucleotide diversity, finds conserved regions, tests "
              "temporal signal and isolation by distance, and exports an Auspice tree. These are screens, not confirmations.",
         needs=["Alignments and the sample table"], makes=["Evolution, diversity and conservation tables"]),
    dict(id="phylogeo", phase="modules", title="Places on the tree (phylogeography)", optional=True, applies=ALL, modes=RUNS, widget=None,
         params=[], gate=dict(param="run_phylogeo", kind="bool"),
         short="Do places cluster on the tree?",
         does="Tests whether sequences from the same state sit closer together on the tree than chance, and estimates between which places "
              "lineages link. It describes the sequences you have, not the route of spread: places that sequence more are over-represented.",
         needs=["A tree (at least 4 samples) and a place for each sample in the metadata"],
         makes=["22_phylogeo: summary, expected transitions between places, and a probability for each tree node"]),
    dict(id="treetime", phase="modules", title="Time-scaled tree (TreeTime)", optional=True, applies=ALL, modes=RUNS, widget=None,
         params=["run_treetime"], gate=dict(param="run_treetime", kind="bool"),
         short="Dated phylogeny, exploratory",
         does="Estimates a time-scaled tree and root date. Needs collection dates and real temporal signal; without it the numbers "
              "come from the model, not your data. The result is checked against the clock-signal test.",
         needs=["Collection dates for most samples", "Temporal signal in the data"],
         makes=["20_treetime: dated tree, rate and root date with an interval"]),
    dict(id="assays", phase="modules", title="Diagnostic assay check", optional=True, applies=ALL, modes=RUNS, widget=None,
         params=["assays", "offtarget"], gate=dict(param="assays", kind="path"),
         short="Primer/probe mismatches",
         does="Scores primer and probe mismatches against each genome (3' mismatches weigh most) and compares them with Ct values. "
              "A mismatch is a hypothesis about a false negative, not proof.",
         needs=["A table of verified primer/probe sequences", "Optional: non-target genomes to check specificity"],
         makes=["09_assays: mismatch summary per genome and assay"]),
    dict(id="gpc", phase="modules", title="Gene of interest: mutations, selection & structure", optional=True, applies=ALL, modes=RUNS, widget=None,
         params=["ref_gpc", "epitopes", "pdb_offset", "pdb_chain", "pdb_model"], gate=dict(param="ref_gpc", kind="path", also=["run_antigen"]),
         short="Mutations, glycosylation, selection",
         does="Extracts the pathogen's gene of interest (GPC for Lassa virus, the spike for SARS-CoV-2, and so on) from every genome, lists substitutions against "
              "a reference protein, tracks N-glycosylation sites, tests site-wise selection and writes structure-colouring scripts. "
              "Epitope overlap needs your curated table.",
         needs=["A reference protein: your own, or the one in the pathogen profile", "Optional: curated epitope table"],
         makes=["10_gpc: mutations, glycosylation, selection tables and structure scripts"]),
    dict(id="nextclade", phase="modules", title="Nextclade lineage calls", optional=True, applies=ALL, modes=RUNS, widget=None,
         params=["nextclade_s", "nextclade_l"], gate=dict(param="nextclade_s", kind="path", also=["nextclade_l", "nextclade_dataset", "nextclade_auto"]),
         short="Authoritative clade assignment",
         does="Runs Nextclade with datasets you supply and uses its calls in the sample table. This is what turns nearest-reference "
              "groups into real lineage assignments.",
         needs=["A Nextclade dataset for S and/or L"], makes=["06_nextclade: clade calls per genome"]),
    dict(id="outputs", phase="outputs", title="Tables, report & exports", optional=False, applies=ALL, modes=RUNS, widget=None,
         params=["geo_level"],
         short="Sample table, surveillance, report",
         does="Joins everything into one sample table, writes surveillance tables (including the negatives audit and the "
              "sequencing-selection table), a forecast, the HTML report and export tables. Finer geography "
              "raises re-identification risk in anything you share.",
         needs=["All earlier results"],
         makes=["11_summary, 12_surveillance, the HTML report and 13_exports"]),
    dict(id="run", phase="outputs", title="Review & run", optional=False, applies=ALL, modes=EVERY_MODE, widget="review",
         params=["nf_workdir", "exec_mode", "max_cpus"],
         short="Name it, check the computer, start",
         does="Name the run, choose how much to do, confirm this computer is ready, and start. Everything stays on this computer "
              "unless you chose BaseSpace.",
         needs=["The steps above set up"], makes=["A run folder in your working folder with logs and a run report"]),
]

STEP_BY_ID = {s["id"]: s for s in STEPS}


for _st in STEPS:                                # per-tool settings join the step that runs the tool
    _st.setdefault("pathogens", None)             # None = the step applies to every pathogen
    _st["params"] = list(_st["params"]) + [i for i in tool_params.BY_STEP.get(_st["id"], []) if i not in _st["params"]]


def describe() -> dict:
    """What the page receives: the phases and steps."""
    return {"phases": [{"id": i, "title": t} for i, t in PHASES], "steps": STEPS}
