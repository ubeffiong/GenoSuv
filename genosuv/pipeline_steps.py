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

from . import stepmap, tool_params

PHASES = [
    ("input", "Input & checks"),
    ("reads", "Reads"),
    ("genomes", "Genomes"),
    ("phylo", "Phylogeny & evolution"),
    ("modules", "Optional modules"),
    ("outputs", "Results"),
]

ALL = ["bcl", "fastq", "fasta", "alignment", "tree"]
GENOMES = ["bcl", "fastq", "fasta", "alignment"]      # steps that need sequences (a tree given on its own has none)
READS = ["bcl", "fastq"]
EVERY_MODE = ["check", "pilot", "full"]
RUNS = ["pilot", "full"]

STEPS: list[dict] = [
    dict(id="pathogen", phase="input", title="Pathogen", optional=False, applies=ALL, modes=EVERY_MODE, widget="pathogen", params=[],
         short="Which organism?",
         does="Chooses the pathogen profile: the segments, expected genome lengths, lineage scheme and which organism-specific analyses apply. "
              "Everything after this step follows from it. Lassa is the default. Each profile shows how far it has been checked on real reads (validated, whole genome only, partial, or none).",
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
         params=["min_depth", "mark_duplicates", "mark_duplicates_amplicon_override", "iupac_min_maf", "iupac_min_minor_depth"],
         short="Best reference, consensus, depth mask",
         does="Maps each sample to its best reference per segment and writes a consensus genome. Positions with too little depth, or "
              "with unresolved variants, are N - never the reference base.",
         needs=["FASTQ reads", "The reference panel"],
         makes=["04_consensus: consensus FASTA, BAM, coverage and mapping statistics"]),
    dict(id="qcgenome", phase="genomes", title="Genome QC & lineage", optional=False, applies=GENOMES, modes=RUNS, widget=None, params=[],
         short="Completeness, PASS/PARTIAL/FAIL, nearest reference",
         does="Scores each genome's completeness per segment and assigns the nearest reference group. A genome that is too incomplete "
              "gets no label at all, and a group label is only called a lineage when the panel carries curated lineages.",
         needs=["Consensus genomes (made in the previous steps, or your FASTA)"],
         makes=["Genome QC table and nearest-reference calls"]),
    dict(id="isnv", phase="genomes", title="Within-host variants", optional=False, applies=READS, modes=RUNS, widget=None,
         params=["isnv_min_depth", "isnv_min_af", "isnv_replicates", "isnv_replicate_tolerance"],
         short="Minority variants (iSNV)",
         does="Calls minority variants within each sample where depth allows. With probe-capture data this is exploratory: read "
              "errors and capture bias look like low-frequency variants.",
         needs=["Mapped reads"], makes=["Per-sample iSNV table and summary"]),
    dict(id="haplotype_link", phase="genomes", title="Minority-variant linkage (exploratory)", optional=True, applies=READS, modes=RUNS, widget=None,
         params=["run_haplotype_link", "haplotype_min_span", "haplotype_min_minor"], gate=dict(param="run_haplotype_link", kind="bool"),
         short="Which minority variants share reads",
         does="For each pair of within-host variants that the same read or read pair covers, counts the four allele combinations and reports the pair as linked "
              "(the minority alleles sit on the same reads), exclusive (they never do) or untestable (too few spanning reads). It is not haplotype assembly. "
              "Two sets that are each linked and exclusive of each other are reported as a hypothesis (consistent with two co-circulating haplotypes), never a call. "
              "Checked on simulated reads only.",
         needs=["The within-host variants step and the mapped reads"],
         makes=["18_haplotype: a table of variant pairs with counts, linkage and a call, and a status file"]),
    dict(id="tree", phase="phylo", title="Alignment, tree & clusters", optional=False, applies=ALL, modes=RUNS, widget=None,
         params=["cluster_snps", "include_refs_in_tree"],
         short="MAFFT + IQ-TREE, SNP clusters",
         does="Aligns the genomes that passed QC per segment, builds a maximum-likelihood tree and groups genomes within a SNP "
              "distance. A tree is only built when enough of your samples pass QC; references are context, never a substitute.",
         needs=["At least 4 sample genomes that passed QC for a segment"],
         makes=["07_phylo: alignments and trees", "08_clusters: cluster labels"]),
    dict(id="posmap", phase="phylo", title="Per-position evidence map", optional=False, applies=ALL, modes=RUNS, widget=None,
         params=["posmap_bin"],
         short="What each genome can actually read",
         does="Turns each alignment into a per-position record of what every genome can speak to: a called base, a masked position, an ambiguous one, "
              "a called deletion, or nothing at all. It is the denominator the coverage, relatedness and drug-target pages take their shares from, so that a "
              "stretch nobody sequenced is never read as agreement with the reference.",
         needs=["An alignment per segment (the tree step builds one)"],
         makes=["31_posmap: per-sample tracks, a per-sample summary, and a site matrix that carries no sample identifier"]),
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
    dict(id="place", phase="modules", title="Place new sequences on an existing tree", optional=True, applies=ALL, modes=RUNS, widget=None,
         params=["run_place", "place_tree", "place_alignment", "place_new", "place_rebuild_pct", "place_max_ambiguous"],
         gate=dict(param="run_place", kind="bool"),
         short="Add sequences to a tree without rebuilding it",
         does="Attaches each new sequence where it adds the fewest substitutions (maximum parsimony) on the tree you give, which is not changed. "
              "It is not a likelihood tree and not a replacement for one: the topology is fixed, the order of placement matters, and a periodic full "
              "rebuild is still advised (the advisory threshold is a default rule of thumb, not a validated cutoff).",
         needs=["An existing tree and its alignment", "New sequences aligned to the same columns"],
         makes=["22_placement: a table of where each sequence was placed (edge, pendant length, tied placements, mutations) and the extended tree"]),
    dict(id="treetime", phase="modules", title="Time-scaled tree (TreeTime)", optional=True, applies=ALL, modes=RUNS, widget=None,
         params=["run_treetime"], gate=dict(param="run_treetime", kind="bool"),
         short="Dated phylogeny, exploratory",
         does="Estimates a time-scaled tree and root date. Needs collection dates and real temporal signal; without it the numbers "
              "come from the model, not your data. The result is checked against the clock-signal test.",
         needs=["Collection dates for most samples", "Temporal signal in the data"],
         makes=["20_treetime: dated tree, rate and root date with an interval"]),
    dict(id="epimodels", phase="modules", title="Case-count models (Rt, nowcast, signals, SEIR)", optional=True, applies=ALL, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_epi_models", kind="bool"), short="Transmission, reporting delay, unusual weeks, scenario",
         does="Estimates the effective reproduction number, corrects recent weeks for cases not yet collected, flags unusual weeks, and runs a SEIR transmission scenario. "
              "Different from the forecast in the results step: that one projects monthly sample counts against a naive baseline; these estimate transmission and delay. "
              "From the sample table every number describes sequenced samples only, not incidence, and counts below k are hidden; give a case-count file to use real incidence. "
              "Exploratory, not validated on real data; the SEIR part is a scenario, not a prediction.",
         needs=["Dated samples (onset or collection dates), or a case-count file", "Serial interval and SEIR rates from your own epidemiology (the defaults are placeholders)"],
         makes=["29_epi_models: weekly series, rt, nowcast, anomalies, seir_scenarios, plots and caveats.txt"]),
    dict(id="denovo", phase="modules", title="De novo assembly of divergent samples", optional=True, applies=READS, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_denovo", kind="bool"),
         short="Assemble samples the reference route could not",
         does="For samples whose reference-based genome is incomplete or whose reads mostly fail to map, assembles the cleaned reads without a reference "
              "(SPAdes, or MEGAHIT) and places the contigs on the reference panel. De novo genomes are reported and made available; they are never swapped "
              "into the tree, clusters or summary table. Placement works up to roughly 15-20% divergence from the panel.",
         needs=["Cleaned reads and the reference-based consensus", "SPAdes/MEGAHIT (the extras environment)"],
         makes=["25_denovo: decision for every sample, contigs, best contig per segment with length, identity and reference coverage, denovo_genomes.fasta"]),
    dict(id="amrfinder", phase="modules", title="Bacterial resistance elements in incidental sequence", optional=True, applies=READS, modes=RUNS, widget=None,
         params=["run_amrfinder", "amrfinder_organism"],
         gate=dict(param="run_amrfinder", kind="bool"),
         short="What AMRFinderPlus finds in the assembled contigs",
         does="Runs AMRFinderPlus (NCBI) over the de novo contigs of every assembled sample and pools what it finds, with the set of samples actually searched "
              "written down as the denominator. A sample with no assembly was not searched and is never counted as one without resistance genes. These libraries "
              "are probe-captured for a virus, so any bacterium in them is incidental: a hit is a gene found in an assembly, not a statement about an organism's "
              "susceptibility or a person's infection, and no panel reads it as one.",
         needs=["The de novo assembly step (run_denovo), so there are contigs to search", "AMRFinderPlus and its database (the extras environment)"],
         makes=["32_amrfinder: pooled elements and classes with the searched denominator, a per-sample count, and a status file"]),
    dict(id="epitope", phase="modules", title="Epitope and glycosylation prediction", optional=True, applies=GENOMES, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_epitope", kind="bool"),
         short="Predicted T-cell epitope and sequon changes",
         does="Around every protein change in the gene of interest, predicts MHC class I binding of the reference and the sample peptide (binder loss, gain or "
              "no change) and scans N-glycosylation sequons (retained, lost, gained). Predicted binding is not immunogenicity or escape; the HLA list is yours to choose.",
         needs=["The gene-of-interest step", "MHCflurry (open source) or your own licensed NetMHCpan"],
         makes=["26_epitopes: predictions, per-sample and per-variant summaries, glyco_scan.tsv, caveats"]),
    dict(id="selection_tests", phase="modules", title="Selection and recombination tests (exploratory)", optional=True, applies=GENOMES, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_hyphy_tests", kind="bool"),
         short="BUSTED, aBSREL and GARD on the gene of interest",
         does="Runs HyPhy BUSTED (gene-wide), aBSREL (per branch, with a false-discovery adjustment across branches) and GARD (recombination breakpoints) on the gene of interest. "
              "Exploratory: short outbreaks inflate omega, and recombination invalidates the selection tests, so breakpoints from GARD withhold the other verdicts. "
              "RELAX results are read if you supply them but the pipeline does not run RELAX.",
         needs=["The gene-of-interest step", "At least 4 samples with the gene extracted", "HyPhy"],
         makes=["21_gpc_selection: selection_tests.tsv and the raw HyPhy JSON for each test"]),
    dict(id="pangolin", phase="modules", title="Pangolin lineage calls (SARS-CoV-2)", optional=True, applies=GENOMES, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_pangolin", kind="bool"),
         short="Pangolin lineage assignment for SARS-CoV-2",
         does="Runs Pangolin on the genomes and keeps its lineage report. Only for the SARS-CoV-2 profile; any other pathogen is refused. When Nextclade did not run, "
              "Pangolin's lineage is the external label the sample table and the lineage concordance panel compare with the k-mer screen; when Nextclade ran, its calls are used and "
              "the Pangolin report is kept alongside.",
         needs=["Pangolin installed (not bundled)"],
         makes=["06_pangolin: lineage_report.csv and pangolin_calls.tsv"]),
    dict(id="clasv", phase="modules", title="CLASV lineage prediction (Lassa)", optional=True, applies=GENOMES, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_clasv", kind="bool"),
         short="CLASV Lassa lineage prediction (published, not parsed)",
         does="Runs CLASV (clasv find-lassa) on the genomes and publishes its output folder. Only for the Lassa profile. CLASV's prediction table layout is not documented, "
              "so GenoSuv does not read it: its calls do not reach the sample table.",
         needs=["CLASV installed (pip install clasv; not bundled)"],
         makes=["06_clasv: CLASV's extracted sequences, predictions and visuals"]),
    dict(id="beast", phase="modules", title="BEAST skygrid (alternative to TreeTime)", optional=True, applies=ALL, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_beast", kind="bool"), short="Bayesian dated tree and population history",
         does="Runs BEAST with a skygrid tree prior on each segment alignment: clock rate, root date and population-size history with 95% intervals. It refuses "
              "when too few samples have collection dates or the dates do not spread out in time, and it flags chains that have not converged (ESS below 200). "
              "Default chain lengths are a starting point, not publication-grade.",
         needs=["Collection dates for at least 10 samples spanning a month or more", "Alignments from the tree step"],
         makes=["23_beast: summary table, skygrid trajectory, MCC tree, status table"]),
    dict(id="transmission", phase="modules", title="Transmission trees (hypothesis only)", optional=True, applies=ALL, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_transmission", kind="bool"), short="Who could have infected whom",
         does="TransPhylo (from the TreeTime dated tree) or outbreaker2 (from alignment and dates) estimate who could have infected whom. Lassa is mostly "
              "rodent-to-human spillover and these methods assume person-to-person chains, so treat every link as a hypothesis. The generation-time defaults "
              "are placeholders: set them from local epidemiology.",
         needs=["Collection dates", "For TransPhylo: the time-scaled tree (switch on TreeTime)"],
         makes=["24_transmission: links with support, reproduction number (TransPhylo), caveat file, status table"]),
    dict(id="assays", phase="modules", title="Diagnostic assay check", optional=True, applies=GENOMES, modes=RUNS, widget=None,
         params=["assays", "offtarget"], gate=dict(param="assays", kind="path"),
         short="Primer/probe mismatches",
         does="Scores primer and probe mismatches against each genome (3' mismatches weigh most) and compares them with Ct values. "
              "A mismatch is a hypothesis about a false negative, not proof.",
         needs=["A table of verified primer/probe sequences", "Optional: non-target genomes to check specificity"],
         makes=["09_assays: mismatch summary per genome and assay"]),
    dict(id="gpc", phase="modules", title="Gene of interest: mutations, selection & structure", optional=True, applies=GENOMES, modes=RUNS, widget=None,
         params=["ref_protein", "epitopes", "pdb_offset", "pdb_chain", "pdb_model", "pdb_file"], gate=dict(param="ref_protein", kind="path", also=["run_antigen"]),
         short="Mutations, glycosylation, selection",
         does="Extracts the pathogen's gene of interest (GPC for Lassa virus, the spike for SARS-CoV-2, and so on) from every genome, lists substitutions against "
              "a reference protein, tracks N-glycosylation sites, tests site-wise selection and writes structure-colouring scripts. "
              "Epitope overlap needs your curated table.",
         needs=["A reference protein: your own, or the one in the pathogen profile", "Optional: curated epitope table"],
         makes=["10_gpc: mutations, glycosylation, selection tables, structure scripts and, with a structure file, the backbone trace the dashboard draws"]),
    dict(id="amr", phase="modules", title="Antiviral drug-target sites", optional=True, applies=GENOMES, modes=RUNS, widget=None,
         params=["resistance_targets", "resistance_markers", "resistance_regions", "resistance_phenotypes", "resistance_use_isnv", "amr_min_identity", "amr_minor_min_depth", "amr_minor_min_af", "amr_bacterial_min_reads"],
         gate=dict(param="resistance_markers", kind="path", also=["resistance_targets"]),
         short="Variation at the drug-target residues you supply",
         does="Reads the drug-target and marker tables you supply (every row with its source: GenoSuv ships no resistance catalogue), locates each target gene in "
              "every genome and records, per marker, whether the residue is the reference one, a change, or could not be read at all. A residue that could not be "
              "read is excluded from the denominator, never counted as the reference. Variation at a drug-target site is not resistance, and nothing here says it is.",
         needs=["Consensus genomes", "A target table and a marker table, each row with a source", "Optional: a region table, and the within-host variant step for minority variants"],
         makes=["30_amr: per-marker calls, the loss accounting, region variation and a status file naming every table read"]),
    dict(id="nextclade", phase="modules", title="Nextclade lineage calls", optional=True, applies=GENOMES, modes=RUNS, widget=None,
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
    dict(id="dashboard", phase="outputs", title="Analytical dashboard", optional=True, applies=ALL, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_dashboard", kind="bool"), short="One self-contained page of the results",
         does="Draws the results as one HTML page you can open anywhere: lineage and diversity, molecular evolution, quality and operations, place and time, metadata. "
              "Everything is computed from this run's files; a panel without its inputs says what it needs. Places and groups with fewer than k genomes are pooled, rows are anonymous, "
              "and the key to the labels is a separate file.",
         needs=["The finished results"], makes=["dashboard.html and dashboard_id_map.tsv (the key: keep it in the lab)"]),
    dict(id="davt", phase="outputs", title="Data payload for DAVT", optional=True, applies=ALL, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_davt_export", kind="bool"), short="Versioned data for DAVT's public visualisation",
         does="Builds a versioned payload (JSON plus CSV copies, with a data dictionary and reconciliation checks) from the results: aggregates only, small cells pooled, no identifiers. It never sends anything.",
         needs=["The finished results"], makes=["davt/payloads/<PayloadId>/, davt/CHANGELOG.tsv"]),
    dict(id="quarto", phase="outputs", title="Quarto report (editable)", optional=True, applies=ALL, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_quarto", kind="bool"), short="Editable HTML/Word report",
         does="Writes report.qmd from the results (pure markdown: no Jupyter or R) and renders it to HTML and/or Word with Quarto. Tables with one row per "
              "sample are summarised and small counts are masked. Exploratory, not validated; the report says so.",
         needs=["The finished results", "The quarto program (optional: the .qmd is written regardless)"],
         makes=["27_quarto: report.qmd, report.html, report.docx, figures"]),
    dict(id="submission", phase="outputs", title="Submission package (ENA / Pathoplexus)", optional=True, applies=GENOMES, modes=RUNS, widget=None, params=[],
         gate=dict(param="run_submission", kind="bool"), short="Files ready for upload (nothing is uploaded)",
         does="Builds one folder per repository from the anonymised public release only: metadata, FASTA of the segments that passed QC, ENA manifests, a "
              "plain-language validation report, a record of what was withheld and the upload steps. It never uploads and never handles credentials.",
         needs=["Consent confirmed (Tables, report & exports) and a salt file", "The consensus genomes", "Things only you can supply: collector, authors, accessions, terms"],
         makes=["28_submission/ena and pathoplexus, validation_report.tsv, withheld_report.tsv"]),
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
    _st["procs"] = stepmap.procs(_st["id"])        # the pipeline processes of this step: how the left panel tells which step is running or done


def describe() -> dict:
    """What the page receives: the phases and steps."""
    return {"phases": [{"id": i, "title": t} for i, t in PHASES], "steps": STEPS}
