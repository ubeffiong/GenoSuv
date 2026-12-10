"""Per-tool settings of the pipeline: what a user may change for each program, with safe choices.

Every entry is a normal setting of the schema in `wizard.PARAMS` (the page draws it, the server validates it,
`nf_args` passes it to Nextflow as `--name value`). What is special here:

* `tool` names the program the setting belongs to; the page shows settings grouped under it.
* `presets` (numbers and text) are suggestions shown in a drop-down that still accepts any value inside the limits.
* A setting of kind `choice` is a closed list. Free text is restricted by a `pattern` that cannot contain
  shell characters, and the Groovy side (`workflows/lib/ToolArgs.groovy`) checks it again, because a user can also
  start Nextflow by hand.

Defaults reproduce what the pipeline did before these settings existed, so a run that touches none of them is
unchanged. `workflows/nextflow.config` holds the same defaults for command-line use; a test keeps the two equal.
"""
from __future__ import annotations

from . import pathogens

# characters allowed in a free-text option list: no shell metacharacters, no quotes, no backslash
SAFE_ARGS = r"^[A-Za-z0-9_ .,=:/+-]{0,200}$"
SAFE_SEQ = r"^[ACGTNacgtn]{0,80}$"
SAFE_MODEL = r"^[A-Za-z0-9+*{},._-]{1,60}$"
SAFE_NUM = r"^(\d+(\.\d+)?(e-?\d+)?)?$"
SAFE_NAME = r"^[A-Za-z0-9 .,&()/;:-]{0,160}$"        # names for repository forms: no quotes or shell characters
SAFE_DATE = r"^(\d{4}-\d{2}-\d{2})?$"
# options a user may not add, because the pipeline sets them (input, output, threads) and a second value would break the task
FORBID_FASTP = r"(^|\s)(-i|-I|-o|-O|-j|-h|-w|--in1|--in2|--out1|--out2|--json|--html|--thread|--report_title|--adapter_sequence|--adapter_sequence_r2)(\s|=|$)"
FORBID_MM2 = r"(^|\s)(-o|-t|-a|-x|-d|-I|--secondary|--split-prefix)(\s|=|$)"

FASTP = "fastp (read trimming and filtering)"
NANOPORE = "Nanopore reads (long-read filter)"
MINIMAP_HOST = "minimap2 + samtools (host removal)"
KRAKEN = "Kraken2 (taxonomic screen)"
MAPPING = "minimap2 + samtools (mapping to the reference)"
CALLING = "bcftools (base and variant calling)"
ISNV = "bcftools (within-host variants)"
MAFFT = "MAFFT (alignment)"
IQTREE = "IQ-TREE (maximum-likelihood tree)"
CLUST = "Clusters (SNP distance)"
TREETIME = "TreeTime (time-scaled tree)"
HYPHY = "HyPhy (selection on the GPC)"
REPORT = "Reports and public release"
PHYLOGEO = "Phylogeography (places on the tree)"
PATHOGEN = "Pathogen"
STUDY = "Study (which stages run)"
SAFE_STAGES = r"^[a-z_,; ]{0,200}$"
NEXTCLADE = "Nextclade (lineage calling)"
PRIMERS = "Amplicon primers"
ANTIGEN = "Gene of interest"
QUARTO = "Quarto report"
SUBMIT = "Repository submission package"
DASHSET = "Analytical dashboard"
AMRSET = "Antiviral drug-target sites"
DAVT = "DAVT sharing"
EPIMODELS = "Case-count models (Rt, nowcast, signals, SEIR)"
DENOVO = "De novo assembly (SPAdes / MEGAHIT)"
AMRFINDER = "Bacterial resistance elements (AMRFinderPlus)"
EPITOPE = "Epitope and glycosylation prediction"
HYPHYTESTS = "HyPhy gene-wide and recombination tests (exploratory)"
HAPLO = "Minority-variant linkage (exploratory)"
PANGOLINSET = "Pangolin (SARS-CoV-2 lineages)"
CLASVSET = "CLASV (Lassa lineages)"
QCGENOME = "Genome QC and nearest-reference screen"
BEAST = "BEAST (skygrid phylodynamics)"
TRANSMISSION = "Transmission trees (TransPhylo / outbreaker2)"
SAFE_PATH = r"^[A-Za-z0-9_./:~+-]{0,200}$"


def _study_ids() -> list:
    from . import studies
    return studies.study_ids()


def _stage_options() -> list:
    from . import studies
    return [{"v": k, "l": v["title"]} for k, v in studies.spec()["stages"].items()]


def _place_options() -> list:
    from . import context
    out = [{"v": "@samples", "l": "Same countries as my samples (from the metadata)", "g": "Choose by"},
           {"v": "@any", "l": "Anywhere in the world", "g": "Choose by"}]
    out += [{"v": "@" + k, "l": context.REGION_LABELS[k], "g": "Regions"} for k in context.REGION_LABELS]
    out += [{"v": c, "l": c, "g": "Countries"} for c in sorted(c for c in set(context.REGIONS["africa"] + context.REGIONS["europe"] + context.REGIONS["asia"]
                                                                    + context.REGIONS["americas"] + context.REGIONS["oceania"]) if "'" not in c)]      # (a name with an apostrophe is reached through its region)
    return out


def _ppx_organisms() -> list:
    try:
        from . import submission_pkg
        return list(submission_pkg.PPX_ORGANISMS)
    except Exception:                      # a broken optional module must not take the settings page down
        return []


def _p(id, tool, label, kind, default, help, **kw):
    d = dict(id=id, group=tool, tool=tool, label=label, kind=kind, default=default, target="nf", help=help)
    d.update(kw)
    return d


TOOL_PARAMS: list[dict] = [
    # ---------------------------------------------------------------- pathogen
    _p("pathogen", PATHOGEN, "Pathogen", "choice", pathogens.DEFAULT, "Sets the segments, expected genome lengths, lineage scheme and which organism-specific "
       "analyses apply. Lassa is the only pathogen run on real data here; the others are profiles to validate before relying on them.",
       choices=pathogens.ids()),
    _p("variant", PATHOGEN, "Serotype, subtype or clade", "choice", "", "For pathogens that are several viruses (dengue 1 to 4, poliovirus 1 to 3, RSV A or B, the influenza subtypes, mpox clades): "
       "which one you sequenced. It selects the reference and the Nextclade dataset. Blank = the profile's first variant.", choices=[""] + pathogens.all_variant_ids()),
    _p("study", STUDY, "What to run", "choice", "full", "The question this run answers. 'full' runs everything the input and pathogen allow; 'phylo' runs only the alignment, "
       "tree and tree-based analyses (the genome quality check and sample table are added because the tree needs them); the others run one analysis. "
       "The plan on this page lists exactly what will run and why.", choices=_study_ids()),
    _p("stages", STUDY, "Run exactly these stages", "multi", "", "Optional, overrides the choice above: tick the stages you want. Stages they need are added and listed. "
       "Ticking an optional module (for example TreeTime) switches it on.", options=_stage_options()),
    _p("skip_stages", STUDY, "Never run these stages", "multi", "", "Optional. A stage that something you asked for needs cannot be skipped: the run is refused with the reason.", options=_stage_options()),
    _p("context_fasta", STUDY, "Public context genomes for the tree (FASTA)", "path", "", "A FASTA from `genosuv context` (or the Data step's 'Fetch context'): published genomes of the same pathogen "
       "that are shown in the tree next to your samples. They are never counted as samples. Leave blank for a tree of your samples only."),
    _p("context_auto", STUDY, "Fetch the context genomes during the run", "bool", False, "Downloads public genomes of this pathogen near your samples in time and place when the run starts (needs internet), "
       "instead of using a FASTA you made earlier."),
    _p("context_n", STUDY, "Context genomes per segment", "int", 50, "How many public genomes to add for each segment.", min=3, max=500, presets=[20, 50, 100, 200]),
    _p("context_strategy", STUDY, "How context genomes are chosen", "choice", "closest", "Closest in time and place to your samples (the default), spread evenly over time, in proportion to the countries "
       "present, or the most diverse set.", choices=["closest", "temporal_uniform", "geographic_weighted", "max_diversity"]),
    _p("context_country", STUDY, "Context genomes only from", "multi", "", "Tick places: the countries in your metadata, anywhere, a region (West Africa, Europe ...), "
       "or named countries; add others by typing. Blank = the countries in your metadata, or anywhere if it names none.", options=_place_options(), custom=True,
       custom_pattern=r"^[A-Za-z][A-Za-z .()-]{1,60}$"),
    _p("context_window", STUDY, "Time window for context genomes", "choice", "auto", "auto = the years of your samples, a year either side; wide = two years either side; any = any time. "
       "Dates below override it.", choices=["auto", "wide", "any"]),
    _p("context_since", STUDY, "Context genomes from year", "text", "", "Optional: first year, for example 2020.", pattern=r"^(\d{4})?$"),
    _p("context_until", STUDY, "Context genomes up to year", "text", "", "Optional: last year, for example 2023.", pattern=r"^(\d{4})?$"),
    _p("require_tree", STUDY, "Stop if no tree can be built", "bool", False, "Off: a run with too few genomes for a tree carries on without one (and says so). On: it stops, "
       "which is what a phylogenetics-only study wants."),
    _p("nextclade_auto", NEXTCLADE, "Download the pathogen's Nextclade dataset for the run", "bool", False, "Uses the dataset names in the pathogen profile (checked against the Nextclade index when "
       "the profile was built) and downloads them inside the run: needs internet. Samples that cover only a target region are typed with that region's dataset. "
       "Ignored when you give a dataset folder yourself."),
    _p("run_antigen", ANTIGEN, "Analyse the pathogen's gene of interest", "bool", False, "Extracts the gene (for example Lassa GPC, SARS-CoV-2 spike, the measles H gene) from every genome, "
       "lists substitutions against the reference protein in the pathogen profile, tracks N-glycosylation sites and tests site-wise selection. "
       "Alternatively give your own reference protein, which is used instead."),
    _p("primer_bed", PRIMERS, "Primer scheme (BED)", "path", "", "For tiled-amplicon protocols: primer coordinates against the scheme's reference. "
       "Bases from the primers are clipped before calling, so they cannot hide or create variants. Leave blank for capture or metagenomic libraries."),
    _p("nextclade_dataset", NEXTCLADE, "Nextclade dataset (single-segment pathogens)", "path", "", "A dataset folder from `nextclade dataset get`. "
       "For a two-segment pathogen use the S and L dataset settings instead."),
    # ---------------------------------------------------------------- fastp
    _p("fastp_qual", FASTP, "Minimum base quality (Phred)", "int", 20, "A base below this is 'unqualified'. 20 = 1 error in 100; 30 = 1 in 1000. "
       "Higher is stricter and keeps fewer reads.", min=1, max=40, presets=[15, 20, 25, 30]),
    dict(_p("fastp_unqual_pct", FASTP, "Reads dropped when this % of bases are unqualified", "int", 40,
            "A read with more than this share of low-quality bases is removed.", min=0, max=100, presets=[20, 40, 60])),
    _p("fastp_min_len", FASTP, "Shortest read kept (bases)", "int", 50, "Reads shorter than this after trimming are removed. Short reads map ambiguously.",
       min=15, max=500, presets=[30, 50, 75, 100]),
    _p("fastp_max_n", FASTP, "Most N bases allowed in a read", "int", 5, "Reads with more unknown bases than this are removed.", min=0, max=50, presets=[0, 2, 5, 10]),
    _p("read_platform", NANOPORE, "Sequencing platform of the reads", "choice", "illumina", "illumina = short paired or single reads (fastp). nanopore = long reads: they are "
       "filtered by length and mean quality instead, mapped with minimap2 map-ont, and minority variants are not called. Nanopore is written and tested on synthetic reads only; "
       "it is not validated on real data, and host removal is not available with it.", choices=["illumina", "nanopore"]),
    _p("nano_min_len", NANOPORE, "Shortest nanopore read kept (bases)", "int", 200, "Used only with the nanopore platform. Shorter reads are removed.",
       min=1, max=100000, presets=[200, 500, 1000]),
    _p("nano_max_len", NANOPORE, "Longest nanopore read kept (bases, 0 = no limit)", "int", 0, "Used only with the nanopore platform. 0 keeps every length.",
       min=0, max=10000000, presets=[0, 5000, 12000]),
    _p("nano_min_q", NANOPORE, "Lowest mean read quality kept (Phred)", "float", 10.0, "Used only with the nanopore platform. The mean is taken over error "
       "probabilities, so one very poor stretch is not hidden by good bases.", min=0, max=60, presets=[7, 10, 12]),
    _p("fastp_trim_tail", FASTP, "Trim low-quality bases from the 3' end", "bool", True, "Cuts the end of each read while its bases are poor. Standard for Illumina reads."),
    _p("fastp_cut_right", FASTP, "Sliding-window trimming", "bool", False, "Scans from the 5' end and cuts the rest of the read where the window's mean quality "
       "drops below the threshold. More aggressive than end trimming."),
    _p("fastp_cut_window", FASTP, "Sliding-window size (bases)", "int", 4, "Only used by the two trimming modes above.", min=1, max=50, presets=[4, 5, 10]),
    _p("fastp_cut_mean_q", FASTP, "Window mean quality to keep", "int", 20, "Only used by the two trimming modes above.", min=1, max=40, presets=[15, 20, 25, 30]),
    _p("fastp_trim_front", FASTP, "Always cut this many bases from the start", "int", 0, "Removes a fixed number of bases from the 5' end of every read, "
       "for example a primer or a random-hexamer bias. 0 = off.", min=0, max=100, presets=[0, 5, 10, 15]),
    _p("fastp_trim_end", FASTP, "Always cut this many bases from the end", "int", 0, "Removes a fixed number of bases from the 3' end of every read. 0 = off.",
       min=0, max=100, presets=[0, 5, 10]),
    _p("fastp_adapters", FASTP, "Adapter trimming", "choice", "auto-detect", "auto-detect finds adapters from the reads themselves (paired reads also use their overlap). "
       "none leaves adapters in. custom uses the sequence(s) below.", choices=["auto-detect", "none", "custom"]),
    _p("fastp_adapter_seq", FASTP, "Custom adapter, read 1", "text", "", "Used only when adapter trimming is 'custom'. Letters A, C, G, T, N.", pattern=SAFE_SEQ,
       presets=["AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", "CTGTCTCTTATACACATCT"]),
    _p("fastp_adapter_seq2", FASTP, "Custom adapter, read 2", "text", "", "Used only when adapter trimming is 'custom' and the reads are paired.", pattern=SAFE_SEQ,
       presets=["AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", "CTGTCTCTTATACACATCT"]),
    _p("fastp_poly_g", FASTP, "Poly-G tail trimming", "choice", "auto", "Two-colour instruments (NextSeq, NovaSeq, iSeq) read 'no signal' as G, which makes false poly-G tails. "
       "auto lets fastp detect them; on forces trimming; off disables it.", choices=["auto", "on", "off"]),
    _p("fastp_poly_x", FASTP, "Trim poly-X tails of any base", "bool", False, "Also trims runs of A, C or T at the 3' end."),
    _p("fastp_complexity", FASTP, "Remove low-complexity reads", "bool", False, "Drops reads dominated by a repeat (for example AAAAAA). "
       "Rarely needed for virus capture data."),
    _p("fastp_complexity_thr", FASTP, "Complexity threshold (%)", "int", 30, "Only used when the filter above is on. Higher removes more reads.", min=0, max=100,
       presets=[20, 30, 40, 50]),
    _p("fastp_dedup", FASTP, "Remove duplicate reads", "bool", False, "Off by default: in a low-input or amplicon-like library, real reads from "
       "the same molecule are not distinguishable, and removing them lowers depth."),
    _p("fastp_overlap_correct", FASTP, "Correct bases in the paired-read overlap", "bool", False, "Where mates overlap and disagree, the higher-quality base wins. Paired reads only."),
    _p("fastp_extra", FASTP, "Extra fastp options", "text", "", "For anything not listed above, for example --trim_poly_x. Letters, digits and - _ . , = : / + only; "
       "options that change input or output files are not allowed.", pattern=SAFE_ARGS, forbid=FORBID_FASTP),

    # ---------------------------------------------------------------- host removal
    _p("host_extra", MINIMAP_HOST, "Extra minimap2 options for host mapping", "text", "", "For example -k 15 -w 5 for a more sensitive seed. "
       "Letters, digits and - _ . , = : / + only.", pattern=SAFE_ARGS, forbid=FORBID_MM2, presets=["", "-k 15 -w 5", "-k 21 -w 11"]),

    # ---------------------------------------------------------------- Kraken2
    _p("kraken_confidence", KRAKEN, "Confidence threshold", "float", 0.0, "Share of a read's k-mers that must agree before it is assigned to a taxon. "
       "0 assigns every read; higher is stricter and misses divergent organisms.", min=0.0, max=1.0, presets=[0, 0.05, 0.1, 0.2, 0.5]),
    _p("kraken_min_hit_groups", KRAKEN, "Minimum hit groups", "int", 2, "How many separate k-mer hit clusters support a call. Higher reduces false calls from a single chance match.",
       min=1, max=20, presets=[1, 2, 3, 5]),
    _p("kraken_min_base_quality", KRAKEN, "Ignore bases below this quality", "int", 0, "0 uses every base.", min=0, max=40, presets=[0, 10, 20]),
    _p("kraken_memory_mapping", KRAKEN, "Memory-map the database", "bool", False, "Reads the database from disk instead of loading it into memory. "
       "Needed when the database is larger than the available RAM; slower."),

    # ---------------------------------------------------------------- mapping
    _p("screen_min_mapq", MAPPING, "Mapping quality to choose the best reference", "int", 0, "Only reads at or above this quality vote for the nearest reference in the panel. "
       "The panel's genomes are near-identical, so a high value can leave a sample with no reference.", min=0, max=60, presets=[0, 1, 10, 20]),
    _p("min_mapq", MAPPING, "Mapping quality counted in the sample statistics", "int", 20, "Reads below this do not count toward the mapped-reads and depth figures.",
       min=0, max=60, presets=[0, 10, 20, 30]),
    _p("map_extra", MAPPING, "Extra minimap2 options for reference mapping", "text", "", "For example -k 15 for more sensitivity to divergent lineages. "
       "Letters, digits and - _ . , = : / + only.", pattern=SAFE_ARGS, forbid=FORBID_MM2, presets=["", "-k 15", "-k 15 -w 5"]),

    _p("mark_duplicates", MAPPING, "Mark duplicate reads (samtools fixmate + markdup)", "bool", False, "Off by default. Marks (does not remove) reads with the same start and end. "
       "Refused when a primer BED is set: amplicon reads share start and end by design. Not run in real Nextflow yet."),
    _p("mark_duplicates_amplicon_override", MAPPING, "Allow duplicate marking on amplicon data", "bool", False, "Only for someone who has a reason; "
       "position-based marking flags most amplicon reads and lowers depth."),
    _p("iupac_min_maf", CALLING, "Minor allele share for an IUPAC code (genosuv consensus-iupac)", "float", 0.2, "Used by the opt-in command, not by the workflow. "
       "A default, not a validated cutoff; validated on simulation only.", min=0.01, max=0.5, presets=[0.1, 0.2, 0.3]),
    _p("iupac_min_minor_depth", CALLING, "Reads the minor allele needs for an IUPAC code", "int", 5, "Used by the opt-in command, not by the workflow.", min=1, max=100000, presets=[3, 5, 10, 20]),

    # ---------------------------------------------------------------- calling
    _p("min_base_q", CALLING, "Minimum base quality counted", "int", 13, "Bases below this are ignored both when masking low-depth sites and when calling variants, "
       "so the two always agree.", min=0, max=40, presets=[0, 13, 20, 30]),
    _p("max_depth", CALLING, "Depth cap per position", "int", 10000, "Reads beyond this at one position are ignored. Raise it for very deep amplicon data.",
       min=100, max=1000000, presets=[1000, 10000, 100000]),
    _p("call_min_qual", CALLING, "Minimum variant quality (QUAL)", "int", 30, "Variants below this are not written into the consensus.", min=0, max=200, presets=[10, 20, 30, 50]),
    _p("call_min_af", CALLING, "Share of reads that must show a variant", "float", 0.5, "A variant is used in the consensus only if at least this share of the reads at "
       "the site carry it. 0.5 = a simple majority; 0.8 is stricter and leaves mixed sites as N.", min=0.5, max=1.0, presets=[0.5, 0.6, 0.7, 0.8, 0.9]),
    _p("isnv_min_baseq", ISNV, "Minimum base quality counted", "int", 20, "Low-quality bases are ignored when counting minor alleles.", min=0, max=40, presets=[13, 20, 30]),

    # ---------------------------------------------------------------- MAFFT / IQ-TREE / clusters
    _p("mafft_mode", MAFFT, "Alignment mode", "choice", "auto", "auto picks a method by data size. accurate (L-INS-i style) is slower and better for divergent sequences. "
       "fast is quickest, for very large sets.", choices=["auto", "accurate", "fast"]),
    _p("iqtree_model", IQTREE, "Substitution model", "text", "MFP", "MFP lets IQ-TREE choose the best model (recommended). Or name one: GTR+G, HKY+G and so on.",
       pattern=SAFE_MODEL, presets=["MFP", "GTR+G", "GTR+I+G", "HKY+G", "TN93+G", "JC"]),
    _p("iqtree_bootstrap", IQTREE, "Ultrafast bootstrap replicates", "choice", "1000", "Branch support. 0 skips it. IQ-TREE needs at least 1000.",
       choices=["0", "1000", "2000", "5000", "10000"]),
    _p("iqtree_alrt", IQTREE, "SH-aLRT replicates", "choice", "1000", "A second branch-support measure. 0 skips it.", choices=["0", "1000", "5000"]),
    _p("iqtree_seed", IQTREE, "Random seed (0 = random)", "int", 0, "Set a number to get the same tree every time you repeat the run.", min=0, max=2147483647, presets=[0, 1, 12345]),
    _p("tree_min_samples", CLUST, "Fewest samples to build a tree", "int", 4, "Below this many passing sample genomes for a segment, no tree is built for it.", min=3, max=1000, presets=[3, 4, 6, 10]),
    _p("tree_max_refs", CLUST, "Most reference genomes added to the tree", "int", 60, "Only used when references are included. More gives context and a slower tree.",
       min=0, max=1000, presets=[0, 20, 60, 120]),
    _p("cluster_min_overlap", CLUST, "Shared called share to compare two genomes", "float", 0.5, "Both genomes must call at least this share of the alignment, or their distance is not reported.",
       min=0.1, max=1.0, presets=[0.3, 0.5, 0.7, 0.9]),

    # ---------------------------------------------------------------- TreeTime
    _p("treetime_clock_filter", TREETIME, "Outlier filter (standard deviations)", "int", 3, "Tips further than this from the clock line are dropped. 0 keeps every tip.",
       min=0, max=10, presets=[0, 3, 4]),
    _p("treetime_confidence", TREETIME, "Confidence intervals for dates", "bool", True, "Adds date ranges to internal nodes. Slower."),
    _p("treetime_reroot", TREETIME, "Rooting", "choice", "default", "default uses TreeTime's own choice. least-squares and min_dev root the tree where the "
       "dates fit a clock best; oldest roots on the oldest sample.", choices=["default", "least-squares", "min_dev", "oldest"]),
    _p("treetime_clock_rate", TREETIME, "Fix the clock rate (substitutions/site/year)", "text", "", "Blank = estimated from your data. With few samples, "
       "a published rate is more reliable.", pattern=SAFE_NUM, presets=["", "0.0005", "0.001"]),

    # ---------------------------------------------------------------- HyPhy
    _p("hyphy_methods", HYPHY, "Selection methods", "choice", "fel meme", "FEL finds sites under constant selection; MEME also finds sites with short bursts of it. Both = slowest.",
       choices=["fel meme", "fel", "meme"]),
    _p("hyphy_pvalue", HYPHY, "Significance level for sites", "float", 0.1, "HyPhy's own threshold for calling a site. Raw p-values across hundreds of sites over-call; "
       "treat the list as leads, not findings.", min=0.001, max=0.5, presets=[0.01, 0.05, 0.1]),

    _p("run_hyphy_tests", HYPHYTESTS, "Run BUSTED, aBSREL and recombination (GARD) tests", "bool", False, "EXPLORATORY. Tests the gene of interest for episodic selection (BUSTED gene-wide, aBSREL per branch) and for recombination (GARD). "
       "Short outbreaks inflate omega, and recombination invalidates the selection tests: when GARD finds breakpoints their results are withheld. Needs the gene-of-interest step and several minutes to hours. "
       "The HyPhy commands have not been checked against a real HyPhy run."),
    _p("hyphy_tests", HYPHYTESTS, "Tests to run", "choice", "busted absrel gard", "GARD (recombination) gates the others; leaving it out means recombination is not checked.",
       choices=["busted absrel gard", "busted absrel", "busted gard", "absrel gard", "busted", "absrel", "gard"]),

    # ---------------------------------------------------------------- read-backed linkage of minority variants (default off)
    _p("run_haplotype_link", HAPLO, "Check which minority variants share reads", "bool", False, "EXPLORATORY. For each pair of within-host variants covered by the same read or read pair, "
       "reports whether the minority alleles sit on the same reads (linked), never do (exclusive) or cannot be tested. It is not haplotype assembly; two exclusive linked sets are only "
       "a hypothesis (for example a mixed sample), never a call. Needs the within-host variants step and a reference. Checked on simulated reads only, not on real reads."),
    _p("haplotype_min_span", HAPLO, "Fewest reads covering both variants", "int", 20, "A pair needs at least this many reads or read pairs that cover both sites before it can be called. "
       "A default, not a validated cut-off.", min=1, max=100000, presets=[10, 20, 50]),
    _p("haplotype_min_minor", HAPLO, "Fewest reads carrying each minority allele", "int", 3, "Within those reads, each minority allele must be seen at least this often. "
       "Fewer is untestable, not exclusive.", min=1, max=1000, presets=[2, 3, 5]),

    # ---------------------------------------------------------------- external lineage callers (default off)
    _p("run_pangolin", PANGOLINSET, "Run Pangolin lineage assignment", "bool", False, "SARS-CoV-2 only: any other pathogen is refused. Needs Pangolin installed (it is not bundled). "
       "When Nextclade did not run, Pangolin's lineage becomes the external label compared with the k-mer screen. The command line follows Pangolin's documentation; it has not been run here."),
    _p("run_clasv", CLASVSET, "Run CLASV lineage prediction", "bool", False, "Lassa only: any other pathogen is refused. Needs CLASV installed (pip install clasv; not bundled). "
       "CLASV's output table is not documented, so its predictions are published but not read into the sample table. The command line follows CLASV's README; it has not been run here."),

    # ---------------------------------------------------------------- phylogeography
    _p("run_phylogeo", PHYLOGEO, "Run phylogeography", "bool", False, "Tests whether sequences from the same place cluster on the tree and estimates "
       "where lineages link. Needs a tree (at least 4 samples) and a place for each sample."),
    _p("phylogeo_trait", PHYLOGEO, "Place to analyse", "choice", "state", "state is the safer choice: finer places have too few sequences each, "
       "and a place with very few cases could identify them.", choices=["state", "region", "lineage", "sex", "age_band"]),
    _p("phylogeo_min_tips", PHYLOGEO, "Fewest sequences for a place to count", "int", 5, "Places with fewer sequences are pooled as 'Other'.",
       min=3, max=100, presets=[3, 5, 10]),
    _p("phylogeo_permutations", PHYLOGEO, "Random shuffles for the clustering test", "int", 1000, "More shuffles give a finer p-value and take longer.",
       min=100, max=100000, presets=[199, 999, 9999]),
    _p("phylogeo_min_posterior", PHYLOGEO, "Confidence for a well-supported transition", "float", 0.8, "A branch counts only if both ends are assigned a place "
       "with at least this probability.", min=0.5, max=0.99, presets=[0.7, 0.8, 0.9, 0.95]),

    # ---------------------------------------------------------------- reporting
    _p("k_anonymity", REPORT, "Smallest group shown in shared tables (k)", "int", 5, "A table cell with fewer people than this is hidden in the public release and submissions, "
       "so no one can be picked out. Lower values risk re-identification.", min=2, max=100, presets=[3, 5, 10]),
    _p("confirm_release", REPORT, "I confirm consent and ethics cover public release", "bool", False, "Needed before any file for ENA or Pathoplexus is built from your data. "
       "It is your statement, not a check GenoSuv can make."),
    _p("salt_file", REPORT, "File holding the private salt for public IDs", "path", "", "A text file whose first line is a secret phrase. It turns lab IDs into public IDs "
       "nobody can reverse. Keep the file out of Git and out of anything you share."),

    _p("run_dashboard", REPORT, "Write the analytical dashboard (one HTML file)", "bool", True, "A single self-contained page of the results: lineage and diversity, quality, place and time. It never needs the internet. A panel without its inputs says what it needs. Computed from this run's own files; not validated on real data."),
    _p("dashboard_show_ids", REPORT, "Show sample IDs instead of anonymous labels in the dashboard", "bool", False, "No longer applied: the dashboard is public-safe and always uses anonymous labels (S001, S002...). The key from label to sample and lab id is written beside the page as dashboard_id_map.tsv and stays in the lab."),
    _p("dashboard_kinds", DASHSET, "Dashboard pages to write", "text", "all", "all, or a comma list of: lineage, coverage, negatives, assays, evolution, outcomes, phylodynamics, cohort, operations. "
       "'all' writes every public page and adds the overview landing page; operations holds internal run diagnostics and is written only when it is named here. A page whose inputs are missing says what it needs.",
       pattern=r"^[a-z, ]{1,120}$", presets=["all", "lineage", "lineage,assays", "cohort", "operations"]),
    _p("assay_dct_threshold", DASHSET, "Assay check: GPC-minus-L Ct gap that counts as discordant", "float", 3.0, "Operational default, not validated. A sample is a probable mismatch case only if the lagging target also carries a 3-prime primer mismatch.", min=0.5, max=15.0, presets=[2.0, 3.0, 4.0]),
    _p("assay_lod_ct", DASHSET, "Assay check: limit-of-detection Ct (optional)", "text", "", "Blank = not used. When given, the page adds a model-based what-if of samples pushed past this Ct.", pattern=SAFE_NUM),
    _p("assay_min_mismatch_samples", DASHSET, "Assay check: fewest samples with a 3-prime mismatch", "int", 5, "Below this the mismatch effect on Ct is reported as insufficient, not estimated.", min=2, max=100, presets=[3, 5, 10]),
    # ---------------------------------------------------------------- Genome QC and lineage screen
    _p("qc_pass_frac", QCGENOME, "Completeness for PASS", "text", "", "Share of the expected segment length that must be called (A, C, G or T) for a genome to be PASS. Blank = the pathogen profile's own value "
       "(0.90 for Lassa). Operational default, not validated: set it before looking at the results.", pattern=SAFE_NUM, presets=["", "0.8", "0.9", "0.95"]),
    _p("qc_partial_frac", QCGENOME, "Completeness for PARTIAL (below it: FAIL)", "text", "", "A genome between this and the PASS value is PARTIAL (kept for the tree, flagged); below it is FAIL (left out of the tree). "
       "Blank = the pathogen profile's own value (0.70 for Lassa). It cannot be higher than the PASS value.", pattern=SAFE_NUM, presets=["", "0.5", "0.7", "0.8"]),
    _p("lineage_min_completeness", QCGENOME, "Least completeness to name the nearest reference", "float", 0.7, "A genome less complete than this gets no nearest-reference label at all: a 10%-complete genome "
       "has no meaningful nearest reference. The label is a group of your reference panel, and only a lineage when the panel carries curated lineages.", min=0.0, max=1.0, presets=[0.5, 0.7, 0.9]),
    _p("lineage_k", QCGENOME, "k-mer size for the nearest-reference screen", "int", 13, "Genomes are compared with the references by shared k-mers. Shorter k finds more distant relatives but separates close ones less well; "
       "longer k is stricter. 13 suits genomes a few kilobases long.", min=7, max=21, presets=[11, 13, 15]),
    _p("baseline_window", DASHSET, "Baseline window for 'new since' comparisons", "text", "",
       "Two months, for example 2021-01:2022-12. The substitutions seen inside this window become a frozen comparison set, so later samples are judged against a "
       "denominator that does not move as the run grows. Blank: the comparison is not made and the panel says what it needs.",
       pattern=r"^$|^\d{4}-\d{2}:\d{4}-\d{2}$", presets=["", "2021-01:2022-12"]),
    _p("assay_min_n", DASHSET, "Assay check: fewest samples with a Ct before a regression is tried", "int", 10, "Operational default, not validated. Below this the Ct-versus-mismatch lines are reported as insufficient, not estimated.", min=3, max=500, presets=[5, 10, 20]),
    _p("assay_heatmap_rows", DASHSET, "Assay check: most oligo rows drawn in the mismatch heat map", "int", 40, "Operational default. Only affects how much of the heat map is drawn; the full tables stay in 09_assays.", min=5, max=500, presets=[20, 40, 100]),
    _p("neg_min_breadth10", DASHSET, "Negatives: breadth at 10x to call LASV", "float", 0.5, "Share of the genome at 10x or deeper. Fix it before looking at the data.", min=0.0, max=1.0, presets=[0.3, 0.5, 0.8]),
    _p("neg_min_breadth1", DASHSET, "Negatives: breadth at 1x for a low-level candidate", "float", 0.10, "Share of the genome at 1x or deeper.", min=0.0, max=1.0, presets=[0.05, 0.1, 0.2]),
    _p("neg_min_fold", DASHSET, "Negatives: fold over the blank control", "float", 10.0, "Reads must exceed the negative control by this factor (its inverse is the contamination flag).", min=1.0, max=1000.0, presets=[5.0, 10.0, 20.0]),
    _p("outcome_min_events", DASHSET, "Outcomes: fewest deaths (or survivors) to fit a model", "int", 10, "A regression is not fitted unless both the deaths and the survivors number at least this many. Operational default, not validated.", min=3, max=200, presets=[5, 10, 20]),
    _p("outcome_min_carriers", DASHSET, "Outcomes: fewest carriers of a variant to test it", "int", 3, "A variant carried by fewer cases (or lacked by fewer) is not tested. Operational default, not validated.", min=2, max=50, presets=[3, 5, 10]),
    _p("dashboard_focus_variant", DASHSET, "Outcomes: variant fixed in advance", "text", "", "Name one variant (for example A76T) BEFORE looking at the results. It is shown without a multiple-comparison penalty. Blank = none.", pattern=r"^[A-Za-z0-9*]{0,20}$"),
    _p("reprep_min_rin", DASHSET, "Re-prep: lowest RNA integrity (RIN)", "float", 5.0, "Below this a sample is treated as degraded. Operational default, not validated.", min=1.0, max=10.0, presets=[4.0, 5.0, 7.0]),
    _p("reprep_max_days", DASHSET, "Re-prep: longest days from collection to processing", "int", 14, "Longer delays count as a missed criterion. Operational default, not validated.", min=1, max=365, presets=[7, 14, 30]),
    _p("reprep_min_volume_ul", DASHSET, "Re-prep: least residual volume (uL)", "float", 10.0, "Less than this means no new preparation is possible. Operational default, not validated.", min=0.0, max=1000.0, presets=[5.0, 10.0, 20.0]),
    _p("reprep_min_complexity", DASHSET, "Re-prep: least library complexity (0 to 1)", "float", 0.3, "Share of non-duplicate reads. Operational default, not validated.", min=0.0, max=1.0, presets=[0.2, 0.3, 0.5]),
    _p("reprep_sample_types", DASHSET, "Re-prep: sample types suitable for unbiased sequencing", "text", "whole blood, blood, plasma, serum, csf", "Comma-separated; a type containing one of these words counts as suitable. Your choice for your protocol.", pattern=SAFE_NAME),

    _p("vaccine_immunogens", DASHSET, "Coverage page: vaccine insert sequences (your table)", "path", "", "FASTA of the insert's protein, or TSV with columns name, protein_sequence, source and optionally lineage. GenoSuv ships none: you supply them with their source. Blank = the insert panels say they are not assessed."),
    _p("mab_contacts", DASHSET, "Coverage page: antibody contact residues (your table)", "path", "", "TSV with columns antibody, position, wildtype, note, source and optionally class. Positions are used exactly as numbered in your table. Blank = the antibody panels say they are not assessed (the epitope table is used instead if given)."),
    _p("hla_frequencies", DASHSET, "Coverage page: HLA allele frequencies (your table)", "path", "", "TSV with columns allele, frequency for the population you care about. Without it T-cell coverage is not weighted by population."),
    _p("coverage_flag_contact_subs", DASHSET, "Coverage flags: contact residues changed per genome", "int", 2, "A genome counts toward the contact-residue rule when at least this many antibody contact residues differ from the nearest insert. Operational default, not validated.", min=1, max=50, presets=[1, 2, 3]),
    _p("coverage_flag_min_identity", DASHSET, "Coverage flags: identity to the nearest insert below", "float", 0.95, "A genome counts toward the identity rule when its amino-acid identity to the nearest insert is below this. Operational default, not validated.", min=0.5, max=1.0, presets=[0.9, 0.95, 0.98]),
    _p("coverage_flag_group_share", DASHSET, "Coverage flags: share of a group's genomes that raises a flag", "float", 0.25, "A rule fires for a group when at least this share of its genomes meet it. Operational default, not validated.", min=0.05, max=1.0, presets=[0.1, 0.25, 0.5]),
    _p("coverage_window", DASHSET, "Coverage page: window length along the protein (residues)", "int", 25, "Windows used for the substitution-density and conservation panels.", min=5, max=200, presets=[10, 25, 50]),
    _p("dashboard_depth_deep_years", DASHSET, "Phylodynamics page: 'deep' common ancestor is more than (years before the latest sample)", "float", 10.0, "Operational default, not validated. Sets the depth classes of the common-ancestor dates; a deep date is not evidence of anything by itself.", min=1.0, max=200.0, presets=[5.0, 10.0, 20.0]),
    _p("dashboard_depth_shallow_years", DASHSET, "Phylodynamics page: 'shallow' common ancestor is less than (years before the latest sample)", "float", 5.0, "Operational default, not validated. Must be smaller than the deep limit; it sets the shallow class of the common-ancestor dates.", min=0.5, max=100.0, presets=[2.0, 5.0, 10.0]),
    _p("dashboard_compare_years", DASHSET, "Phylodynamics page: two calendar years to compare (blank = earliest and latest with enough genomes)", "text", "", "Two years separated by a comma, for example 2022,2024. Each needs at least 10 dated genomes. The comparison is descriptive, not a test of change in transmission.", pattern=r"^(\d{4},\d{4})?$", presets=["", "2022,2024"]),
    _p("dashboard_h2h_max_days", DASHSET, "Phylodynamics page: pairs count as close in time within (days)", "int", 21, "Operational default, not validated. A pair is 'close in sequence and time' when it is within the cluster SNP limit and within this many days; it is used only to describe patterns, never to infer a link.", min=1, max=365, presets=[14, 21, 42]),

    _p("run_davt_export", DAVT, "Build a data payload for DAVT after the run", "bool", False, "Builds a versioned JSON payload (aggregates only, small cells pooled) and a CSV copy. It never sends anything: sending is a separate step."),
    _p("davt_tier", DAVT, "Payload tier built by the pipeline", "choice", "public", "The pipeline builds the public tier only. A restricted (case-level) payload is built by hand with an explicit confirmation.", choices=["public", "restricted"]),
    _p("submitter_name", DAVT, "Your name (sent to DAVT with the payload)", "text", "", "Contact details of the person who sends the payload, so DAVT can ask about it. Never a patient's. Sent unless you untick the box below. Blank = the details saved with genosuv davt-submitter.", pattern=r"^[^\x00-\x1f]{0,200}$"),
    _p("submitter_email", DAVT, "Your email address (sent to DAVT with the payload)", "text", "", "Used only to ask about a payload. Blank = the saved details.", pattern=r"^([^@\s]+@[^@\s]+\.[A-Za-z]{2,})?$"),
    _p("submitter_organisation", DAVT, "Your organisation (sent to DAVT with the payload)", "text", "", "Blank = the saved details.", pattern=r"^[^\x00-\x1f]{0,200}$"),
    _p("submitter_role", DAVT, "Your role (optional, not required)", "text", "", "For example laboratory scientist or epidemiologist.", pattern=r"^[^\x00-\x1f]{0,100}$"),
    _p("submitter_consent", DAVT, "Send these details to DAVT with the payload", "bool", True, "On by default. Untick it and no contact details are sent; DAVT will then not accept the payload."),
    _p("lab_name", DAVT, "Sequencing laboratory name (shared with DAVT)", "text", "", "Blank = shared as a generic laboratory label.", pattern=SAFE_NAME),
    _p("dashboard_season_months", DAVT, "Months counted as the assumed high-transmission season", "text", "12,1,2,3", "An assumption, not a finding. Used for the season flag in the date table.", pattern=r"^[0-9, ]{0,40}$"),

    # ---------------------------------------------------------------- Quarto report
    _p("run_quarto", QUARTO, "Also write a Quarto report (editable HTML and Word)", "bool", False, "The standard HTML report is always written; this adds an editable "
       "report.qmd rendered to the formats below. Needs the quarto program (Set up this computer installs it); without it the .qmd is still written."),
    _p("quarto_formats", QUARTO, "Report formats", "choice", "html", "docx opens in Word.", choices=["html", "docx", "html docx"]),
    _p("quarto_per_sample", QUARTO, "List one-row-per-sample tables", "bool", False, "Off: such tables are summarised and counts below k are masked. On is for your own "
       "lab's copy; lab IDs are never printed either way."),

    # ---------------------------------------------------------------- repository submission package
    _p("run_submission", SUBMIT, "Build a submission package (ENA / Pathoplexus)", "bool", False, "Only built when you also confirm release and give a salt file. "
       "Nothing is uploaded and no credentials are used."),
    _p("submission_target", SUBMIT, "Repository", "choice", "both", "Lassa virus is not a Pathoplexus organism (checked 2026-11-13); that part then says so and builds nothing.",
       choices=["ena", "pathoplexus", "both"]),
    _p("submission_institution", SUBMIT, "Collecting institution", "text", "", "Required by ENA.", pattern=SAFE_NAME),
    _p("submission_collector", SUBMIT, "Collector name", "text", "", "Required by ENA checklist ERC000033.", pattern=SAFE_NAME),
    _p("submission_platform", SUBMIT, "Sequencing platform (ENA manifest)", "text", "", "For example Illumina NextSeq 500.", pattern=SAFE_NAME),
    _p("submission_study", SUBMIT, "ENA study accession", "text", "", "PRJEB... from the Webin portal.", pattern=r"^(PRJ[EDN][A-Z]\d+)?$"),
    _p("submission_authors", SUBMIT, "Authors (Pathoplexus)", "text", "", "Surname, Given; Surname, Given (ASCII letters).", pattern=SAFE_NAME),
    _p("submission_affiliation", SUBMIT, "Author affiliations (Pathoplexus)", "text", "", "Institution(s) of the authors, as the repository should show them.", pattern=SAFE_NAME),
    _p("submission_terms", SUBMIT, "Pathoplexus data-use terms", "choice", "", "Your decision; there is no default.", choices=["", "open", "restricted"]),
    _p("submission_restricted_until", SUBMIT, "Restricted until (YYYY-MM-DD)", "text", "", "At most one year ahead.", pattern=SAFE_DATE),
    _p("submission_organism", SUBMIT, "Pathoplexus organism", "choice", "", "Blank = from the pathogen profile.", choices=[""] + sorted(_ppx_organisms())),
    _p("submission_instrument", SUBMIT, "Sequencing instrument (Pathoplexus)", "text", "", "For example Illumina NextSeq 500.", pattern=SAFE_NAME),
    _p("submission_min_completeness", SUBMIT, "Least completeness for a segment to be submitted", "float", 0.9, "Segments below this are left out.", min=0.5, max=1.0,
       presets=[0.7, 0.8, 0.9, 0.95]),
    # ---------------------------------------------------------------- case-count models
    _p("run_epi_models", EPIMODELS, "Run case-count models (Rt, nowcast, signals, SEIR)", "bool", False, "Exploratory models of transmission, reporting delay and unusual weeks, plus a SEIR scenario. Not validated on real data. From the sample table they describe sequenced samples only, not incidence, and hide counts below k."),
    _p("case_counts", EPIMODELS, "Case-count file (optional)", "path", "", "CSV or TSV with columns date, place, cases. When given it replaces the sample table as input (real incidence) and small-cell hiding is not applied to it."),
    _p("epi_date_column", EPIMODELS, "Date used for the sample table", "choice", "auto", "auto uses the onset date, falling back to the collection date.", choices=["auto", "onset_date", "collection_date"]),
    _p("epi_by", EPIMODELS, "Analyse", "choice", "all", "all = one series. state = also each state with enough cases (counts below k are never shown).", choices=["all", "state"]),
    _p("epi_min_cases", EPIMODELS, "Fewest cases for a state to be analysed", "int", 20, "States with fewer dated cases are skipped.", min=5, max=1000, presets=[10, 20, 50]),
    _p("rt_si_mean", EPIMODELS, "Serial interval, mean (days)", "float", 8.0, "PLACEHOLDER, not an estimate for any disease. Set it from contact tracing or the literature for your pathogen.", min=1.0, max=60.0, presets=[5.0, 8.0, 12.0]),
    _p("rt_si_sd", EPIMODELS, "Serial interval, spread (days)", "float", 4.0, "PLACEHOLDER, not an estimate for any disease. Set it from your own epidemiology.", min=0.5, max=40.0, presets=[2.0, 4.0, 6.0]),
    _p("rt_si_mean_sd", EPIMODELS, "Serial interval, uncertainty in the mean (days)", "float", 0.0, "How unsure you are of the mean above (a standard deviation of your belief, not measured by GenoSuv). 0 = treat it as exact. Above 0, rt_adjusted.tsv carries the uncertainty into the Rt interval.", min=0.0, max=30.0, presets=[0.0, 1.0, 2.0]),
    _p("rt_si_sd_sd", EPIMODELS, "Serial interval, uncertainty in the spread (days)", "float", 0.0, "How unsure you are of the spread above. 0 = treat it as exact.", min=0.0, max=20.0, presets=[0.0, 0.5, 1.0]),
    _p("rt_delay_adjust", EPIMODELS, "Correct Rt for late reports", "bool", False, "Divides recent daily counts by the share expected to be reported by now (the delay is learned as in the nowcast) and writes rt_adjusted.tsv. Needs onset and collection dates.", presets=[False, True]),
    _p("rt_delay_min_fraction", EPIMODELS, "Newest days kept when correcting for late reports", "float", 0.5, "Days where under this share of cases is expected to be reported are dropped rather than scaled up (scaling up a tiny share only multiplies noise).", min=0.1, max=1.0, presets=[0.3, 0.5, 0.8]),
    _p("rt_window_days", EPIMODELS, "Rt window (days)", "int", 14, "Cases in this many days feed each estimate. Longer is steadier, shorter follows change faster.", min=7, max=60, presets=[7, 14, 28]),
    _p("nowcast_max_delay_days", EPIMODELS, "Longest reporting delay considered (days)", "int", 28, "Onset-to-collection delays beyond this are ignored. Cases with onset earlier than this many days before the latest collection teach the model the delay.", min=7, max=120, presets=[14, 28, 56]),
    _p("nowcast_delay_mean", EPIMODELS, "Reporting delay, mean (days; 0 = learn from the data)", "float", 0.0, "Set both mean and spread only when there are too few fully observed cases to learn the delay.", min=0.0, max=60.0),
    _p("nowcast_delay_sd", EPIMODELS, "Reporting delay, spread (days; 0 = learn from the data)", "float", 0.0, "Used together with the mean above.", min=0.0, max=60.0),
    _p("anomaly_method", EPIMODELS, "Unusual-week method", "choice", "both", "farrington = regression limit on past weeks; ears = CDC EARS C2 rolling limit. A flag is a prompt to look, not an outbreak.", choices=["farrington", "ears", "both"]),
    _p("anomaly_baseline_weeks", EPIMODELS, "Weeks of history for the limit", "int", 26, "A shorter series gets a shorter baseline (never below 8 weeks).", min=8, max=156, presets=[12, 26, 52]),
    _p("anomaly_alpha", EPIMODELS, "False-alarm level", "float", 0.05, "About this share of normal weeks is flagged by chance.", min=0.001, max=0.2, presets=[0.01, 0.05, 0.1]),
    _p("anomaly_min_cases", EPIMODELS, "Fewest cases for a week to be flagged", "int", 5, "Weeks with fewer cases are never flagged.", min=1, max=100, presets=[3, 5, 10]),
    _p("seir_population", EPIMODELS, "SEIR scenario: population", "int", 100000, "PLACEHOLDER. The scenario is not fitted to your data and is not a prediction.", min=100, max=1000000000, presets=[10000, 100000, 1000000]),
    _p("seir_r0", EPIMODELS, "SEIR scenario: R0", "float", 1.5, "PLACEHOLDER, not an estimate for any disease. Scenario only.", min=0.1, max=20.0, presets=[0.8, 1.5, 2.5]),
    _p("seir_incubation_days", EPIMODELS, "SEIR scenario: incubation (days)", "float", 7.0, "PLACEHOLDER. Time from infection to becoming infectious.", min=0.5, max=60.0, presets=[3.0, 7.0, 14.0]),
    _p("seir_infectious_days", EPIMODELS, "SEIR scenario: infectious period (days)", "float", 8.0, "PLACEHOLDER. Time someone stays infectious.", min=0.5, max=60.0, presets=[4.0, 8.0, 14.0]),
    _p("seir_initial_infectious", EPIMODELS, "SEIR scenario: people infectious at the start", "int", 10, "Scenario starting point, not taken from your data.", min=1, max=1000000, presets=[1, 10, 100]),
    _p("seir_horizon_days", EPIMODELS, "SEIR scenario: days to simulate", "int", 180, "How far the scenario runs.", min=30, max=730, presets=[90, 180, 365]),
    _p("seir_reduction", EPIMODELS, "SEIR scenario: cut in transmission (0 = no second scenario)", "float", 0.0, "Adds a scenario where transmission falls by this share from the day below.", min=0.0, max=0.95, presets=[0.0, 0.3, 0.5]),
    _p("seir_intervention_day", EPIMODELS, "SEIR scenario: day the cut starts", "int", 30, "Used only when the cut above is more than 0.", min=0, max=730, presets=[14, 30, 60]),
    _p("seir_stochastic_runs", EPIMODELS, "SEIR scenario: random replicates (0 = none)", "int", 0, "Adds chance variation (5th, 50th, 95th percentile of infectious people).", min=0, max=1000, presets=[0, 100, 500]),
    _p("epi_seed", EPIMODELS, "Random seed", "int", 1, "Set a number to repeat the same intervals.", min=0, max=2147483647, presets=[1, 12345]),
    # ---------------------------------------------------------------- de novo assembly
    _p("run_denovo", DENOVO, "Assemble divergent samples de novo", "bool", False, "For samples the reference-based genome handled badly (low completeness, or few reads mapped), assembles the reads without a reference and places the contigs on the reference panel. The result is reported separately and is never added to the tree."),
    _p("denovo_when", DENOVO, "Which samples to assemble", "choice", "divergent", "divergent = only samples that fall below the thresholds below. all = every sample (slow). never = switch the step off while keeping its settings.", choices=["divergent", "all", "never"]),
    _p("denovo_assembler", DENOVO, "Assembler", "choice", "spades", "SPAdes (rnaviralSPAdes mode) is the first choice. MEGAHIT is faster and lighter on memory, and is used automatically if SPAdes fails.", choices=["spades", "megahit"]),
    _p("denovo_min_completeness", DENOVO, "A segment is divergent below this completeness", "float", 0.9, "Share of the expected segment length that the reference-based genome called. Below this in any segment, the sample is assembled.", min=0.1, max=1.0, presets=[0.7, 0.8, 0.9, 0.95]),
    _p("denovo_min_mapped", DENOVO, "...or when fewer reads than this share mapped", "float", 0.2, "Share of reads that mapped to the panel. Capture libraries have off-target reads, so keep this low.", min=0.0, max=1.0, presets=[0.05, 0.1, 0.2, 0.4]),
    _p("denovo_min_contig", DENOVO, "Shortest contig kept (bases)", "int", 500, "Shorter contigs are dropped before placing them on the reference.", min=100, max=5000, presets=[200, 500, 1000]),
    _p("denovo_timeout_min", DENOVO, "Stop an assembler that runs longer than (minutes; 0 = no limit)", "int", 60, "An assembler that has not finished by then is stopped (with its child programs) and the sample is reported as timed out; MEGAHIT is tried next if SPAdes timed out.", min=0, max=1440, presets=[30, 60, 240]),
    _p("denovo_min_cover", DENOVO, "Share of the nearest reference a contig must cover", "float", 0.5, "A best contig covering less than this is reported as a fragment and not written to denovo_genomes.fasta.", min=0.1, max=1.0, presets=[0.3, 0.5, 0.8, 0.9]),

    _p("run_amrfinder", AMRFINDER, "Screen the assembled contigs for bacterial resistance genes", "bool", False,
       "Runs AMRFinderPlus (NCBI) over the de novo contigs and pools what it finds, with the set of searched samples written down. "
       "These libraries are probe-captured for a virus, so any bacterium in them is incidental: a hit is a gene found in an assembly, "
       "never a statement about an organism's susceptibility or a person's infection. Needs the de novo assembly step and the amrfinder tool."),
    _p("amrfinder_organism", AMRFINDER, "Organism to use AMRFinderPlus's point-mutation rules for", "text", "",
       "An AMRFinderPlus organism name (for example Escherichia or Staphylococcus_aureus). Leave empty to report acquired genes only: "
       "point-mutation rules are organism-specific and applying the wrong organism's rules is worse than reporting none.",
       pattern=r"^[A-Za-z_]{0,60}$"),

    # ---------------------------------------------------------------- Antiviral drug-target sites (optional; the tables are yours, with a source per row)
    _p("posmap_bin", AMRSET, "Positions per bin in the per-position evidence map", "int", 50, "How finely the coverage map is summarised. Smaller bins give a sharper picture and a larger page; the per-sample record is unaffected.", min=1, max=500, presets=[10, 50, 100]),
    _p("resistance_targets", AMRSET, "Drug targets to screen (TSV)", "path", "", "Your own table: target_id, gene, segment, numbering and a source for every row. "
       "GenoSuv ships no targets; a template is at genosuv/data/amr_targets_template.tsv."),
    _p("resistance_markers", AMRSET, "Markers to look for (TSV)", "path", "", "Your own table: marker_id, target_id, position, wildtype, alt, effect, evidence and a source for every row. "
       "A row without a source is rejected. Without this file the screen does not run, which is a blocked question, not a finding. Template: genosuv/data/amr_markers_template.tsv."),
    _p("resistance_regions", AMRSET, "Target regions (TSV, optional)", "path", "", "Domains or motifs used to annotate the target protein: target_id, region_name, start, end, kind, source. Annotation only; it never changes a call."),
    _p("resistance_phenotypes", AMRSET, "Laboratory phenotypes (TSV, optional)", "path", "", "Measured fold-changes for markers you supply: marker_id, assay, fold_change, direction, comparator, source. "
       "Shown beside a marker and never combined into a score."),
    _p("resistance_use_isnv", AMRSET, "Also look at within-host minority variants", "bool", False, "On: marker sites are also read from the within-host variant table, with that step's depth and allele-fraction gates. "
       "A site below the depth gate is reported as not assessable, which is not the same as nothing being there."),
    _p("amr_min_identity", AMRSET, "Lowest protein identity for 'gene found'", "float", 0.6, "Below this the target gene counts as not found in that genome, and every marker on it is uncallable. Operational default, not validated.", min=0.3, max=1.0, presets=[0.5, 0.6, 0.8]),
    _p("amr_minor_min_depth", AMRSET, "Depth needed to assess minority variants", "int", 100, "A marker site below this depth cannot be assessed for minority variants and is reported as such.", min=10, max=5000, presets=[50, 100, 500]),
    _p("amr_bacterial_min_reads", AMRSET, "Reads a bacterial organism needs before gene calling is worth trying", "int", 1000000, "Used only to draw a line on the bacterial feasibility panel. These libraries capture the target pathogen, so bacterial reads are incidental; this is an operational working figure, not a validated limit.", min=10000, max=100000000, presets=[500000, 1000000, 5000000]),
    _p("amr_minor_min_af", AMRSET, "Lowest minority allele fraction reported", "float", 0.03, "Operational default shared with the within-host variant step. Consensus callers rarely report alleles below a few percent.", min=0.005, max=0.5, presets=[0.02, 0.03, 0.05]),
    # ---------------------------------------------------------------- epitope and glycosylation
    _p("run_epitope", EPITOPE, "Predict epitope and glycosylation changes", "bool", False, "For every protein change in the gene of interest, predicts MHC class I binding of the reference and the sample peptide and scans N-glycosylation sequons. Needs the gene-of-interest step. Predicted binding is not immunogenicity or escape."),
    _p("epitope_backend", EPITOPE, "Predictor", "choice", "auto", "auto uses MHCflurry (open source) if it is installed, else your own NetMHCpan if its path is set below. NetMHCpan is licensed software from DTU: GenoSuv does not install it.", choices=["auto", "mhcflurry", "netmhcpan"]),
    _p("epitope_alleles", EPITOPE, "HLA class I alleles", "text", "HLA-A*01:01,HLA-A*02:01,HLA-A*03:01,HLA-A*24:02,HLA-B*07:02,HLA-B*08:01,HLA-B*15:01,HLA-B*35:01,HLA-B*44:02,HLA-B*58:01", "Comma-separated. The default is a short list of widely used reference alleles, NOT matched to the allele frequencies of any population: choose alleles for the people you study.", pattern=r"^[A-Za-z0-9*:,\- ]{0,600}$"),
    _p("epitope_lengths", EPITOPE, "Peptide lengths", "text", "8-11", "A range or a list, 8 to 15.", pattern=r"^\d{1,2}(-\d{1,2})?(,\d{1,2}(-\d{1,2})?)*$", presets=["8-11", "9", "9-10"]),
    _p("epitope_aff_nm", EPITOPE, "Binder: affinity at most (nM)", "int", 500, "A peptide counts as a binder when its predicted affinity is at most this AND its percentile rank is within the next setting.", min=50, max=50000, presets=[50, 500, 1000]),
    _p("epitope_rank_pct", EPITOPE, "Binder: percentile rank at most", "float", 2.0, "Lower is stricter. 2 = within the best 2% of random peptides for that allele.", min=0.1, max=20.0, presets=[0.5, 2.0, 5.0]),
    _p("epitope_netmhcpan", EPITOPE, "NetMHCpan program (your own licensed copy)", "text", "", "Path of the netMHCpan script as seen where the pipeline runs (inside WSL or the container). Blank = not used.", pattern=SAFE_PATH),
    _p("epitope_netnglyc", EPITOPE, "NetNGlyc program (your own licensed copy)", "text", "", "Optional: adds NetNGlyc's predicted potential to the glycosylation table. Blank = not used.", pattern=SAFE_PATH),
    # ---------------------------------------------------------------- BEAST skygrid
    _p("run_beast", BEAST, "Run BEAST skygrid (alternative to TreeTime)", "bool", False, "Bayesian dated tree and population-size history (GMRF skygrid). Slow; needs collection dates that span time. Not run when too few samples are dated; the reason is in 23_beast/beast_status.tsv."),
    _p("beast_model", BEAST, "Substitution model", "choice", "HKY", "HKY is simpler; GTR has more parameters.", choices=["HKY", "GTR"]),
    _p("beast_clock", BEAST, "Clock", "choice", "strict", "strict = one rate; relaxed = a rate per branch (needs more data).", choices=["strict", "relaxed"]),
    _p("beast_grid_points", BEAST, "Skygrid population-size parameters", "int", 20, "More points = finer population history, noisier.", min=3, max=200, presets=[10, 20, 50]),
    _p("beast_cutoff", BEAST, "Skygrid span (years before latest sample; 0 = automatic)", "float", 0, "Must be older than the root. Automatic is a heuristic.", min=0, max=100000, presets=[0, 10, 30, 100]),
    _p("beast_chain", BEAST, "MCMC length (states)", "int", 10000000, "10 million is a starting point, not publication-grade. Check the ESS column.", min=10000, max=2000000000, presets=[1000000, 10000000, 100000000]),
    _p("beast_sample_every", BEAST, "Log every (states; 0 = chain/2000)", "int", 0, "0 gives about 2000 samples.", min=0, max=100000000),
    _p("beast_seed", BEAST, "Random seed", "int", 1, "Same seed, same chain.", min=1, max=2147483647, presets=[1, 12345]),
    _p("beast_burnin", BEAST, "Burn-in fraction", "float", 0.1, "Share of the chain discarded.", min=0, max=0.9, presets=[0.1, 0.2, 0.3]),
    _p("beast_min_dated", BEAST, "Fewest dated samples", "int", 10, "Fewer than this: the step refuses.", min=4, max=10000, presets=[10, 20]),
    _p("beast_min_span_days", BEAST, "Least spread of collection dates (days)", "float", 30, "Dates must span at least this long, or a rate cannot be told from the prior.", min=0, max=36500, presets=[30, 90, 365]),
    _p("beast_partial_dates", BEAST, "Dates known only to the month or year", "choice", "uncertainty", "uncertainty = sample the date within its month/year; drop = leave the sample out (listed in beast_S_dropped.tsv).", choices=["uncertainty", "drop"]),
    _p("beast_trait", BEAST, "Place trait for the discrete-trait analysis", "choice", "none", "none = skygrid only. state, region, lga or lineage adds a discrete-trait analysis (ancestral places, route support, jumps) on that table column. It describes where lineages were among the SAMPLED places; sampling bias distorts it.", choices=["none", "state", "region", "lga", "lineage"]),
    _p("beast_trait_min_tips", BEAST, "Fewest samples for a place to stay separate", "int", 5, "Places with fewer samples are pooled as 'Other'.", min=2, max=100, presets=[3, 5, 10]),
    _p("beast_bssvs", BEAST, "Test which routes the data need (BSSVS)", "bool", True, "Switches each place-to-place rate on or off and reports a Bayes factor per route. Off = all routes always on, no support values."),
    _p("beast_jumps", BEAST, "Count place-to-place jumps (Markov jumps)", "bool", True, "Expected number of changes of place along the branches, per route. Adds a history log file."),
    _p("beast_dta_min_bf", BEAST, "Bayes factor for a route to count as supported", "float", 3.0, "A route is called supported when its BSSVS Bayes factor is at least this and its inclusion probability is at least 0.5. 3 is a common, weak threshold; 10 is stricter.", min=1.0, max=1000.0, presets=[3.0, 10.0, 100.0]),

    # ---------------------------------------------------------------- transmission trees
    _p("run_transmission", TRANSMISSION, "Run transmission-tree inference", "bool", False, "HYPOTHESIS ONLY: Lassa is mostly rodent spillover, and this assumes person-to-person chains."),
    _p("transmission_method", TRANSMISSION, "Method", "choice", "transphylo", "transphylo needs the time-scaled tree (TreeTime); outbreaker2 uses the alignment and dates.", choices=["transphylo", "outbreaker2"]),
    _p("transmission_iterations", TRANSMISSION, "MCMC iterations", "int", 5000, "More is slower; outbreaker2 took about 3.5 minutes for 61 cases at 20000.", min=500, max=100000000, presets=[5000, 20000, 100000]),
    _p("transmission_burnin", TRANSMISSION, "Burn-in fraction", "float", 0.5, "Share discarded.", min=0, max=0.9, presets=[0.3, 0.5]),
    _p("transmission_seed", TRANSMISSION, "Random seed", "int", 1, "Same seed, same chain.", min=1, max=2147483647),
    _p("transmission_min_tips", TRANSMISSION, "Fewest dated samples", "int", 5, "Fewer: the step refuses.", min=3, max=10000),
    _p("transmission_gen_mean", TRANSMISSION, "Generation time, mean (days)", "float", 10, "PLACEHOLDER: set from local epidemiology. Until you change the four timing settings, results are marked placeholder.", min=0.5, max=365),
    _p("transmission_gen_sd", TRANSMISSION, "Generation time, sd (days)", "float", 5, "PLACEHOLDER, as above.", min=0.1, max=365),
    _p("transmission_samp_mean", TRANSMISSION, "Infection-to-collection delay, mean (days)", "float", 12, "PLACEHOLDER: set from local epidemiology.", min=0.5, max=365),
    _p("transmission_samp_sd", TRANSMISSION, "Infection-to-collection delay, sd (days)", "float", 6, "PLACEHOLDER, as above.", min=0.1, max=365),
]

# headings inside a tool's block, so twenty settings read as five short groups
_SUBS = {
    "Quality filter": ["fastp_qual", "fastp_unqual_pct", "fastp_min_len", "fastp_max_n"],
    "Trimming": ["fastp_trim_tail", "fastp_cut_right", "fastp_cut_window", "fastp_cut_mean_q", "fastp_trim_front", "fastp_trim_end"],
    "Adapters": ["fastp_adapters", "fastp_adapter_seq", "fastp_adapter_seq2"],
    "Artefacts and duplicates": ["fastp_poly_g", "fastp_poly_x", "fastp_complexity", "fastp_complexity_thr", "fastp_dedup", "fastp_overlap_correct"],
    "Advanced": ["fastp_extra", "host_extra", "map_extra"],
}
for _title, _ids in _SUBS.items():
    for _p_ in TOOL_PARAMS:
        if _p_["id"] in _ids:
            _p_["sub"] = _title

# which step each tool group appears on (pipeline_steps.STEPS lists the ids)
BY_STEP = {
    "pathogen": ["pathogen", "variant", "study", "stages", "skip_stages", "require_tree", "context_fasta", "context_auto", "context_n", "context_strategy", "context_country", "context_window", "context_since", "context_until"],
    "qc": [p["id"] for p in TOOL_PARAMS if p["tool"] in (FASTP, NANOPORE)],
    "host": ["host_extra"],
    "screen": [p["id"] for p in TOOL_PARAMS if p["tool"] == KRAKEN],
    "consensus": [p["id"] for p in TOOL_PARAMS if p["tool"] in (MAPPING, CALLING, PRIMERS)],
    "isnv": ["isnv_min_baseq"],
    "qcgenome": [p["id"] for p in TOOL_PARAMS if p["tool"] == QCGENOME],
    "tree": [p["id"] for p in TOOL_PARAMS if p["tool"] in (MAFFT, IQTREE, CLUST)],
    "treetime": [p["id"] for p in TOOL_PARAMS if p["tool"] == TREETIME],
    "phylogeo": [p["id"] for p in TOOL_PARAMS if p["tool"] == PHYLOGEO],
    "gpc": ["run_antigen"] + [p["id"] for p in TOOL_PARAMS if p["tool"] == HYPHY],
    "outputs": ["k_anonymity", "confirm_release", "salt_file"],
    "davt": [p["id"] for p in TOOL_PARAMS if p["tool"] == DAVT],
    "dashboard": ["run_dashboard", "dashboard_show_ids"] + [p["id"] for p in TOOL_PARAMS if p["tool"] == DASHSET],
    "quarto": [p["id"] for p in TOOL_PARAMS if p["tool"] == QUARTO],
    "submission": [p["id"] for p in TOOL_PARAMS if p["tool"] == SUBMIT],
    "epimodels": [p["id"] for p in TOOL_PARAMS if p["tool"] == EPIMODELS],
    "denovo": [p["id"] for p in TOOL_PARAMS if p["tool"] == DENOVO],
    "amrfinder": [p["id"] for p in TOOL_PARAMS if p["tool"] == AMRFINDER],
    "epitope": [p["id"] for p in TOOL_PARAMS if p["tool"] == EPITOPE],
    "selection_tests": [p["id"] for p in TOOL_PARAMS if p["tool"] == HYPHYTESTS],
    "haplotype_link": [p["id"] for p in TOOL_PARAMS if p["tool"] == HAPLO],
    "beast": [p["id"] for p in TOOL_PARAMS if p["tool"] == BEAST],
    "transmission": [p["id"] for p in TOOL_PARAMS if p["tool"] == TRANSMISSION],
    "nextclade": ["nextclade_dataset", "nextclade_auto"],
    "pangolin": ["run_pangolin"],
    "clasv": ["run_clasv"],
}
