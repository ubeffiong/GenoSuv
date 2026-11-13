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
# options a user may not add, because the pipeline sets them (input, output, threads) and a second value would break the task
FORBID_FASTP = r"(^|\s)(-i|-I|-o|-O|-j|-h|-w|--in1|--in2|--out1|--out2|--json|--html|--thread|--report_title|--adapter_sequence|--adapter_sequence_r2)(\s|=|$)"
FORBID_MM2 = r"(^|\s)(-o|-t|-a|-x|-d|-I|--secondary|--split-prefix)(\s|=|$)"

FASTP = "fastp (read trimming and filtering)"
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
NEXTCLADE = "Nextclade (lineage calling)"
PRIMERS = "Amplicon primers"
ANTIGEN = "Gene of interest"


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
    "pathogen": ["pathogen", "variant"],
    "qc": [p["id"] for p in TOOL_PARAMS if p["tool"] == FASTP],
    "host": ["host_extra"],
    "screen": [p["id"] for p in TOOL_PARAMS if p["tool"] == KRAKEN],
    "consensus": [p["id"] for p in TOOL_PARAMS if p["tool"] in (MAPPING, CALLING, PRIMERS)],
    "isnv": ["isnv_min_baseq"],
    "tree": [p["id"] for p in TOOL_PARAMS if p["tool"] in (MAFFT, IQTREE, CLUST)],
    "treetime": [p["id"] for p in TOOL_PARAMS if p["tool"] == TREETIME],
    "phylogeo": [p["id"] for p in TOOL_PARAMS if p["tool"] == PHYLOGEO],
    "gpc": ["run_antigen"] + [p["id"] for p in TOOL_PARAMS if p["tool"] == HYPHY],
    "outputs": ["k_anonymity"],
    "nextclade": ["nextclade_dataset", "nextclade_auto"],
}
