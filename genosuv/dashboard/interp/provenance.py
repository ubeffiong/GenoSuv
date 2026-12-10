"""Where each panel's numbers came from, recorded while the panel is built (never typed by hand).

`common.Results` reports every result file, sample-table column and setting a builder touches to `note_*`; `common.ok / not_assessed / insufficient`
call `take()` when a panel is created and attach what was touched since the previous panel. `attach` (in this package) turns that into the
card's "Where the data come from" and "Settings used" sections.

Attribution is by order of use: reads made after one panel was created and before the next belong to the next panel. Reads made while a pack is being
set up (before its first panel) are therefore recorded on its first panel. Files and columns are harmless there (mostly the sample table), but settings
would be wrong, so `attach` shows on a pack's first panel only the settings its registry entry declares (`settings`).
The recording is switched on only while `dashboard.build` runs (`ACTIVE`), so nothing else pays for it.
"""
from __future__ import annotations

ACTIVE = False
_files: dict = {}
_cols: set = set()
_params: set = set()

# results sub-folder -> (pipeline step, program(s) that wrote it)
STEP_OF = {
    "00_prepare": ("Check sample sheet and metadata", "GenoSuv"),
    "01_fastq": ("Split reads by sample", "GenoSuv demultiplexer or BCL Convert"),
    "02_qc": ("Read quality control", "fastp, MultiQC"),
    "03_taxonomy": ("Other-pathogen screen", "Kraken2"),
    "04_consensus": ("Map reads and call the consensus", "minimap2, samtools, bcftools"),
    "05_genome_qc": ("Genome quality check and reference screen", "GenoSuv"),
    "06_nextclade": ("Lineage calls", "Nextclade"),
    "07_phylo": ("Alignment and tree", "MAFFT, IQ-TREE"),
    "08_clusters": ("SNP clusters", "GenoSuv"),
    "09_assays": ("Diagnostic assay check", "GenoSuv"),
    "10_gpc": ("Gene of interest: mutations and glycosylation", "GenoSuv"),
    "11_summary": ("Sample table", "GenoSuv"),
    "12_surveillance": ("Surveillance tables", "GenoSuv"),
    "13_exports": ("Exports", "GenoSuv"),
    "14_negatives_audit": ("Negatives audit", "GenoSuv"),
    "15_evolution": ("Evolution and diversity screens", "GenoSuv"),
    "16_isnv": ("Within-host variants", "bcftools, GenoSuv"),
    "17_assay_targets": ("Assay target design", "GenoSuv"),
    "18_auspice": ("Auspice export", "GenoSuv"),
    "19_forecast": ("Forecast", "GenoSuv"),
    "20_treetime": ("Time-scaled tree", "TreeTime"),
    "21_gpc_selection": ("Selection on the gene of interest", "HyPhy"),
    "22_phylo_signal": ("Clock signal and isolation by distance", "GenoSuv"),
    "22_phylogeo": ("Places on the tree", "GenoSuv"),
    "23_beast": ("BEAST skygrid and discrete trait", "BEAST"),
    "24_transmission": ("Transmission trees", "TransPhylo or outbreaker2"),
    "25_denovo": ("De novo assembly", "SPAdes or MEGAHIT"),
    "26_epitopes": ("Epitope and glycosylation prediction", "MHCflurry or NetMHCpan"),
    "27_quarto": ("Quarto report", "Quarto"),
    "28_submission": ("Submission package", "GenoSuv"),
    "29_epi_models": ("Case-count models", "GenoSuv"),
    "21_benchmark": ("Comparison with a reference pipeline", "GenoSuv (genosuv benchmark-plan, compare-pipelines)"),
    "pipeline_info": ("Pipeline record", "Nextflow"),
}


def start():
    global ACTIVE
    ACTIVE = True
    reset()


def stop():
    global ACTIVE
    ACTIVE = False
    reset()


def reset():
    _files.clear()
    _cols.clear()
    _params.clear()


def note_file(rel, found: bool, kind: str = "file"):
    if ACTIVE:
        r = str(rel).replace("\\", "/")
        prev = _files.get(r)
        _files[r] = {"found": bool(found) or bool(prev and prev["found"]), "kind": kind}


def note_col(c):
    if ACTIVE:
        _cols.add(str(c))


def note_param(k):
    if ACTIVE:
        _params.add(str(k))


def take() -> dict:
    """What was touched since the last call, then clear."""
    d = {"files": [dict(path=p, **v) for p, v in sorted(_files.items())], "columns": sorted(_cols), "params": sorted(_params)}
    reset()
    return d


def step_of(path: str):
    top = str(path).replace("\\", "/").split("/")[0]
    return STEP_OF.get(top, ("", ""))
