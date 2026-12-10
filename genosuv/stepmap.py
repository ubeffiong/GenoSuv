"""Which workflow step each Nextflow process belongs to, so the left panel's spinners and ticks follow what the pipeline is really doing.

A step is 'running' while any of its processes has a task not yet finished, 'done' when everything it submitted has finished, 'failed' when one of its tasks failed.
A test (tests/test_step_tracking.py) fails if a process exists in workflows/ without an entry here, or an entry names a step that does not exist.
"""
from __future__ import annotations

STEP_PROCESSES = {
    "pathogen": ["FETCH_CONTEXT"],
    "data": ["IMPORT_STUDY"],
    "sheet": ["VALIDATE"],
    "demux": ["BCLCONVERT"],
    "qc": ["MERGE_LANES", "FASTP", "NANOPORE_FILTER", "MULTIQC"],
    "host": ["HOST_DEPLETE"],
    "screen": ["KRAKEN2", "PATHOGEN_CALL"],
    "refs": ["FETCH_REFS"],
    "consensus": ["MAP_CONSENSUS", "SAMPLE_STATS"],
    "qcgenome": ["GENOME_QC"],
    "isnv": ["ISNV"],
    "haplotype_link": ["HAPLOTYPE_LINK"],
    "tree": ["ALIGN_TREE", "CLUSTERS", "TREE_FROM_ALIGNMENT"],
    "evolution": ["EVOLUTION", "CONSERVATION", "AUSPICE_EXPORT", "FORECAST", "PHYLO_SIGNAL"],
    "phylogeo": ["PHYLOGEO"],
    "place": ["PLACE"],
    "treetime": ["TREETIME"],
    "epimodels": ["EPI_MODELS"],
    "denovo": ["DENOVO", "DENOVO_MERGE"],
    "epitope": ["EPITOPE"],
    "beast": ["BEAST_SKYGRID"],
    "transmission": ["TRANSMISSION"],
    "assays": ["ASSAYS"],
    "gpc": ["GPC", "GPC_SELECTION", "GPC_SELECTION_TESTS", "GPC_STRUCTURE"],
    "amr": ["AMR"],
    "posmap": ["POSMAP"],
    "amrfinder": ["AMRFINDER", "AMRFINDER_MERGE"],
    "nextclade": ["NEXTCLADE", "NEXTCLADE_AUTO"],
    "pangolin": ["PANGOLIN"],
    "clasv": ["CLASV"],
    "outputs": ["SUMMARIZE", "SURVEILLANCE", "REPORT", "EXPORT", "NEG_AUDIT"],
    "dashboard": ["DASHBOARD"],
    "davt": ["DAVT_EXPORT"],
    "quarto": ["QUARTO_REPORT"],
    "submission": ["SUBMISSION_PACKAGE"],
    "run": ["PREFLIGHT_IMAGE"],
}

PROCESS_STEP = {p: s for s, ps in STEP_PROCESSES.items() for p in ps}


def procs(step_id: str) -> list:
    return list(STEP_PROCESSES.get(step_id, []))
