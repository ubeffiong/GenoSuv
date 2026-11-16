// Optional modules: de novo assembly of divergent samples, and epitope / glycosylation prediction for the gene of interest.
// Both are off unless switched on (run_denovo, run_epitope). Their outputs are optional so that a sample that needs no assembly, or a
// machine without a predictor, never fails the run: the reason is written to a file instead.
//
// These tools (SPAdes, MEGAHIT, MHCflurry) are not in the main pipeline image: they come from the "extras" environment
// (containers/env/denovo.yml, containers/env/epitope.yml). The container choice is made in nextflow.config.

// One sample: decide whether the reference-based genome is good enough, and only if it is not, assemble the cleaned reads and place the
// contigs on the reference panel. The decision is always written, so a sample that was left alone says why.
process DENOVO {
    tag "$sid"
    cpus 4
    publishDir "${params.outdir}/25_denovo/samples", mode: 'copy'
    input:
    tuple val(sid), path(r1), path(r2), path(consensus), path(flagstat)
    path refs
    output:
    path "${sid}.denovo_decision.tsv", emit: decision
    path "${sid}.denovo_summary.tsv", optional: true, emit: summary
    path "${sid}.denovo_genomes.fasta", optional: true, emit: genomes
    tuple val(sid), path("${sid}.contigs.fasta"), optional: true, emit: contigs
    script:
    def opts = ToolArgs.denovo(params)
    def pe = r2.name != 'NO_FILE' && r2.size() > 0
    def mem = task.memory ? task.memory.toGiga() : 8
    """
    set -euo pipefail
    genosuv denovo-run --sample ${sid} --reads1 ${r1} ${pe ? "--reads2 ${r2}" : ''} --consensus ${consensus} --flagstat ${flagstat} \\
        --refs ${refs} ${opts} --threads ${task.cpus} --mem-gb ${mem} --outdir .
    """
}

// Every sample's decision and result in one place, plus the de novo genomes as one FASTA (kept apart from the reference-based genomes).
process DENOVO_MERGE {
    publishDir "${params.outdir}/25_denovo", mode: 'copy'
    input:
    path files
    output:
    path 'denovo_decisions.tsv'
    path 'denovo_summary.tsv'
    path 'denovo_genomes.fasta', optional: true
    path 'denovo_README.txt'
    script:
    """
    set -euo pipefail
    genosuv denovo-merge . --outdir .
    """
}

// Predicted MHC class I binding of reference vs sample peptides around every protein change, and N-glycosylation sequons retained / lost /
// gained. Needs the gene-of-interest proteins from the GPC step. With no predictor available it writes epitope_status.txt and carries on.
process EPITOPE {
    publishDir "${params.outdir}/26_epitopes", mode: 'copy'
    input:
    path gpc_files             // GPC.out.files: gpc_proteins.faa is among them
    path ref                   // the reference protein, or NO_FILE for the pathogen profile's own
    output:
    path 'epitope_*', optional: true
    path 'glyco_scan.tsv', optional: true
    script:
    def rp = ref.name != 'NO_FILE' ? "--ref-protein ${ref}" : ''
    def opts = ToolArgs.epitope(params)
    def gly = ToolArgs.glyco(params)
    """
    set -euo pipefail
    if [ ! -s gpc_proteins.faa ]; then
        echo "skipped: the gene-of-interest step produced no proteins" > epitope_status.txt
        exit 0
    fi
    genosuv epitope-predict --proteins gpc_proteins.faa ${rp} ${opts} --skip-if-unavailable --outdir .
    genosuv glyco-scan --proteins gpc_proteins.faa ${rp} ${gly} --skip-if-unavailable --outdir .
    """
}
