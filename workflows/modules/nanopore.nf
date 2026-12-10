// Long-read (nanopore) quality step: takes the place of FASTP when params.read_platform = 'nanopore'.
// STATUS: written and tested on synthetic reads only (tests/test_nanopore.py); not validated on real nanopore data.
// Output has the same shape as FASTP's reads (an empty second file marks single-end input) so MAP_CONSENSUS needs no other change
// than its minimap2 preset (see ToolArgs.mapPreset).
process NANOPORE_FILTER {
    tag "$sid"
    cpus 1
    publishDir "${params.outdir}/02_qc/nanopore", mode: 'copy', pattern: '*.tsv'
    input:
    tuple val(sid), path(r1), path(r2)
    output:
    tuple val(sid), path("${sid}.clean_R1.fastq.gz"), path("${sid}.clean_R2.fastq.gz"), emit: reads
    path "${sid}.nanopore_filter.tsv", emit: stats
    script:
    def a = ToolArgs.nanopore(params)            // numbers inside their limits, validated before they reach the shell
    """
    genosuv nanopore-filter --sample ${sid} --in ${r1} --out ${sid}.clean_R1.fastq.gz --stats ${sid}.nanopore_filter.tsv ${a}
    : > ${sid}.clean_R2.fastq.gz                              # empty second file = single-end marker for the next steps
    """
}
