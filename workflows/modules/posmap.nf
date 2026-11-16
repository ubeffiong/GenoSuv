// Per-position evidence per genome against the reference: what each genome can actually speak to.
// Cheap, needs no extra tool and no extra input, so it runs whenever there is an alignment to read.

process POSMAP {
    publishDir "${params.outdir}/31_posmap", mode: 'copy'
    errorStrategy 'ignore'          // a denominator map never fails the run
    input:
    path alignments
    output:
    path 'posmap_*', emit: files
    script:
    """
    genosuv posmap ${alignments} --bin-size ${params.posmap_bin} --outdir .
    """
}
