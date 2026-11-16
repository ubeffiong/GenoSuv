// Antiviral drug-target screen. Optional and off unless a marker table is given: GenoSuv ships no resistance
// catalogue, so without the user's sourced tables there is nothing to screen for and the step does not run.
// It is plain Python on the main image, so it needs no container of its own.

process AMR {
    publishDir "${params.outdir}/30_amr", mode: 'copy'
    errorStrategy 'ignore'          // an optional, user-supplied analysis never fails the run
    input:
    path fastas
    path targets
    path markers
    path regions
    path isnv
    path tree
    output:
    path 'amr_*', emit: files
    script:
    def reg = regions.name != 'NO_FILE' ? "--regions ${regions}" : ''
    def isn = isnv.name != 'NO_FILE' ? "--isnv ${isnv}" : ''
    def tre = tree.name != 'NO_FILE' ? "--tree ${tree}" : ''
    """
    cat ${fastas} > all.fasta
    genosuv amr all.fasta --targets ${targets} --markers ${markers} ${reg} ${isn} ${tre} \\
      --pathogen ${params.pathogen} --min-identity ${params.amr_min_identity} \\
      --minor-min-depth ${params.amr_minor_min_depth} --minor-min-af ${params.amr_minor_min_af} --outdir .
    """
}
