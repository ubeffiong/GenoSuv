// Bacterial resistance elements in incidental sequence: AMRFinderPlus over the de novo contigs.
//
// These libraries are probe-captured for a virus, so any bacterium in them is incidental. The step exists to
// read what AMRFinderPlus says about the contigs that were assembled, with the set of searched samples
// written down, so the dashboard divides by what was actually looked at and not by the whole run.

process AMRFINDER {
    tag "$sid"
    cpus 2
    publishDir "${params.outdir}/32_amrfinder/samples", mode: 'copy'
    errorStrategy 'ignore'          // an incidental, optional screen never fails the run
    input:
    tuple val(sid), path(contigs)
    output:
    path "${sid}.amrfinder.tsv", emit: report
    script:
    def org = params.amrfinder_organism ? "--organism ${params.amrfinder_organism}" : ''
    """
    set -euo pipefail
    # A contig file with nothing in it still names a searched sample: an empty report is a real answer.
    if [ ! -s ${contigs} ]; then
      printf 'Element symbol\\tElement name\\tType\\tSubtype\\tClass\\tSubclass\\tMethod\\n' > ${sid}.amrfinder.tsv
      exit 0
    fi
    amrfinder --nucleotide ${contigs} ${org} --threads ${task.cpus} --plus \\
        --output ${sid}.amrfinder.tsv 2> ${sid}.amrfinder.log || {
      echo "AMRFinderPlus failed for ${sid}; see the log" >&2
      printf 'Element symbol\\tElement name\\tType\\tSubtype\\tClass\\tSubclass\\tMethod\\n' > ${sid}.amrfinder.tsv
    }
    """
}

// One pooled table for the run, with the denominator stated: every sample a report exists for was searched.
process AMRFINDER_MERGE {
    publishDir "${params.outdir}/32_amrfinder", mode: 'copy'
    input:
    path reports
    output:
    path 'amrfinder_*', emit: files
    script:
    """
    set -euo pipefail
    for f in ${reports}; do basename "\$f" .amrfinder.tsv; done | sort -u > searched.txt
    genosuv amrfinder-summary ${reports} --searched-file searched.txt --k ${params.k_anonymity} --outdir .
    """
}
