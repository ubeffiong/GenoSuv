// Optional phylodynamic steps. Both write their reasons to a status table instead of failing the run:
// a refusal (too few dated samples, no tree, R or BEAST missing) is information, not an error.
// Tools (BEAST, Rscript with TransPhylo/outbreaker2) come from containers/env/phylodyn.yml.

// BEAST (1.10 / BEAST X) GMRF Skygrid: an ALTERNATIVE to TreeTime for dated phylogenies and population-size history.
// Only runs per segment when enough samples have collection dates that span enough time; see beast_status.tsv.
process BEAST_SKYGRID {
    publishDir "${params.outdir}/23_beast", mode: 'copy'
    input:
    path alignments
    path table
    path clusters              // 08_clusters/clusters_all.tsv (or NO_FILE): cluster TMRCAs and monophyly are computed for these when a place trait is on
    output:
    path 'beast_*', optional: true
    path '*_dta_*.tsv', optional: true
    path 'DTA_CAVEATS.txt', optional: true
    path 'beast_status.tsv', emit: status, optional: true
    script:
    def opts = PhyloArgs.beast(params)
    """
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      CL=""
      [ -s ${clusters} ] && [ "${clusters}" != "NO_FILE" ] && CL="--clusters ${clusters}"
      genosuv beast-run \$A --table ${table} --segment \$SEG --outdir . --status beast_status.tsv \$CL ${opts}
    done
    """
}

// Transmission trees (TransPhylo from TreeTime's dated tree, or outbreaker2 from the alignment + dates). HYPOTHESIS-GENERATING ONLY:
// Lassa is mostly rodent spillover, and the generation-time settings are placeholders until set from local epidemiology.
process TRANSMISSION {
    publishDir "${params.outdir}/24_transmission", mode: 'copy'
    input:
    path alignments
    path table
    path treetime_files        // treetime_<SEG>/ directories from TREETIME (or a NO_FILE placeholder when TreeTime was not run)
    output:
    path 'transmission_*', optional: true
    path 'TRANSMISSION_CAVEATS.txt', optional: true
    path 'transmission_status.tsv', emit: status, optional: true
    script:
    def opts = PhyloArgs.transmission(params)
    """
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      TREE=""
      [ -s treetime_\$SEG/timetree.nexus ] && TREE="--tree treetime_\$SEG/timetree.nexus"
      genosuv transmission-run --table ${table} --alignment \$A \$TREE --segment \$SEG --outdir . --status transmission_status.tsv ${opts}
    done
    """
}
