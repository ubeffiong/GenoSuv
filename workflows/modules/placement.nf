// Optional incremental placement (`genosuv place`): new sequences are added to a tree you already have, without rebuilding it.
// Maximum parsimony on a FIXED topology; it is not UShER, not a likelihood tree and not a replacement for one. The order in which
// sequences are placed matters and is recorded. A periodic full rebuild is still advised: place_rebuild_pct is that advisory, a default
// rule of thumb and not a validated cutoff. Needs only the GenoSuv package (numpy). A bad input (wrong names, wrong columns) fails
// this step with the reason; it is a step the user switched on with their own files.

// One value quoted for the shell.
def placeQuote(Object v) {
    "'" + v.toString().replace("'", "'\"'\"'") + "'"
}

process PLACE {
    publishDir "${params.outdir}/22_placement", mode: 'copy'
    input:
    path tree                       // params.place_tree: the existing tree (Newick, branch lengths)
    path aln                        // params.place_alignment: the alignment of that tree
    path newseqs                    // params.place_new: new sequences aligned to the same columns
    output:
    path 'placements.tsv', emit: table
    path 'placed.nwk'
    path 'placement_summary.json'
    script:
    """
    genosuv place ${tree} ${aln} ${newseqs} --outdir . \
        --max-ambiguous ${placeQuote(params.place_max_ambiguous)} --rebuild-pct ${placeQuote(params.place_rebuild_pct)}
    """
}
