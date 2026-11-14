// Quote a value for the shell: single quotes, with any single quote inside it closed, escaped and reopened.
def shq(String v) {
    return "'" + v.replace("'", "'" + "\\" + "''") + "'"
}

// Starting a study from something other than reads: finished genomes, a ready alignment, a ready tree, or a reference panel
// fetched for the run. The checks live in genosuv/studyio.py; a bad input stops here with the reason.

// Check genomes / an alignment / a tree, rename sequences to `sample|SEGMENT`, write one consensus file per sample, and write the
// metadata and sample-ID crosswalk (a minimal row per sample when there is no metadata file).
process IMPORT_STUDY {
    publishDir "${params.outdir}/00_input", mode: 'copy', pattern: '{prepare/*,study_input.tsv}'
    input:
    val use                                   // which of the four inputs below were given: letters g, a, t, m (a placeholder file keeps its name only until it is staged)
    path genomes,    stageAs: 'in_genomes'
    path alignments, stageAs: 'in_alignments'
    path trees,      stageAs: 'in_trees'
    path meta,       stageAs: 'in_meta/*'
    output:
    path 'consensus/*.consensus.fasta', emit: consensus, optional: true
    path 'alignments/*.aln.fasta',      emit: alignments, optional: true
    path 'trees/*.treefile',            emit: trees, optional: true
    path 'prepare/metadata.clean.tsv',  emit: metadata
    path 'prepare/crosswalk.tsv',       emit: crosswalk
    path 'consensus_qc.placeholder.tsv', emit: qc_placeholder
    path 'lineage_screen.placeholder.tsv', emit: lineage_placeholder
    path 'study_input.tsv'
    path 'prepare/*'
    script:
    def g = use.contains('g') ? "--genomes-dir ${genomes}" : ''
    def a = use.contains('a') ? "--alignment-dir ${alignments}" : ''
    def t = use.contains('t') ? "--tree-dir ${trees}" : ''
    def m = use.contains('m') ? "--metadata ${meta}" : ''
    """
    set -euo pipefail
    genosuv import-study --outdir . ${g} ${a} ${t} ${m}
    """
}

// IQ-TREE on alignments the user supplied (MAFFT is not run: the alignment is theirs). Fewer sequences than tree_min_samples (never
// fewer than 3) gives no tree for that segment, recorded in tree_input_status.tsv; --require_tree true makes that an error.
process TREE_FROM_ALIGNMENT {
    publishDir "${params.outdir}/07_phylo", mode: 'copy'
    cpus 8
    input:
    path alns
    output:
    path '*.treefile', optional: true, emit: trees
    path '*.iqtree', optional: true
    path 'tree_input_status.tsv', emit: status
    script:
    def minn = Math.max(3, params.tree_min_samples as int)
    """
    set -uo pipefail
    printf 'segment\\tbuilt\\tsamples\\treferences\\treason\\n' > tree_input_status.tsv
    BUILT=0
    for A in ${alns}; do
      SEG=\$(basename \$A .aln.fasta)
      N=\$(grep -c '>' \$A || true)
      if [ "\$N" -lt ${minn} ]; then
        printf '%s\\t0\\t%s\\t0\\tonly %s sequence(s); %s required - no tree is built for this segment\\n' "\$SEG" "\$N" "\$N" "${minn}" >> tree_input_status.tsv
        continue
      fi
      IQ=\$(command -v iqtree2 || command -v iqtree3 || command -v iqtree)
      \$IQ -s \$A ${ToolArgs.iqtree(params)} -T ${task.cpus} --prefix \$SEG
      printf '%s\\t1\\t%s\\t0\\tyour alignment, used as given\\n' "\$SEG" "\$N" >> tree_input_status.tsv
      BUILT=1
    done
    if [ "\$BUILT" = 0 ] && [ "${Params.bool(params.require_tree, false)}" = true ]; then
      echo "ERROR: no tree could be built (see tree_input_status.tsv) and --require_tree is on" >&2
      exit 1
    fi
    """
}

// The reference panel for this pathogen, downloaded from NCBI for the run (--refs auto). It is the profile's own reference genome(s), a
// starting point and not a curated lineage panel. Needs internet in the task.
process FETCH_REFS {
    publishDir "${params.outdir}/00_input", mode: 'copy'
    input:
    val variant
    output:
    path 'lasv_refs.fasta', emit: refs
    path 'panel_report.tsv', optional: true
    script:
    def v = variant ? "--variant ${variant}" : ''
    """
    set -euo pipefail
    genosuv fetch-panel --outdir . ${v}
    """
}

// Public genomes of this pathogen as context for the tree (--context_fasta auto), chosen by closeness in time and place to your samples
// (their dates and countries are read from the metadata table). Needs internet in the task. Identity of the choice is recorded in context.json.
process FETCH_CONTEXT {
    publishDir "${params.outdir}/00_input/context", mode: 'copy'
    input:
    path focal_table
    val exclude                // accessions of your own isolates, so they are not added a second time
    output:
    path 'context.fasta', emit: fasta
    path 'context_metadata.tsv'
    path 'context.json'
    script:
    def ctry = (params.context_country ?: '').toString().tokenize(',').collect { "--country ${shq(it.trim())}" }.join(' ')
    def ex = (exclude ?: '').toString().tokenize(',').collect { "--exclude ${shq(it.trim())}" }.join(' ')
    def since = params.context_since ? "--since ${shq(params.context_since.toString())}" : ''
    def until = params.context_until ? "--until ${shq(params.context_until.toString())}" : ''
    """
    set -euo pipefail
    genosuv context --outdir . --n ${params.context_n} --strategy ${params.context_strategy} --window ${params.context_window} --focal-metadata ${focal_table} ${ctry} ${since} ${until} ${ex}
    """
}
