// Additional analysis processes (evolution, iSNV, negatives audit, assay-target design, exports, selection).
// Authored without a Nextflow runtime available: smoke-test with `-profile test,docker` before real use.

process NEG_AUDIT {
    publishDir "${params.outdir}/14_negatives_audit", mode: 'copy'
    input:
    path table
    path mapstats
    output:
    path 'negatives_audit.tsv', optional: true   // no PCR-negative samples (or no metadata)
    script:
    def ntc = params.ntc_ids ? "--ntc ${params.ntc_ids.tokenize(',').join(' ')}" : ''
    def thr = "--min-breadth10 ${params.neg_min_breadth10} --min-breadth1 ${params.neg_min_breadth1} --min-fold ${params.neg_min_fold}"
    """
    genosuv negatives-audit ${table} --mapstats ${mapstats} ${ntc} ${thr} --out negatives_audit.tsv
    """
}

process EVOLUTION {
    publishDir "${params.outdir}/15_evolution", mode: 'copy'
    input:
    path alignments
    path table
    output:
    path '*'
    script:
    """
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      genosuv diversity \$A --table ${table} --group ${params.diversity_group} --outdir diversity_\$SEG \\
        ${Params.flag(params.include_refs_in_tree, '--include-refs', false)}
      genosuv recomb \$A --out recomb_\$SEG.tsv
    done
    if [ -f S.aln.fasta ] && [ -f L.aln.fasta ]; then genosuv discordance S.aln.fasta L.aln.fasta --outdir reassortment; fi
    """
}

process ISNV {
    publishDir "${params.outdir}/16_isnv", mode: 'copy'
    input:
    path vcfs
    path table
    output:
    path 'isnv_*.tsv', emit: tables
    script:
    """
    genosuv isnv ${vcfs} --table ${table} --min-depth ${params.isnv_min_depth} --min-af ${params.isnv_min_af} --outdir .
    """
}

process CONSERVATION {
    publishDir "${params.outdir}/17_assay_targets", mode: 'copy'
    input:
    path alignments
    path offtarget
    output:
    path '*/*.tsv'
    script:
    def off = offtarget.name != 'NO_FILE' ? "--offtarget ${offtarget}" : ''
    """
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      genosuv conservation \$A ${off} --outdir \$SEG
    done
    """
}

process AUSPICE_EXPORT {
    publishDir "${params.outdir}/18_auspice", mode: 'copy'
    input:
    path alignments
    path table
    output:
    path '*.json'
    script:
    """
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      genosuv auspice \$A ${table} --title "GenoSuv \${SEG} segment" --out auspice_\${SEG}.json
    done
    """
}

process FORECAST {
    publishDir "${params.outdir}/19_forecast", mode: 'copy'
    input:
    path table
    output:
    path '*.tsv', optional: true      // no collection dates (e.g. FASTA input without metadata) -> nothing to forecast
    script:
    """
    genosuv forecast ${table} --outdir .
    """
}

// Time-scaled analysis; needs an IQ-TREE tree and collection dates. Names in the date table must match tree tips.
process TREETIME {
    publishDir "${params.outdir}/20_treetime", mode: 'copy'
    input:
    path alignments
    path trees
    path table
    path clock_files          // clock_<SEG>/clock_signal.json from PHYLO_SIGNAL, for the cross-check
    output:
    path 'treetime_*', optional: true          // needs collection dates
    path 'treetime_summary.tsv', emit: summary, optional: true
    script:
    """
    python - <<'PY'
import csv
rows = list(csv.DictReader(open('${table}'), delimiter='\\t'))
with open('dates.csv', 'w') as fh:
    fh.write('name,date\\n')
    for r in rows:
        if r.get('sample_id') and r.get('collection_date'):
            for seg in [${Pathogen.segmentPyList(params, workflow.projectDir)}]:
                fh.write(r['sample_id'] + '|' + seg + ',' + r['collection_date'] + '\\n')
PY
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      if [ -f \$SEG.treefile ]; then
        if ! treetime --tree \$SEG.treefile --aln \$A --dates dates.csv ${ToolArgs.treetime(params)} \\
               --outdir treetime_\$SEG > treetime_\$SEG.log 2>&1; then
          mkdir -p treetime_\$SEG
          cp treetime_\$SEG.log treetime_\$SEG/FAILED.log
          echo "TreeTime failed for \$SEG; see treetime_\$SEG/FAILED.log" >&2
        fi
      fi
    done
    # Read TreeTime's own output into a table and cross-check it against the tool-free
    # root-to-tip regression. Without this the process wrote a directory nothing opened.
    for SEG in ${Pathogen.segmentWords(params, workflow.projectDir)}; do
      if [ -d treetime_\$SEG ]; then
        CLK=""
        for C in clock_\$SEG/clock_signal.json clock_signal_\$SEG.json clock_signal.json; do
          [ -s "\$C" ] && CLK="--clock \$C" && break
        done
        genosuv treetime-summary treetime_\$SEG \$CLK --segment \$SEG --aln \$SEG.aln.fasta \\
            --outdir treetime_\$SEG --append-to treetime_summary.tsv
      fi
    done
    """
}

// Temporal signal, isolation by distance and onset intervals: the checks that decide whether a
// dated or phylogeographic analysis is justified at all. Each writes its own caveats.
process PHYLO_SIGNAL {
    publishDir "${params.outdir}/22_phylo_signal", mode: 'copy'
    input:
    path alignments
    path trees
    path table
    path coords
    output:
    path '*', emit: files
    script:
    def crd = coords.name != 'NO_FILE' ? "--coords ${coords}" : ''
    """
    set -uo pipefail
    : > phylo_signal_status.tsv
    printf 'segment\\tanalysis\\tstatus\\tdetail\\n' >> phylo_signal_status.tsv

    # Each check writes its own verdict and caveats; a check that cannot run is recorded as
    # FAILED in a published file, never left as a line in a log nobody reads. A missing result
    # must be visible as missing, not as an absent finding.
    note () { printf '%s\\t%s\\t%s\\t%s\\n' "\$1" "\$2" "\$3" "\$4" >> phylo_signal_status.tsv; }

    # segments come from the trees and the alignments (a tree given without an alignment still gets its clock check)
    SEGS=\$( (for f in ${alignments}; do basename \$f .aln.fasta; done; for f in ${trees}; do basename \$f .treefile; done) | grep -v NO_FILE | sort -u )
    for SEG in \$SEGS; do
      A=\$SEG.aln.fasta
      if [ -f \$SEG.treefile ]; then
        if genosuv clock-signal \$SEG.treefile --table ${table} --outdir clock_\$SEG \\
             --date-column ${params.date_column} --permutations ${params.clock_permutations} \\
             > clock_\$SEG.log 2>&1; then
          note "\$SEG" clock-signal OK "\$(head -c 300 clock_\$SEG.log | tr '\\n' ' ')"
        else
          note "\$SEG" clock-signal FAILED "\$(tail -c 300 clock_\$SEG.log | tr '\\n' ' ')"
        fi
      else
        note "\$SEG" clock-signal NO_TREE "no tree was built for this segment"
      fi
      if [ ! -f \$A ]; then
        note "\$SEG" mantel NO_ALIGNMENT "no alignment was given for this segment"
        note "\$SEG" onset-intervals NO_ALIGNMENT "no alignment was given for this segment"
        continue
      fi
      if genosuv mantel \$A --table ${table} --against place --place ${params.geo_level} ${crd} \\
           --permutations ${params.mantel_permutations} --out mantel_\$SEG.json > mantel_\$SEG.log 2>&1; then
        note "\$SEG" mantel OK "\$(head -c 300 mantel_\$SEG.log | tr '\\n' ' ')"
      else
        note "\$SEG" mantel FAILED "\$(tail -c 300 mantel_\$SEG.log | tr '\\n' ' ')"
      fi
      if genosuv onset-intervals \$A --table ${table} --snps ${params.cluster_snps} \\
           --out onset_intervals_\$SEG.json > onset_\$SEG.log 2>&1; then
        note "\$SEG" onset-intervals OK ""
      else
        note "\$SEG" onset-intervals FAILED "\$(tail -c 300 onset_\$SEG.log | tr '\\n' ' ')"
      fi
    done
    """
}

// Site-specific selection on GPC: protein MSA -> codon alignment -> tree -> HyPhy FEL/MEME.
process GPC_SELECTION {
    publishDir "${params.outdir}/21_gpc_selection", mode: 'copy'
    cpus 4
    input:
    path gpcfiles
    output:
    path 'selection_*'
    path 'dnds.tsv', optional: true
    script:
    // Selection needs several sequences. With too few (low-coverage samples such as wastewater, or a gene the genomes do not cover)
    // the step says so and ends cleanly: an analysis that cannot be done must not fail the run.
    """
    N=\$(grep -c '>' gpc_proteins.faa || true)
    if [ "\${N:-0}" -lt 4 ]; then
      echo "Selection analysis skipped: only \${N:-0} sample(s) have the gene extracted; at least 4 are needed." | tee selection_SKIPPED.txt
      exit 0
    fi
    mafft ${ToolArgs.mafft(params)} --thread ${task.cpus} gpc_proteins.faa > prot.aln.fasta
    genosuv codon-align prot.aln.fasta gpc_cds.fasta --out codon.aln.fasta
    IQ=\$(command -v iqtree2 || command -v iqtree3 || command -v iqtree)
    \$IQ -s codon.aln.fasta -m GTR+G --prefix codon -T ${task.cpus}
    for M in ${ToolArgs.hyphyMethods(params)}; do
      if ! hyphy \$M --alignment codon.aln.fasta --tree codon.treefile --pvalue ${ToolArgs.hyphyP(params)} --output selection_\$M.json \\
             > selection_\$M.log 2>&1; then
        echo "HyPhy \$M failed; see selection_\$M.log" >&2
        mv selection_\$M.log selection_\$M.FAILED.log
      fi
    done
    genosuv hyphy-summary --outdir . --out selection_sites.tsv --p ${ToolArgs.hyphyP(params)}
    # Counting-based gene-wide dN/dS from the same codon alignment: it needs no tree or fit, so
    # it is reported even when HyPhy fails, and the two can be compared.
    genosuv dn-ds codon.aln.fasta --outdir . --name GPC
    """
}

process GPC_STRUCTURE {
    publishDir "${params.outdir}/10_gpc/structure", mode: 'copy'
    input:
    path gpcfiles
    path epitopes          // staged into the task dir: a host path does not exist inside the container
    path structure_file    // the same: a PDB or mmCIF file the user supplied, or NO_FILE
    output:
    path 'gpc_variation.*'
    path 'gpc_structure_*', optional: true
    script:
    def ep = epitopes.name != 'NO_FILE' ? "--epitopes ${epitopes}" : ''
    def pdb = structure_file.name != 'NO_FILE' ? "--pdb ${structure_file} --k ${params.k_anonymity}" : ''
    """
    if [ \$(wc -l < gpc_site_frequencies.tsv) -lt 2 ]; then
      echo "Structure colouring skipped: no sites were found (the gene was not extracted from any sample)." | tee gpc_variation.SKIPPED.txt
      exit 0
    fi
    genosuv structure gpc_site_frequencies.tsv ${ep} ${pdb} --model '${params.pdb_model}' --chain ${params.pdb_chain} --offset ${params.pdb_offset} --outdir .
    """
}

process PHYLOGEO {
    publishDir "${params.outdir}/22_phylogeo", mode: 'copy'
    input:
    path trees
    path table
    output:
    path '*phylogeo_*.tsv'
    script:
    // A tree with too little information is reported in <seg>_phylogeo_status.tsv and does not fail the run.
    def opts = ToolArgs.phylogeo(params)
    """
    set -euo pipefail
    for T in ${trees}; do
      SEG=\$(basename \$T .treefile)
      genosuv phylogeo \$T --table ${table} ${opts} --prefix \$SEG --outdir .
    done
    """
}
