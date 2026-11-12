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
    """
    genosuv negatives-audit ${table} --mapstats ${mapstats} ${ntc} --out negatives_audit.tsv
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
    path 'isnv_*.tsv'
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
    output:
    path 'treetime_*', optional: true // needs collection dates
    script:
    """
    python - <<'PY'
import csv
rows = list(csv.DictReader(open('${table}'), delimiter='\\t'))
with open('dates.csv', 'w') as fh:
    fh.write('name,date\\n')
    for r in rows:
        if r.get('sample_id') and r.get('collection_date'):
            for seg in ('S', 'L'):
                fh.write(r['sample_id'] + '|' + seg + ',' + r['collection_date'] + '\\n')
PY
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      if [ -f \$SEG.treefile ]; then
        if ! treetime --tree \$SEG.treefile --aln \$A --dates dates.csv --clock-filter 3 \\
               --outdir treetime_\$SEG > treetime_\$SEG.log 2>&1; then
          mkdir -p treetime_\$SEG
          cp treetime_\$SEG.log treetime_\$SEG/FAILED.log
          echo "TreeTime failed for \$SEG; see treetime_\$SEG/FAILED.log" >&2
        fi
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
    script:
    """
    mafft --auto --thread ${task.cpus} gpc_proteins.faa > prot.aln.fasta
    genosuv codon-align prot.aln.fasta gpc_cds.fasta --out codon.aln.fasta
    IQ=\$(command -v iqtree2 || command -v iqtree3 || command -v iqtree)
    \$IQ -s codon.aln.fasta -m GTR+G --prefix codon -T ${task.cpus}
    for M in fel meme; do
      if ! hyphy \$M --alignment codon.aln.fasta --tree codon.treefile --output selection_\$M.json \\
             > selection_\$M.log 2>&1; then
        echo "HyPhy \$M failed; see selection_\$M.log" >&2
        mv selection_\$M.log selection_\$M.FAILED.log
      fi
    done
    genosuv hyphy-summary --outdir . --out selection_sites.tsv
    """
}

process GPC_STRUCTURE {
    publishDir "${params.outdir}/10_gpc/structure", mode: 'copy'
    input:
    path gpcfiles
    path epitopes          // staged into the task dir: a host path does not exist inside the container
    output:
    path 'gpc_variation.*'
    script:
    def ep = epitopes.name != 'NO_FILE' ? "--epitopes ${epitopes}" : ''
    """
    genosuv structure gpc_site_frequencies.tsv ${ep} --model '${params.pdb_model}' --chain ${params.pdb_chain} --offset ${params.pdb_offset} --outdir .
    """
}
