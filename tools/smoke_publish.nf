// Runs QUARTO_REPORT and SUBMISSION_PACKAGE on an existing results folder, to check them under a real Nextflow (not just the linter).
//   nextflow run tools/smoke_publish.nf -lib workflows/lib -c <config with the params below> \
//       --outdir <results> --table <sample_table.tsv> --fasta_dir <results/04_consensus> --params_used <params_used.json>
nextflow.enable.dsl = 2
include { QUARTO_REPORT; SUBMISSION_PACKAGE } from '../workflows/modules/publish.nf'

workflow {
    ch_results = Channel.value(file(params.outdir))
    QUARTO_REPORT(ch_results, params.params_used ? file(params.params_used) : file('NO_FILE'))
    SUBMISSION_PACKAGE(file(params.table), Channel.fromPath("${params.fasta_dir}/*.fasta").collect(),
                       params.salt_file ? file(params.salt_file) : file('NO_FILE'), ch_results)
}
