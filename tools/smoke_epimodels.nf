// Runs EPI_MODELS under a real Nextflow (not just the linter) on a sample table.
//   nextflow run tools/smoke_epimodels.nf -lib workflows/lib -c <config with the epi_* params> --outdir <out> --table <sample_table.tsv> [--case_counts <csv>]
nextflow.enable.dsl = 2
include { EPI_MODELS } from '../workflows/modules/epimodels.nf'

workflow {
    EPI_MODELS(file(params.table), params.case_counts ? file(params.case_counts) : file('NO_FILE'))
}
