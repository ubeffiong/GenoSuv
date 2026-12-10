// Optional case-count models (effective reproduction number, nowcast, outbreak signals, SEIR scenario): `genosuv epi-models`.
// Exploratory and NOT validated on real surveillance data; from the sample table every output says "sequenced samples only, not incidence"
// and hides counts below k. A case-count file (params.case_counts) is preferred when given. This step never fails a finished run: a part
// that cannot run says why in epi_models_status.json. Container: needs only the GenoSuv package (numpy).

// One value quoted for the shell.
def epiQuote(Object v) {
    "'" + v.toString().replace("'", "'\"'\"'") + "'"
}

process EPI_MODELS {
    publishDir "${params.outdir}/29_epi_models", mode: 'copy', saveAs: { it.replaceFirst('^epi/', '') }
    errorStrategy 'ignore'          // an optional model that cannot run must not fail a finished run
    input:
    path table                      // 11_summary/sample_table.tsv
    path case_counts                // the user's case-count file, or NO_FILE
    output:
    path 'epi/*', optional: true
    script:
    def cc = case_counts.name != 'NO_FILE' ? "--case-counts ${case_counts}" : ''
    def names = ['epi_date_column', 'epi_by', 'epi_min_cases', 'rt_si_mean', 'rt_si_sd', 'rt_si_mean_sd', 'rt_si_sd_sd', 'rt_delay_adjust', 'rt_delay_min_fraction', 'rt_window_days', 'nowcast_max_delay_days',
                 'nowcast_delay_mean', 'nowcast_delay_sd', 'anomaly_method', 'anomaly_baseline_weeks', 'anomaly_alpha', 'anomaly_min_cases',
                 'seir_population', 'seir_r0', 'seir_incubation_days', 'seir_infectious_days', 'seir_initial_infectious', 'seir_horizon_days',
                 'seir_reduction', 'seir_intervention_day', 'seir_stochastic_runs', 'epi_seed']
    def opts = names.findAll { n -> params[n] != null && params[n].toString() != '' }
                    .collect { n -> "--${n.replace('_', '-')} ${epiQuote(params[n])}" }.join(' ')
    """
    set +e
    genosuv epi-models --table ${table} ${cc} --outdir epi --k ${params.k_anonymity} ${opts}
    mkdir -p epi
    exit 0
    """
}
