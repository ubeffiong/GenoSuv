// The analytical dashboard: one self-contained HTML file (no network) built from the published results folder, plus the RESTRICTED id map.
// It runs last, may produce nothing and never fails a finished run. `kind` = lineage | assays | all (a comma list is also accepted).
// Container: needs only the GenoSuv package (python + numpy).

def dashQuote(Object v) {
    "'" + v.toString().replace("'", "'\"'\"'") + "'"
}

process DASHBOARD {
    publishDir "${params.outdir}", mode: 'copy'
    errorStrategy 'ignore'          // a dashboard that cannot be made must not fail a finished run
    input:
    path results                    // the published results folder (staged so a container can see it)
    path params_used                // the run's params_used.json, or NO_FILE
    val kind
    path inputs                     // the user's own tables named in settings (assay, contact, insert, HLA, case counts), or NO_FILE
    output:
    path 'dashboard.html', optional: true
    path 'dashboard_id_map.tsv', optional: true
    path 'dashboard_status.txt', optional: true
    script:
    def pu = params_used.name != 'NO_FILE' ? "mkdir -p rundir && cp ${params_used} rundir/params_used.json" : "mkdir -p rundir"
    def ids = (params.dashboard_show_ids.toString() == 'true') ? '--show-ids' : ''
    """
    set +e
    # the published copies of other steps' folders may still be arriving: wait briefly for the sample table
    for i in \$(seq 1 30); do [ -s ${results}/11_summary/sample_table.tsv ] && break; sleep 2; done
    ${pu}
    # point the settings at the staged copies: the container cannot see the paths on the host
    python - <<'PY'
import json, os
f = 'rundir/params_used.json'
if os.path.exists(f):
    P = json.load(open(f))
    for k in ('assays', 'epitopes', 'vaccine_immunogens', 'mab_contacts', 'hla_frequencies', 'case_counts'):
        v = str(P.get(k) or '')
        if v and os.path.exists(os.path.basename(v)):
            P[k] = os.path.abspath(os.path.basename(v))
    json.dump(P, open(f, 'w'))
PY
    genosuv dashboard ${results} --out dashboard.html --kind ${dashQuote(kind)} --run-dir rundir --k ${params.k_anonymity} --geo-level ${params.geo_level} ${ids} > dashboard_status.txt 2>&1
    exit 0
    """
}
