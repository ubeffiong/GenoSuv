// DAVT sharing: BUILD a versioned payload (JSON envelope + CSV copies + MANIFEST) from the published results. It never posts anything:
// sending is the separate command `genosuv davt-push --send`. Public tier only: a restricted payload is built by hand (--confirm-restricted), never here.
// It runs last, may produce nothing and never fails a finished run. Container: needs only the GenoSuv package (python + numpy).

def davtQuote(Object v) {
    "'" + v.toString().replace("'", "'\"'\"'") + "'"
}

process DAVT_EXPORT {
    publishDir "${params.outdir}", mode: 'copy'
    errorStrategy 'ignore'          // a payload that cannot be built must not fail a finished run
    input:
    path results                    // the published results folder (staged so a container can see it)
    path params_used                // the run's params_used.json, or NO_FILE
    output:
    path 'davt/**', optional: true
    path 'davt_status.txt', optional: true
    script:
    def pu = params_used.name != 'NO_FILE' ? "mkdir -p rundir && cp ${params_used} rundir/params_used.json" : "mkdir -p rundir"
    def pub = params.davt_tier.toString() == 'public'
    """
    set +e
    # the published copies of other steps' folders may still be arriving: wait briefly for the sample table
    for i in \$(seq 1 30); do [ -s ${results}/11_summary/sample_table.tsv ] && break; sleep 2; done
    ${pu}
    mkdir -p davt
    # keep the history (CHANGELOG, latest pointers) so BatchId and Supersedes continue across runs; earlier archives are not copied again
    for f in CHANGELOG.tsv latest_PublicAggregate.json latest_RestrictedCaseLevel.json; do [ -f ${results}/davt/\$f ] && cp ${results}/davt/\$f davt/\$f; done
    if [ "${pub}" = "true" ]; then
      genosuv davt-export ${results} --out davt --tier public --interface pipeline --run-dir rundir --k ${params.k_anonymity} --geo-level ${params.geo_level} > davt_status.txt 2>&1
    else
      echo "davt_tier is ${davtQuote(params.davt_tier)}: the pipeline builds the public tier only. Build a restricted payload by hand with genosuv davt-export --tier restricted --confirm-restricted." > davt_status.txt
    fi
    exit 0
    """
}
