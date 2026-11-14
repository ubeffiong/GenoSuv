// Optional publishing steps: a Quarto report and a one-step ENA / Pathoplexus submission package.
// Both run LAST (after the results folders exist) and both are allowed to produce nothing: they never fail a run.
// Neither uploads anything or touches credentials. Container: needs `quarto` for QUARTO_REPORT (see containers/env/publish.yml);
// SUBMISSION_PACKAGE needs only the GenoSuv package.

// Quote one value for the shell (same rule as processes.nf; that helper is private to its file).
def shq(Object v) {
    "'" + v.toString().replace("'", "'\"'\"'") + "'"
}

// "--flag 'value'" when the value is set, else nothing.
def optArg(String flag, Object v) {
    v ? "${flag} ${shq(v)}".toString() : ''
}

// The report is written from the PUBLISHED results folder (params.outdir), because its sections are discovered by the numbered
// folders the other steps wrote. `results` is that folder, staged as an input so a container can see it; `trigger` is only there to
// order this task after the steps whose output it reports (it is not read).
process QUARTO_REPORT {
    publishDir "${params.outdir}/27_quarto", mode: 'copy', saveAs: { it.replaceFirst('^quarto/', '') }
    errorStrategy 'ignore'          // a report that cannot be made must not fail a finished run
    input:
    path results
    path params_used                // the run's params_used.json, or NO_FILE
    output:
    path 'quarto/*', optional: true
    script:
    def formats = (params.quarto_formats ?: 'html').toString().tokenize(', ').join(' ')
    def pu = params_used.name != 'NO_FILE' ? "mkdir -p rundir && cp ${params_used} rundir/params_used.json" : "mkdir -p rundir"
    """
    set +e
    # published copies of the other steps' folders may still be arriving: wait briefly for the sample table
    for i in \$(seq 1 30); do [ -s ${results}/11_summary/sample_table.tsv ] && break; sleep 2; done
    ${pu}
    genosuv qreport ${results} --outdir quarto --run-name ${shq(params.run_id)} --run-dir rundir \\
        --formats ${formats} --k ${params.k_anonymity} ${Params.bool(params.quarto_per_sample, false) ? '--per-sample' : ''} || true
    exit 0
    """
}

// Builds `submission/{ena,pathoplexus}/...` from the anonymised public release ONLY. Without --confirm-release (confirm_release) and a
// salt it writes a note and nothing else: a package that appears without anyone having agreed to publish is an invitation to upload it.
process SUBMISSION_PACKAGE {
    publishDir "${params.outdir}/28_submission", mode: 'copy', saveAs: { it.replaceFirst('^submission/', '') }
    errorStrategy 'ignore'
    input:
    path table
    path fasta
    path saltfile
    path results                    // for the release cross-check (13_exports/release/public_release_metadata.csv)
    output:
    path 'submission/*', optional: true
    script:
    def haveFile = saltfile.name != 'NO_FILE'
    def salt = haveFile ? "--salt-file ${saltfile}" : (params.salt ? "--salt ${shq(params.salt)}" : '')
    def want = Params.bool(params.confirm_release, false) && (haveFile || params.salt)
    def args = [
        optArg('--institution', params.submission_institution), optArg('--collector-name', params.submission_collector),
        optArg('--platform', params.submission_platform), optArg('--study', params.submission_study),
        optArg('--authors', params.submission_authors), optArg('--affiliation', params.submission_affiliation),
        optArg('--data-use-terms', params.submission_terms), optArg('--restricted-until', params.submission_restricted_until),
        optArg('--pathoplexus-organism', params.submission_organism), optArg('--instrument', params.submission_instrument),
    ].findAll { it }.join(' ')
    if (!want) {
        """
        mkdir -p submission
        echo "No submission package was built: confirm_release (and a salt or salt_file) were not given. Nothing was uploaded." > submission/NOT_BUILT.txt
        """
    } else {
        """
        set +e
        mkdir -p submission
        genosuv submit-package ${table} --outdir submission --target ${params.submission_target} --fasta ${fasta} --results ${results} \\
            ${salt} --k ${params.k_anonymity} --min-completeness ${params.submission_min_completeness} --confirm-release ${args} \\
            > submission/build.log 2>&1 || { mkdir -p submission; echo "the package was refused or failed: see build.log" > submission/FAILED.txt; }
        mkdir -p submission
        exit 0
        """
    }
}
