// Runs workflows/lib/Stages.groovy on the cases in --cases (written by tests/test_studies.py) and compares with Python's answer.
// Run as:  nextflow run tools/smoke_stages.nf -lib workflows/lib --cases cases.json
nextflow.enable.dsl = 2

workflow {
    def doc = new groovy.json.JsonSlurper().parse(new File(params.cases.toString()))
    def bad = []
    doc.expected.each { e ->
        def c = new groovy.json.JsonSlurper().parseText(e.case)
        def dirKey = [reads: 'run_dir', genomes: 'fasta_dir', alignment: 'alignment_dir', tree: 'tree_dir'][c.entry ?: 'reads']
        def p = [study: c.study ?: 'full', stages: c.stages ?: '', skip_stages: c.skip ?: ''] + [(dirKey): 'x']
        (c.flags ?: [:]).each { k, v -> p[k] = v }
        def got = Stages.resolve(p, workflow.projectDir, [nextclade: true, assays: true, antigen: true]).collectEntries { [(it.id): it.state] }
        if (got != e.states) {
            bad << ("MISMATCH ${e.case}: " + got.findAll { k, v -> e.states[k] != v }.collect { k, v -> "${k}: groovy ${v}, python ${e.states[k]}" }.join('; '))
        }
    }
    bad.each { println it }
    if (bad) { error "STAGES_DIFFER ${bad.size()}" }
    println "STAGES_MATCH ${doc.expected.size()} cases"
}
