/*
 * Which stages run for a study. Auto-loaded by Nextflow from <projectDir>/lib.
 *
 * The rules are the ones in genosuv/studies.py and the data is the same file (genosuv/data/studies.json), so the page, `genosuv plan`
 * and the workflow cannot disagree; tests/test_studies.py runs both on the same cases.
 */
import groovy.json.JsonSlurper

class Stages {

    private static Map SPEC = null

    static Map spec(projectDir) {
        if (SPEC == null)
            SPEC = (Map) new JsonSlurper().parse(new File(projectDir.toString(), '../genosuv/data/studies.json'))
        SPEC
    }

    static List csv(v) {
        if (v == null) return []
        v.toString().replace(';', ',').split(',').collect { it.trim() }.findAll { it }
    }

    /** reads | genomes | alignment | tree, from which input folder was given (a tree wins over an alignment over genomes over reads). */
    static String entry(Map params) {
        if (params.tree_dir) return 'tree'
        if (params.alignment_dir) return 'alignment'
        if (params.fasta_dir) return 'genomes'
        'reads'
    }

    /**
     * The plan as a list of maps [id, title, group, state, reason]; state is run | auto | off | skipped | unavailable.
     * caps: [nextclade: bool, assays: bool, antigen: bool] says whether the pathogen and the settings can supply those stages.
     */
    static List resolve(Map params, projectDir, Map caps) {
        Map sp = spec(projectDir)
        Map S = sp.stages
        String study = (params.study ?: 'full').toString().trim() ?: 'full'
        String entry = entry(params)
        boolean hasAln = params.alignment_dir as boolean
        if (!sp.studies.containsKey(study))
            throw new IllegalArgumentException("unknown --study '${study}' (choose one of: ${sp.studies.keySet().join(', ')})" as String)
        List explicit = csv(params.stages)
        List skips = csv(params.skip_stages)
        (explicit + skips).each { n ->
            if (!S.containsKey(n)) throw new IllegalArgumentException("unknown stage '${n}' (stages: ${S.keySet().join(', ')})" as String)
        }
        def flagOn = { String sid ->
            String f = S[sid].flag
            if (!f) return true
            // a dataset or a reference protein given on its own switches its stage on, as it always has
            if (f == 'nextclade_auto' && (params.nextclade_s || params.nextclade_l || params.nextclade_dataset)) return true
            if (f == 'run_antigen' && (params.ref_protein ?: params.ref_gpc)) return true
            Params.bool(params[f], (S[sid].flag_default ?: false) as boolean)
        }
        Map st = sp.studies[study]
        List opt = st.optional == 'all' ? new ArrayList(S.keySet()) : (st.optional ?: [])
        Set base = new LinkedHashSet()
        if (explicit) {
            base.addAll(explicit)
        } else if (st.select == 'all') {
            S.keySet().each { if (flagOn(it)) base << it }
        } else {
            base.addAll(st.select)
            opt.each { if (S[it].flag && flagOn(it)) base << it }
        }
        base.removeAll(skips)

        def available = { String sid ->
            List ents = S[sid].entries
            if (!(ents.contains(entry) || (entry == 'tree' && ents.contains('tree*') && hasAln))) {
                String why = ents == ['reads'] ? 'needs sequencing reads'
                           : entry == 'tree' ? (ents.contains('tree*') ? 'needs an alignment: add --alignment_dir' : 'needs the sequences, and only a tree was given')
                           : 'needs the genomes'
                return [false, why]
            }
            String req = S[sid].requires
            if (req == 'nextclade' && !caps.nextclade) return [false, "this pathogen has no Nextclade dataset in its profile and none was given"]
            if (req == 'assays' && !caps.assays) return [false, "needs an assay table (--assays) and a pathogen profile that supports the assay analysis"]
            if (req == 'antigen' && !caps.antigen) return [false, "this pathogen's profile has no gene of interest and no reference protein was given"]
            return [true, '']
        }

        Map whyAdded = [:]
        Set run = new LinkedHashSet(base)
        boolean changed = true
        while (changed) {
            changed = false
            for (String sid : new ArrayList(run).sort()) {
                if (!available(sid)[0]) continue
                for (String need : (List) S[sid].needs) {
                    if (run.contains(need)) continue
                    if (skips.contains(need))
                        throw new IllegalArgumentException("'${sid}' needs '${need}', which you skipped; drop one of the two" as String)
                    if (!available(need)[0]) continue
                    if (S[need].flag && !flagOn(need) && !explicit.contains(need)) continue
                    run << need
                    if (!whyAdded.containsKey(need)) whyAdded[need] = "needed by ${sid}" as String
                    changed = true
                }
            }
        }
        List out = []
        S.each { String sid, Map s ->
            Map row = [id: sid, title: s.title, group: s.group, state: 'off', reason: '']
            if (skips.contains(sid)) {
                row.state = 'skipped'; row.reason = 'you skipped it'
            } else if (run.contains(sid)) {
                def av = available(sid)
                if (!av[0]) { row.state = 'unavailable'; row.reason = av[1] }
                else if (whyAdded.containsKey(sid)) { row.state = 'auto'; row.reason = whyAdded[sid] }
                else row.state = 'run'
            } else if (s.flag && !flagOn(sid) && (opt.contains(sid) || (!explicit && st.select == 'all'))) {
                row.reason = "switch on --${s.flag} to run it" as String
            } else if (explicit || st.select != 'all') {
                row.reason = 'not part of this study'
            } else {
                def av = available(sid)
                row.state = av[0] ? 'off' : 'unavailable'
                row.reason = av[0] ? 'switched off' : av[1]
            }
            if (row.state == 'unavailable' && s.requires && !explicit.contains(sid) && st.select == 'all' && s.entries.contains(entry))
                row.state = 'off'                                // not configured for this pathogen: switched off, not a problem
            out << row
        }
        List asked = out.findAll { base.contains(it.id) }
        if (asked && !asked.any { it.state in ['run', 'auto'] })
            throw new IllegalArgumentException(("nothing can run: " + asked.findAll { it.state == 'unavailable' }.collect { "${it.title}: ${it.reason}" }.join('; ')) as String)
        out
    }

    static boolean on(List plan, String id) {
        Map r = plan.find { it.id == id }
        r != null && (r.state == 'run' || r.state == 'auto')
    }

    /** The plan as a tab-separated table (what the run records and prints). */
    static String table(List plan) {
        (['stage\tstate\treason'] + plan.collect { "${it.id}\t${it.state}\t${it.reason}" }).join('\n') + '\n'
    }
}
