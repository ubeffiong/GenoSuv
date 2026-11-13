/*
 * The pathogen profile as the workflow sees it. Auto-loaded by Nextflow from <projectDir>/lib.
 *
 * One JSON file per organism lives in <repo>/genosuv/data/pathogens/ (the same files the Python code reads), so the
 * segments, expected lengths and lineage scheme cannot differ between the workflow and the tools it calls. The default
 * is Lassa virus, so a run that does not set --pathogen behaves exactly as it always did.
 *
 * Inside the tasks the choice reaches the Python tools through the GENOSUV_PATHOGEN environment variable
 * (see `env` in nextflow.config).
 */
import groovy.json.JsonSlurper

class Pathogen {

    static final String DEFAULT = 'lassa'
    private static final Map CACHE = [:]

    static String id(Map params) {
        String s = (params.pathogen == null ? DEFAULT : params.pathogen.toString().trim().toLowerCase())
        s == '' ? DEFAULT : s
    }

    static File dir(projectDir) {
        new File(projectDir.toString(), '../genosuv/data/pathogens')
    }

    static List available(projectDir) {
        File d = dir(projectDir)
        d.exists() ? d.listFiles().findAll { it.name.endsWith('.json') }.collect { it.name - '.json' }.sort() : []
    }

    /** The profile as a Map; fails with the list of valid choices when the name is unknown. */
    static Map load(Map params, projectDir) {
        String pid = id(params)
        if (!(pid ==~ /^[a-z0-9][a-z0-9-]*$/))
            throw new IllegalArgumentException("--pathogen '${pid}': use lowercase letters, digits and hyphens" as String)
        if (CACHE.containsKey(pid)) return CACHE[pid]
        File f = new File(dir(projectDir), "${pid}.json")
        if (!f.exists())
            throw new IllegalArgumentException("unknown --pathogen '${pid}' (available: ${available(projectDir).join(', ')})" as String)
        Map p = (Map) new JsonSlurper().parse(f)
        if (!p.segments)
            throw new IllegalArgumentException("pathogen profile '${pid}' has no segments" as String)
        CACHE[pid] = p
        p
    }

    static List segments(Map params, projectDir) {
        load(params, projectDir).segments.collect { it.id.toString() }
    }

    /** Segments for a shell `for` loop: "S L" or "G". */
    static String segmentWords(Map params, projectDir) {
        segments(params, projectDir).join(' ')
    }

    /** Segments for an inline Python list: 'S', 'L'. */
    static String segmentPyList(Map params, projectDir) {
        segments(params, projectDir).collect { "'${it}'" }.join(', ')
    }

    static boolean hasModule(Map params, projectDir, String name) {
        (load(params, projectDir).modules ?: []).contains(name)
    }

    /**
     * Shell that runs Nextclade once per segment that has a dataset and writes nextclade_calls.tsv.
     * Datasets are given in segment order (the first for the first segment, as --nextclade_s was always the S dataset);
     * the first segment with a result is the one whose calls reach the sample table.
     */
    static String nextcladeScript(List segs, List dsNames, List dsPaths) {
        def lines = []
        segs.eachWithIndex { seg, i ->
            if (i < dsNames.size())
                lines << "if [ \"${dsNames[i]}\" != \"NO_FILE\" ] && [ -s ${seg}.fasta ]; then" as String
            if (i < dsNames.size())
                lines << "    nextclade run --input-dataset ${dsPaths[i]} --output-tsv nextclade_${seg}.tsv ${seg}.fasta" as String
            if (i < dsNames.size())
                lines << "fi" as String
        }
        def usable = segs.take(dsNames.size())
        usable.eachWithIndex { seg, i ->
            lines << ("${i == 0 ? 'if' : 'elif'} [ -s nextclade_${seg}.tsv ]; then cp nextclade_${seg}.tsv nextclade_calls.tsv" as String)
        }
        if (usable) {
            lines << "else printf 'seqName\\tclade\\n' > nextclade_calls.tsv" as String
            lines << "fi" as String
        } else {
            lines << "printf 'seqName\\tclade\\n' > nextclade_calls.tsv" as String
        }
        lines.join('\n')
    }
}
