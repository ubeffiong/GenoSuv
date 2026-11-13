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

    /** The chosen variant (serotype, subtype, clade) id, or '' for the profile's default. Fails for a name the profile does not have. */
    static String variantId(Map params, projectDir) {
        String v = params.variant == null ? '' : params.variant.toString().trim()
        if (v == '') return ''
        List ids = (load(params, projectDir).reference?.variants ?: []).collect { it.id.toString() }
        if (!(v in ids))
            throw new IllegalArgumentException("unknown --variant '${v}' for ${id(params)} (available: ${ids ? ids.join(', ') : 'none'})" as String)
        v
    }

    /** {segment: dataset name} for the chosen variant, else for the profile. */
    static Map nextcladeSegments(Map params, projectDir) {
        Map p = load(params, projectDir)
        String v = variantId(params, projectDir)
        if (v) {
            def var = p.reference.variants.find { it.id == v }
            if (var?.nextclade) return var.nextclade
        }
        (p.nextclade?.datasets ?: [:])
    }

    /** {target region: dataset name}: datasets that type a sample covering only that region. */
    static Map nextcladeRegions(Map params, projectDir) {
        (load(params, projectDir).nextclade?.region_datasets ?: [:])
    }

    /**
     * Shell that downloads each of the pathogen's Nextclade datasets and runs it, one segment at a time and one target region at a
     * time, then merges the calls into nextclade_calls.tsv. A dataset that cannot be downloaded or a run that fails is written to a
     * <name>.FAILED.txt file and does not stop the run: the sample table then shows no Nextclade call for those samples.
     * Inputs in the work directory: S.fasta etc. (split by segment) and the file `regionfasta` (REGION_ONLY windows, or NO_FILE).
     */
    static String nextcladeAutoScript(Map params, projectDir, String regionFile) {
        def lines = ["touch nextclade_datasets.txt"]
        nextcladeSegments(params, projectDir).each { seg, name ->
            String s = seg.toString(), n = name.toString()
            lines << "if [ -s ${s}.fasta ]; then" as String
            lines << "  if nextclade dataset get --name '${n}' --output-dir ds_${s} > nextclade_${s}.get.log 2>&1 && nextclade run --input-dataset ds_${s} --output-tsv nextclade_${s}.tsv ${s}.fasta > nextclade_${s}.run.log 2>&1; then" as String
            lines << "    printf '%s\\t%s\\t%s\\n' '${s}' '${n}' \$(date -u +%F) >> nextclade_datasets.txt" as String
            lines << "  else echo 'Nextclade for ${s} (${n}) failed; see nextclade_${s}.get.log and nextclade_${s}.run.log' > nextclade_${s}.FAILED.txt; fi" as String
            lines << "fi" as String
        }
        nextcladeRegions(params, projectDir).each { reg, name ->
            String r = reg.toString().replaceAll(/[^A-Za-z0-9]/, '_'), n = name.toString()
            lines << "if [ ${regionFile} != NO_FILE ] && [ -s ${regionFile} ]; then" as String
            lines << "  if nextclade dataset get --name '${n}' --output-dir ds_region_${r} > nextclade_region_${r}.get.log 2>&1 && nextclade run --input-dataset ds_region_${r} --output-tsv nextclade_region_${r}.tsv ${regionFile} > nextclade_region_${r}.run.log 2>&1; then" as String
            lines << "    printf '%s\\t%s\\t%s\\n' 'region:${r}' '${n}' \$(date -u +%F) >> nextclade_datasets.txt" as String
            lines << "  else echo 'Nextclade for the ${reg} region (${n}) failed; see the logs' > nextclade_region_${r}.FAILED.txt; fi" as String
            lines << "fi" as String
        }
        lines << "genosuv nextclade-merge --out nextclade_calls.tsv --region-fasta ${regionFile} nextclade_*.tsv" as String
        lines.join('\n')
    }

    /** "ALIAS=REFSEQ,..." (accessions without versions) for the pathogen: names of the same sequence that primer schemes may use. */
    static String synonymList(Map params, projectDir) {
        def raw = load(params, projectDir).reference?.synonyms
        // JsonSlurper gives an empty {} as a lazy map that fails on any access: copy through entrySet only when it has entries
        Map syn = [:]
        if (raw instanceof Map) { try { raw.each { k, v -> syn[k] = v } } catch (Exception e) { syn = [:] } }
        syn.collect { k, v -> "${k.toString().replaceAll(/\.\d+$/, '')}=${v.toString().replaceAll(/\.\d+$/, '')}" }.join(',')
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
