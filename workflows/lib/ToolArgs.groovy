/*
 * Command-line options for each tool, built from the user's settings (params.*).
 * Auto-loaded by Nextflow from <projectDir>/lib, like Params.groovy.
 *
 * The page validates every value before a run, but Nextflow is also started by hand, so the same rules are
 * enforced here: numbers must be numbers inside their limits, closed lists must match, and free text may not
 * contain shell characters or an option the pipeline already sets. Defaults reproduce what the pipeline
 * did before these settings existed.
 */
class ToolArgs {

    static final String SAFE = /^[A-Za-z0-9_ .,=:\/+-]{0,200}$/

    // ---------------------------------------------------------------- readers
    static int  num(value, int fallback, int lo, int hi, String name) {
        if (value == null || value.toString().trim() == '') return fallback
        int n
        try { n = new BigDecimal(value.toString().trim()).intValueExact() }
        catch (Exception e) { throw new IllegalArgumentException("${name}: '${value}' is not a whole number" as String) }
        if (n < lo || n > hi) throw new IllegalArgumentException("${name}: ${n} is outside ${lo}..${hi}" as String)
        n
    }

    static BigDecimal dec(value, BigDecimal fallback, BigDecimal lo, BigDecimal hi, String name) {
        if (value == null || value.toString().trim() == '') return fallback
        BigDecimal n
        try { n = new BigDecimal(value.toString().trim()) }
        catch (Exception e) { throw new IllegalArgumentException("${name}: '${value}' is not a number" as String) }
        if (n < lo || n > hi) throw new IllegalArgumentException("${name}: ${n} is outside ${lo}..${hi}" as String)
        n
    }

    static String pick(value, List choices, String fallback, String name) {
        String s = value == null ? fallback : value.toString().trim()
        if (s == '') s = fallback
        if (!(s in choices)) throw new IllegalArgumentException("${name}: '${s}' is not one of ${choices.join(', ')}" as String)
        s
    }

    /** Free-text options: only safe characters, and none of the options the pipeline sets itself. */
    static String extra(value, String forbid, String name) {
        String s = value == null ? '' : value.toString().trim()
        if (s == '' || s == 'null') return ''
        if (!(s ==~ SAFE)) throw new IllegalArgumentException("${name}: unexpected characters" as String)
        if (forbid && (s =~ forbid).find())
            throw new IllegalArgumentException("${name}: an option here is set by the pipeline itself" as String)
        s
    }

    static String seq(value, String name) {
        String s = value == null ? '' : value.toString().trim()
        if (s != '' && !(s ==~ /^[ACGTNacgtn]{1,80}$/)) throw new IllegalArgumentException("${name}: letters A, C, G, T, N only" as String)
        s
    }

    static final String FORBID_FASTP = /(^|\s)(-i|-I|-o|-O|-j|-h|-w|--in1|--in2|--out1|--out2|--json|--html|--thread|--report_title|--adapter_sequence|--adapter_sequence_r2)(\s|=|$)/
    static final String FORBID_MM2   = /(^|\s)(-o|-t|-a|-x|-d|-I|--secondary|--split-prefix)(\s|=|$)/

    // ---------------------------------------------------------------- read platform (illumina | nanopore)
    static String platform(Map p) { pick(p.read_platform, ['illumina', 'nanopore'], 'illumina', 'read_platform') }
    static boolean isNanopore(Map p) { platform(p) == 'nanopore' }
    /** minimap2 preset for mapping reads to the references: short reads 'sr', nanopore 'map-ont'. */
    static String mapPreset(Map p) { isNanopore(p) ? 'map-ont' : 'sr' }
    static String nanopore(Map p) {
        int lo = num(p.nano_min_len, 200, 1, 100000, 'nano_min_len')
        int hi = num(p.nano_max_len, 0, 0, 10000000, 'nano_max_len')
        if (hi != 0 && hi < lo) throw new IllegalArgumentException("nano_max_len: ${hi} is smaller than nano_min_len ${lo}" as String)
        "--min-len ${lo} --max-len ${hi} --min-q ${dec(p.nano_min_q, 10.0, 0.0, 60.0, 'nano_min_q').toPlainString()}"
    }

    // ---------------------------------------------------------------- fastp
    static String fastp(Map p, boolean paired) {
        def a = []
        a << "-q ${num(p.fastp_qual, 20, 1, 40, 'fastp_qual')}"
        a << "-u ${num(p.fastp_unqual_pct, 40, 0, 100, 'fastp_unqual_pct')}"
        a << "-l ${num(p.fastp_min_len, 50, 15, 500, 'fastp_min_len')}"
        a << "-n ${num(p.fastp_max_n, 5, 0, 50, 'fastp_max_n')}"
        boolean tail = Params.bool(p.fastp_trim_tail, true)
        boolean right = Params.bool(p.fastp_cut_right, false)
        if (tail) a << '--cut_tail'
        if (right) a << '--cut_right'
        if (tail || right) {
            a << "--cut_window_size ${num(p.fastp_cut_window, 4, 1, 50, 'fastp_cut_window')}"
            a << "--cut_mean_quality ${num(p.fastp_cut_mean_q, 20, 1, 40, 'fastp_cut_mean_q')}"
        }
        int front = num(p.fastp_trim_front, 0, 0, 100, 'fastp_trim_front')
        if (front > 0) a << "--trim_front1 ${front}" << (paired ? "--trim_front2 ${front}" : '')
        int endn = num(p.fastp_trim_end, 0, 0, 100, 'fastp_trim_end')
        if (endn > 0) a << "--trim_tail1 ${endn}" << (paired ? "--trim_tail2 ${endn}" : '')
        switch (pick(p.fastp_adapters, ['auto-detect', 'none', 'custom'], 'auto-detect', 'fastp_adapters')) {
            case 'none':   a << '--disable_adapter_trimming'; break
            case 'custom':
                String s1 = seq(p.fastp_adapter_seq, 'fastp_adapter_seq')
                String s2 = seq(p.fastp_adapter_seq2, 'fastp_adapter_seq2')
                if (s1 == '') throw new IllegalArgumentException('fastp_adapters is custom but no adapter sequence for read 1 was given')
                a << "--adapter_sequence ${s1}"
                if (paired && s2 != '') a << "--adapter_sequence_r2 ${s2}"
                break
            default:       if (paired) a << '--detect_adapter_for_pe'
        }
        switch (pick(p.fastp_poly_g, ['auto', 'on', 'off'], 'auto', 'fastp_poly_g')) {
            case 'on':  a << '--trim_poly_g'; break
            case 'off': a << '--disable_trim_poly_g'; break
        }
        if (Params.bool(p.fastp_poly_x, false)) a << '--trim_poly_x'
        if (Params.bool(p.fastp_complexity, false))
            a << "--low_complexity_filter --complexity_threshold ${num(p.fastp_complexity_thr, 30, 0, 100, 'fastp_complexity_thr')}"
        if (Params.bool(p.fastp_dedup, false)) a << '--dedup'
        if (paired && Params.bool(p.fastp_overlap_correct, false)) a << '--correction'
        a << extra(p.fastp_extra, FORBID_FASTP, 'fastp_extra')
        a.findAll { it }.join(' ')
    }

    // ---------------------------------------------------------------- minimap2 extras
    static String hostExtra(Map p)    { extra(p.host_extra, FORBID_MM2, 'host_extra') }
    static String mapExtra(Map p)     { extra(p.map_extra, FORBID_MM2, 'map_extra') }

    // ---------------------------------------------------------------- Kraken2
    static String kraken(Map p) {
        def a = []
        a << "--confidence ${dec(p.kraken_confidence, 0.0, 0.0, 1.0, 'kraken_confidence').toPlainString()}"
        a << "--minimum-hit-groups ${num(p.kraken_min_hit_groups, 2, 1, 20, 'kraken_min_hit_groups')}"
        int mbq = num(p.kraken_min_base_quality, 0, 0, 40, 'kraken_min_base_quality')
        if (mbq > 0) a << "--minimum-base-quality ${mbq}"
        if (Params.bool(p.kraken_memory_mapping, false)) a << '--memory-mapping'
        a.join(' ')
    }

    // ---------------------------------------------------------------- calling (values go into awk/bcftools expressions)
    static int    baseQ(Map p)    { num(p.min_base_q, 13, 0, 40, 'min_base_q') }
    static int    maxDepth(Map p) { num(p.max_depth, 10000, 100, 1000000, 'max_depth') }
    static int    callQual(Map p) { num(p.call_min_qual, 30, 0, 200, 'call_min_qual') }
    static String callAf(Map p)   { dec(p.call_min_af, 0.5, 0.5, 1.0, 'call_min_af').toPlainString() }
    static int    isnvBaseQ(Map p){ num(p.isnv_min_baseq, 20, 0, 40, 'isnv_min_baseq') }
    static int    minMapq(Map p)  { num(p.min_mapq, 20, 0, 60, 'min_mapq') }
    static int    screenMapq(Map p){ num(p.screen_min_mapq, 0, 0, 60, 'screen_min_mapq') }
    static int    haplotypeMinSpan(Map p)  { num(p.haplotype_min_span, 20, 1, 100000, 'haplotype_min_span') }
    static int    haplotypeMinMinor(Map p) { num(p.haplotype_min_minor, 3, 1, 1000, 'haplotype_min_minor') }

    // ---------------------------------------------------------------- duplicate marking and IUPAC calling (both default off)
    /** True when MAP_CONSENSUS should run samtools fixmate -m + markdup. Refuses amplicon data (a primer BED is set) unless
     *  mark_duplicates_amplicon_override is true: amplicons share start and end by design, so nearly every read would be marked. */
    static boolean markDuplicates(Map p) {
        if (!Params.bool(p.mark_duplicates, false)) return false
        String bed = p.primer_bed == null ? '' : p.primer_bed.toString().trim()
        if (bed != '' && bed != 'null' && bed != 'NO_FILE' && !Params.bool(p.mark_duplicates_amplicon_override, false))
            throw new IllegalArgumentException('mark_duplicates is on but a primer BED is set (amplicon data): amplicons start and end at the same positions by design, so position-based duplicate marking would flag most reads. Turn mark_duplicates off, or set mark_duplicates_amplicon_override=true if you accept that.')
        true
    }
    /** Thresholds for `genosuv consensus-iupac` (not run by the workflow; declared so one settings page covers them). */
    static BigDecimal iupacMinMaf(Map p)  { dec(p.iupac_min_maf, 0.2, 0.01, 0.5, 'iupac_min_maf') }
    static int    iupacMinMinorDepth(Map p) { num(p.iupac_min_minor_depth, 5, 1, 100000, 'iupac_min_minor_depth') }

    // ---------------------------------------------------------------- MAFFT and IQ-TREE
    static String mafft(Map p) {
        switch (pick(p.mafft_mode, ['auto', 'accurate', 'fast'], 'auto', 'mafft_mode')) {
            case 'accurate': return '--localpair --maxiterate 1000'
            case 'fast':     return '--retree 1 --maxiterate 0'
            default:         return '--auto'
        }
    }

    static String iqtree(Map p) {
        String model = p.iqtree_model == null || p.iqtree_model.toString().trim() == '' ? 'MFP' : p.iqtree_model.toString().trim()
        if (!(model ==~ /^[A-Za-z0-9+*{},._-]{1,60}$/)) throw new IllegalArgumentException('iqtree_model: unexpected characters')
        def a = ["-m ${model}"]
        int b = num(p.iqtree_bootstrap, 1000, 0, 10000, 'iqtree_bootstrap')
        if (b > 0 && b < 1000) throw new IllegalArgumentException('iqtree_bootstrap: IQ-TREE needs at least 1000 replicates (or 0 to skip)')
        if (b > 0) a << "-B ${b}"
        int r = num(p.iqtree_alrt, 1000, 0, 100000, 'iqtree_alrt')
        if (r > 0) a << "--alrt ${r}"
        int seed = num(p.iqtree_seed, 0, 0, 2147483647, 'iqtree_seed')
        if (seed > 0) a << "--seed ${seed}"
        a.join(' ')
    }

    // ---------------------------------------------------------------- TreeTime
    static String treetime(Map p) {
        def a = []
        int cf = num(p.treetime_clock_filter, 3, 0, 10, 'treetime_clock_filter')
        a << "--clock-filter ${cf}"
        if (Params.bool(p.treetime_confidence, true)) a << '--confidence'
        String rr = pick(p.treetime_reroot, ['default', 'least-squares', 'min_dev', 'oldest'], 'default', 'treetime_reroot')
        if (rr != 'default') a << "--reroot ${rr}"
        String cr = p.treetime_clock_rate == null ? '' : p.treetime_clock_rate.toString().trim()
        if (cr != '') {
            if (!(cr ==~ /^\d+(\.\d+)?(e-?\d+)?$/)) throw new IllegalArgumentException('treetime_clock_rate: not a number')
            a << "--clock-rate ${cr}"
        }
        a.join(' ')
    }

    // ---------------------------------------------------------------- phylogeography
    static String phylogeo(Map p) {
        String trait = pick(p.phylogeo_trait, ['state', 'region', 'lineage', 'sex', 'age_band'], 'state', 'phylogeo_trait')
        int tips = num(p.phylogeo_min_tips, 5, 3, 100, 'phylogeo_min_tips')
        int perms = num(p.phylogeo_permutations, 1000, 100, 100000, 'phylogeo_permutations')
        BigDecimal post = dec(p.phylogeo_min_posterior, 0.8, 0.5, 0.99, 'phylogeo_min_posterior')
        "--trait ${trait} --min-tips ${tips} --permutations ${perms} --min-posterior ${post.toPlainString()}"
    }

    // ---------------------------------------------------------------- HyPhy
    static String hyphyMethods(Map p) { pick(p.hyphy_methods, ['fel meme', 'fel', 'meme'], 'fel meme', 'hyphy_methods') }
    static String hyphyTests(Map p) {
        pick(p.hyphy_tests, ['busted absrel gard', 'busted absrel', 'busted gard', 'absrel gard', 'busted', 'absrel', 'gard'], 'busted absrel gard', 'hyphy_tests')
    }
    static String hyphyP(Map p)       { dec(p.hyphy_pvalue, 0.1, 0.001, 0.5, 'hyphy_pvalue').toPlainString() }

    // ---------------------------------------------------------------- genome QC and lineage screen (processes.nf: GENOME_QC)
    // qc_pass_frac / qc_partial_frac left blank = the pathogen profile's own cut-offs (nothing is passed).
    static String genomeQc(Map p) {
        BigDecimal pf = dec(p.qc_pass_frac, null, 0.1, 1.0, 'qc_pass_frac')
        BigDecimal qf = dec(p.qc_partial_frac, null, 0.0, 1.0, 'qc_partial_frac')
        if (pf != null && qf != null && qf > pf) throw new IllegalArgumentException("qc_partial_frac (${qf}) cannot be higher than qc_pass_frac (${pf})" as String)
        (pf != null ? "--pass-frac ${pf.toPlainString()} " : '') + (qf != null ? "--partial-frac ${qf.toPlainString()}" : '')
    }
    static String lineage(Map p) {
        "--k ${num(p.lineage_k, 13, 7, 21, 'lineage_k')} --min-completeness ${dec(p.lineage_min_completeness, 0.7, 0.0, 1.0, 'lineage_min_completeness').toPlainString()}"
    }

    // ---------------------------------------------------------------- de novo assembly (assembly.nf: DENOVO)
    static String denovo(Map p) {
        String when = pick(p.denovo_when, ['divergent', 'all', 'never'], 'divergent', 'denovo_when')
        String asm  = pick(p.denovo_assembler, ['spades', 'megahit'], 'spades', 'denovo_assembler')
        BigDecimal mc  = dec(p.denovo_min_completeness, 0.9, 0.1, 1.0, 'denovo_min_completeness')
        BigDecimal mm  = dec(p.denovo_min_mapped, 0.2, 0.0, 1.0, 'denovo_min_mapped')
        int ml = num(p.denovo_min_contig, 500, 100, 5000, 'denovo_min_contig')
        BigDecimal cov = dec(p.denovo_min_cover, 0.5, 0.1, 1.0, 'denovo_min_cover')
        int tmo = num(p.denovo_timeout_min, 60, 0, 1440, 'denovo_timeout_min')
        "--timeout-min ${tmo} --when ${when} --assembler ${asm} --min-completeness ${mc.toPlainString()} --min-mapped ${mm.toPlainString()} --min-contig ${ml} --min-cover ${cov.toPlainString()}"
    }

    // ---------------------------------------------------------------- epitope and glycosylation (assembly.nf: EPITOPE)
    static final String HLA_LIST = /^(HLA-)?[ABC]\*?\d{2}:?\d{2,3}(\s*,\s*(HLA-)?[ABC]\*?\d{2}:?\d{2,3})*$/
    static final String PEPTIDE_LENGTHS = /^\d{1,2}(-\d{1,2})?(,\d{1,2}(-\d{1,2})?)*$/

    /** A program path: only characters that cannot end a quoted shell word; blank = not used. */
    static String toolPath(value, String name) {
        String s = value == null ? '' : value.toString().trim()
        if (s != '' && !(s ==~ /^[A-Za-z0-9_.\/:~+-]{1,200}$/)) throw new IllegalArgumentException("${name}: unexpected characters in the path" as String)
        s
    }

    static String epitope(Map p) {
        String backend = pick(p.epitope_backend, ['auto', 'mhcflurry', 'netmhcpan'], 'auto', 'epitope_backend')
        String al = p.epitope_alleles == null ? '' : p.epitope_alleles.toString().trim()
        if (al != '' && !(al ==~ HLA_LIST)) throw new IllegalArgumentException('epitope_alleles: write alleles like HLA-A*02:01 separated by commas' as String)
        String len = (p.epitope_lengths == null || p.epitope_lengths.toString().trim() == '') ? '8-11' : p.epitope_lengths.toString().trim()
        if (!(len ==~ PEPTIDE_LENGTHS)) throw new IllegalArgumentException('epitope_lengths: a number or range between 8 and 15' as String)
        int aff = num(p.epitope_aff_nm, 500, 50, 50000, 'epitope_aff_nm')
        BigDecimal rk = dec(p.epitope_rank_pct, 2.0, 0.1, 20.0, 'epitope_rank_pct')
        String np = toolPath(p.epitope_netmhcpan, 'epitope_netmhcpan')
        def a = ["--backend ${backend}", "--lengths ${len}", "--aff-nm ${aff}", "--rank-pct ${rk.toPlainString()}"]
        if (al != '') a << "--alleles '${al.replaceAll(/\s+/, '')}'"
        if (np != '') a << "--netmhcpan '${np}'"
        a.join(' ')
    }

    static String glyco(Map p) {
        String np = toolPath(p.epitope_netnglyc, 'epitope_netnglyc')
        np == '' ? '' : "--netnglyc '${np}'"
    }
}
