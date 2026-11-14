#!/usr/bin/env nextflow
/*
 * GenoSuv - genomic surveillance pipeline for capture/amplicon/metagenomic LASV runs
 *
 *  BCL (or FASTQ) -> validate/crosswalk -> demux -> fastp -> [host depletion] -> [kraken2]
 *  -> per-segment best-reference mapping -> consensus + coverage -> consensus QC -> lineage screen
 *  -> [Nextclade] -> alignment/IQ-TREE/[TreeTime] -> SNP clusters -> primer/probe mismatch -> GPC analysis
 *  -> sample table -> surveillance tables -> HTML report -> SORMAS/DHIS2 + public-release exports
 *
 * Not run on real data in the authoring environment: validate with `-profile test` and `-preview` first.
 */
nextflow.enable.dsl = 2

include { PREFLIGHT_IMAGE; VALIDATE; BCLCONVERT; MERGE_LANES; FASTP; HOST_DEPLETE; KRAKEN2; MAP_CONSENSUS; SAMPLE_STATS;
          GENOME_QC; NEXTCLADE; NEXTCLADE_AUTO; ALIGN_TREE; CLUSTERS; ASSAYS; GPC; PATHOGEN_CALL;
          SUMMARIZE; SURVEILLANCE; REPORT; EXPORT; MULTIQC } from './modules/processes.nf'
include { NEG_AUDIT; EVOLUTION; ISNV; CONSERVATION; AUSPICE_EXPORT; FORECAST; TREETIME; PHYLO_SIGNAL;
          GPC_SELECTION; GPC_STRUCTURE; PHYLOGEO } from './modules/extras.nf'
include { QUARTO_REPORT; SUBMISSION_PACKAGE } from './modules/publish.nf'
include { DASHBOARD } from './modules/dashboard.nf'
include { EPI_MODELS } from './modules/epimodels.nf'
include { BEAST_SKYGRID; TRANSMISSION } from './modules/phylodyn.nf'
include { DENOVO; DENOVO_MERGE; EPITOPE } from './modules/assembly.nf'

def helpMsg() {
    log.info """
    GenoSuv pipeline
      --run_dir        Illumina run folder (BCL)            [or --fastq_dir / --fasta_dir]
      --fastq_dir      Folder with <id>_R1/_R2 FASTQ (paired or single-end; .fastq/.fq, .gz or plain; skips BCL Convert)
      --fasta_dir      Folder with <id>.consensus.fasta (headers >id|S and >id|L): genome stages only, no reads
      --prepared_dir   Folder from `genosuv ingest` (metadata.clean.tsv, crosswalk.tsv): replaces --samplesheet/--metadata
      --samplesheet    Illumina v2 SampleSheet.csv          (BCL runs)
      --metadata       Metadata workbook (.xlsx)            (BCL runs)
      --lasv_refs      Multi-FASTA of references, ids 'accession|lineage|segment' (S/L)
      --outdir         Output directory (default: results)
    Optional: --host_ref  --kraken_db  --kraken_targets  --ntc_ids  --assays  --ref_gpc  --epitopes
              --nextclade_s  --nextclade_l  --min_depth  --cluster_snps  --pathogen  --variant  --nextclade_auto  --run_antigen  --run_treetime  --run_phylogeo  --run_quarto  --run_dashboard  --run_submission  --run_epi_models  --run_beast  --run_transmission  --run_denovo  --run_epitope  --salt  --salt_file
    """.stripIndent()
}

workflow {
    if (Params.bool(params.help)) { helpMsg(); exit 0 }
    // Booleans arrive as strings from the command line; fail loudly on '--flag maybe'
    // rather than silently treating it as true.
    Params.validateBooleans(params, ['help', 'strict_validation', 'include_refs_in_tree', 'run_treetime', 'run_phylogeo', 'nextclade_auto', 'run_antigen', 'run_quarto', 'run_dashboard', 'dashboard_show_ids', 'run_submission', 'run_epi_models', 'run_beast', 'run_transmission', 'run_denovo', 'run_epitope', 'quarto_per_sample', 'confirm_release'])
    def prof = Pathogen.load(params, workflow.projectDir)      // fails at once, with the valid names, for an unknown --pathogen
    log.info "Pathogen profile: ${prof.name} (segments: ${Pathogen.segmentWords(params, workflow.projectDir)})"
    if (!(params.refs ?: params.lasv_refs)) error "missing --refs (or --lasv_refs): the reference panel"
    if (!params.prepared_dir) {
        ['samplesheet', 'metadata'].each { if (!params[it]) error "missing --${it} (or give --prepared_dir from `genosuv ingest`)" }
    }
    if (!params.run_dir && !params.fastq_dir && !params.fasta_dir) error "provide --run_dir (BCL), --fastq_dir (reads) or --fasta_dir (genomes)"

    // Before anything expensive: is the image as new as this workflow?
    if (!Params.bool(params.skip_image_check, false)) { PREFLIGHT_IMAGE() }

    ch_refs = Channel.value(file(params.refs ?: params.lasv_refs, checkIfExists: true))

    // metadata + sample-ID crosswalk: from the sample sheet/workbook (BCL runs), or already prepared by `genosuv ingest` (FASTQ/FASTA input)
    if (params.prepared_dir) {
        ch_metadata  = Channel.value(file("${params.prepared_dir}/metadata.clean.tsv", checkIfExists: true))
        ch_crosswalk = Channel.value(file("${params.prepared_dir}/crosswalk.tsv", checkIfExists: true))
        ch_fixed     = Channel.value(file('NO_FILE'))
    } else {
        ch_ss   = Channel.value(file(params.samplesheet, checkIfExists: true))
        ch_meta = Channel.value(file(params.metadata, checkIfExists: true))
        ch_runinfo = params.run_dir ? Channel.value(file("${params.run_dir}/RunInfo.xml", checkIfExists: true))
                                    : Channel.value(file('NO_FILE'))
        VALIDATE(ch_ss, ch_meta, ch_runinfo)
        ch_metadata  = VALIDATE.out.metadata
        ch_crosswalk = VALIDATE.out.crosswalk
        ch_fixed     = VALIDATE.out.fixed_sheet
    }

    if (params.fasta_dir) {
        // genomes in, no reads: skip fastp / mapping / consensus and start at genome QC
        ch_fa = Channel.fromPath("${params.fasta_dir}/*.consensus.fasta", checkIfExists: true).collect()
        ch_mapstats = Channel.value(file('NO_FILE'))
    } else {
    if (params.fastq_dir) {
        // paired or single-end; .fastq.gz / .fq.gz / .fastq / .fq; BCL Convert names
        // (Sample_S1_L001_R1_001) or <id>_R1/_R2. Lanes are grouped per sample and merged:
        // taking only the first two files silently discarded lanes 2-4 of a 4-lane run.
        // checkIfExists on a LIST of patterns requires EVERY pattern to match, so a directory
        // holding only .fastq.gz failed with "no files match *.fq.gz". The patterns are
        // alternatives: check that the combined channel is non-empty instead, which also gives
        // a message naming the directory that was searched.
        ch_lane_files = Channel.fromPath(["${params.fastq_dir}/*_{R1,R2}*.fastq.gz", "${params.fastq_dir}/*_{R1,R2}*.fq.gz",
                                          "${params.fastq_dir}/*_{R1,R2}*.fastq", "${params.fastq_dir}/*_{R1,R2}*.fq"])
                              .ifEmpty { error "no FASTQ files in ${params.fastq_dir}: expected names like " +
                                               "<sample>_R1.fastq.gz or <sample>_S1_L001_R1_001.fastq.gz " +
                                               "(.fastq/.fq, gzipped or plain)" }
    } else {
        BCLCONVERT(file(params.run_dir, checkIfExists: true), ch_fixed)
        ch_lane_files = BCLCONVERT.out.fastq.flatten().filter { !(it.name =~ /^Undetermined/) }
    }

    // sample id / read number / lane from the file name, then one group per sample
    ch_grouped = ch_lane_files
        .map { f ->
            def n = f.name
            def read = (n =~ /_(R[12])[_.]/) ? (n =~ /_(R[12])[_.]/)[0][1] : 'R1'
            def sid = n.replaceAll(/\.(fastq|fq)(\.gz)?$/, '')
                       .replaceAll(/_(R[12])(_001)?$/, '')
                       .replaceAll(/_L\d{3}$/, '')
                       .replaceAll(/_S\d+$/, '')
            tuple(sid, read, f)
        }
        .groupTuple(by: 0)
        .map { sid, reads, files ->
            def r1 = []
            def r2 = []
            [reads, files].transpose().each { rd, f -> (rd == 'R2' ? r2 : r1) << f }
            tuple(sid, r1.sort { it.name }, r2.sort { it.name })
        }

    MERGE_LANES(ch_grouped)
    // single-end samples carry a zero-byte R2 placeholder; downstream the convention is NO_FILE
    ch_reads = MERGE_LANES.out.reads.map { sid, r1, r2 ->
        tuple(sid, r1, r2.size() > 0 ? r2 : file('NO_FILE'))
    }

    FASTP(ch_reads)
    ch_clean = FASTP.out.reads
    if (params.host_ref) {
        HOST_DEPLETE(ch_clean, file(params.host_ref, checkIfExists: true))
        ch_clean = HOST_DEPLETE.out.reads
    }
    if (params.kraken_db) {
        KRAKEN2(ch_clean, file(params.kraken_db, checkIfExists: true))
        if (params.kraken_targets) {
            PATHOGEN_CALL(KRAKEN2.out.report.map { it[1] }.collect(), file(params.kraken_targets, checkIfExists: true))
        }
    }

    ch_primers = params.primer_bed ? Channel.value(file(params.primer_bed, checkIfExists: true)) : Channel.value(file('NO_FILE'))
    MAP_CONSENSUS(ch_clean, ch_refs, ch_primers)
    SAMPLE_STATS(MAP_CONSENSUS.out.stats)
    ch_fa = MAP_CONSENSUS.out.consensus.map { it[1] }.collect()
    ch_mapstats = SAMPLE_STATS.out.table.collect()
    if (Params.bool(params.run_denovo, false)) {
        DENOVO(ch_clean.join(MAP_CONSENSUS.out.consensus).join(MAP_CONSENSUS.out.stats.map { sid, fs, sm, th -> tuple(sid, fs) }), ch_refs)
        DENOVO_MERGE(DENOVO.out.decision.mix(DENOVO.out.summary, DENOVO.out.genomes).collect())
    }
    }   // end of the reads-based branch

    GENOME_QC(ch_fa, ch_refs)
    def ncS = params.nextclade_s ?: params.nextclade_dataset
    def ncAuto = Params.bool(params.nextclade_auto, false) && !(ncS || params.nextclade_l)
    Pathogen.variantId(params, workflow.projectDir)            // fails at once for a variant this pathogen does not have
    if (ncAuto && (Pathogen.nextcladeSegments(params, workflow.projectDir) || Pathogen.nextcladeRegions(params, workflow.projectDir))) {
        NEXTCLADE_AUTO(ch_fa, GENOME_QC.out.regions)
        ch_nextclade = NEXTCLADE_AUTO.out.calls
    } else if (ncS || params.nextclade_l) {
        NEXTCLADE(ch_fa, ncS ? file(ncS) : file('NO_FILE'),
                  params.nextclade_l ? file(params.nextclade_l) : file('NO_FILE'))
        ch_nextclade = NEXTCLADE.out.calls
    } else {
        ch_nextclade = Channel.value(file('NO_FILE'))
    }
    ALIGN_TREE(GENOME_QC.out.passed, ch_refs)
    CLUSTERS(ALIGN_TREE.out.alignments, ch_metadata)

    if (params.assays && !Pathogen.hasModule(params, workflow.projectDir, 'assays')) {
        log.warn "--assays is set but the assay analysis is not available for ${prof.name}: skipped"
    }
    if (params.assays && Pathogen.hasModule(params, workflow.projectDir, 'assays')) {
        ASSAYS(ch_fa, file(params.assays, checkIfExists: true))
        ch_assay = ASSAYS.out.summary
    } else {
        ch_assay = Channel.value(file('NO_FILE'))
    }
    def antigenOn = Params.bool(params.run_antigen, false)
    if (antigenOn && !params.ref_gpc && !prof.antigen) { log.warn "--run_antigen is on but ${prof.name} has no gene of interest in its profile and no --ref_gpc was given: skipped" }
    def gpcOn = params.ref_gpc || (antigenOn && prof.antigen)
    if (gpcOn) {
        GPC(ch_fa, params.ref_gpc ? file(params.ref_gpc, checkIfExists: true) : file('NO_FILE'), params.epitopes ? file(params.epitopes) : file('NO_FILE'))
    }

    // Too few sample genomes passed QC for a tree -> no alignment -> CLUSTERS never runs. That must
    // not stop the run: SUMMARIZE, SURVEILLANCE, REPORT and EXPORT do not need clusters. Without
    // this the run exited 0 having produced no sample table at all.
    ch_clusters = CLUSTERS.out.clusters.ifEmpty {
        log.warn "No tree/cluster step ran: fewer than ${params.tree_min_samples} sample genomes passed QC per segment " +
                 "(see 07_phylo/tree_input_status.tsv). Continuing without cluster labels."
        file('NO_FILE')
    }
    SUMMARIZE(ch_metadata, ch_crosswalk, GENOME_QC.out.qc, GENOME_QC.out.lineage, ch_assay,
              ch_clusters, ch_mapstats, ch_nextclade)
    EVOLUTION(ALIGN_TREE.out.alignments, SUMMARIZE.out.table)
    CONSERVATION(ALIGN_TREE.out.alignments, params.offtarget ? file(params.offtarget) : file('NO_FILE'))
    AUSPICE_EXPORT(ALIGN_TREE.out.alignments, SUMMARIZE.out.table)
    FORECAST(SUMMARIZE.out.table)
    if (!params.fasta_dir) {   // these need reads
        NEG_AUDIT(SUMMARIZE.out.table, SUMMARIZE.out.mapstats)
        ISNV(MAP_CONSENSUS.out.isnv_vcf.map { it[1] }.collect(), SUMMARIZE.out.table)
    }
    // Temporal/spatial signal checks run on every tree: they are cheap, need no extra tool, and
    // say whether a dated or phylogeographic analysis would mean anything.
    PHYLO_SIGNAL(ALIGN_TREE.out.alignments, ALIGN_TREE.out.trees, SUMMARIZE.out.table,
                 params.geo_coords ? file(params.geo_coords, checkIfExists: true) : file('NO_FILE'))
    if (Params.bool(params.run_treetime)) {
        TREETIME(ALIGN_TREE.out.alignments, ALIGN_TREE.out.trees, SUMMARIZE.out.table,
                 PHYLO_SIGNAL.out.files.collect())
    }
    if (Params.bool(params.run_beast)) {
        BEAST_SKYGRID(ALIGN_TREE.out.alignments, SUMMARIZE.out.table, ch_clusters)
    }
    if (Params.bool(params.run_transmission)) {
        ch_tt = Params.bool(params.run_treetime) ? TREETIME.out[0].collect().ifEmpty(file('NO_FILE')) : Channel.value(file('NO_FILE'))
        TRANSMISSION(ALIGN_TREE.out.alignments, SUMMARIZE.out.table, ch_tt)
    }
    if (Params.bool(params.run_phylogeo)) {
        PHYLOGEO(ALIGN_TREE.out.trees, SUMMARIZE.out.table)
    }
    if (gpcOn) {
        GPC_SELECTION(GPC.out.files)
        if (Params.bool(params.run_epitope, false)) {
            EPITOPE(GPC.out.files, params.ref_gpc ? file(params.ref_gpc, checkIfExists: true) : file('NO_FILE'))
        }
        GPC_STRUCTURE(GPC.out.files, params.epitopes ? file(params.epitopes) : file('NO_FILE'))
    }
    SURVEILLANCE(SUMMARIZE.out.table)
    if (Params.bool(params.run_epi_models, false)) {
        EPI_MODELS(SUMMARIZE.out.table, params.case_counts ? file(params.case_counts, checkIfExists: true) : file('NO_FILE'))
    }
    REPORT(SUMMARIZE.out.table)
    ch_salt = params.salt_file ? Channel.value(file(params.salt_file, checkIfExists: true)) : Channel.value(file('NO_FILE'))
    EXPORT(SUMMARIZE.out.table, ch_salt)
    if (!params.fasta_dir) { MULTIQC(FASTP.out.json.collect()) }
    // Reports and repository packages read the published results, so they wait for the tables they summarise.
    if (Params.bool(params.run_quarto, false) || Params.bool(params.run_submission, false) || Params.bool(params.run_dashboard, true)) {
        def ch_surv = SURVEILLANCE.out          // (a variable keeps the static linter from reading '.collect' as an output name)
        def ch_rep = REPORT.out
        def ch_exp = EXPORT.out[0]
        ch_results = ch_surv.collect().combine(ch_rep).combine(ch_exp.collect()).map { file(params.outdir) }
        if (Params.bool(params.run_dashboard, true)) {
            def dpu = file("${params.outdir}/../params_used.json")
            def dash_in = [params.assays, params.epitopes, params.vaccine_immunogens, params.mab_contacts, params.hla_frequencies, params.case_counts].findAll { it }.collect { file(it) }
            DASHBOARD(ch_results, dpu.exists() ? dpu : file('NO_FILE'), Channel.value(params.dashboard_kinds.toString()), dash_in ?: file('NO_FILE'))
        }
        if (Params.bool(params.run_quarto, false)) {
            def pu = file("${params.outdir}/../params_used.json")
            QUARTO_REPORT(ch_results, pu.exists() ? pu : file('NO_FILE'))
        }
        if (Params.bool(params.run_submission, false)) {
            SUBMISSION_PACKAGE(SUMMARIZE.out.table, ch_fa, ch_salt, ch_results)
        }
    }
}
