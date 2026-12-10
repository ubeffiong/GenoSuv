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
          GPC_SELECTION; GPC_SELECTION_TESTS; GPC_STRUCTURE; PHYLOGEO; PANGOLIN; CLASV; HAPLOTYPE_LINK } from './modules/extras.nf'
include { QUARTO_REPORT; SUBMISSION_PACKAGE } from './modules/publish.nf'
include { IMPORT_STUDY; TREE_FROM_ALIGNMENT; FETCH_REFS; FETCH_CONTEXT } from './modules/study.nf'
include { DASHBOARD } from './modules/dashboard.nf'
include { PLACE } from './modules/placement.nf'
include { DAVT_EXPORT } from './modules/davt.nf'
include { EPI_MODELS } from './modules/epimodels.nf'
include { BEAST_SKYGRID; TRANSMISSION } from './modules/phylodyn.nf'
include { AMR } from './modules/amr.nf'
include { POSMAP } from './modules/posmap.nf'
include { NANOPORE_FILTER } from './modules/nanopore.nf'
include { AMRFINDER; AMRFINDER_MERGE } from './modules/amrfinder.nf'
include { DENOVO; DENOVO_MERGE; EPITOPE } from './modules/assembly.nf'

def helpMsg() {
    log.info """
    GenoSuv pipeline
      --run_dir        Illumina run folder (BCL)            [or --fastq_dir / --fasta_dir]
      --fastq_dir      Folder with <id>_R1/_R2 FASTQ (paired or single-end; .fastq/.fq, .gz or plain; skips BCL Convert)
      --fasta_dir      Folder with <id>.consensus.fasta (headers >id|S and >id|L): genome stages only, no reads
      --alignment_dir  Folder with a ready alignment per segment (<segment>.aln.fasta; one file for a one-segment pathogen): starts at the tree
      --tree_dir       Folder with a ready tree per segment (<segment>.treefile / .nwk): starts at the tree-based analyses
      --study          What to run: full (default), phylo, typing, genome_qc, antigen, assays, surveillance
      --stages         Run exactly these stages (comma list, e.g. tree,clusters); prerequisites are added and listed
      --skip_stages    Never run these stages
      --context_fasta  Public genomes to show your samples among (from `genosuv context`), or 'auto' to fetch them for the run (needs internet)
      --refs auto      Download the pathogen profile's reference genome(s) for the run (needs internet)
      --prepared_dir   Folder from `genosuv ingest` (metadata.clean.tsv, crosswalk.tsv): replaces --samplesheet/--metadata
      --samplesheet    Illumina v2 SampleSheet.csv          (BCL runs)
      --metadata       Metadata workbook (.xlsx)            (BCL runs)
      --lasv_refs      Multi-FASTA of references, ids 'accession|lineage|segment' (S/L)
      --outdir         Output directory (default: results)
    Optional: --host_ref  --kraken_db  --kraken_targets  --ntc_ids  --assays  --ref_protein (old name --ref_gpc)  --epitopes
              --nextclade_s  --nextclade_l  --min_depth  --cluster_snps  --study --stages --skip_stages --require_tree  --pathogen  --variant  --nextclade_auto  --run_antigen  --run_treetime  --run_phylogeo  --run_quarto  --run_dashboard  --run_davt_export  --run_submission  --run_epi_models  --run_beast  --run_transmission  --run_denovo  --run_epitope  --run_hyphy_tests  --run_pangolin  --run_clasv  --salt  --salt_file
    """.stripIndent()
}

workflow {
    if (Params.bool(params.help)) { helpMsg(); exit 0 }
    // Booleans arrive as strings from the command line; fail loudly on '--flag maybe'
    // rather than silently treating it as true.
    Params.validateBooleans(params, ['help', 'strict_validation', 'include_refs_in_tree', 'require_tree', 'context_auto', 'run_treetime', 'run_phylogeo', 'run_place', 'run_haplotype_link', 'nextclade_auto', 'run_antigen', 'run_quarto', 'run_dashboard', 'run_davt_export', 'dashboard_show_ids', 'run_submission', 'run_epi_models', 'run_beast', 'run_transmission', 'run_denovo', 'run_epitope', 'run_hyphy_tests', 'run_pangolin', 'run_clasv', 'quarto_per_sample', 'confirm_release'])
    if (workflow.profile.tokenize(',').any { it in ['awsbatch', 'googlebatch'] } && !(params.container_registry ?: System.getenv('GENOSUV_REGISTRY'))) {
        error "-profile awsbatch / googlebatch needs the registry that holds the GenoSuv images: --container_registry <path> or GENOSUV_REGISTRY (push the images there first)"
    }
    // the reference protein of the gene of interest: --ref_protein (--ref_gpc is the old, Lassa-specific name and still works)
    def refProtein = params.ref_protein ?: params.ref_gpc
    if (params.ref_gpc && !params.ref_protein) { log.warn "--ref_gpc is deprecated; use --ref_protein" }
    if (Params.bool(params.run_pangolin) && Pathogen.id(params) != 'sars-cov-2') error "--run_pangolin assigns SARS-CoV-2 lineages: use it with --pathogen sars-cov-2 (this run's pathogen is '${Pathogen.id(params)}')"
    if (Params.bool(params.run_clasv) && Pathogen.id(params) != 'lassa') error "--run_clasv assigns Lassa virus lineages: use it with --pathogen lassa (this run's pathogen is '${Pathogen.id(params)}')"
    def prof = Pathogen.load(params, workflow.projectDir)      // fails at once, with the valid names, for an unknown --pathogen
    log.info "Pathogen profile: ${prof.name} (segments: ${Pathogen.segmentWords(params, workflow.projectDir)})"
    Pathogen.variantId(params, workflow.projectDir)            // fails at once for a variant this pathogen does not have

    // What runs: the study (or --stages) and the input decide, prerequisites are added, and the plan is printed and recorded.
    def entry = Stages.entry(params)
    def userNextclade = (params.nextclade_s || params.nextclade_l || params.nextclade_dataset) as boolean
    def caps = [nextclade: (userNextclade || Pathogen.nextcladeSegments(params, workflow.projectDir) || Pathogen.nextcladeRegions(params, workflow.projectDir)) as boolean,
                assays: (params.assays && Pathogen.hasModule(params, workflow.projectDir, 'assays')) as boolean,
                antigen: (refProtein || prof.antigen) as boolean]
    def plan = Stages.resolve(params, workflow.projectDir, caps)
    log.info "Study: ${params.study ?: 'full'}; input: ${entry}. Stages that run: ${plan.findAll { it.state in ['run', 'auto'] }.collect { it.id + (it.state == 'auto' ? ' (' + it.reason + ')' : '') }.join(', ')}"
    plan.findAll { it.state in ['unavailable', 'skipped'] }.each { log.info "  not run: ${it.id}: ${it.reason}" }
    file(params.outdir).mkdirs()
    file("${params.outdir}/stage_plan.tsv").text = Stages.table(plan)

    if (!params.run_dir && !params.fastq_dir && !params.fasta_dir && !params.alignment_dir && !params.tree_dir)
        error "provide an input: --run_dir (BCL), --fastq_dir (reads), --fasta_dir (genomes), --alignment_dir (a ready alignment) or --tree_dir (a ready tree)"
    if (entry == 'reads' && !params.prepared_dir) {
        ['samplesheet', 'metadata'].each { if (!params[it]) error "missing --${it} (or give --prepared_dir from `genosuv ingest`)" }
    }

    // Before anything expensive: is the image as new as this workflow?
    if (!Params.bool(params.skip_image_check, false)) { PREFLIGHT_IMAGE() }

    // the reference panel: given, downloaded for the run (--refs auto), or absent (genome stages then skip the closest-reference screen)
    def refsParam = params.refs ?: params.lasv_refs
    if (refsParam && refsParam.toString() == 'auto') {
        FETCH_REFS(Pathogen.variantId(params, workflow.projectDir))
        ch_refs = FETCH_REFS.out.refs
    } else if (refsParam) {
        ch_refs = Channel.value(file(refsParam, checkIfExists: true))
    } else if (entry == 'reads') {
        error "missing --refs (or --lasv_refs): the reference panel the reads are mapped to (--refs auto downloads the pathogen's own reference)"
    } else {
        if (Stages.on(plan, 'qc')) log.warn "No reference panel (--refs): the closest-reference screen is skipped. Use --refs auto to download the pathogen's reference."
        ch_refs = Channel.value(file('NO_FILE'))
    }

    // metadata + sample-ID crosswalk: from the sample sheet/workbook (BCL runs), already prepared by `genosuv ingest`, or - for genomes, an
    // alignment or a tree given on their own - checked and prepared here (--metadata is then an optional table of any layout)
    def importStudy = entry in ['alignment', 'tree'] || (entry == 'genomes' && !params.prepared_dir && !(params.samplesheet && params.metadata))
    if (importStudy) {
        def useLetters = (entry == 'genomes' ? 'g' : '') + (params.alignment_dir ? 'a' : '') + (params.tree_dir ? 't' : '') + (params.metadata ? 'm' : '')
        IMPORT_STUDY(Channel.value(useLetters),
                     entry == 'genomes' ? Channel.value(file(params.fasta_dir, checkIfExists: true)) : Channel.value(file('NO_FILE')),
                     params.alignment_dir ? Channel.value(file(params.alignment_dir, checkIfExists: true)) : Channel.value(file('NO_FILE')),
                     params.tree_dir ? Channel.value(file(params.tree_dir, checkIfExists: true)) : Channel.value(file('NO_FILE')),
                     params.metadata ? Channel.value(file(params.metadata, checkIfExists: true)) : Channel.value(file('NO_FILE')))
    }
    if (params.prepared_dir) {
        ch_metadata  = Channel.value(file("${params.prepared_dir}/metadata.clean.tsv", checkIfExists: true))
        ch_crosswalk = Channel.value(file("${params.prepared_dir}/crosswalk.tsv", checkIfExists: true))
        ch_fixed     = Channel.value(file('NO_FILE'))
    } else if (importStudy) {
        ch_metadata  = IMPORT_STUDY.out.metadata
        ch_crosswalk = IMPORT_STUDY.out.crosswalk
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

    def nanopore = ToolArgs.isNanopore(params)      // read platform; used by the QC step, minority variants and MultiQC below
    ch_fa = null
    if (entry == 'tree') {
        ch_mapstats = Channel.value(file('NO_FILE'))                       // no sequences at all: only the tree-based analyses
    } else if (importStudy) {
        ch_fa = IMPORT_STUDY.out.consensus.flatten().collect()
        ch_mapstats = Channel.value(file('NO_FILE'))
    } else if (params.fasta_dir) {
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

    // Read platform: Illumina reads go through fastp; nanopore reads through a length and mean-quality filter (NANOPORE_FILTER).
    // Nanopore is written and tested on synthetic reads only: it is not validated on real data (see genosuv/nanopore.py).
    if (nanopore && params.host_ref)
        error "host removal (--host_ref) maps short reads and is not available with --read_platform nanopore: leave host_ref empty"
    if (nanopore) {
        NANOPORE_FILTER(ch_reads)
        ch_clean = NANOPORE_FILTER.out.reads
    } else {
        FASTP(ch_reads)
        ch_clean = FASTP.out.reads
    }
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
    if (Stages.on(plan, 'denovo')) {
        DENOVO(ch_clean.join(MAP_CONSENSUS.out.consensus).join(MAP_CONSENSUS.out.stats.map { sid, fs, sm, th -> tuple(sid, fs) }), ch_refs)
        DENOVO_MERGE(DENOVO.out.decision.mix(DENOVO.out.summary, DENOVO.out.genomes).collect())
        // Incidental bacterial sequence: only over contigs that exist, so the denominator is what was searched.
        if (Stages.on(plan, 'amrfinder')) {
            AMRFINDER(DENOVO.out.contigs)
            AMRFINDER_MERGE(AMRFINDER.out.report.collect())
        }
    }
    }   // end of the reads-based branch

    // genome quality gate and closest-reference screen; a tree given on its own has no sequences, so the sample table gets empty stand-ins
    if (Stages.on(plan, 'qc')) {
        GENOME_QC(ch_fa, ch_refs)
        ch_qc = GENOME_QC.out.qc
        ch_lineage = GENOME_QC.out.lineage
        ch_passed = GENOME_QC.out.passed
        ch_regions = GENOME_QC.out.regions
    } else if (importStudy) {
        ch_qc = IMPORT_STUDY.out.qc_placeholder
        ch_lineage = IMPORT_STUDY.out.lineage_placeholder
    }
    def ncS = params.nextclade_s ?: params.nextclade_dataset
    if (Stages.on(plan, 'nextclade') && (ncS || params.nextclade_l)) {
        NEXTCLADE(ch_fa, ncS ? file(ncS) : file('NO_FILE'),
                  params.nextclade_l ? file(params.nextclade_l) : file('NO_FILE'))
        ch_nextclade = NEXTCLADE.out.calls
    } else if (Stages.on(plan, 'nextclade')) {
        NEXTCLADE_AUTO(ch_fa, ch_regions)
        ch_nextclade = NEXTCLADE_AUTO.out.calls
    } else {
        ch_nextclade = Channel.value(file('NO_FILE'))
    }
    if (Stages.on(plan, 'pangolin')) {
        PANGOLIN(ch_fa)
        if (!Stages.on(plan, 'nextclade')) { ch_nextclade = PANGOLIN.out.calls }      // Nextclade's calls win when both ran; Pangolin's report is still published
    }
    if (Stages.on(plan, 'clasv')) { CLASV(ch_fa) }

    // the tree: built from the genomes (MAFFT + IQ-TREE), built from your alignment (IQ-TREE), or yours as given
    ch_aln = Channel.value(file('NO_FILE'))
    ch_trees = Channel.empty()
    if (Stages.on(plan, 'tree')) {
        if (entry == 'alignment') {
            TREE_FROM_ALIGNMENT(IMPORT_STUDY.out.alignments)
            ch_aln = IMPORT_STUDY.out.alignments
            ch_trees = TREE_FROM_ALIGNMENT.out.trees
        } else if (entry == 'tree') {
            ch_trees = IMPORT_STUDY.out.trees
            if (params.alignment_dir) { ch_aln = IMPORT_STUDY.out.alignments }
        } else {
            ch_context = Channel.value(file('NO_FILE'))
            if ((params.context_fasta && params.context_fasta.toString() == 'auto') || (Params.bool(params.context_auto, false) && !params.context_fasta)) {
                FETCH_CONTEXT(params.metadata ? Channel.value(file(params.metadata, checkIfExists: true)) : ch_metadata, Channel.value(params.context_exclude ?: ''))
                ch_context = FETCH_CONTEXT.out.fasta
            } else if (params.context_fasta) {
                ch_context = Channel.value(file(params.context_fasta, checkIfExists: true))
            }
            ALIGN_TREE(ch_passed, ch_refs, ch_context)
            ch_aln = ALIGN_TREE.out.alignments
            ch_trees = ALIGN_TREE.out.trees
        }
    }
    ch_clusters = Channel.value(file('NO_FILE'))
    if (Stages.on(plan, 'clusters')) {
        CLUSTERS(ch_aln, ch_metadata)
        // Too few sample genomes passed QC for a tree -> no alignment -> CLUSTERS never runs. That must not stop the run: SUMMARIZE,
        // SURVEILLANCE, REPORT and EXPORT do not need clusters (without this the run once exited 0 having made no sample table).
        ch_clusters = CLUSTERS.out.clusters.ifEmpty {
            log.warn "No tree/cluster step ran: fewer than ${params.tree_min_samples} sample genomes passed QC per segment " +
                     "(see 07_phylo/tree_input_status.tsv). Continuing without cluster labels."
            file('NO_FILE')
        }
    }

    ch_assay = Channel.value(file('NO_FILE'))
    if (Stages.on(plan, 'assays')) {
        ASSAYS(ch_fa, file(params.assays, checkIfExists: true))
        ch_assay = ASSAYS.out.summary
    } else if (params.assays) {
        log.warn "--assays is set but the assay analysis does not run here (${plan.find { it.id == 'assays' }.reason}): skipped"
    }
    def gpcOn = Stages.on(plan, 'antigen')
    if (gpcOn) {
        GPC(ch_fa, refProtein ? file(refProtein, checkIfExists: true) : file('NO_FILE'), params.epitopes ? file(params.epitopes) : file('NO_FILE'))
    }

    if (Stages.on(plan, 'summary')) {
        SUMMARIZE(ch_metadata, ch_crosswalk, ch_qc, ch_lineage, ch_assay, ch_clusters, ch_mapstats, ch_nextclade)
    }
    if (Stages.on(plan, 'evolution'))     { EVOLUTION(ch_aln, SUMMARIZE.out.table) }
    if (Stages.on(plan, 'conservation'))  { CONSERVATION(ch_aln, params.offtarget ? file(params.offtarget) : file('NO_FILE')) }
    if (Stages.on(plan, 'auspice'))       { AUSPICE_EXPORT(ch_aln, SUMMARIZE.out.table) }
    if (Stages.on(plan, 'forecast'))      { FORECAST(SUMMARIZE.out.table) }
    if (Stages.on(plan, 'read_evidence')) {
        NEG_AUDIT(SUMMARIZE.out.table, SUMMARIZE.out.mapstats)
        // Minority-variant calling is not meaningful on nanopore's error profile, so it is not run for that platform.
        if (!nanopore) { ISNV(MAP_CONSENSUS.out.isnv_vcf.map { it[1] }.collect(), SUMMARIZE.out.table, params.isnv_replicates ? file(params.isnv_replicates, checkIfExists: true) : file('NO_FILE')) }
        // Read-backed linkage of minority variants: exploratory, default off, simulation-validated only
        if (!nanopore && Stages.on(plan, 'haplotype_link')) { HAPLOTYPE_LINK(MAP_CONSENSUS.out.bam.collect(), ISNV.out.tables.collect(), ch_refs) }
    }
    // What each genome can actually speak to, position by position: the denominator every later claim rests on.
    if (Stages.on(plan, 'posmap')) { POSMAP(ch_aln.map { it[1] }.collect()) }

    // Antiviral drug-target screen: only when the user supplied a sourced marker table (no catalogue ships with GenoSuv).
    if (Stages.on(plan, 'amr') && params.resistance_markers && params.resistance_targets) {
        AMR(ch_fa, file(params.resistance_targets, checkIfExists: true), file(params.resistance_markers, checkIfExists: true),
            params.resistance_regions ? file(params.resistance_regions) : file('NO_FILE'),
            (params.resistance_use_isnv && Stages.on(plan, 'read_evidence')) ? ISNV.out.tables.collect() : file('NO_FILE'),
            ch_trees.map { it[1] }.first().ifEmpty(file('NO_FILE')))
    } else if (params.resistance_markers && !Stages.on(plan, 'amr')) {
        log.warn "--resistance_markers is set but the antiviral target-site screen does not run here: skipped"
    }
    // Temporal/spatial signal checks run on every tree: they are cheap, need no extra tool, and
    // say whether a dated or phylogeographic analysis would mean anything.
    if (Stages.on(plan, 'signal')) {
        PHYLO_SIGNAL(ch_aln, ch_trees, SUMMARIZE.out.table,
                     params.geo_coords ? file(params.geo_coords, checkIfExists: true) : file('NO_FILE'))
    }
    if (Stages.on(plan, 'treetime')) {
        TREETIME(ch_aln, ch_trees, SUMMARIZE.out.table, PHYLO_SIGNAL.out.files.collect())
    }
    if (Stages.on(plan, 'beast')) {
        BEAST_SKYGRID(ch_aln, SUMMARIZE.out.table, ch_clusters)
    }
    if (Stages.on(plan, 'transmission')) {
        ch_tt = Stages.on(plan, 'treetime') ? TREETIME.out[0].collect().ifEmpty(file('NO_FILE')) : Channel.value(file('NO_FILE'))
        TRANSMISSION(ch_aln, SUMMARIZE.out.table, ch_tt)
    }
    if (Stages.on(plan, 'phylogeo')) {
        PHYLOGEO(ch_trees, SUMMARIZE.out.table)
    }
    // Place new sequences on a tree the user already has (their own files, not the tree built in this run).
    def ch_pl = Channel.value(true)
    if (Stages.on(plan, 'place')) {
        if (!params.place_tree || !params.place_alignment || !params.place_new) {
            error "--run_place needs --place_tree, --place_alignment and --place_new"
        }
        PLACE(file(params.place_tree, checkIfExists: true), file(params.place_alignment, checkIfExists: true), file(params.place_new, checkIfExists: true))
        ch_pl = PLACE.out.table.collect()
    }
    if (gpcOn) {
        GPC_SELECTION(GPC.out.files)
        if (Stages.on(plan, 'selection_tests')) {
            GPC_SELECTION_TESTS(GPC.out.files)
        }
        if (Stages.on(plan, 'epitope')) {
            EPITOPE(GPC.out.files, refProtein ? file(refProtein, checkIfExists: true) : file('NO_FILE'))
        }
        GPC_STRUCTURE(GPC.out.files, params.epitopes ? file(params.epitopes) : file('NO_FILE'), params.pdb_file ? file(params.pdb_file, checkIfExists: true) : file('NO_FILE'))
    }
    if (Stages.on(plan, 'surveillance')) { SURVEILLANCE(SUMMARIZE.out.table) }
    if (Stages.on(plan, 'epi_models')) {
        EPI_MODELS(SUMMARIZE.out.table, params.case_counts ? file(params.case_counts, checkIfExists: true) : file('NO_FILE'))
    }
    if (Stages.on(plan, 'report')) { REPORT(SUMMARIZE.out.table) }
    ch_salt = params.salt_file ? Channel.value(file(params.salt_file, checkIfExists: true)) : Channel.value(file('NO_FILE'))
    if (Stages.on(plan, 'export')) { EXPORT(SUMMARIZE.out.table, ch_salt) }
    if (entry == 'reads' && !nanopore) { MULTIQC(FASTP.out.json.collect()) }
    // Reports and repository packages read the published results, so they wait for the tables they summarise.
    if (Stages.on(plan, 'quarto') || Stages.on(plan, 'submission') || Stages.on(plan, 'dashboard') || Stages.on(plan, 'davt')) {
        def ch_surv = SURVEILLANCE.out          // (a variable keeps the static linter from reading '.collect' as an output name)
        def ch_rep = REPORT.out
        def ch_exp = EXPORT.out[0]
        ch_results = ch_surv.collect().combine(ch_rep).combine(ch_exp.collect()).combine(ch_pl).map { file(params.outdir) }
        if (Stages.on(plan, 'dashboard')) {
            def dpu = file("${params.outdir}/../params_used.json")
            def dash_in = [params.assays, params.epitopes, params.vaccine_immunogens, params.mab_contacts, params.hla_frequencies, params.case_counts].findAll { it }.collect { file(it) }
            DASHBOARD(ch_results, dpu.exists() ? dpu : file('NO_FILE'), Channel.value(params.dashboard_kinds.toString()), dash_in ?: file('NO_FILE'))
        }
        if (Stages.on(plan, 'davt')) {
            def dvp = file("${params.outdir}/../params_used.json")
            DAVT_EXPORT(ch_results, dvp.exists() ? dvp : file('NO_FILE'))
        }
        if (Stages.on(plan, 'quarto')) {
            def pu = file("${params.outdir}/../params_used.json")
            QUARTO_REPORT(ch_results, pu.exists() ? pu : file('NO_FILE'))
        }
        if (Stages.on(plan, 'submission')) {
            SUBMISSION_PACKAGE(SUMMARIZE.out.table, ch_fa, ch_salt, ch_results)
        }
    }
}
