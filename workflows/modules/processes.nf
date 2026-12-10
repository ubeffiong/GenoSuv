// GenoSuv process definitions. All tools come from one container (containers/Dockerfile)
// except BCL Convert, which is Illumina-licensed and supplied via params.bclconvert_container.

// Quote a value for the shell. A top-level function: the strict Nextflow parser does not resolve a
// closure assigned with `def q = { ... }` inside a script block ("`q` is not defined").
def shellQuote(String v) {
    return "'" + v.replace("'", "'" + "\\" + "''") + "'"
}


// Fails the run immediately when the container image is older than this workflow. Without it
// the first stale-image symptom is "unrecognized arguments" inside GENOME_QC, minutes in, and
// -resume cannot tell that the image changed.
process PREFLIGHT_IMAGE {
    publishDir "${params.outdir}/00_prepare", mode: 'copy'
    cpus 1
    // 'terminate' stops the whole run when the image is stale (the default 'finish' lets every
    // already-submitted task run to completion first, which is the expensive thing this check exists
    // to avoid). 'cache false' because the script is identical on every run: with -resume it would be a
    // cache hit, which is exactly the path on which a stale image goes undetected.
    errorStrategy 'terminate'
    cache false
    output:
    path 'image_selftest.tsv', optional: true
    path 'image_selftest.log'
    script:
    """
    set -uo pipefail
    if genosuv selftest --out image_selftest.tsv > image_selftest.log 2>&1; then
        cat image_selftest.log
    else
        cat image_selftest.log >&2
        echo "" >&2
        echo "The container image (${task.container ?: 'the one configured for this process'}) is older than this workflow." >&2
        echo "Rebuild it:" >&2
        echo "    docker build -f containers/Dockerfile -t genosuv:0.1.0 ." >&2
        echo "then start the run WITHOUT -resume: Nextflow cannot detect that an image changed," >&2
        echo "so a resumed run would reuse the stale one." >&2
        exit 1
    fi
    """
}

process VALIDATE {
    publishDir "${params.outdir}/00_prepare", mode: 'copy'
    input:
    path samplesheet
    path metadata
    path runinfo
    output:
    path 'SampleSheet.fixed.csv', emit: fixed_sheet, optional: true
    path 'metadata.clean.tsv',    emit: metadata
    path 'crosswalk.tsv',         emit: crosswalk
    path 'prepare_report.html'
    path 'samplesheet_issues.txt'
    script:
    def ri = runinfo.name != 'NO_FILE' ? "--run-dir ." : ''
    """
    ${runinfo.name != 'NO_FILE' ? "cp ${runinfo} RunInfo.xml.tmp && mv RunInfo.xml.tmp RunInfo.xml" : ''}
    genosuv prepare ${ri} --samplesheet ${samplesheet} --metadata ${metadata} --outdir . ${Params.flag(params.strict_validation, '--strict', true)}
    """
}

process BCLCONVERT {
    container params.bclconvert_container
    cpus params.cpus_high
    publishDir "${params.outdir}/01_fastq", mode: 'copy', pattern: 'fastq/Reports/*'
    input:
    path run_dir
    path sheet
    output:
    path 'fastq/*.fastq.gz', emit: fastq
    path 'fastq/Reports/*', optional: true
    script:
    """
    mkdir -p fastq
    bcl-convert --bcl-input-directory ${run_dir} --output-directory fastq \\
        --sample-sheet ${sheet} --force --bcl-num-parallel-tiles ${task.cpus} \\
        --no-lane-splitting true \\
        --bcl-sampleproject-subdirectories false
    """
}

// Concatenate every lane of a sample into one R1/R2 pair, and record what was merged.
// A NextSeq/NovaSeq run splits each sample across lanes; dropping all but the first pair
// throws away most of the reads without any warning in the logs.
process MERGE_LANES {
    tag "$sid"
    publishDir "${params.outdir}/01_fastq/lane_merge", mode: 'copy', pattern: '*.lanes.tsv'
    input:
    tuple val(sid), path(r1s), path(r2s)
    output:
    tuple val(sid), path("${sid}.merged_R1.fastq.gz"), path("${sid}.merged_R2.fastq.gz"), emit: reads
    path "${sid}.lanes.tsv", emit: manifest
    script:
    def r1list = r1s instanceof List ? r1s : [r1s]
    def r2list = (r2s instanceof List ? r2s : (r2s ? [r2s] : [])).findAll { it }
    if (r1list.isEmpty()) error "no R1 files for sample ${sid}"
    if (!r2list.isEmpty() && r1list.size() != r2list.size())
        error "sample ${sid}: ${r1list.size()} R1 file(s) but ${r2list.size()} R2 file(s) - lanes do not pair up"
    // Built as plain single-quoted strings, not a GString nested in the template: the text is
    // inserted verbatim, so \t, \n and "$f" reach printf and the shell exactly as written here.
    // (The earlier nested form over-escaped: R2 rows got a literal "\t" and the file name "$f".)
    def r2log = r2list.isEmpty() ? '' :
        ('for f in ' + r2list.join(' ') + '; do printf \'%s\\tR2\\t%s\\n\' "' + sid + '" "$f" >> ' + sid + '.lanes.tsv; done')
    // A paired sample whose R2 files are all empty is broken input. Left alone, the 0-byte
    // merged R2 would later be read as the single-end placeholder and the sample silently
    // analysed as single-end.
    def r2check = r2list.isEmpty() ? '' :
        ('test -s ' + sid + '.merged_R2.fastq.gz || { echo "ERROR: ' + sid + ': R2 is empty although R1 has reads; refusing to treat this sample as single-end" >&2; exit 2; }')
    """
    set -euo pipefail
    printf 'sample\\tread\\tfile\\n' > ${sid}.lanes.tsv
    for f in ${r1list.join(' ')}; do printf '%s\\tR1\\t%s\\n' "${sid}" "\$f" >> ${sid}.lanes.tsv; done
    ${r2log}

    cat_any () {   # gzip and plain input both end up gzipped
        for f in "\$@"; do
            case "\$f" in
                *.gz) cat "\$f" ;;
                *)    gzip -c "\$f" ;;
            esac
        done
    }
    cat_any ${r1list.join(' ')} > ${sid}.merged_R1.fastq.gz
    ${r2list.isEmpty()
        ? ": > ${sid}.merged_R2.fastq.gz   # single-end: an empty R2 is created only as a channel placeholder"
        : "cat_any ${r2list.join(' ')} > ${sid}.merged_R2.fastq.gz"}
    test -s ${sid}.merged_R1.fastq.gz
    ${r2check}
    """
}

process FASTP {
    tag "$sid"
    cpus 4
    publishDir "${params.outdir}/02_qc/fastp", mode: 'copy', pattern: '*.{json,html}'
    input:
    tuple val(sid), path(r1), path(r2)
    output:
    tuple val(sid), path("${sid}.clean_R1.fastq.gz"), path("${sid}.clean_R2.fastq.gz"), emit: reads
    path "${sid}.fastp.json", emit: json
    path "${sid}.fastp.html"
    script:
    def pe = r2.name != 'NO_FILE' && r2.size() > 0          // single-end input arrives with no second file
    def opts = ToolArgs.fastp(params, pe)               // every fastp setting on the page; defaults = the old fixed options
    pe ? """
    fastp -i ${r1} -I ${r2} -o ${sid}.clean_R1.fastq.gz -O ${sid}.clean_R2.fastq.gz \\
        ${opts} --thread ${task.cpus} \\
        -j ${sid}.fastp.json -h ${sid}.fastp.html
    """ : """
    fastp -i ${r1} -o ${sid}.clean_R1.fastq.gz ${opts} --thread ${task.cpus} \\
        -j ${sid}.fastp.json -h ${sid}.fastp.html
    : > ${sid}.clean_R2.fastq.gz                              # empty second file = single-end marker for the next steps
    """
}

process HOST_DEPLETE {
    tag "$sid"
    cpus 4
    input:
    tuple val(sid), path(r1), path(r2)
    path host_ref
    output:
    tuple val(sid), path("${sid}.nohost_R1.fastq.gz"), path("${sid}.nohost_R2.fastq.gz"), emit: reads
    path "${sid}.host.flagstat"
    script:
    def pe = r2.name != 'NO_FILE' && r2.size() > 0
    def hx = ToolArgs.hostExtra(params)
    // samtools fastq needs name-grouped input: on a coordinate-sorted BAM the mates are not
    // adjacent, so R1/R2 come out of step and every downstream pair is wrong. Sort by name
    // (or collate) before writing FASTQ; the coordinate-sorted BAM is kept only for flagstat.
    pe ? """
    set -euo pipefail
    minimap2 -ax sr ${hx} -t ${task.cpus} ${host_ref} ${r1} ${r2} | samtools sort -@2 -o host.bam -
    samtools flagstat host.bam > ${sid}.host.flagstat
    samtools collate -@2 -u -O host.bam \\
      | samtools fastq -@2 -f 12 -F 0x900 -1 ${sid}.nohost_R1.fastq.gz -2 ${sid}.nohost_R2.fastq.gz \\
          -0 /dev/null -s /dev/null -n -
    """ : """
    set -euo pipefail
    minimap2 -ax sr ${hx} -t ${task.cpus} ${host_ref} ${r1} | samtools sort -@2 -o host.bam -
    samtools flagstat host.bam > ${sid}.host.flagstat
    samtools fastq -@2 -f 4 -F 0x900 host.bam | gzip > ${sid}.nohost_R1.fastq.gz
    : > ${sid}.nohost_R2.fastq.gz
    """
}

process KRAKEN2 {
    tag "$sid"
    cpus 8
    publishDir "${params.outdir}/03_taxonomy", mode: 'copy'
    input:
    tuple val(sid), path(r1), path(r2)
    path db
    output:
    tuple val(sid), path("${sid}.kraken.report"), emit: report
    script:
    def pe = r2.name != 'NO_FILE' && r2.size() > 0
    def ko = ToolArgs.kraken(params)
    pe ? """
    kraken2 --db ${db} --paired ${ko} --threads ${task.cpus} --report ${sid}.kraken.report \\
        --output /dev/null ${r1} ${r2}
    """ : """
    kraken2 --db ${db} ${ko} --threads ${task.cpus} --report ${sid}.kraken.report --output /dev/null ${r1}
    """
}

process PATHOGEN_CALL {
    publishDir "${params.outdir}/03_taxonomy", mode: 'copy'
    input:
    path reports
    path targets
    output:
    path 'pathogen_calls.tsv'
    script:
    def ntc = params.ntc_ids ? "--ntc ${params.ntc_ids.tokenize(',').collect { it + '.kraken.report' }.join(' ')}" : ''
    """
    genosuv pathogen ${reports} --targets ${targets} ${ntc} \\
        --min-reads ${params.min_reads} --min-rpm ${params.min_rpm} --ntc-fold ${params.ntc_fold} --out pathogen_calls.tsv
    """
}

// Amplicon protocols: bases that come from the primers are not the sample's. They are soft-clipped (so mapping, depth and
// calling all ignore them) before anything is counted. The primer BED names its contig by the scheme's reference accession;
// it applies only when the reference chosen for the sample carries that accession (a panel for amplicon data normally holds
// just the scheme's reference). Whatever happens is written to <sample>.primer_trim.tsv: a skipped trim is never silent.
def primerClip(String sid, primers, String synonyms) {
    // synonyms: "MN908947=NC_045512,..." - accessions of the same sequence (the primer schemes are published against the GenBank
    // accession, the panel holds the RefSeq one), taken from the pathogen profile where they were checked to be identical.
    return """
        BEST_ACC=\$(echo "\$BEST" | cut -d'|' -f1)
        awk -F'\\t' -v a="\$BEST_ACC" -v b="\$BEST" -v syn='${synonyms}' 'BEGIN{OFS="\\t"; n=split(syn,p,","); for(i=1;i<=n;i++){split(p[i],kv,"="); al[kv[1]]=kv[2]}} {c=\$1; sub(/\\.[0-9]+\$/,"",c); x=a; sub(/\\.[0-9]+\$/,"",x); y=c; if (c in al) y=al[c]; if (\$1==a || \$1==b || c==x || y==x) {\$1=b; print}}' ${primers} > primers_\$SEG.bed
        if [ -s primers_\$SEG.bed ]; then
          samtools ampliconclip --soft-clip --both-ends -b primers_\$SEG.bed -o \$SEG.clip.bam \$SEG.bam
          samtools sort -@2 -o \$SEG.bam \$SEG.clip.bam
          rm -f \$SEG.clip.bam
          printf '%s\\t%s\\tclipped\\t%s primers\\n' "${sid}" "\$SEG" "\$(wc -l < primers_\$SEG.bed)" >> ${sid}.primer_trim.tsv
        else
          printf '%s\\t%s\\tNOT clipped\\tno primer in the scheme is on the chosen reference %s\\n' "${sid}" "\$SEG" "\$BEST_ACC" >> ${sid}.primer_trim.tsv
        fi"""
}

// Best-reference-per-segment mapping, then consensus with low-depth masking (N < min_depth).
process MAP_CONSENSUS {
    tag "$sid"
    cpus 4
    publishDir "${params.outdir}/04_consensus", mode: 'copy', pattern: '*.{fasta,bam,bam.bai,primer_trim.tsv,coverage_windows.bed.gz}'
    input:
    tuple val(sid), path(r1), path(r2)
    path refs
    path primers          // amplicon primer BED, or NO_FILE
    output:
    tuple val(sid), path("${sid}.consensus.fasta"), emit: consensus
    tuple val(sid), path("${sid}.flagstat"), path("${sid}.mosdepth.summary.txt"), path("${sid}.thresholds.bed.gz"), emit: stats
    path "${sid}.bam", emit: bam
    path "${sid}.bam.bai"
    tuple val(sid), path("${sid}.isnv.vcf"), emit: isnv_vcf
    path "${sid}.reference_choice.tsv", emit: ref_choice
    path "${sid}.no_consensus.txt", optional: true, emit: no_consensus
    path "${sid}.primer_trim.tsv", optional: true, emit: primer_trim
    path "${sid}.coverage_windows.bed.gz", optional: true
    script:
    // Every value below is validated by ToolArgs (numbers inside their limits) before it reaches a shell or awk.
    def segs = Pathogen.segmentWords(params, workflow.projectDir)  // the pathogen's segments: S L for Lassa, G for a single-segment virus
    def mx  = ToolArgs.mapExtra(params)
    def preset = ToolArgs.mapPreset(params)     // 'sr' for Illumina, 'map-ont' for nanopore (read_platform)
    def bq  = ToolArgs.baseQ(params)
    def md  = ToolArgs.maxDepth(params)
    def cq  = ToolArgs.callQual(params)
    def caf = ToolArgs.callAf(params)
    def ibq = ToolArgs.isnvBaseQ(params)
    def smq = ToolArgs.screenMapq(params)
    def mq  = ToolArgs.minMapq(params)
    def haveBed = primers.name != 'NO_FILE'
    // default off; ToolArgs refuses it when a primer BED is set (amplicon data) unless mark_duplicates_amplicon_override is true
    def markdup = ToolArgs.markDuplicates(params)
    // flags read from the samtools fixmate and markdup manuals: fixmate needs name-sorted input and -m (adds ms tags); markdup needs
    // coordinate-sorted input that went through fixmate -m. Duplicates are MARKED (flag 0x400), not removed; the downstream filters
    // (-F 0x904 for the stats BAM) already exclude flag 0x400. Not run in real Nextflow.
    def markdupCmd = '''samtools sort -n -@2 -o $SEG.nsort.bam $SEG.bam
        samtools fixmate -m -@2 $SEG.nsort.bam $SEG.fix.bam
        samtools sort -@2 -o $SEG.csort.bam $SEG.fix.bam
        samtools markdup -@2 -s -f $SEG.markdup_stats.txt $SEG.csort.bam $SEG.bam
        rm -f $SEG.nsort.bam $SEG.fix.bam $SEG.csort.bam'''
    def syn = Pathogen.synonymList(params, workflow.projectDir)
    def pe = r2.name != 'NO_FILE' && r2.size() > 0
    def reads = pe ? "${r1} ${r2}" : "${r1}"                  // single-end: map the one file
    """
    set -euo pipefail
    # A zero-byte R2 is a broken input, not single-end data: say so instead of silently halving the run.
    # (a sample with no reads at all has an empty R1 as well: that is handled below, not an error)
    if [ "${r2.name}" != 'NO_FILE' ] && [ ! -s "${r2}" ] && [ -s "${r1}" ]; then
        echo "ERROR: ${sid}: R2 (${r2}) exists but is empty - refusing to treat this as single-end" >&2
        exit 2
    fi

    # 1. screen: map to all references, pick the best reference per segment.
    #    Secondary/supplementary alignments are excluded (primary alignment only), so a read counts
    #    once. The MAPQ cut here is its own parameter (screen_min_mapq, default 0): across a panel of
    #    hundreds of near-identical references the best reference's reads often have MAPQ 0 because
    #    several references tie, and a MAPQ>=20 cut would discard exactly that evidence. The stricter
    #    min_mapq is applied later, against the single chosen reference.
    if [ -s "${r1}" ]; then
        minimap2 -ax ${preset} ${mx} -t ${task.cpus} ${refs} ${reads} | samtools sort -@2 -o screen.bam -
    else
        # A sample with no reads at all (a short pilot run, a failed library): minimap2 writes no header for empty input, so
        # make an empty alignment with the panel's header. The sample then reads "no reference mapped" instead of ending the run.
        echo "NOTE: ${sid} has no reads after QC; reporting it as having no genome" >&2
        samtools faidx ${refs}
        { printf '@HD\\tVN:1.6\\tSO:coordinate\\n'; awk '{print "@SQ\\tSN:"\$1"\\tLN:"\$2}' ${refs}.fai; } | samtools view -b -o screen.bam -
    fi
    samtools index screen.bam
    samtools view -c screen.bam -F 0x900 > ${sid}.screen_total_reads.txt
    samtools view -F 0x904 -q ${smq} screen.bam \\
      | awk -F'\\t' '{c[\$3]++} END {for (k in c) print k"\\t"c[k]}' | sort -k2,2nr > ref_counts.txt
    : > ${sid}.consensus.fasta
    : > ${sid}.reference_choice.tsv
    printf 'sample\\tsegment\\treference\\tuniquely_mapped_reads\\trunner_up\\trunner_up_reads\\n' >> ${sid}.reference_choice.tsv
    for SEG in ${segs}; do
        awk -F'\\t' -v s=\$SEG '{n=split(\$1,a,"|"); if (n>=3 && toupper(a[3])==s) print}' ref_counts.txt > seg_\$SEG.txt
        BEST=\$(awk -F'\\t' 'NR==1 && \$2>0 {print \$1}' seg_\$SEG.txt)
        BESTN=\$(awk -F'\\t' 'NR==1 && \$2>0 {print \$2}' seg_\$SEG.txt)
        RU=\$(awk -F'\\t' 'NR==2 {print \$1}' seg_\$SEG.txt)
        RUN=\$(awk -F'\\t' 'NR==2 {print \$2}' seg_\$SEG.txt)
        if [ -z "\$BEST" ]; then
            printf '%s\\t%s\\t\\t0\\t\\t\\n' "${sid}" "\$SEG" >> ${sid}.reference_choice.tsv
            continue
        fi
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "${sid}" "\$SEG" "\$BEST" "\$BESTN" "\${RU:-}" "\${RUN:-}" >> ${sid}.reference_choice.tsv
        samtools faidx ${refs} "\$BEST" > ref_\$SEG.fa
        samtools faidx ref_\$SEG.fa
        minimap2 -ax ${preset} ${mx} -t ${task.cpus} ref_\$SEG.fa ${reads} | samtools sort -@2 -o \$SEG.bam -
        ${haveBed ? primerClip(sid, primers, syn) : ''}
        ${markdup ? markdupCmd : ''}
        samtools index \$SEG.bam
        # depth filters must match the mpileup that calls the variants, or the mask and the calls
        # disagree about which sites had evidence (-q 13 = mpileup's default min base quality)
        samtools depth -a -J -q ${bq} -Q 0 -d ${md} \$SEG.bam \\
          | awk -v d=${params.min_depth} '\$3<d {print \$1"\\t"\$2-1"\\t"\$2}' > mask_\$SEG.bed
        bcftools mpileup -Ou -f ref_\$SEG.fa -Q ${bq} -d ${md} -a FORMAT/AD,FORMAT/DP \$SEG.bam \\
          | bcftools call -mv --ploidy 1 -Oz -o \$SEG.vcf.gz
        bcftools index \$SEG.vcf.gz
        bcftools filter -i 'QUAL>=${cq} && INFO/DP>=${params.min_depth} && FMT/AD[0:1]/FMT/DP[0]>=${caf}' \\
          -Oz -o \$SEG.flt.vcf.gz \$SEG.vcf.gz
        bcftools index \$SEG.flt.vcf.gz
        # Sites with variant evidence that failed the filters are NOT reference: they are unresolved.
        # Mask them, so a borderline 50/50 site becomes N instead of a confident reference base.
        bcftools view -H \$SEG.vcf.gz \\
          | awk -v OFS='\\t' '{print \$1, \$2-1, \$2}' > called_\$SEG.bed
        bcftools view -H \$SEG.flt.vcf.gz \\
          | awk -v OFS='\\t' '{print \$1, \$2-1, \$2}' > passed_\$SEG.bed
        # called but not passed. comm cannot be used: it needs LEXICAL order and aborts ("not in
        # sorted order", exit 1) on numerically sorted positions such as 98, 99, 100. A set lookup
        # needs no ordering. FILENAME==ARGV[1] (not NR==FNR) so an empty passed-file still works.
        awk -F'\\t' 'FILENAME==ARGV[1] {p[\$1 FS \$3]=1; next} !((\$1 FS \$3) in p)' \\
            passed_\$SEG.bed called_\$SEG.bed > failed_\$SEG.bed
        cat mask_\$SEG.bed failed_\$SEG.bed | sort -k1,1 -k2,2n > maskall_\$SEG.bed
        bcftools mpileup -Ou -f ref_\$SEG.fa -Q ${ibq} -d ${md} -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR \$SEG.bam \\
          | bcftools call -mv -A --ploidy 1 -Ov -o \$SEG.isnv.vcf
        bcftools consensus -f ref_\$SEG.fa -m maskall_\$SEG.bed --mask-with N \$SEG.flt.vcf.gz \\
          | sed "1s/.*/>${sid}|\$SEG/" >> ${sid}.consensus.fasta
    done
    # iSNV VCF: header of the first segment plus records of all segments
    FIRST=\$(ls S.isnv.vcf L.isnv.vcf 2>/dev/null | head -n1 || true)
    if [ -n "\${FIRST:-}" ]; then
      grep '^#' "\$FIRST" > ${sid}.isnv.vcf
      for f in S.isnv.vcf L.isnv.vcf; do
        if [ -f \$f ]; then grep -v '^#' \$f >> ${sid}.isnv.vcf || test \$? -eq 1; fi
      done
    else
      : > ${sid}.isnv.vcf
    fi
    # Stats BAM: mapped reads against the chosen references only. Merging the per-segment BAMs
    # as they are would count every read twice (each contains the full read set), doubling
    # total_reads in the mapping statistics.
    SEGBAMS=""
    for SEG in ${segs}; do
      if [ -f \$SEG.bam ]; then
        samtools view -b -F 0x904 -q ${mq} \$SEG.bam > \$SEG.mapped.bam
        SEGBAMS="\$SEGBAMS \$SEG.mapped.bam"
      fi
    done
    if [ -n "\$SEGBAMS" ]; then
      samtools merge -f ${sid}.bam \$SEGBAMS
    else
      samtools view -b -f 4 screen.bam > ${sid}.bam      # nothing mapped: keep an honest empty BAM
    fi
    samtools index ${sid}.bam
    # The stats BAM holds mapped reads only, so its own flagstat reports total == mapped and every
    # sample looks ~100% mapped. The denominator is the number of primary reads that went INTO the
    # mapping (counted from the unfiltered screening BAM), written over the first flagstat line.
    SCREEN_TOTAL=\$(cat ${sid}.screen_total_reads.txt)
    samtools flagstat ${sid}.bam | sed "1s/^[0-9][0-9]* + /\${SCREEN_TOTAL} + /" > ${sid}.flagstat
    # whole-reference regions so breadth thresholds are reported per reference (mosdepth needs --by with --thresholds)
    samtools faidx ${refs}
    awk -v OFS='\\t' '{print \$1, 0, \$2, \$1}' ${refs}.fai > refs.bed
    mosdepth --by refs.bed --thresholds 1,10,100 ${sid} ${sid}.bam
    # mean depth per 100 bp window, kept only for the reference chosen per segment: the input of the DAVT coverage track
    : > ${sid}.coverage_windows.bed
    if mosdepth -n --by 100 ${sid}.win ${sid}.bam 2>/dev/null && [ -s ${sid}.win.regions.bed.gz ]; then
      cut -f3 ${sid}.reference_choice.tsv | awk 'NR>1 && \$1 != ""' > best_refs.txt
      zcat ${sid}.win.regions.bed.gz | awk -F'\\t' 'NR==FNR {b[\$1]=1; next} (\$1 in b)' best_refs.txt - > ${sid}.coverage_windows.bed || true
    fi
    gzip -f ${sid}.coverage_windows.bed
    if [ ! -s ${sid}.consensus.fasta ]; then
      # No segment could be reconstructed. Emit an explicitly empty record so the sample stays
      # visible in QC (it scores 0% complete and FAILs) and record why.
      echo ">${sid}|S" > ${sid}.consensus.fasta
      echo "${sid}\tno reference had primary-aligned reads (screen MAPQ >= ${smq})" > ${sid}.no_consensus.txt
    fi
    """
}

process SAMPLE_STATS {
    tag "$sid"
    input:
    tuple val(sid), path(flagstat), path(summary), path(thr)
    output:
    path "${sid}.mapstats.tsv", emit: table
    script:
    """
    genosuv sample-stats --sample ${sid} --flagstat ${flagstat} --mosdepth-summary ${summary} \\
        --thresholds ${thr} --out ${sid}.mapstats.tsv
    """
}

process GENOME_QC {
    publishDir "${params.outdir}/05_genome_qc", mode: 'copy'
    input:
    path fastas
    path refs
    output:
    path 'consensus_qc.tsv',  emit: qc
    path 'lineage_screen.tsv', emit: lineage
    path 'segment_presence.tsv', emit: segments
    path 'region_only.fasta', emit: regions
    path 'passed.fasta',      emit: passed
    path 'all_consensus.fasta'
    script:
    // QC thresholds and the completeness gate live in genosuv.genomes, not in this file:
    // duplicating them in inline Python is how the two drift apart.
    def qcArgs = ToolArgs.genomeQc(params)
    def linArgs = ToolArgs.lineage(params)
    """
    set -euo pipefail
    cat ${fastas} > all_consensus.fasta
    genosuv consensus-qc all_consensus.fasta --out consensus_qc.tsv \\
        --passed passed.fasta --segments-out segment_presence.tsv --region-out region_only.fasta ${qcArgs}
    if [ "${refs.name}" != 'NO_FILE' ]; then
        genosuv lineage all_consensus.fasta --refs ${refs} --out lineage_screen.tsv \\
            --consensus-qc consensus_qc.tsv ${linArgs}
    else
        # no reference panel was given: the closest-reference screen is skipped, and the table says so instead of leaving a gap
        printf 'genome\\tsegment\\tref_group\\tlineage\\tlabel_source\\tbest_ref\\tcontainment\\trunner_up_group\\tmargin\\tflag\\n' > lineage_screen.tsv
        echo "NOTE: no reference panel (--refs): the closest-reference screen was skipped" >&2
    fi
    touch passed.fasta region_only.fasta
    """
}

// Nextclade with the pathogen's own datasets, downloaded for the run (needs internet in the task).
// The datasets come from the pathogen profile (and the chosen variant); samples that cover only a target region are typed with
// that region's dataset.
process NEXTCLADE_AUTO {
    publishDir "${params.outdir}/06_nextclade", mode: 'copy'
    input:
    path fastas
    path regionfasta
    output:
    path 'nextclade_*.tsv', emit: tsv
    path 'nextclade_calls.tsv', emit: calls
    path 'nextclade_datasets.txt', emit: datasets
    path 'nextclade_*.FAILED.txt', optional: true
    script:
    def runs = Pathogen.nextcladeAutoScript(params, workflow.projectDir, regionfasta.name)
    """
    set -euo pipefail
    cat ${fastas} > all.fasta
    genosuv split-segments all.fasta --outdir .
    ${runs}
    """
}

process NEXTCLADE {
    publishDir "${params.outdir}/06_nextclade", mode: 'copy'
    input:
    path fastas
    path ds_s
    path ds_l
    output:
    path 'nextclade_*.tsv', emit: tsv
    path 'nextclade_calls.tsv', emit: calls
    script:
    // One run per segment that has a dataset: the first dataset belongs to the pathogen's first segment (S for Lassa), the
    // second to its second. A single-segment pathogen uses the first only.
    def segs = Pathogen.segments(params, workflow.projectDir)
    def runs = Pathogen.nextcladeScript(segs, [ds_s.name, ds_l.name], [ds_s, ds_l])
    """
    set -euo pipefail
    cat ${fastas} > all.fasta
    genosuv split-segments all.fasta --outdir .
    ${runs}
    """
}

process ALIGN_TREE {
    publishDir "${params.outdir}/07_phylo", mode: 'copy'
    cpus 8
    input:
    path passed
    path refs
    path context           // public context genomes (ACCESSION|context|SEG) or NO_FILE: always added to the tree, never counted as samples
    output:
    path '*.aln.fasta', emit: alignments, optional: true
    path '*.treefile', optional: true, emit: trees
    path '*.iqtree', optional: true
    path 'tree_input_status.tsv', emit: status
    script:
    // A tree is built only when enough of THIS RUN's genomes passed QC. References may be added
    // as context; they can never stand in for the samples (that produced a plausible-looking
    // phylogeny containing none of the run's samples).
        def segs = Pathogen.segmentWords(params, workflow.projectDir)  // the pathogen's segments: S L for Lassa, G for a single-segment virus
    """
    set -euo pipefail
    genosuv tree-input --genomes ${passed} --refs ${refs} --outdir . ${context.name != 'NO_FILE' ? "--context ${context}" : ''} \\
        --min-samples ${params.tree_min_samples} --max-refs ${params.tree_max_refs} \\
        ${Params.bool(params.include_refs_in_tree, false) ? '--include-refs' : '--no-include-refs'} \\
        ${Params.flag(params.require_tree, '--require-tree', false)}
    for SEG in ${segs}; do
      [ -s \$SEG.fasta ] || continue
      mafft ${ToolArgs.mafft(params)} --thread ${task.cpus} \$SEG.fasta > \$SEG.aln.fasta
      # IQ-TREE cannot build a tree from fewer than 3 sequences; say so and go on instead of failing the run
      if [ \$(grep -c '>' \$SEG.aln.fasta) -lt 3 ]; then echo "\$SEG: fewer than 3 sequences, no tree" | tee \$SEG.no_tree.txt; continue; fi
      IQ=\$(command -v iqtree2 || command -v iqtree3 || command -v iqtree)
      \$IQ -s \$SEG.aln.fasta ${ToolArgs.iqtree(params)} -T ${task.cpus} --prefix \$SEG
    done
    """
}

process CLUSTERS {
    publishDir "${params.outdir}/08_clusters", mode: 'copy'
    input:
    path alignments
    path metadata
    output:
    path 'clusters_all.tsv', emit: clusters
    path '*'
    script:
    """
    for A in ${alignments}; do
      SEG=\$(basename \$A .aln.fasta)
      genosuv cluster \$A --snps ${params.cluster_snps} --metadata ${metadata} --outdir cl_\$SEG \
        --min-overlap ${params.cluster_min_overlap} ${Params.flag(params.include_refs_in_tree, '--include-refs', false)}
    done
    python - <<'PY'
import csv, glob
rows = []
for f in sorted(glob.glob('cl_*/clusters.tsv')):
    seg = f.split('/')[0][3:]
    for r in csv.DictReader(open(f), delimiter='\\t'):
        rows.append({'genome': r['genome'], 'cluster': seg + '_' + r['cluster']})
with open('clusters_all.tsv', 'w') as fh:
    fh.write('genome\\tcluster\\n')
    for r in rows: fh.write(r['genome'] + '\\t' + r['cluster'] + '\\n')
PY
    """
}

process ASSAYS {
    publishDir "${params.outdir}/09_assays", mode: 'copy'
    input:
    path fastas
    path assays
    output:
    path 'assay_summary.tsv', emit: summary
    path 'assay_oligo_mismatches.tsv'
    script:
    """
    cat ${fastas} > all.fasta
    genosuv assays all.fasta --assays ${assays} --outdir .
    """
}

process GPC {
    publishDir "${params.outdir}/10_gpc", mode: 'copy'
    input:
    path fastas
    path ref
    path epitopes
    output:
    path 'gpc_*', emit: files
    script:
    def ep = epitopes.name != 'NO_FILE' ? "--epitopes ${epitopes}" : ''
    def rp = ref.name != 'NO_FILE' ? "--ref-protein ${ref}" : ''          // none given: the gene of interest in the pathogen profile
    """
    cat ${fastas} > all.fasta
    genosuv gpc all.fasta ${rp} ${ep} --outdir .
    for f in gpc_*; do :; done
    """
}

process SUMMARIZE {
    publishDir "${params.outdir}/11_summary", mode: 'copy'
    input:
    path metadata
    path crosswalk
    path cqc
    path lineage
    path assay
    path clusters
    path mapstats
    path nextclade
    output:
    path 'sample_table.tsv', emit: table
    path 'mapstats_all.tsv', emit: mapstats
    script:
    def asy = assay.name != 'NO_FILE' ? "--assay-summary ${assay}" : ''
    def ncl = nextclade.name != 'NO_FILE' ? "--nextclade ${nextclade}" : ''
    def cl  = clusters.name != 'NO_FILE' ? "--clusters ${clusters}" : ''
    """
    python - <<'PY'
import csv
rows = []
hdr = None
import glob
for f in sorted(glob.glob('*.mapstats.tsv')):
    r = list(csv.DictReader(open(f), delimiter='\\t'))
    rows += r
keys = list(dict.fromkeys(k for r in rows for k in r))
with open('mapstats_all.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=keys, delimiter='\\t'); w.writeheader(); w.writerows(rows)
PY
    genosuv summarize --metadata ${metadata} --crosswalk ${crosswalk} --consensus-qc ${cqc} --lineage ${lineage} \\
        ${asy} ${ncl} ${cl} --mapstats mapstats_all.tsv --run-id ${params.run_id} --out sample_table.tsv
    """
}

process SURVEILLANCE {
    publishDir "${params.outdir}/12_surveillance", mode: 'copy'
    input:
    path table
    output:
    path '*.tsv'
    script:
    """
    genosuv surveillance ${table} --outdir .
    """
}

process REPORT {
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path table
    output:
    path 'genosuv_report.html'
    script:
    """
    genosuv report ${table} --out genosuv_report.html --run-id ${params.run_id}
    """
}

process EXPORT {
    // Two folders on purpose. release/ holds what is built from the anonymised public release
    // (aliases, month-level dates, state-level places). restricted/ holds files that carry lab ids and
    // exact dates and belong inside the system that already holds the case. Publishing them side by side
    // made it easy to hand the wrong folder to someone.
    publishDir "${params.outdir}/13_exports/release", mode: 'copy', pattern: 'public_release_metadata.csv'
    publishDir "${params.outdir}/13_exports/release", mode: 'copy', pattern: 'submission/*'
    publishDir "${params.outdir}/13_exports/restricted", mode: 'copy', pattern: 'surveillance_linelist.csv'
    publishDir "${params.outdir}/13_exports/restricted", mode: 'copy', pattern: 'integration/*'
    input:
    path table
    path saltfile
    output:
    path '*.csv'
    path 'submission/*', optional: true
    path 'integration/*', optional: true
    script:
    // Prefer --salt_file: the file is staged into the task and only its name appears in .command.sh.
    // A salt given as --salt is quoted for the shell but still lands in .command.sh and in Nextflow's reports.
    def haveFile = saltfile.name != 'NO_FILE'
    def salt = haveFile ? "--salt-file ${saltfile}" : (params.salt ? "--salt ${shellQuote(params.salt.toString())}" : '')
    // Repository and surveillance exports are produced only when the operator has stated that
    // the governance for them is in place. The default is to produce neither: a submission
    // table that appears without anyone having agreed to publish is an invitation to upload it.
    def wantRelease = Params.bool(params.confirm_release, false) && (haveFile || params.salt)
    def wantSormas = Params.bool(params.confirm_internal, false) && params.sormas_lab
    // each opt-in export is allowed to fail on its own (for example k-anonymity withholding every row)
    // without discarding the main export; the failure is written next to where the output would be
    def submission = wantRelease
        ? "mkdir -p submission\n" +
          "    for SYS in genbank pathoplexus; do\n" +
          "      if ! genosuv integration-export ${table} --system \$SYS --outdir submission " +
          "${salt} --k ${params.k_anonymity} --confirm-release > submission/\$SYS.log 2>&1; then\n" +
          "        echo \"\$SYS export refused or failed; see \$SYS.log\" > submission/\$SYS.FAILED.txt\n" +
          "      fi\n    done"
        : "echo 'repository submission tables not produced: confirm_release (and salt) were not given'"
    def sormas = wantSormas
        ? "mkdir -p integration\n" +
          "    if ! genosuv integration-export ${table} --system sormas --outdir integration " +
          "--lab ${shellQuote(params.sormas_lab.toString())} --confirm-internal > integration/sormas.log 2>&1; then\n" +
          "      echo 'SORMAS export refused or failed; see sormas.log' > integration/sormas.FAILED.txt\n    fi"
        : "echo 'SORMAS export not produced: confirm_internal and sormas_lab were not given'"
    """
    set -euo pipefail
    genosuv export ${table} --outdir . ${salt} --geo ${params.geo_level}
    ${submission}
    ${sormas}
    """
}


process MULTIQC {
    publishDir "${params.outdir}/02_qc", mode: 'copy'
    input:
    path jsons
    output:
    path 'multiqc_report.html'
    script:
    """
    multiqc . -n multiqc_report.html
    """
}
