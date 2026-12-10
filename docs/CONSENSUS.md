# IUPAC consensus and duplicate marking (opt-in)

Both features are off by default. The workflow's own consensus (majority rule, unresolved sites N) is unchanged.

## `genosuv consensus-iupac`

    genosuv consensus-iupac sample.mpileup --outdir out          # or a VCF with FORMAT/AD
    genosuv consensus-iupac --validate                           # simulated-read sensitivity / false positives

Per position: total depth below `--min-depth` (default 10) gives N. Otherwise the major allele is kept and every other allele with
frequency >= `--min-maf` (default 0.2) and >= `--min-minor-depth` reads (default 5) is added. Two or three bases give R Y S W K M or
B D H V. Four bases, or a deletion mixed with a base, give N. A lone deletion is written `-`. Positions with no input line are N.
The reference base is never written for an unresolved site.

Limits: the defaults are not validated cutoffs. Validation is on simulation only (independent uniform errors, no mapping error, strand
bias or amplicon dropout). The VCF reader counts SNV alleles only; indel alleles are tallied in the notes and skipped. The command is not
part of the Nextflow workflow. Settings `iupac_min_maf` and `iupac_min_minor_depth` are declared for the settings page only.

## `mark_duplicates`

Default false. When true, MAP_CONSENSUS runs, per segment BAM: `samtools sort -n`, `samtools fixmate -m`, `samtools sort`,
`samtools markdup -s -f stats` (fixmate needs name-sorted input; markdup needs coordinate-sorted input that went through `fixmate -m`,
per the samtools manuals). Duplicates are marked, not removed.

Do not use it on amplicon data: reads from one amplicon share start and end by design, so position-based marking flags most of them.
The run refuses when `primer_bed` is set unless `mark_duplicates_amplicon_override=true`.

Not run in real Nextflow. Unverified: behaviour of `fixmate -m` and `markdup` on single-end reads, and that bcftools/samtools depth skip
flag 0x400 by default in the installed versions (recalled, not read from the manuals here).
