#!/usr/bin/env bash
# Reference-style consensus workflow used in the first real comparison (docs/BENCHMARKING.md). NOT a named pipeline.
#   fastp -> minimap2 (sr) -> [samtools ampliconclip] -> samtools depth mask -> bcftools mpileup/call/filter/consensus
# It is written to differ from GenoSuv's MAP_CONSENSUS in reads kept (MAPQ >= 20), and to share the same depth gate (min depth 10),
# so a high concordance with GenoSuv is expected and says little: both use minimap2 and bcftools.
#
# usage: run_benchmark_wsl.sh SAMPLE R1 R2 REF.fasta SEGMENT OUTDIR [PRIMER.bed]
#   REF.fasta  one reference sequence for this segment (indexed here with samtools faidx)
#   SEGMENT    label written into the consensus header: >SAMPLE|SEGMENT (the same header GenoSuv writes)
# Needs on PATH: fastp minimap2 samtools bcftools. Appends the consensus to OUTDIR/SAMPLE.consensus.fasta and the VCF to OUTDIR/SAMPLE.SEGMENT.vcf.gz.
set -euo pipefail
SID=$1; R1=$2; R2=$3; REF=$4; SEG=$5; OUT=$6; BED=${7:-}
MINDEPTH=${MINDEPTH:-10}; CALLQ=${CALLQ:-30}; AF=${AF:-0.5}; MAPQ=${MAPQ:-20}; BQ=${BQ:-13}; T=${THREADS:-4}
mkdir -p "$OUT"; W=$(mktemp -d "$OUT/.work.XXXXXX"); trap 'rm -rf "$W"' EXIT
cp "$REF" "$W/ref.fa"; samtools faidx "$W/ref.fa"; CONTIG=$(cut -f1 "$W/ref.fa.fai" | head -n1)
fastp -i "$R1" -I "$R2" -o "$W/c1.fq.gz" -O "$W/c2.fq.gz" -q 20 -u 40 -l 50 -n 5 --cut_tail --cut_window_size 4 --cut_mean_quality 20 \
      --detect_adapter_for_pe --thread "$T" -j "$OUT/$SID.fastp.json" -h /dev/null 2> "$W/fastp.log"
minimap2 -ax sr -t "$T" "$W/ref.fa" "$W/c1.fq.gz" "$W/c2.fq.gz" 2> "$W/mm2.log" | samtools sort -@2 -o "$W/all.bam" -
if [ -n "$BED" ]; then
  awk -F'\t' -v c="$CONTIG" 'BEGIN{OFS="\t"}{$1=c; print}' "$BED" > "$W/p.bed"
  samtools ampliconclip --soft-clip --both-ends -b "$W/p.bed" -o "$W/clip.bam" "$W/all.bam"; samtools sort -@2 -o "$W/all.bam" "$W/clip.bam"
fi
samtools view -b -F 0x904 -q "$MAPQ" "$W/all.bam" > "$W/q.bam"; samtools index "$W/q.bam"
samtools depth -a -J -q "$BQ" -Q 0 "$W/q.bam" | awk -v d="$MINDEPTH" '$3<d {print $1"\t"$2-1"\t"$2}' > "$W/mask.bed"
bcftools mpileup -Ou -f "$W/ref.fa" -Q "$BQ" -d 10000 -a FORMAT/AD,FORMAT/DP "$W/q.bam" | bcftools call -mv --ploidy 1 -Oz -o "$W/raw.vcf.gz"
bcftools index "$W/raw.vcf.gz"
bcftools filter -i "QUAL>=$CALLQ && INFO/DP>=$MINDEPTH && FMT/AD[0:1]/FMT/DP[0]>=$AF" -Oz -o "$OUT/$SID.$SEG.vcf.gz" "$W/raw.vcf.gz"
bcftools index "$OUT/$SID.$SEG.vcf.gz"
bcftools consensus -f "$W/ref.fa" -m "$W/mask.bed" --mask-with N "$OUT/$SID.$SEG.vcf.gz" | sed "1s/.*/>$SID|$SEG/" >> "$OUT/$SID.consensus.fasta"
echo "$SID $SEG done"
