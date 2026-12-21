#!/bin/bash
# For each sample of the samples CSV (sequentially): align with STAR (chimeric detection), call fusions with Arriba and
# sort/index the BAM. Exits with status 1 if any sample failed (the other samples are still processed).
# Called by arriba.R (system()), which then does the cohort-wide steps. Requires STAR and samtools on PATH.
#
# Usage: arriba.sh cpu samples_csv outdir star_index fasta gtf arriba_dir blacklist known_fusions protein_domains

set -uo pipefail

if [ "$#" -ne 10 ]; then
  echo "Usage: $0 cpu samples_csv outdir star_index fasta gtf arriba_dir blacklist known_fusions protein_domains" >&2
  exit 1
fi

cpu=$1
samples_csv=$2
outdir=$3
star_index=$4
fasta=$5
gtf=$6
arriba_dir=$7
blacklist=$8
known_fusions=$9
protein_domains=${10}

mkdir -p "$outdir"

# STAR + Arriba + samtools for one sample; returns non-zero as soon as a step fails (no `set -e`: it is ignored in a
# function called from an `if`, so every step is checked explicitly). Returns 0 = done, 1 = failed, 2 = skipped.
run_sample() {
  local sample=$1 fq1=$2 fq2=$3
  local sdir=$outdir/output_arriba_$sample
  mkdir -p "$sdir" || return 1

  # STAR, Arriba and samtools only run if the sorted BAM is missing
  if [ -f "$sdir/Aligned.sortedByCoord.out.bam" ]; then
    return 2
  fi

  # STAR with Arriba's recommended chimeric settings; the BAM is streamed into Arriba.
  # --chimOutType WithinBAM: chimeric alignments go in the main BAM (what Arriba reads).
  STAR \
    --runThreadN "$cpu" \
    --genomeDir "$star_index" \
    --genomeLoad NoSharedMemory \
    --readFilesIn "$fq1" "$fq2" \
    --readFilesCommand zcat \
    --outStd BAM_Unsorted \
    --outSAMtype BAM Unsorted \
    --outSAMunmapped Within \
    --outBAMcompression 0 \
    --outFilterMultimapNmax 50 \
    --peOverlapNbasesMin 10 \
    --alignSplicedMateMapLminOverLmate 0.5 \
    --alignSJstitchMismatchNmax 5 -1 5 5 \
    --chimSegmentMin 10 \
    --chimOutType WithinBAM HardClip \
    --chimJunctionOverhangMin 10 \
    --chimScoreDropMax 30 \
    --chimScoreJunctionNonGTAG 0 \
    --chimScoreSeparation 1 \
    --chimSegmentReadGapMax 3 \
    --chimMultimapNmax 50 \
    --outFileNamePrefix "$sdir/" \
  | tee "$sdir/Aligned.out.bam" \
  | "$arriba_dir/arriba" \
      -x /dev/stdin \
      -o "$sdir/fusions_${sample}.tsv" \
      -O "$sdir/fusions_discarded_${sample}.tsv" \
      -a "$fasta" \
      -g "$gtf" \
      -b "$blacklist" \
      -k "$known_fusions" \
      -t "$known_fusions" \
      -p "$protein_domains" \
  || { rm -f "$sdir/fusions_${sample}.tsv" "$sdir/fusions_discarded_${sample}.tsv"; return 1; }   # no partial table for arriba.R

  # Sorted/indexed BAM (needed for the Arriba plots, the breakpoint BAMs and IGV), then drop the unsorted one
  samtools sort -@ "$cpu" -o "$sdir/Aligned.sortedByCoord.out.bam.partial" "$sdir/Aligned.out.bam" || return 1
  mv "$sdir/Aligned.sortedByCoord.out.bam.partial" "$sdir/Aligned.sortedByCoord.out.bam" || return 1
  samtools index "$sdir/Aligned.sortedByCoord.out.bam" || return 1
  rm "$sdir/Aligned.out.bam"
}

# Timestamp such as 2026-12-09 07:34
now() { date '+%Y-%m-%d %H:%M'; }

# Samples CSV: header, then sample,fastq_1,fastq_2,... (read on fd 3 so STAR/Arriba cannot consume it from stdin)
failed=0
while IFS=, read -r -u 3 sample fq1 fq2 _; do
  [ -n "$sample" ] || continue
  run_sample "$sample" "$fq1" "$fq2"
  case $? in
    0) echo "Done sample $sample ~~~ Time is: $(now)" ;;
    2) echo "Sample ~~~ $sample already exists ~~~ Time is: $(now)" ;;
    *) echo "Sample $sample failed ~~~ Time is: $(now)" >&2; failed=$((failed + 1)) ;;
  esac
done 3< <(tail -n +2 "$samples_csv")

[ "$failed" -eq 0 ] || exit 1
