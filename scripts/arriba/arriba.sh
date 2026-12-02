#!/bin/bash
# Align one sample with STAR (chimeric detection), call fusions with Arriba,
# keep only high-confidence events, sort/index the BAM, then draw fusion plots (arriba_draw.R).
# Called by arriba.slurm. Requires STAR, samtools and Rscript on PATH.
#
# Usage: arriba.sh cpu sample fq1 fq2 sdir star_index fasta gtf arriba_dir blacklist known_fusions protein_domains cytobands

set -euo pipefail

if [ "$#" -ne 13 ]; then
  echo "Usage: $0 cpu sample fq1 fq2 sdir star_index fasta gtf arriba_dir blacklist known_fusions protein_domains cytobands" >&2
  exit 1
fi

cpu=$1
sample=$2
fq1=$3
fq2=$4
sdir=$5
star_index=$6
fasta=$7
gtf=$8
arriba_dir=$9
blacklist=${10}
known_fusions=${11}
protein_domains=${12}
cytobands=${13}

# arriba_draw.R lives next to this script
scriptdir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

mkdir -p "$sdir"
echo "Sample: $sample"

# STAR + Arriba, the high-confidence filter and samtools only run if the sorted BAM is missing
if [ ! -f "$sdir/Aligned.sortedByCoord.out.bam" ]; then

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
      -p "$protein_domains"

  # Keep only high-confidence events: the header plus rows whose confidence is "high".
  # The column is found by name, so it doesn't depend on its position.
  awk -F'\t' -v OFS='\t' 'NR==1 { for (i=1;i<=NF;i++) if ($i=="confidence") c=i; print; next }
                           $c == "high"' "$sdir/fusions_${sample}.tsv" > "$sdir/fusions_filtered_${sample}.tsv"

  # Sorted/indexed BAM (needed for the Arriba plots and IGV), then drop the unsorted one
  samtools sort -@ "$cpu" -o "$sdir/Aligned.sortedByCoord.out.bam.partial" "$sdir/Aligned.out.bam"
  mv "$sdir/Aligned.sortedByCoord.out.bam.partial" "$sdir/Aligned.sortedByCoord.out.bam"
  samtools index "$sdir/Aligned.sortedByCoord.out.bam"
  rm "$sdir/Aligned.out.bam"
else
  echo "$sdir/Aligned.sortedByCoord.out.bam exists; skipping STAR, awk and samtools."
fi


# Fusion plots (skipped by the R script if no fusions remain after filtering)
Rscript "$scriptdir/arriba_draw.R" "$sdir" "$gtf" "$arriba_dir" "$cytobands" "$protein_domains" "$sample"

echo "Done arriba.sh for $sample"
