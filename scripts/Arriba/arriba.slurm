#!/bin/bash
#SBATCH --account=def-rallard
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --job-name=arriba
#SBATCH --output=arriba_%A_%a.out
# Fusion calling with Arriba, one array task per sample.
# Re-aligns the raw FASTQs with STAR + chimeric detection (the rnasplice BAMs have none).
#
# Usage (N = number of samples in the CSV, i.e. lines minus the header):
#   sbatch --array=1-N scripts/Arriba/arriba.slurm
#
# Edit the paths below, or export them before sbatch.

cpu=${SLURM_CPUS_PER_TASK:-16}
module load star/2.7.11b samtools
module load r

# ---- paths (adjust) ---------------------------------------------------------
samples_csv=${SAMPLES_CSV:-/project/def-rallard/COMMUN/PAX_raredisease_rnaseq/data/input/nextflow_samples.csv}
outdir=${ARRIBA_OUT:-/project/def-rallard/COMMUN/PAX_raredisease_rnaseq/arriba}
star_index=/home/renaut/scratch/reference/Homo_sapiens/StarIndex/2.7.11bPrimary
fasta=/home/renaut/scratch/reference/Homo_sapiens/Homo_sapiens.GRCh38.dna.primary_assembly.fa
gtf=/home/renaut/scratch/reference/Homo_sapiens/Homo_sapiens.GRCh38.114.gtf
# Arriba install dir (contains the `arriba` binary and database/), e.g. from
# https://github.com/suhrig/arriba/releases. The database files are versioned,
# and must match GRCh38 (hg38/GRCh38 variants), so check the filenames below.
arriba_dir=${ARRIBA_DIR:-/home/renaut/scratch/software/arriba}
blacklist=$arriba_dir/database/blacklist_hg38_GRCh38_v2.4.0.tsv.gz
known_fusions=$arriba_dir/database/known_fusions_hg38_GRCh38_v2.4.0.tsv.gz
protein_domains=$arriba_dir/database/protein_domains_hg38_GRCh38_v2.4.0.gff3
# -----------------------------------------------------------------------------

# Sample line = array index + 1 (skip header). Columns: sample,fastq_1,fastq_2,...
IFS=, read -r sample fq1 fq2 _ < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$samples_csv")
[ -n "$sample" ] || { echo "No sample for array index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

sdir=$outdir/$sample
mkdir -p "$sdir"
echo "Sample: $sample"

# STAR with Arriba's recommended chimeric settings; BAM is streamed into Arriba.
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
    -o "$sdir/fusions.tsv" \
    -O "$sdir/fusions.discarded.tsv" \
    -a "$fasta" \
    -g "$gtf" \
    -b "$blacklist" \
    -k "$known_fusions" \
    -t "$known_fusions" \
    -p "$protein_domains"

# Sorted/indexed BAM (needed for the Arriba plots and IGV), then drop the unsorted one
samtools sort -@ "$cpu" -o "$sdir/Aligned.sortedByCoord.out.bam" "$sdir/Aligned.out.bam" \
  && samtools index "$sdir/Aligned.sortedByCoord.out.bam" \
  && rm "$sdir/Aligned.out.bam"

# Optional: fusion plots (needs R with GenomicAlignments, circlize)
# "$arriba_dir/draw_fusions.R" --annotation="$gtf" --fusions="$sdir/fusions.tsv" \
#   --output="$sdir/fusions.pdf" --alignments="$sdir/Aligned.sortedByCoord.out.bam" \
#   --cytobands="$arriba_dir/database/cytobands_hg38_GRCh38_v2.4.0.tsv" \
#   --proteinDomains="$protein_domains"

echo "Done $sample"
