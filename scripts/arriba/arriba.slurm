#!/bin/bash
#SBATCH --account=def-rallard
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=80G
#SBATCH --job-name=arriba
#SBATCH --output=slurm-arriba_%A_%a.out
#SBATCH --array=1-61 
# Fusion calling with Arriba, one array task per sample.
# Re-aligns the raw FASTQs with STAR + chimeric detection (the rnasplice BAMs have none).
#   arriba.sh      STAR + Arriba + high-confidence filter + samtools sort/index,
#                  then calls arriba_draw.R (fusion plots via Arriba's draw_fusions.R)
#
# Usage (N = number of samples in the CSV, i.e. lines minus the header):
#   sbatch --array=1-N scripts/arriba/arriba.slurm
# Array task 1 also submits arriba_merge.slurm, which waits for the whole array (afterany, so even if some
# tasks fail) and then builds the cohort-wide fusions_filtered.tsv.
#
# Edit the paths below, or export them before sbatch.

cpu=${SLURM_CPUS_PER_TASK:-16}
module load star/2.7.11b samtools r

# SLURM runs a copy of this script, so locate the helper scripts from the submit dir
scriptsdir=${ARRIBA_SCRIPTS:-${SLURM_SUBMIT_DIR:-.}}

# ---- paths (adjust) ---------------------------------------------------------
samples_csv=${SAMPLES_CSV:-/project/def-rallard/COMMUN/PAX_raredisease_rnaseq/data/input/nextflow/nextflow_samples.csv}
outdir=${ARRIBA_OUT:-/home/renaut/scratch/arriba/}
star_index=/home/renaut/scratch/reference/Homo_sapiens/StarIndex/2.7.11bPrimary
fasta=/home/renaut/scratch/reference/Homo_sapiens/Homo_sapiens.GRCh38.dna.primary_assembly.fa
gtf=/home/renaut/scratch/reference/Homo_sapiens/Homo_sapiens.GRCh38.114.gtf
# Arriba install dir (contains the `arriba` binary, draw_fusions.R and database/), e.g. from
# https://github.com/suhrig/arriba/releases. The database files are versioned and
# must match GRCh38 (hg38/GRCh38 variants), so check the filenames below.
arriba_dir=${ARRIBA_DIR:-/home/renaut/scratch/software/arriba}
blacklist=$arriba_dir/database/blacklist_hg38_GRCh38_v2.5.1.tsv.gz
known_fusions=$arriba_dir/database/known_fusions_hg38_GRCh38_v2.5.1.tsv.gz
protein_domains=$arriba_dir/database/protein_domains_hg38_GRCh38_v2.5.1.gff3
cytobands=$arriba_dir/database/cytobands_hg38_GRCh38_v2.5.1.tsv
# -----------------------------------------------------------------------------

# Sample line = array index + 1 (skip header). Columns: sample,fastq_1,fastq_2,...
IFS=, read -r sample fq1 fq2 _ < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$samples_csv")
[ -n "$sample" ] || { echo "No sample for array index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

sdir=$outdir/output_arriba_$sample

# Task 1 queues the merge job (cohort-wide fusions_filtered.tsv) to start once every task of this array has ended
if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then
  sbatch --dependency=afterany:"$SLURM_ARRAY_JOB_ID" --export=ALL,ARRIBA_SCRIPTS="$scriptsdir",ARRIBA_OUT="$outdir" \
    "$scriptsdir/arriba_merge.slurm" \
    || echo "Could not submit arriba_merge.slurm; run it manually after the array" >&2
fi

bash "$scriptsdir/arriba.sh" "$cpu" "$sample" "$fq1" "$fq2" "$sdir" \
  "$star_index" "$fasta" "$gtf" "$arriba_dir" "$blacklist" "$known_fusions" "$protein_domains" "$cytobands" \
  || { echo "arriba.sh failed for $sample" >&2; exit 1; }

echo "Done $sample"
