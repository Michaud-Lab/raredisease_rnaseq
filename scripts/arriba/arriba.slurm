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
# Edit the paths in data/input/configs.json.

cpu=${SLURM_CPUS_PER_TASK:-16}
module load star/2.7.11b samtools r

# SLURM runs a copy of this script, so locate the helper scripts from the submit dir
scriptsdir=${ARRIBA_SCRIPTS:-${SLURM_SUBMIT_DIR:-.}}

# ---- paths (adjust) ---------------------------------------------------------
# read paths from configs.json (no env-var overrides)
configs=$scriptsdir/../../data/input/configs.json
read gtf < <(jq -r '.general.gtf' "$configs")
read samples_csv outdir star_index fasta arriba < <(
  jq -r '.arriba | [.samples_csv, .arriba_outdir, .star_index, .fasta, .arriba] | @tsv' "$configs"
)

# Arriba install dir (contains the `arriba` binary, draw_fusions.R and database/), e.g. from
# https://github.com/suhrig/arriba/releases. The database files are versioned and
# must match GRCh38 (hg38/GRCh38 variants), so check the filenames below.

blacklist=$arriba/database/blacklist_hg38_GRCh38_v2.5.1.tsv.gz
known_fusions=$arriba/database/known_fusions_hg38_GRCh38_v2.5.1.tsv.gz
protein_domains=$arriba/database/protein_domains_hg38_GRCh38_v2.5.1.gff3
cytobands=$arriba/database/cytobands_hg38_GRCh38_v2.5.1.tsv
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
  "$star_index" "$fasta" "$gtf" "$arriba" "$blacklist" "$known_fusions" "$protein_domains" "$cytobands" \
  || { echo "arriba.sh failed for $sample" >&2; exit 1; }

echo "Done $sample"
