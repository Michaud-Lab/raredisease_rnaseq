#!/bin/bash
#SBATCH --account=def-rallard
#SBATCH --time=00:10:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --job-name=arriba_merge
#SBATCH --output=slurm-arriba_merge_%j.out
# Build the cohort-wide fusions_filtered.tsv once all the arriba array tasks are done.
# Submitted automatically by array task 1 of arriba.slurm, with --dependency=afterany:<array jobid>
# (afterany: the table is built from the samples that finished, even if some tasks failed).
# To run it by hand after an array:
#   sbatch --dependency=afterany:<array jobid> scripts/arriba/arriba_merge.slurm

module load r

scriptsdir=${ARRIBA_SCRIPTS:-${SLURM_SUBMIT_DIR:-.}}   # folder holding arriba_merge.R (same as arriba.slurm)
# read configs.json (ARRIBA_OUT still overrides)
read outdir < <(jq -r '.arriba.arriba_outdir' "$scriptsdir/../../data/input/configs.json")

Rscript "$scriptsdir/arriba_merge.R" "$outdir"
