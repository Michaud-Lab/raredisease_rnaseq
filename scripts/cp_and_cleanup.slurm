#!/bin/bash

#SBATCH --time=01:00:00
#SBATCH --mem=32G
#SBATCH --account=def-rallard
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --job-name=cp_and_cleanup

# Consolidate every step's outputs into data/ and zip it for transfer.
# Run after featureCounts, OUTRIDER, FRASER, consensus, ASE (and arriba, if used) are done.
#
# cp_and_cleanup.R resolves the project root (params$workdir) and rnaseq_helper_functions.R
# relative to the current directory, so this must be submitted from the scripts/ directory,
# like the other step scripts (which use relative paths to configs.json):
#   cd scripts && sbatch cp_and_cleanup.slurm

module load r

Rscript cp_and_cleanup.R
