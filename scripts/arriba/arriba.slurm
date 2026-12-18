#!/bin/bash
#SBATCH --account=def-rallard
#SBATCH --time=09:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=256G
#SBATCH --job-name=arriba
#SBATCH --output=slurm-arriba_%j.out


cpu=64
module load star/2.7.11b samtools r


# -----------------------------------------------------------------------------

read gtf < <(jq -r '.general.gtf' ../../data/input/configs.json)

read samples_csv outdir star_index fasta arriba < <(
  jq -r '.arriba | [.samples_csv, .arriba_outdir, .star_index, .fasta, .arriba] | @tsv' ../../data/input/configs.json
)

blacklist=$arriba/database/blacklist_hg38_GRCh38_v2.5.1.tsv.gz
known_fusions=$arriba/database/known_fusions_hg38_GRCh38_v2.5.1.tsv.gz
protein_domains=$arriba/database/protein_domains_hg38_GRCh38_v2.5.1.gff3
cytobands=$arriba/database/cytobands_hg38_GRCh38_v2.5.1.tsv

# -----------------------------------------------------------------------------

# arriba.R runs arriba.sh (STAR + Arriba of every sample), then the cohort-wide steps
Rscript arriba.R "$cpu" "$samples_csv" "$outdir" \
  "$star_index" "$fasta" "$gtf" "$arriba" "$blacklist" "$known_fusions" "$protein_domains" "$cytobands" \
  || { echo "arriba.R reported errors" >&2; exit 1; }

echo "Done arriba"
