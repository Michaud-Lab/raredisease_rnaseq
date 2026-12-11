#!/bin/bash

#SBATCH --time=00:59:00
#SBATCH --mem=200G
#SBATCH --account=def-rallard
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32

cpu=30
module load subread/2.0.6
module load r


#read configs.json
read workdir rnasplice_bamdir gtf candidate_genes< <(
  jq -r '.general | [.workdir, .rnasplice_bamdir, .gtf, .candidate_genes] | @tsv' ../../data/input/configs.json
)

read fc_exons fc_genes gtf_out gtf_MANE ens_gene masterlog  < <(
  jq -r '.featureCounts | [.fc_exons, .fc_genes, .gtf_out, .gtf_MANE, .ens_gene, .masterlog] | @tsv' ../../data/input/configs.json
)

read scratchdir < <(jq -r '.arriba.arriba_outdir' ../../data/input/configs.json)

#run
./featureCounts.sh $cpu $gtf $gtf_out "$rnasplice_bamdir" $workdir $gtf_MANE $ens_gene $masterlog $fc_exons $fc_genes $candidate_genes $scratchdir
#echo $cpu $gtf $gtf_out "$rnasplice_bamdir" $workdir $gtf_MANE $ens_gene $masterlog $fc_exons $fc_genes $candidate_genes
#echo 'Done featureCounts.sh'

