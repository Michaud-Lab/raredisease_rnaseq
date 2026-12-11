#!/bin/bash
#SBATCH --account=def-rallard
#SBATCH --time=00:30:00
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

module load r samtools

scriptsdir=${ARRIBA_SCRIPTS:-${SLURM_SUBMIT_DIR:-.}}   # folder holding arriba_merge.R (same as arriba.slurm)
# read configs.json (ARRIBA_OUT still overrides)
read outdir < <(jq -r '.arriba.arriba_outdir' "$scriptsdir/../../data/input/configs.json")

Rscript "$scriptsdir/arriba_merge.R" "$outdir"

# Subset each sample's BAM around the two breakpoints of every fusion in fusions_filtered.tsv:
# one BAM (+ index) per breakpoint, in $outdir/breakpoint_bams/<sample>_<gene1>_<gene2>_bp1.bam and _bp2.bam.
# BREAKPOINT_WINDOW = bases kept on each side of the breakpoint (default 1000).
window=${BREAKPOINT_WINDOW:-1000}
fus=$outdir/fusions_filtered.tsv
bpdir=$outdir/breakpoint_bams
if [ -s "$fus" ]; then
  mkdir -p "$bpdir"
  # columns are found by header name: sample, gene1, gene2, breakpoint1, breakpoint2 (breakpoint = chr:pos)
  awk -F'\t' -v OFS='\t' 'NR==1 { for (i=1;i<=NF;i++) c[$i]=i; next }
       { print $c["sample"], $c["gene1"], $c["gene2"], $c["breakpoint1"], $c["breakpoint2"] }' "$fus" |
  while IFS=$'\t' read -r sample gene1 gene2 bp1 bp2; do
    bam=$outdir/output_arriba_$sample/Aligned.sortedByCoord.out.bam
    [ -f "$bam" ] || { echo "No BAM for $sample, skipping" >&2; continue; }
    tag=$(printf '%s_%s_%s' "$sample" "$gene1" "$gene2" | tr -c 'A-Za-z0-9._\n-' '_')   # safe filename
    for n in 1 2; do
      bp=bp$n; bp=${!bp}
      chr=${bp%%:*}; pos=${bp##*:}
      start=$(( pos > window ? pos - window : 1 )); end=$(( pos + window ))
      out=$bpdir/${tag}_bp$n.bam
      samtools view -b -o "$out" "$bam" "$chr:$start-$end" && samtools index "$out" \
        || echo "samtools failed for $sample bp$n ($chr:$start-$end)" >&2
    done
  done
else
  echo "$fus missing or empty; no breakpoint BAMs made" >&2
fi
