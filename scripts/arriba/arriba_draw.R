#!/usr/bin/env Rscript
# Draw fusion plots for one sample with Arriba's draw_fusions.R.
# Called by arriba.slurm after arriba.sh. Uses the filtered fusions (high confidence only).
#
# Usage: Rscript arriba_draw.R sdir gtf arriba_dir cytobands protein_domains sample

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop("Usage: Rscript arriba_draw.R sdir gtf arriba_dir cytobands protein_domains sample")
}
sdir            <- args[1]
gtf             <- args[2]
arriba_dir      <- args[3]
cytobands       <- args[4]
protein_domains <- args[5]
sample          <- args[6]

fusions <- file.path(sdir, paste0("fusions_filtered_", sample, ".tsv"))
bam     <- file.path(sdir, "Aligned.sortedByCoord.out.bam")
pdf_out <- file.path(sdir, paste0("fusions_", sample, ".pdf"))

# draw_fusions.R fails on an empty table, so skip samples with no fusions left after filtering
if (!file.exists(fusions) || length(readLines(fusions)) < 2) {
  message("No fusions in ", fusions, "; nothing to plot.")
  quit(status = 0)
}

status <- system2(
  "Rscript",
  c(file.path(arriba_dir, "draw_fusions.R"),
    paste0("--annotation=",     gtf),
    paste0("--fusions=",        fusions),
    paste0("--output=",         pdf_out),
    paste0("--alignments=",     bam),
    paste0("--cytobands=",      cytobands),
    paste0("--proteinDomains=", protein_domains))
)
if (status != 0) stop("draw_fusions.R failed with exit status ", status)
message("Wrote ", pdf_out)
