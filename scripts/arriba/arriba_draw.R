#!/usr/bin/env Rscript
# Draw fusion plots for one sample with Arriba's draw_fusions.R, one PDF per fusion (row).
# Called by arriba.slurm after arriba.sh. Uses the filtered fusions (high confidence only).
# Output: <sdir>/fusions_<sample>_<row>_<gene1>_<gene2>.pdf
# The cohort-wide fusions_filtered.tsv is built once, after the whole array, by arriba_merge.R.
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

# draw_fusions.R fails on an empty table, so skip samples with no fusions left after filtering
lines <- if (file.exists(fusions)) readLines(fusions) else character(0)
lines <- lines[nzchar(lines)]
if (length(lines) < 2) {
  message("No fusions in ", fusions, "; nothing to plot.")
  quit(status = 0)
}
header <- lines[1]
rows   <- lines[-1]

# Remove PDFs from a previous run of this sample, so rows that no longer pass the filter don't linger
old <- list.files(sdir, pattern = "\\.pdf$")
old <- old[startsWith(old, paste0("fusions_", sample, "_"))]
if (length(old) > 0) invisible(file.remove(file.path(sdir, old)))

width  <- nchar(length(rows))
failed <- 0
for (i in seq_along(rows)) {
  # Genes (columns 1 and 2) go in the file name; keep only characters that are safe in a file name
  genes <- strsplit(rows[i], "\t", fixed = TRUE)[[1]][1:2]
  genes <- gsub("[^A-Za-z0-9._-]+", "-", genes)
  pdf_out <- file.path(sdir, sprintf("fusions_%s_%0*d_%s_%s.pdf", sample, width, i, genes[1], genes[2]))

  # draw_fusions.R draws every row of its input, so give it the header plus this one row
  one <- tempfile(fileext = ".tsv")
  writeLines(c(header, rows[i]), one)

  status <- system2(
    "Rscript",
    c(file.path(arriba_dir, "draw_fusions.R"),
      paste0("--annotation=",     gtf),
      paste0("--fusions=",        one),
      paste0("--output=",         pdf_out),
      paste0("--alignments=",     bam),
      paste0("--cytobands=",      cytobands),
      paste0("--proteinDomains=", protein_domains))
  )
  unlink(one)

  if (status != 0) {
    message("draw_fusions.R failed for row ", i, " (exit status ", status, ")")
    failed <- failed + 1
  } else {
    message("Wrote ", pdf_out)
  }
}
if (failed > 0) stop(failed, " of ", length(rows), " fusion plots failed")
