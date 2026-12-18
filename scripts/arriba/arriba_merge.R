#!/usr/bin/env Rscript
# Build <outdir>/fusions_filtered.tsv: the filtered Arriba fusions of all samples
# (one <outdir>/output_arriba_<sample>/fusions_filtered_<sample>.tsv each), Remove the '_01/02' parents,
# without the fusions involving a gene found in more than one sample, and keeping only the first of rows sharing
# the same breakpoint1 and breakpoint2.
# Run once after the whole arriba array has finished (see arriba_merge.slurm);
# cp_and_cleanup.R then copies the result into data/arriba/.
#
# Usage: Rscript arriba_merge.R outdir

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript arriba_merge.R outdir")
outdir <- args[1]

build_fusions_filtered <- function(outdir) {
  per_sample <- lapply(Sys.glob(file.path(outdir, "output_arriba_*")), function(d) {
    smp <- sub("^output_arriba_", "", basename(d))
    f <- file.path(d, paste0("fusions_filtered_", smp, ".tsv"))
    if (!file.exists(f)) return(NULL)
    x <- read.delim(f, colClasses = "character", check.names = FALSE, quote = "", comment.char = "",
                    na.strings = character(0))
    colnames(x) <- sub("^#", "", colnames(x))   # Arriba's header starts with "#gene1"
    if (nrow(x) == 0) return(NULL)
    cbind(sample = smp, x)
  })
  per_sample <- Filter(Negate(is.null), per_sample)
  if (length(per_sample) == 0) return(invisible(NULL))
  fus <- do.call(rbind, per_sample)

  #Remove the '_01/02' parents, then drop every fusion involving a gene found in more than one sample
  fus <- fus[!grepl("_0[12]_", fus$sample), , drop = FALSE]
  # Same breakpoint1 and breakpoint2 in one sample: keep only the first row
  if (nrow(fus) > 0) {
    dup <- duplicated(fus[, c("sample", "breakpoint1", "breakpoint2")])
    message("Fusions: removed ", sum(dup), " rows with the same breakpoint1 and breakpoint2 as an earlier row of the sample")
    fus <- fus[!dup, , drop = FALSE]
  }
  if (nrow(fus) > 0) {
    # gene1/gene2 can hold several genes, e.g. 'GENEA(1234),GENEB(567)'; everything after a '(' is dropped
    split_genes <- function(x) unique(trimws(sub("\\(.*$", "", unlist(strsplit(x, ",")))))
    genes_per_row <- lapply(seq_len(nrow(fus)), function(i) split_genes(c(fus$gene1[i], fus$gene2[i])))
    genes_samples <- unique(data.frame(gene = unlist(genes_per_row),
                                       sample = rep(fus$sample, lengths(genes_per_row))))
    shared_genes <- names(which(table(genes_samples$gene) > 1))
    shared_row <- vapply(genes_per_row, function(g) any(g %in% shared_genes), logical(1))
    message("Fusions: removed ", sum(shared_row), " rows with a gene found in more than one sample (",
            length(shared_genes), " genes)")
    fus <- fus[!shared_row, , drop = FALSE]
  }

  # Write to a temporary file and rename, so that concurrent array tasks never leave a half-written table
  out <- file.path(outdir, "fusions_filtered.tsv")
  tmp <- tempfile(pattern = "fusions_filtered_", tmpdir = outdir, fileext = ".tmp")
  write.table(fus, tmp, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  file.rename(tmp, out)
  invisible(out)
}

build_fusions_filtered(outdir)
