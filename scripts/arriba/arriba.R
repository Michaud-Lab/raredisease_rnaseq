#!/usr/bin/env Rscript
# First runs arriba.sh: STAR + Arriba + samtools of every sample of the samples CSV, sequentially. Then the cohort-wide steps:

# ---- 0. Arguments ------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 11) stop("Usage: Rscript arriba.R cpu samples_csv outdir star_index fasta gtf arriba_dir blacklist known_fusions protein_domains cytobands")
cpu             <- args[1]
samples_csv     <- args[2]
outdir          <- args[3]
star_index      <- args[4]
fasta           <- args[5]
gtf             <- args[6]
arriba_dir      <- args[7]
blacklist       <- args[8]
known_fusions   <- args[9]
protein_domains <- args[10]
cytobands       <- args[11]
window          <- as.integer(Sys.getenv("BREAKPOINT_WINDOW", "1000"))

# ---- 1. STAR + Arriba + samtools of every sample ( skips the samples whose sorted BAM exists) ------------------------------
sh_args <- c(cpu, samples_csv, outdir, star_index, fasta, gtf, arriba_dir, blacklist, known_fusions, protein_domains)
command <- paste('./arriba.sh', paste(sh_args, collapse = " "))
message("Running: ", command)
sh_status <- system(command)

if (sh_status != 0) message("arriba.sh reported failed samples (exit status ", sh_status, "); continuing with the others")

# ---- 2. read the fusions of all samples, keep the high-confidence events, merge --------------------------------
per_sample <- lapply(Sys.glob(file.path(outdir, "output_arriba_*")), function(d) {
  smp <- sub("^output_arriba_", "", basename(d))
  f <- file.path(d, paste0("fusions_", smp, ".tsv"))
  if (!file.exists(f)) return(NULL)
  x <- read.delim(f, colClasses = "character", check.names = FALSE, quote = "", comment.char = "",
                  na.strings = character(0))
  colnames(x) <- sub("^#", "", colnames(x))   # Arriba's header starts with "#gene1"
  x <- x[x$confidence == "high", , drop = FALSE]
  if (nrow(x) == 0) return(NULL)
  cbind(sample = smp, x)
})
per_sample <- Filter(Negate(is.null), per_sample)
if (length(per_sample) == 0) {
  message("No high-confidence fusions found in ", outdir, "; nothing to do.")
  quit(status = 0)
}
fus <- do.call(rbind, per_sample)
message("Fusions: ", nrow(fus), " high-confidence rows in ", length(per_sample), " samples")

# ---- 3. filtering ----------------------------------------------------------
# Remove the '_01/02' parents
fus <- fus[!grepl("_0[12]_", fus$sample), , drop = FALSE]

# gene1/gene2 can hold several genes, e.g. 'GENEA(1234),GENEB(567)'; everything after a '(' is dropped
split_genes <- function(x) unique(trimws(sub("\\(.*$", "", unlist(strsplit(x, ",")))))

# Remove the rows involving a gene that starts with one of these (haemoglobin, HLA-*, SELPLG): prefix matching, so that
# e.g. 'HLA' also removes HLA-A, HLA-B, ...
excluded_genes <- c('HBB','HBA1','HBA2','HBD','HLA','HBG','HBQ','HBE','HBZ','HBM','SELPLG')
if (nrow(fus) > 0) {
  starts_with_excluded <- function(g) any(vapply(excluded_genes, function(x) any(startsWith(g, x)), logical(1)))
  excluded <- vapply(seq_len(nrow(fus)), function(i) starts_with_excluded(split_genes(c(fus$gene1[i], fus$gene2[i]))), logical(1))
  message("Fusions: removed ", sum(excluded), " rows involving a gene starting with ", paste(excluded_genes, collapse = ", "))
  fus <- fus[!excluded, , drop = FALSE]
}

# Same breakpoint1 and breakpoint2 in one sample: keep only the first row
if (nrow(fus) > 0) {
  dup <- duplicated(fus[, c("sample", "breakpoint1", "breakpoint2")])
  message("Fusions: removed ", sum(dup), " rows with the same breakpoint1 and breakpoint2 as an earlier row of the sample")
  fus <- fus[!dup, , drop = FALSE]
}

# Drop every fusion involving a gene found in more than one sample
if (nrow(fus) > 0) {
  genes_per_row <- lapply(seq_len(nrow(fus)), function(i) split_genes(c(fus$gene1[i], fus$gene2[i])))
  genes_samples <- unique(data.frame(gene = unlist(genes_per_row),
                                     sample = rep(fus$sample, lengths(genes_per_row))))
  shared_genes <- names(which(table(genes_samples$gene) > 1))
  shared_row <- vapply(genes_per_row, function(g) any(g %in% shared_genes), logical(1))
  message("Fusions: removed ", sum(shared_row), " rows with a gene found in more than one sample (",
          length(shared_genes), " genes)")
  fus <- fus[!shared_row, , drop = FALSE]
}

# Write fusions.
out <- file.path(outdir, "fusions_filtered.tsv")
write.table(fus, out, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
message("Fusions: ", nrow(fus), " rows saved in ", out)

# ---- 3. and 4. functions applied to one fusion (one row of fus) -------------------------------------------------
fus_cols <- colnames(fus)   # Arriba's columns + sample, without the helper columns added below
fus$k <- ave(seq_len(nrow(fus)), fus$sample, FUN = seq_along)   # row number among the sample's rows (the dashboard "plot" number)
fus$width <- nchar(ave(fus$k, fus$sample, FUN = max))           # digits of the PDF numbers of the sample

# 3. Plot with Arriba's draw_fusions.R, from the sample's sorted BAM. An existing PDF is kept.
pdfdir <- file.path(outdir, "pdf")
plot_fusion <- function(row) {
  bam <- file.path(outdir, paste0("output_arriba_", row$sample),"Aligned.sortedByCoord.out.bam")
  
  # Genes go in the file name; keep only characters that are safe in a file name
  genes <- gsub("[^A-Za-z0-9._-]+", "-", c(row$gene1, row$gene2))
  pdf_out <- file.path(pdfdir, sprintf("fusions_%s_%0*d_%s_%s.pdf", row$sample, row$width, row$k, genes[1], genes[2]))
  if (file.exists(pdf_out)) {
    Sys.setFileTime(pdf_out, Sys.time())   # touch
        message("Sample ~~~ ", pdf_out,' already exists ~~~ Time is: ',Sys.time())
    return(TRUE)
  }

  # draw_fusions.R draws every row of its input: give it this one row, in Arriba's own layout (no 'sample' column)
  one <- row[, setdiff(fus_cols, "sample"), drop = FALSE]
  colnames(one)[1] <- "#gene1"
  one_file <- tempfile(fileext = ".tsv")
  write.table(one, one_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")

  status <- system2("Rscript", c(file.path(arriba_dir, "draw_fusions.R"),
                                 paste0("--annotation=",     gtf),
                                 paste0("--fusions=",        one_file),
                                 paste0("--output=",         pdf_out),
                                 paste0("--alignments=",     bam),
                                 paste0("--cytobands=",      cytobands),
                                 paste0("--proteinDomains=", protein_domains)))
  unlink(one_file)
  if (status != 0) {
    message("draw_fusions.R failed for ", row$sample, " fusion ", row$k, " (exit status ", status, ")")
    return(FALSE)
  }
  message("Wrote ", pdf_out)
  TRUE
}

# 4. One BAM (+ index) per breakpoint of one fusion, window bases on each side, from the sample's sorted BAM
bpdir <- file.path(outdir, "breakpoint_bams")
make_breakpoint_bams <- function(row) {
  bam <- file.path(outdir, paste0("output_arriba_", row$sample), "Aligned.sortedByCoord.out.bam")

  tag <- gsub("[^A-Za-z0-9._-]", "_", paste(row$sample, row$k, row$gene1, row$gene2, sep = "_"))   # safe filename
  for (n in 1:2) {
    bp  <- strsplit(row[[paste0("breakpoint", n)]], ":", fixed = TRUE)[[1]]   # chr:pos
    pos <- as.integer(bp[2])
    region <- sprintf("%s:%d-%d", bp[1], max(1L, pos - window), pos + window)
    bp_bam <- file.path(bpdir, paste0(tag, "_bp", n, ".bam"))
    ok <- system2("samtools", c("view", "-b", "-o", bp_bam, bam, region)) == 0 &&
          system2("samtools", c("index", bp_bam)) == 0
    if (!ok) message("samtools failed for ", row$sample, " bp", n, " (", region, ")")
  }
  invisible(TRUE)
}

# Run both functions for each row of fus data.frames
dir.create(bpdir, showWarnings = FALSE)
dir.create(pdfdir, showWarnings = FALSE)
for (i in seq_len(nrow(fus))) {
  plot_fusion(fus[i, , drop = FALSE])
  make_breakpoint_bams(fus[i, , drop = FALSE])
}

