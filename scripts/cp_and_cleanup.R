# =============================================================================
# cp_and_cleanup.R - Consolidate all pipeline outputs into the data/ directory
#                    and package for transfer
# =============================================================================
source("rnaseq_helper_functions.R")
load_install_library(c('readxl','tidyr','data.table','dplyr','zip','jsonlite'))

# Timing helper: prints time spent since the previous tick() call
.t_start = Sys.time(); .t_last = .t_start
tick = function(label) {
  now = Sys.time()
  cat(sprintf('[timing] %-45s %8.1f s (total %.1f s)\n', label,
              as.numeric(difftime(now, .t_last, units = 'secs')),
              as.numeric(difftime(now, .t_start, units = 'secs'))))
  .t_last <<- now
}

# -----------------------------------------------------------------------------
# 1. Parameters
# -----------------------------------------------------------------------------
params = list(workdir = file.path(getwd(),'..'))
params$datadir = file.path(params$workdir, 'data/')
params$resultdir = file.path(params$workdir, 'rnasplice_results')
params$scratchdir = '/home/renaut/scratch/arriba/'

dir.create(params$datadir, showWarnings = FALSE)
dir.create(paste0(params$datadir, 'bams_subset'), showWarnings = FALSE)
tick('1. Parameters')

# -----------------------------------------------------------------------------
# 2. Copy ASE results
# -----------------------------------------------------------------------------
cp_ASE = paste0('cp ', params$workdir, '/ASE/gw* ', params$datadir, '/.')
if(file.exists(paste0(params$workdir,'/ASE/gwASE.tsv'))) system(cp_ASE)
tick('2. Copy ASE results')

# -----------------------------------------------------------------------------
# 3. Compile genome-wide FRASER results
# -----------------------------------------------------------------------------
chrs = list.files(file.path(params$workdir, 'FRASER/bams_chr_subset_refcohorte/'), full.names = TRUE)

# Read a FRASER csv with fread, dropping the first (row-name) column
read_csv_fast = function(f) data.table::fread(f, header = TRUE, drop = 1, data.table = FALSE)

gwFRASER_list = list()
gwFRASER_min_list = list()

for (c in 1:length(chrs)) {
  if (file.exists(file.path(chrs[c], 'res_dt.csv'))) {
    gwFRASER_temp = read_csv_fast(file.path(chrs[c], 'res_dt.csv'))
    gwFRASER_temp = gwFRASER_temp[gwFRASER_temp$pValue < 0.001, ]
    gwFRASER_temp$sampleID = gsub(paste0("_", gwFRASER_temp$seqnames[1], "$"), "", gwFRASER_temp$sampleID)
    gwFRASER_list[[c]] = gwFRASER_temp
  }

  if (file.exists(file.path(chrs[c], 'res_dt_min.csv'))) {
    gwFRASER_tempMIN = read_csv_fast(file.path(chrs[c], 'res_dt_min.csv'))
    gwFRASER_tempMIN$seqnames = as.character(gwFRASER_tempMIN$seqnames)
    gwFRASER_min_list[[c]] = gwFRASER_tempMIN
  }

}

gwFRASER = as.data.frame(data.table::rbindlist(gwFRASER_list, fill = TRUE))   # bind once (NULL entries are skipped)
gwFRASER_min = as.data.frame(data.table::rbindlist(gwFRASER_min_list, fill = TRUE))

saveRDS(gwFRASER_min,file.path(params$datadir, 'gwFRASER_min.rds'))

colnames(gwFRASER)[c(1, 20)] = c('chr', 'pos')
write.table(gwFRASER, file.path(params$datadir, 'gwFRASER.tsv'),sep = '\t')
tick('3. Compile genome-wide FRASER')

# -----------------------------------------------------------------------------
# 4. Copy scripts and project metadata
# -----------------------------------------------------------------------------
rm_temp = paste0('rm ', params$workdir, "/scripts/FRASER/.Rsubread*")

cp_scripts = paste0("rsync -av --exclude='deprecat*' --exclude='.*' --exclude='slurm*' ",
                    params$workdir, "/scripts ", params$datadir, "/.")

cp_info = paste0('cp ', paste0(params$workdir,
                               c('/VERSION.json ', '/CHANGELOG.md ', '/README.md ', '/RNAseq_shiny_v* '),
                               collapse = ''), params$datadir, '/.')

system(rm_temp)
system(cp_scripts)
system(cp_info)
tick('4b. rsync & cp')

# -----------------------------------------------------------------------------
# 5. Copy featureCounts outputs
# -----------------------------------------------------------------------------
cp_data_fc = paste0('cp ', params$workdir, '/featureCounts/*tsv ', params$datadir, '/.')
cp_rda_fc = paste0('cp ', params$workdir, '/featureCounts/gene_annotations.rda ', params$datadir, '/.')
system(cp_data_fc)
system(cp_rda_fc)
tick('5. Copy featureCounts')

# -----------------------------------------------------------------------------
# 6. Copy sashimi plots, consensus sequences, arriba and OUTRIDER
# -----------------------------------------------------------------------------
dir.create(file.path(params$datadir, 'sashimis'), showWarnings = FALSE)
system(paste0('cp ', params$workdir, '/FRASER/results/*/*_sashimi.png ', params$datadir, '/sashimis/.'))
system(paste0('cp -r ', params$workdir, '/consensus ', params$datadir, '/.'))

# Arriba gene fusions (scripts/arriba): filtered table + one PDF per fusion
params$arriba = file.path(params$datadir, 'arriba')
dir.create(params$arriba, showWarnings = FALSE, recursive = TRUE)
system(paste0('cp ', params$scratchdir, '/output_arriba_*/fusions_*.pdf ',params$arriba,'/.'))

fusions_per_sample = lapply(Sys.glob(file.path(params$scratchdir, 'output_arriba_*')), function(sdir) {
  sample = sub('^output_arriba_', '', basename(sdir))
  f = file.path(sdir, paste0('fusions_filtered_', sample, '.tsv'))
  if (!file.exists(f)) return(NULL)
  d = read.delim(f, colClasses = 'character', check.names = FALSE, quote = '', comment.char = '',
                 na.strings = character(0))
  colnames(d) = sub('^#', '', colnames(d))   # Arriba's header starts with "#gene1"
  if (nrow(d) == 0) return(NULL)
  cbind(sample = sample, d)
})

fusions_filtered = dplyr::bind_rows(fusions_per_sample)

# Keep the '_03_PAX' samples only, then drop every fusion involving a gene found in more than one sample
if (nrow(fusions_filtered) > 0) {
  fusions_filtered = fusions_filtered[grepl('_03_PAX', fusions_filtered$sample), , drop = FALSE]

  # gene1/gene2 can hold several genes, e.g. 'GENEA(1234),GENEB(567)'; everything after a '(' is dropped
  split_genes = function(x) unique(trimws(sub('\\(.*$', '', unlist(strsplit(x, ',')))))
  genes_per_row = lapply(seq_len(nrow(fusions_filtered)), function(i) split_genes(c(fusions_filtered$gene1[i], fusions_filtered$gene2[i])))
  genes_samples = unique(data.frame(gene = unlist(genes_per_row),
                                    sample = rep(fusions_filtered$sample, lengths(genes_per_row))))
  shared_genes = names(which(table(genes_samples$gene) > 1))
  shared_row = vapply(genes_per_row, function(g) any(g %in% shared_genes), logical(1))
  print(paste0('Fusions: removed ', sum(shared_row), ' rows with a gene found in more than one sample (', length(shared_genes), ' genes)'))
  fusions_filtered = fusions_filtered[!shared_row, , drop = FALSE]
}
write.table(fusions_filtered, file.path(params$arriba,'fusions_filtered.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, na = '')

system(paste0('cp -r ', params$workdir, '/OUTRIDER/*OUTRIDER.tsv ', params$datadir, '/.'))
system(paste0('cp -r ', params$workdir, '/OUTRIDER/table_genes_OUTRIDER.rds ', params$datadir, '/.'))
tick('6. Sashimis, consensus, arriba, OUTRIDER')

# -----------------------------------------------------------------------------
# 7. Annotate candidates with FRASER/OUTRIDER/ASE/HPO results, then copy
#    per-candidate BAM subsets, depth files, and FRASER results
# -----------------------------------------------------------------------------
candidates = read.csv(file.path(params$datadir, 'input/candidate_genes_ALL.csv'), check.names = FALSE)
configs = read_json(file.path(params$datadir, 'input/configs.json'))

write.csv(candidates, file.path(params$datadir, 'input/candidate_genes_ALL.csv'), quote = TRUE, row.names = FALSE)

for (i in 1:nrow(candidates)) {
  gene_dir = paste0('bams_subset/gene', candidates$geneID[i],
                    '_chr', candidates$chromosome[i],
                    '_', candidates$start[i] - 5000,
                    '_', candidates$stop[i] + 5000, '/')
  in_dir = paste0(params$workdir, '/FRASER/', gene_dir)
  out_dir = paste0(params$datadir, gene_dir)

  dir.create(out_dir, showWarnings = TRUE)

  if (length(Sys.glob(paste0(in_dir, candidates$proband[i], '_sorted_chrN.bam*'))) > 0)
    system(paste0('cp ', in_dir, candidates$proband[i], '_sorted_chrN.bam* ', out_dir, '/.'))

  if (length(Sys.glob(paste0(in_dir, '*depth5.csv'))) > 0)
    system(paste0('cp ', in_dir, '*depth5.csv ', out_dir, '/.'))

  if (length(Sys.glob(paste0(in_dir, '*_res_dt_candidate_gene.csv'))) > 0)
    system(paste0('cp ', in_dir, '*_res_dt_candidate_gene.csv ', out_dir, '/.'))
}

tick('7. Candidate BAM/depth/FRASER copy')

# -----------------------------------------------------------------------------
# 8. Fix and copy MultiQC HTML report (remove malformed JS line)
# -----------------------------------------------------------------------------
html_files = paste0(list.dirs(params$resultdir,recursive = F), '/multiqc/multiqc_report.html')

for(i in 1:length(html_files)){
  if(file.exists(html_files[i])) {
    lines = readLines(html_files[i])
    problematic_line = grep("this.renderTo.parentNode.insertBefore", lines, fixed = TRUE)
    lines = lines[-problematic_line]
    writeLines(lines, file.path(params$datadir, paste0('multiqc_report_', i, '.html')))}
}

tick('8. Fix and copy MultiQC')

# -----------------------------------------------------------------------------
# 10. Zip everything for transfer
# -----------------------------------------------------------------------------
setwd(params$workdir)

paths = strsplit(getwd(),'/',fixed = T)[[1]]
data_name = strsplit(tail(paths,1),'_')[[1]][1]

zip(zipfile = paste0('tmp/data_',data_name,'_', as.character(format(Sys.time(), format = "%Y_%m_%d_%H_%M")), '.zip'), files = 'data')

tick('10. Zip')
print(paste0('All done, Time is: ', Sys.time()))
