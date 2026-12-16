# =============================================================================
# fraser.R - Per-candidate-gene splicing analysis with FRASER
# =============================================================================
# -----------------------------------------------------------------------------
# 1. Arguments and parameters
# -----------------------------------------------------------------------------
# Libraries (loaded inside the main block to avoid loading on already-done runs)
source("../rnaseq_helper_functions.R")
load_install_library(c('data.table','dplyr'))

args = commandArgs(trailingOnly = TRUE)
params = list(workdir = args[1])
params$FRASER = file.path(params$workdir, 'FRASER')
params$rnasplice_bamdir = args[2]
params$fraser_temp_bamdir = args[3]
params$fraser_bamdir = args[4]
params$reference_cohorte = args[5]
options(scipen = 999)
# Keep FRASER matrices in memory (plain arrays) instead of HDF5/DelayedArray-backed objects.
# Avoids "'+' between an array and a DelayedArray object is not supported yet"
# (a DelayedArray/FRASER version mismatch hit once the reference cohort is added).
options(FRASER.maxSamplesNoHDF5 = 10000, FRASER.maxJunctionsNoHDF5 = 1e9)

# -----------------------------------------------------------------------------
# 2. candidate genes to run and reference cohort
# -----------------------------------------------------------------------------
# reference cohort sample IDs (one per line, possibly quoted); only these .bam (plus the proband's) are processed by fraser.sh
candidates = read.csv(file.path(params$workdir, 'data/input/candidate_genes_ALL.csv'))
reference_cohorte = read.table(params$reference_cohorte)[,1]
# -----------------------------------------------------------------------------
# 3. fraser_pipeline function
# -----------------------------------------------------------------------------
fraser_pipeline = function(candidates = candidates, i = 1,reference_cohorte = NULL){
  params$output = paste0(params$FRASER, '/results/output_FRASER_', candidates$proband[i])

  dir.create(params$FRASER, showWarnings = FALSE)
  dir.create(file.path(params$FRASER, 'results'), showWarnings = FALSE)
  dir.create(params$output, showWarnings = FALSE)

  chr = candidates$chromosome[i]
  start = candidates$start[i] - 5000
  if (start <= 0) start = 1
  stop = candidates$stop[i] + 5000
  geneID = candidates$geneID[i]
  proband = candidates$proband[i]

  #if statement to run only if there is a gene present 
  if (geneID != "") {
    out_dir = paste0(params$FRASER, '/bams_subset/gene', geneID, '_chr', chr, '_', start, '_', stop)
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

    samples = paste(unique(c(reference_cohorte, proband)), collapse = ',')
    
    command = paste("./fraser.sh", chr, start, stop, geneID, proband,
                    paste0("'",params$rnasplice_bamdir,"'"),
                    params$fraser_temp_bamdir, params$fraser_bamdir, samples)
    
#    print(command)
    res_dt_outfile = paste0(out_dir, "/gene_", geneID, "_", proband, "_res_dt_candidate_gene.csv")

    #if statement to run only if file does not exist or is empty
    if (!file.exists(res_dt_outfile) | (file.exists(res_dt_outfile) && length(readLines(res_dt_outfile)) < 1)) {
     # Create an empty placeholder in case the analysis fails, to avoid re-running
     #system(paste0('touch ', res_dt_outfile))
     system(paste0("echo 'FRASER not run' >",res_dt_outfile))
     
     # Subset BAM to gene region
     system(command)

     load_install_library(c('patchwork', 'FRASER', 'tidyr', 'GenomeInfoDb'))

      load_install_library(c('TxDb.Hsapiens.UCSC.hg38.knownGene', 'org.Hs.eg.db','SGSeq'))
      txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
      orgDb <- org.Hs.eg.db

      sampleTable = data.table(data.frame(
        sampleID = gsub('_sorted_chrN.bam', '', list.files(out_dir, pattern = '*bam$')),
        bamFile = list.files(out_dir, pattern = '*bam$', full.names = FALSE),
        group = 1,
        pairedEnd = TRUE
      ))
      sampleTable$group = 1:nrow(sampleTable)
      sampleTable$bamFile = paste0(out_dir, '/', sampleTable$bamFile)

     # Probands only
     probands = which(
        grepl('_0[34]_', sampleTable$bamFile) |
        grepl('LC_', sampleTable$bamFile) |
        grepl('F0', sampleTable$bamFile)
      )
      settings = FraserDataSet(colData = sampleTable[probands, ], workingDir = params$output)

      fds = tryCatch({
        invisible(capture.output(
          fds <- suppressMessages(suppressWarnings(
            countRNAData(settings, recount = TRUE)
          )),
          file = nullfile()
        ))
        fds = calculatePSIValues(fds)
       #fds = annotateRanges(fds, GRCh = 38)
        fds = annotateRangesWithTxDb(fds, txdb=txdb, orgDb=orgDb)
        fds = fit(fds, q = c(jaccard = 2))
        fds = calculatePvalues(fds)
        fds = calculatePadjValues(fds, method = 'none', geneLevel = FALSE)
        fds = calculateZscore(fds)
        fds
      }, error = function(e) {
        print(paste0('FRASER failed for sample ~~~ ', i, ' ~~~ ', geneID,
                     ' ~~~ ', conditionMessage(e)))
        print(sys.calls())  # traceback: shows which FRASER step raised the error
        
        # Write an empty CSV (header only) so this sample is not re-run
        system(paste0("echo 'FRASER failed ~ no splice junctions' >",res_dt_outfile))

       NULL
     })

      if (is.null(fds)) {
        print(paste0('Skipping sample ~~~ ', i, ' ~~~ Time is: ', Sys.time()))
        return(invisible(NULL))
     }


      res = suppressMessages(results(fds, all = TRUE, padjCutoff = NA, deltaPsiCutoff = NA))

      print(paste0('Dimensions of res: ', paste(dim(as.data.table(res)), collapse = ' x ')))

      res_dt = as.data.table(res)
      res_dt = res_dt[sampleID == proband, ]

      print(paste0('Dimensions of res_dt: ', paste(dim(res_dt), collapse = ' x ')))

      txdb_chr = keepSeqlevels(
        TxDb.Hsapiens.UCSC.hg38.knownGene,
        paste0('chr', c(1:22, 'X', 'Y', 'M')),
        pruning.mode = "coarse"
      )

      if(geneID == 'CHKB') geneID = 'CHKB;CHKB-CPT1B'
      # exact match first; fall back to matching one symbol inside 'A;B' style entries
      temp = which(res_dt$hgncSymbol == geneID)
      if (length(temp) == 0) {
        temp = which(vapply(strsplit(as.character(res_dt$hgncSymbol), ';', fixed = TRUE),
                            function(s) geneID %in% s, logical(1)))
      }
      # keep only rows with usable coordinates (NA start/end makes the sashimi plot fail)
      temp = temp[!is.na(res_dt$start[temp]) & !is.na(res_dt$end[temp])]
      candidate_gene_localisation = temp[1]
      control_samples = sampleTable$sampleID[grepl('_03_', sampleTable$bamFile) | grepl('LC_', sampleTable$bamFile) | grepl('F_', sampleTable$bamFile)]
      control_samples = control_samples[control_samples != proband][1:5]

      #
      in_window = (res_dt$start >= start) & (res_dt$end <= stop)
      res_dt_candidate_gene = res_dt[which(in_window), ]
      res_dt_candidate_gene$mean = (res_dt_candidate_gene$start + res_dt_candidate_gene$end) / 2
      res_dt_candidate_gene$minuslogpval = -log(res_dt_candidate_gene$pValue, 10)
      write.csv(res_dt_candidate_gene,res_dt_outfile)

      print(paste0('Dimensions of res_dt_candidate_gene: ', paste(dim(res_dt_candidate_gene), collapse = ' x ')))

      # Sashimi plot (fail-safe: initialise with blank plot in case rendering fails)
      sashimi_file = file.path(params$output, paste0('gene_', geneID, '_', proband, '_sashimi.png'))
      png(sashimi_file, width = 1000, height = 600)
      plot(0, main = 'Placeholder - rendering failed')
      dev.off()

      print(paste0('Sashimi: gene ', geneID, ', row in res_dt = ', candidate_gene_localisation, ', n control samples = ', sum(!is.na(control_samples))))
      control_samples = control_samples[!is.na(control_samples)]
      if (is.na(candidate_gene_localisation)) {
        print(paste0('Sashimi SKIPPED for ', geneID, ' ~~~ no junction with valid start/end found in res_dt'))
        print(paste0('Done sample ~~~ ', i, ', gene: ',geneID,' ~~~ Time is: ', Sys.time()))
        return(invisible(NULL))
      }
      png(sashimi_file, width = 1000 + length(temp) * 5, height = 1200)
      tryCatch(plotBamCoverageFromResultTable(
        fds,
        result = res_dt[candidate_gene_localisation, ],
        show_full_gene = TRUE,
        txdb = txdb_chr,
        orgDb = org.Hs.eg.db,
        control_samples = control_samples,
        splicegraph_labels = "id",
        mar = c(1, 10, 0.1, 1)
      ), error = function(e) print(paste0('Sashimi FAILED for ', geneID, ' ~~~ ', conditionMessage(e))))
      dev.off()

      print(paste0('Done sample ~~~ ', i, ', gene: ',geneID,' ~~~ Time is: ', Sys.time()))

    } else {
      print(paste0('Sample ~~~ ', i, ', gene: ',geneID,' already exists ~~~ Time is: ', Sys.time()))
    }
  } else {
    print(paste0('Sample ~~~ ', i, ' did not contain a candidate gene ~~~ Time is: ', Sys.time()))
  }
}

# -----------------------------------------------------------------------------
# 4. Run the fraser_pipeline() function
#
print(paste0('RUNNING fraser_pipeline() ~~~ ', nrow(candidates), ', samples. ~~~ Time is: ', Sys.time()))
for(i in 1 : nrow(candidates)){fraser_pipeline(candidates, i = i, reference_cohorte = reference_cohorte)}
