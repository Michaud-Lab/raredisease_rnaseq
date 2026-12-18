# Changelog

All notable changes to this project are documented here.

---

## 2026-12-18 — arriba-single-job

**Changed**
- `scripts/arriba/arriba.slurm` is now ONE job (no array, no dependent merge job): it calls `arriba.R` once.
- `scripts/arriba/arriba.sh` loops over the samples CSV and runs STAR + Arriba + samtools sort/index for each sample sequentially (samples whose sorted BAM exists are skipped; a failing sample is reported and the loop continues), and exits with status 1 if any sample failed.
- `scripts/arriba/arriba.R` (new, replaces `arriba_draw.R`, `arriba_merge.R` and `arriba_merge.slurm`): first runs `arriba.sh` with `system()`, then reads every `fusions_<sample>.tsv`, keeps the high-confidence events and merges them; drops the `_01/_02` parents, keeps only the first row of a sample repeating a `breakpoint1`/`breakpoint2` pair, drops fusions involving a gene found in more than one sample, and saves `fusions_filtered.tsv`; plots each event of that table (skipped if its PDF already exists; old PDFs are not removed); cuts the `breakpoint_bams/` (`<sample>_<k>_<gene1>_<gene2>_bp<n>.bam`, `k` = the fusion's row among the sample's rows, as in the PDFs and the dashboard "plot" column, so two fusions with the same genes no longer overwrite each other; the IGV selector looks the files up with the same name).
- The per-sample `fusions_filtered_<sample>.tsv` files are no longer written.
- Fusion PDFs are now numbered by the row of the fusion among the sample's rows of `fusions_filtered.tsv`, so the number matches the "plot" column of the dashboard (before, it was the row in the unfiltered per-sample table).

**Removed**
- `scripts/arriba/arriba_draw.R`, `scripts/arriba/arriba_merge.R`, `scripts/arriba/arriba_merge.slurm`.

---

## 2026-12-10 — remove-genemodel-plot

**Removed**
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`: `genemodel_plot()`, the ggplot gene-model / FRASER / coverage stack, unused since the "Gene model" tab was replaced by `splicing_statistics_plotly()`. The comment above `splicing_statistics_plotly()` no longer refers to it.

---

## 2026-12-09 — outrider-exon-refit-on-candidate-change

**Changed**
- `scripts/OUTRIDER/outrider.R`: `outrider_per_exon()` now refits a proband's per-exon OUTRIDER (only that proband; per-gene fits stay cached) when `candidate_genes_ALL.csv` lists a candidate gene that its `cohort_normcounts_exons_<proband>.rds` does not cover, so `exons_normcounts_ggplot_OUTRIDER.tsv` follows candidate list changes without `force_outrider = TRUE`.
  - The cohort normcounts files now carry a `candidate_ensembl` attribute (the candidate genes they were built for), so a candidate gene with no exon passing the expression filter does not trigger a refit on every run. Files written before this change fall back to the `ensemblID`s present in the table (one refit at most, after which the attribute is set).
  - Genes removed from the candidate list do not trigger a refit; their rows remain in the normcounts until the proband is next refitted.
- `scripts/OUTRIDER/outrider.slurm`: `force_outrider` now defaults to `FALSE` (cached fits are reused; new probands are still fitted). Removed the call to `outrider_one_vs_ref.R`, which is not in the repository.
- `scripts/cp_and_cleanup.R`: FRASER genome-wide results are read from `FRASER/bams_chr_subset/` instead of `FRASER/bams_chr_subset_refcohorte/`.
- `scripts/FRASER/fraser_gw.R`: removed the unused `reference_cohorte` argument (and its usage line).

---

## 2026-12-08 — arriba-fusion-candidates

**Added**
- `scripts/rnaseq_helper_functions.R`: `candidate_genes_automated2()` takes `arriba/fusions_filtered.tsv` as a fifth `gwfiles` element (`gw_l[[5]]`, optional: skipped with a message if the file does not exist). Every unique gene involved in a fusion of a proband (`gene1` and `gene2`) is added as an automated candidate, with `Criteria = 'Automated analysis (Arriba fusion: gene1--gene2)'` (all fusions of the proband involving the gene, separated by ` | `):
  - gene fields such as `GENEA(1234),GENEB(567)` are split on commas and everything after a `(` is dropped;
  - `ENSG*` identifiers and the `HB*` / `HLA` / `SELPLG` genes excluded from the other automated analyses are dropped;
  - probands left with no gene after filtering are skipped.
- `scripts/featureCounts/featureCounts.R`: `gwfiles` now includes `/home/renaut/scratch/arriba/fusions_filtered.tsv` (the arriba output directory, as in `cp_and_cleanup.R`) as its fifth path, and the same file is passed to `candidate_genes_gw_annotations2()` (`fusions` argument).
- `scripts/arriba/arriba_merge.R` (new) + `arriba_merge.slurm`: build the cohort-wide `fusions_filtered.tsv` once, after the whole arriba array (array task 1 of `arriba.slurm` submits it with `--dependency=afterany`). It keeps only the `_03_PAX` samples, then drops every fusion involving a gene (`gene1`/`gene2`, text after `(` removed) found in more than one sample. `scripts/cp_and_cleanup.R` now only copies the resulting file into `data/arriba/`.
- `candidate_genes_gw_annotations2()`: new `candidates$fusion` column (new `fusions` argument, default `arriba/fusions_filtered.tsv` next to `gwfiles[1]`): `gene1--gene2 (type)` for each Arriba fusion of the proband involving the gene (`||`-separated), `no fusion` if none, `no data` if the file is missing.

**Changed**
- `candidate_genes_gw_annotations2()`: the `Removed N low priority candidates` message now also lists, on separate lines, the `Criteria` of the removed candidates with a count for each.
- `candidate_genes_automated2()`: `gw_top` is reset at each iteration of the file loop, and the FRASER branch also requires `g == 1`, so the fusions path cannot be mistaken for the FRASER file.

---

## 2026-11-25 — fraser-gw-count-pipeline-split

**Changed**
- `scripts/FRASER/fraser_gw.R`: refactored into two functions, both taking the chromosome as an argument (`params$chromosome` removed):
  - `fraser_gw_count(chromosome)`: subsets all BAMs to the chromosome (`fraser_gw.sh`) and runs `countRNAData()` on all of them, once (skipped if the BAMs/counts already exist).
  - `fraser_gw_pipeline(chromosome, proband)`: runs FRASER on the reference cohort (`data/input/reference_cohorte.txt`) + one sample, re-using the cached counts; `res_dt_<sampleID>.csv` and `res_dt_min_<sampleID>.csv` keep that sample's rows only.
  - The script now loops over all chromosomes (`params$chromosomes`, 1-22, X, Y, MT) and over every `sampleID` of `make_sample_table()`, then merges the per-sample results into one `res_dt.csv` and one `res_dt_min.csv` per chromosome. The chromosome and `probands` command-line arguments are gone (usage: `fraser_chr_bamdir ncores rnasplice_bamdir [reference_cohorte]`).
- `scripts/FRASER/fraser.slurm`: the `for i in ...` chromosome loop is removed; a single `Rscript fraser_gw.R` call, with `cpu=4` set.

**Fixed**
- `scripts/FRASER/fraser_gw.sh`: the chr21 `if` overwrote the chr16 downsampling fraction (separate `if` blocks); now a single `if / elif / else`.

**Removed**
- `scripts/FRASER/fraser_refcohorte.R` and `data_old/.gitignore`.

---

## 2026-11-19 — genemodel-plotly-and-normcounts

**Added**
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`: new `splicing_statistics_plotly()`, a fully native-plotly version of `genemodel_plot()` (the original ggplot function is unchanged and kept for later use). Three panels combined with `plotly::subplot` (linked x-axes, each with its own labels, thousands-separated ticks):
  - Gene model: exons as hoverable rectangles (hover shows the exon label), mutation marked by a dashed line, y-axis -0.6 to 0.6.
  - `fraser_plot`: junctions with -log10(p) > 0 drawn as segments (start to end), zero-valued junctions as black markers; black-to-red colour scale up to the maximum value; y-axis from -0.2 to 1.05 x max; hover shows junction, p-value, deltaPSI, counts / totalCounts and meanCounts / meanTotalCounts.
  - `coverage_plot`: proband line over the reference percentile band, computed directly with `matrixStats::rowQuantiles` instead of `ggplot` + `ggplotly`, which cut a full-gene render from ~13 s to ~2 s.
  - Window is the whole gene with a 5 Kb buffer on each side (no window slider); same axis title / tick label sizes on all panels; panel titles aligned from the real axis domains.
- `plotly_message()` helper: empty plotly figure with a message, used when no gene, FRASER p-values or coverage data are available.
- `RNAseq_shiny_v2.5.R`: new "Gene model (plotly)" tab with its own coverage-interval slider, replacing the previous "Gene model" tab.
- `scripts/OUTRIDER/outrider.R`: `outrider_per_exon()` now saves per-exon normcounts for the candidate gene (`cohort_normcounts_exons_<proband>.rds`); combined into `exons_normcounts_ggplot_OUTRIDER.tsv`.

**Changed**
- `plot_expression_cohort()` now plots OUTRIDER normcounts instead of TPM (`unit` argument for hover and y-axis label). `scripts/Shiny/global.R` loads `exons_normcounts_ggplot_OUTRIDER.tsv` when present and falls back to TPM (with a warning); `reactive_module.R` passes `expression_unit` through. Requires re-running per-exon OUTRIDER with `force_outrider = TRUE` to produce the new file.

**Removed**
- `plot_expression_family()` and its UI/server code, its tests (`scripts/tests/testthat/test_helper_functions.R`) and its README mention.
- The original "Gene model" tab (and its window slider, reference-interval slider and `Figure_genemodel` output) from `RNAseq_shiny_v2.5.R`; `genemodel_plot()` is kept in the helper file but no longer called. (Removed on 2026-12-10.)

---

## 2026-09-23 — data-minimal-refresh

**Added**
- `data_minimal/table_genes_OUTRIDER.rds`, `data_minimal/gwFRASER_min.rds`: synthetic versions of the two files read by the "Search stats" tab, with the same columns as the real `data/` files (OUTRIDER values for MCM5/TTI1 taken from `gw_genes_OUTRIDER.tsv`; FRASER rows are the per-gene/per-sample minimum-p-value event from `gwFRASER.tsv`). The tab's tables now populate when running on `data_minimal/`.
- `data_minimal/fc_exons_raw.tsv`, `fc_exons_tpm.tsv`, `fc_genes_raw_ALL.tsv`, `fc_genes_tpm.tsv`, `fc_exons_tpm_ggplot.tsv`: sample IDs renamed `RNA_xxx_03` → `RNA_xxx_03_PAX` to match the proband IDs in `candidate_genes_ALL.csv` (and the `_PAX` convention of the real `data/` files). The "Plot" tab and the exon expression table were empty because the app filters these tables on the full proband ID.
- `data_minimal/fc_genes_raw_ALL.tsv`: added an `LDHA` row so the "Gene search" default selection (`LDHA`) has data instead of rendering an empty plot.

---

## 2026-09-15 — in-app-dataset-selector

**Added**
- `RNAseq_shiny_v2.5.R`: new "Dataset" selector in the app header lets the user switch between dataset directories without restarting the app. Directories are auto-discovered at startup — every top-level folder whose name starts with `data` (`data/`, `data_minimal/`, `data_PBMC/`, ...) is offered as a choice.
- `scripts/Shiny/global.R`: dataset loading (previously ~18 top-level variable assignments) extracted into `load_rnaseq_dataset(datadir)`, returning everything for one dataset directory as a single named list (including `datadir` itself, used by outputs that build file paths for images/BAMs/sashimi plots/consensus FASTA).
- `.gitignore`: added `/data_PBMC/` (mirrors the existing `data/` exclusion).

**Changed**
- `RNAseq_shiny_v2.5.R`, `scripts/Shiny/reactive_module.R`: server outputs and the proband/gene reactive module now read through a per-session `active_ds()` reactive instead of bare globals, so every output re-renders correctly when the dataset selection changes. `active_ds()` calls `load_rnaseq_dataset()` lazily — only the first time a given dataset is selected — and caches the result for the rest of the session, so switching back to a previously loaded dataset doesn't re-read it from disk. The default dataset is still loaded eagerly at startup so the initial page has data before any selection is made.
- `scripts/Shiny/global.R`: `table_genes_OUTRIDER.rds` and `gwFRASER_min.rds` are now optional, like `gwASE.tsv`/`gwImprinted.tsv` — a missing file falls back to `NULL` with a logged warning instead of crashing `readRDS()`, since `data_minimal/` doesn't ship them.

**Fixed**
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`: `manhattan_plot()` could throw "missing value where TRUE/FALSE is required" when `sample` was empty (the proband/gene selectors briefly out of sync with a just-switched dataset) — added a length/NA guard before the `%in%` lookup.
- `RNAseq_shiny_v2.5.R`: the Gene model tab's genomic-window slider could crash with "min, max, and value cannot be NULL, NA, or empty" during that same transient window — guarded with `req(length(rd$i()) == 1)`.
- `scripts/Shiny/reactive_module.R`: `gene_prioritization_data` (Gene Prioritization tab) could crash with "subscript out of bounds" in the same window — guarded the same way.
- `RNAseq_shiny_v2.5.R`: `table_gene_statistics`/`table_gene_fraser` outputs (Search stats tab) now guarded against a `NULL` `table_genes_OUTRIDER`/`gwFRASER_min`.

---

## 2026-08-20 — fraser-annotation-fixes-and-omim-links

**Fixed**
- `scripts/FRASER/fraser.R`: `fraser_pipeline()` called a bare `stop()` when FRASER failed for a candidate (e.g. no splice junctions found, surfaced as a BiocParallel remote-error/`.stop_quietly()` message). Since the function runs from a plain `for` loop with no surrounding `tryCatch`, this aborted the entire script instead of skipping just that candidate — replaced with `return(invisible(NULL))` so subsequent candidates in `candidate_genes_ALL.csv` still get processed.
- `scripts/featureCounts/featureCounts.R`: added `.groups = 'drop'` to the `summarise()` call that sums exon counts per transcript, silencing dplyr's "has grouped output by..." message.
- `scripts/cp_and_cleanup.R`: `read.csv()` for `candidate_genes_ALL.csv` was missing `check.names = FALSE`, so the `HPO terms` column (containing a space) was renamed to `HPO.terms` on read, making `candidates$`HPO terms`` return `NULL` and crashing `candidate_genes_gw_annotations()` with `strsplit(NULL, ...)`. Added `check.names = FALSE` to match every other reader of this file.

**Changed**
- `scripts/featureCounts/featureCounts.R`, `scripts/cp_and_cleanup.R`: moved the `candidate_genes_gw_annotations()` call (FRASER/OUTRIDER/ASE/HPO annotation of `candidate_genes_ALL.csv`) from `featureCounts.R` to `cp_and_cleanup.R`. featureCounts runs before FRASER/OUTRIDER/ASE in the pipeline, so calling it there either errored (genome-wide result files don't exist yet) or silently annotated against stale results left over from a previous run. It now runs in `cp_and_cleanup.R`, after every upstream step has copied its genome-wide/per-candidate outputs into `data/`, so the annotation always reflects the current run.
- `RNAseq_shiny_v2.5.R`, `scripts/Shiny/global.R`, `scripts/Shiny/reactive_module.R`, `scripts/cp_and_cleanup.R`: removed the "Isoform-specific expression" table option from the Expression tab, along with its supporting `transcripts_named_filtered` / `transcripts_named_filtered_ggplot` data (table construction in `cp_and_cleanup.R`, loading in `global.R`, and the per-proband reactive computation in `reactive_module.R`).
- `scripts/rnaseq_helper_functions.R`: removed leftover debug `print()` statements from `candidate_genes_gw_annotations()`'s per-candidate FRASER loop.
- `scripts/cp_and_cleanup.R`: `params$workdir` now resolves relative to the script's working directory instead of a hard-coded absolute path; library loading now goes through `load_install_library()` instead of individual `library()` calls.

**Added**
- `RNAseq_shiny_v2.5.R`: OMIM gene-entry link added to the "Information" card in the Proband Selection tab.
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`: OMIM gene-entry link added to each gene row in the Summary tab's expandable per-proband candidate gene table.

---

## 2026-07-15 — refactor-fraser-consensus

**Changed**
- `scripts/FRASER/fraser.R`: per-candidate logic wrapped into a `fraser_pipeline(candidates, i)` function, called from a loop over all candidates; added a progress print statement before the loop.
- `scripts/consensus/consensus.R`: per-candidate logic wrapped into a `consensus_pipeline(candidates, i)` function, called from a loop over all candidates. The script now reads `candidate_genes.csv`, `candidate_genes_extra.csv`, and `candidate_genes_automated.csv` itself (matching `fraser.R`) instead of receiving `candidates`/`candidate_genes_extra` paths and a proband index `i` as command-line arguments.
- `scripts/consensus/consensus.slurm`: updated to match the new `consensus.R` argument signature (`workdir`, `fc_exons`, `genome`, `gtf`); removed the per-candidate `Rscript` loop and `candidate_genes`/`candidate_genes_extra` line-count logic, since looping is now handled inside `consensus.R`.
- `scripts/rnaseq_helper_functions.R`: `candidate_genes_automated()` haemoglobin gene exclusion regex broadened from `HBA|HBB|HLA` to anchored prefixes covering `HBA, HBB, HLA, HBG, HBD, HBQ, HBE, HBZ`.
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`: `plot_hb_fraction()` legend moved to a horizontal orientation anchored to the top-right corner of the plot (was default right-side vertical legend).
- `RNAseq_shiny_v2.5.R`: bolded the "Information", "Software Version", and MANE reference card headers.

---

## 2026-07-13 — centralized-package-loading

**Changed**
- Pipeline and analysis scripts now load packages through the shared `load_install_library()` helper instead of individual `library()` calls, so missing packages are installed on demand. Consecutive `library()` calls were collapsed into single grouped `load_install_library(c(...))` calls, and each standalone script gained a `source()` of the helper file:
  - `scripts/ASE/ASE.R`
  - `scripts/OUTRIDER/outrider.R`
  - `scripts/featureCounts/featureCounts.R`
  - `scripts/featureCounts/rnaseq_helper_functions.R` (inside `gene_annotation()`; relies on the helper being sourced by its caller)
  - `scripts/lr_quant/lr_quant.R`
  - `scripts/FRASER/fraser.R`
  - `scripts/FRASER/fraser_gw.R`
  - `scripts/consensus/consensus.R`
- The recursive `library()` calls inside `load_install_library()` itself, plus `scripts/Shiny/create_credentials_db.R` and the `testthat` suite, were intentionally left using `library()`.

---

## 2026-07-08 — password_protection

**Added**
- `scripts/Shiny/create_credentials_db.R`: one-time setup script that creates `data/credentials.sqlite` (bcrypt-hashed passwords via `shinymanager::create_db()`). Passwords are replaced with `"CHANGE_ME"` placeholders — fill them in locally before running. The script aborts with a clear error if any placeholder is left unchanged. The database file is gitignored.
- `RNAseq_shiny_v2.5.R`: new `--use_password` command-line flag; when passed, the UI is wrapped with `shinymanager::secure_app()` and the server calls `shinymanager::secure_server()` to enforce login. Without the flag the app launches as before with no authentication. Flags can be combined: `Rscript RNAseq_shiny_v2.5.R --data_minimal --use_password`.
- `scripts/Shiny/global.R`: added `shinymanager` to the package list.
- `data/credentials.sqlite` added to `.gitignore`.

---

## 2026-07-06 — data-minimal-and-bugfixes

**Added**
- `data_minimal/`: minimal synthetic dataset (2 probands: RNA_101_03_PAX / MCM5, RNA_106_03_PAX / TTI1; 5 cohort samples; 25 chromosomes represented in OUTRIDER and FRASER results) for fast local development and testing of the Shiny app.

**Changed**
- `RNAseq_shiny_v2.5.R`: added `--data_minimal` command-line argument; when passed, the app loads from `data_minimal/` instead of `data/`.
- `scripts/Shiny/global.R`: `params$datadir` now resolves to `data_minimal/` when `use_data_minimal` is `TRUE`; added `header = TRUE` to all four `read.table()` calls (`fc_exons_raw.tsv`, `fc_exons_tpm.tsv`, `fc_genes_tpm.tsv`, `fc_genes_raw_ALL.tsv`) to support files without an implicit row-name column.
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`: `genemodel_plot()` — `candidate$position` is now coerced with `as.character()` before `strsplit()` and resulting NAs are filtered out, preventing a crash when position is empty; `manhattan_plot()` — returns `plot(0, main = 'no data available')` early when the input data frame is NULL, empty, or contains no rows for the requested sample.

---

## 2026-07-03 — outrider-hb-filter

**Changed**
- `scripts/OUTRIDER/outrider.R`: haemoglobin genes (`HBB`, `HBA-1`, `HBA-2`) are now excluded from `genes_counts` before both `OutriderDataSet()` calls (gene-level and exon-level). Gene-level filtering uses `%in%` on rownames; exon-level filtering uses `grepl('^(HBB|HBA-1|HBA-2)_', ...)` to match the `geneID_ensemblID_transcriptID_exonID` rowname format.

---

## 2026-07-02 — candidates-extra-column

**Changed**
- `scripts/featureCounts/featureCounts.R`, `scripts/FRASER/fraser.R`, `scripts/OUTRIDER/outrider.R`, `scripts/consensus/consensus.R`, `scripts/cp_and_cleanup.R`, `scripts/Shiny/global.R`: added `candidates_extra = candidates_extra[, colnames(candidates)]` before every `rbind(candidates, candidates_extra)` to drop any extra columns in `candidate_genes_extra.csv` before merging. This prevents column-mismatch errors when the extra CSV has more columns than `candidate_genes.csv`.

---

## 2026-06-23 — new-plots

**Added**
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`: new `plot_hb_fraction()` function — stacked bar chart showing the fraction of total reads attributed to a user-specified set of genes (default: HBA1, HBA2, HBB, HBG1, HBG2) per sample. Hover tooltip shows sample name, gene ID, percentage of total reads, and raw read count.
- `scripts/tests/testthat/test_helper_functions.R`: 7 unit tests for `plot_hb_fraction()` covering return type, bar chart trace type, fraction range (0–100%), correct trace count, single-gene edge case, custom gene list, and exclusion of the `Length` column.

**Changed**
- `RNAseq_shiny_v2.5.R`: replaced the "Search expression" datatable with a per-gene fraction-of-total-reads bar plot using `plot_hb_fraction()`; gene selection uses `selectizeInput` with server-side loading to handle the full genome-wide gene list efficiently. A fixed haemoglobin multi-gene stacked bar plot is shown below as a second card in the same tab.

---

## 2026-06-18 — candidates-extra

**Changed**
- `scripts/featureCounts/featureCounts.R`, `scripts/FRASER/fraser.R`, `scripts/OUTRIDER/outrider.R`, `scripts/consensus/consensus.R`, `scripts/cp_and_cleanup.R`, `scripts/Shiny/global.R`: all scripts now merge `candidates_extra` from a local CSV (path stored in `configs.json` under `general.candidate_genes_extra`) into `candidates` after loading `candidate_genes.csv`. The CSV is downloaded from Google Sheets by running `update_genes.sh` before the pipeline. The URL is passed as a command-line argument in slurm scripts; `cp_and_cleanup.R` and `global.R` read it directly from `configs.json`.
- `scripts/FRASER/fraser.slurm`, `scripts/OUTRIDER/outrider.slurm`, `scripts/consensus/consensus.slurm`: updated to read `candidate_genes_extra` from `configs.json` and pass it as a new trailing argument to their respective R scripts.
- `README.md`: added `update_genes.sh` as Step 2 in the pipeline overview diagram and usage section; renumbered subsequent steps accordingly.

---

## 2026-06-16 — minorfixes

**Changed**
- `RNAseq_shiny_v2.5.R`: updated BAM file path from `/scratch/raredisease_rnaseq/results_06_01_2026/star_salmon/` to `/project/def-rallard/COMMUN/raredisease_rnaseq/results_nextflow_rnasplice_09_05_2026/star_salmon/`.
- `RNAseq_shiny_v2.5.R`: merged the gene model slider and plot into a single card so the slider is aligned with the plot.
- `scripts/Shiny/rnaseq_shinyhelper_functions.R`, `RNAseq_shiny_v2.5.R`, `RNAseq_shiny_v2.4.R`: renamed `plotting_coverage()` to `genemodel_plot()`.
- `scripts/Shiny/global.R`, `scripts/Shiny/reactive_module.R`, `RNAseq_shiny_v2.5.R`: the app no longer throws an error when `gwASE.tsv` or `gwImprinted.tsv` are absent — missing files are handled gracefully with NULL checks, empty table fallbacks, and a logged warning.
- `scripts/FRASER/fraser.R`: wrapped the FRASER pipeline in a `tryCatch()` block to handle the intermittent featureCounts SAF error ("no features were loaded"), which occurs when a candidate gene region has no split reads. On failure, an empty CSV is written to prevent the sample from being re-run indefinitely.
- `scripts/cp_and_cleanup.R`: section 7 cp commands now guarded by `Sys.glob()` checks — files are only copied if they exist.
- `.gitignore`: added `scripts/**/.*` to exclude hidden files (e.g. `.DS_Store`) at any depth under `scripts/`.
- `RNAseq_shiny_v2.5.R` show alll hpo terms for a proband.
- `RNAseq_shiny_v2.5.R`: added a `candidates_table` to the Proband Selection tab listing all probands with their candidate gene IDs (comma-separated per proband); table is placed to the right of the `selectInput` using a `layout_columns(col_widths = c(3, 9))` layout; displays 10 rows per page.

---

## 2026-06-15 — code-standardisation

**Added**
- Unit tests for `plot_expression_cohort()` and `plot_expression_family()` in `scripts/tests/testthat/test_helper_functions.R`.
- `plot_expression_cohort()` and `plot_expression_family()` helper functions extracted from `RNAseq_shiny_v2.5.R` into `scripts/Shiny/rnaseq_shinyhelper_functions.R`.

**Changed**
- Full code standardisation pass across all R scripts: consistent `=` assignments, `TRUE`/`FALSE` literals, section headers, indentation, and removal of dead commented-out code.
- Hard-coded paths updated for `/project/` HPC mount.
- FRASER and consensus scripts now skip already-processed samples.

---

## 2026-05-19 — ase

**Changed**
- Refactored `ASE.R`.
- Refactored `RNAseq_shiny` (now `RNAseq_shiny_v2.5.R`); modularised reactive inputs into `reactive_module.R`.

---

## 2026-04-24 — ase

**Changed**
- Allele-specific expression analysis v1.
- Minor UI improvements to the Shiny dashboard.
- Consensus: added exon-skipping event detection.

---

## 2026-03-27 — lr_quant

**Changed**
- Long-read RNA-seq analysis added under `scripts/lr_quant/`, based on the [PacBio Iso-Seq reference pipeline](https://isoseq.how/getting-started.html).
- Added download button for the gene prioritisation table.

**Fixed**
- Bug fixes for various edge cases.

---

## 2026-03-27 — bugfixes

**Fixed**
- MANE transcript deduplication (duplicate entries can exist).
- Gene prioritisation table and FRASER summary statistics.

---

## 2026-03-26

**Fixed**
- Bug fixes related to mitochondrial (MT) genes.

---

## 2026-03-24

**Changed**
- Allele-specific expression module added to the Shiny dashboard.

---

## 2026-03-16 — gene-prioritisation

**Fixed**
- Gene prioritisation table logic updated and corrected.

---

## 2026-02-26 — gene-prioritisation

**Fixed**
- Added HPO term names to the gene prioritisation table.

---

## 2026-02-24

**Fixed**
- Minor improvements to gene prioritisation table content.
- Pass per-exon min p-value and max z-score to the genome-wide OUTRIDER view.

---

## 2026-02-20 — gene-prioritisation

**Added**
- Gene prioritisation table combining HPO terms, FRASER, and OUTRIDER gene lists.

**Fixed**
- Minor dashboard improvements.

---

## 2026-02-19 — manhattan-plot

**Fixed**
- OUTRIDER Manhattan plot: point shape now reflects fold-change direction (over/under-expression).

---

## 2026-02-18

**Changed**
- Split the proband selector into a gene-level and sample-level selector.

---

## 2026-02-17 — gwFRASER

**Added**
- Genome-wide OUTRIDER Manhattan plot (manhattan plot function extended accordingly).

**Changed**
- Standardised OUTRIDER output column names.
- BAM subsets now limited to ±5 kb around candidate genes to reduce storage.

**Fixed**
- Updated README.
- Corrected number of genes shown on the genome-wide FRASER plot.

---

## 2026-01-29 — OUTRIDER-per-exon

**Added**
- OUTRIDER results for all candidate exons.
- Genome-wide FRASER results (Manhattan plot and data table).

---

## 2026-01-28 — modern-UI

**Changed**
- Migrated Shiny UI to `bslib` with Bootstrap 5 theme.

---

## 2026-01-22 — error-handling

**Changed**
- Produce placeholder plots when no gene or expression data is available.
- Removed automatic unzipping of the data archive (too cumbersome).

**Fixed**
- Several bugs triggered when multiple candidate genes were present.

---

## 2026-01-20 — new-genes

**Added**
- OUTRIDER p-value threshold selector in the dashboard.

**Changed**
- Parameters now read from a single `configs.json` file.
- `RNAseq_shiny_v2.4.R`: refactored proband index `i` to be defined reactively.

**Fixed**
- Minor refactor to accommodate new gene types (including lncRNAs).
- Bug: not all BAM alignments shown when multiple candidate genes present.
- Bug: incorrect `gsub('03$')` pattern for sample `HSJ_032`.

---

## 2026-01-09

**Changed**
- Minor refactor to accommodate new samples.
- Moved as many parameters as possible into the `.slurm` scripts.

---

## 2026-01-06 — coverage-slider

**Added**
- Slider widget for the coverage plot genomic window.

---

## 2025-12-18 — v2.4

**Changed**
- Updated README, LICENSE, and VERSION.json.

---

## 2025-12-17 — v2.4

**Added**
- `rnaseq_helper_functions.R`: coverage plotting and gene model preparation extracted from `fraser.R`.
- Option to display ±1 kb or ±5 kb coverage window.

**Changed**
- Reference transcript now selected by MANE (Matched Annotation from NCBI and EMBL-EBI).
- Major refactor of `fraser.R`.
- Gene model preparation moved to `featureCounts.R`.

**Fixed**
- Minor Shiny app simplifications.

---

## 2025-12-05 — v2.3

**Added**
- OUTRIDER per-exon analysis and corresponding table in the dashboard.

**Changed**
- Separate coverage plots when multiple mutations are present.
- FASTA sequence displayed as HTML with mutations highlighted in bold.
- Minor refactor of `outrider.R`.

**Fixed**
- Coverage plot hidden when no mutation is defined.
- Incorrect mutation location for sample `HSJ_003_03`.

---

## 2025-11-27 — v2.2

**Added**
- Consensus FASTA sequence generation (`consensus/`).
- This changelog.

**Changed**
- Migrated and updated `RNAseq_version.json` to `scripts/`.
- Standardised script naming to `*.sh` / `*.slurm` / `*.R`.

**Fixed**
- FRASER: removed unused `*closeup.pdf` plot generation.
