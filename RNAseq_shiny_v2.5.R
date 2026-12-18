# Usage: Rscript RNAseq_shiny_v2.5.R
use_data_minimal = FALSE
if(Sys.info()['nodename'] == 'shiny-sebastien') {
  use_password     = TRUE;
  use_server       = TRUE
} else {
  use_password     = FALSE
  use_server       = FALSE
}

  
# Resolve directories:
params = list()
params$datadir = if (use_data_minimal) file.path(getwd(),"data_minimal") else file.path(getwd(),"data")
params$scriptsdir = if (dir.exists(file.path(getwd() ,"scripts"))) {
  file.path(getwd() ,"scripts")} else {
  file.path(params$datadir,"scripts")
  }

# Dataset directories the in-app "Dataset" selector can switch between:
# every top-level directory in the repo whose name starts with "data"
# (e.g. "data", "data_PBMC", "data_minimal").
params$dataset_dirs = list.files(getwd(), pattern = "^data", full.names = TRUE)
params$dataset_dirs = params$dataset_dirs[dir.exists(params$dataset_dirs)]
names(params$dataset_dirs) = basename(params$dataset_dirs)

# Source
source(file.path(params$scriptsdir, "Shiny/global.R"),chdir = T)
source(file.path(params$scriptsdir, "Shiny/rnaseq_shinyhelper_functions.R"),chdir = T)
source(file.path(params$scriptsdir, "Shiny/reactive_module.R"),chdir = T)

# Load all datasets into a single list (one entry per dataset directory)
all_datasets = list()
all_datasets[[basename(params$datadir)]] = load_rnaseq_dataset(params$datadir)

# Expose the current dataset's objects as top-level variables, since the rest
# of the app (below, and reactive_module.R) references them directly
list2env(all_datasets[[basename(params$datadir)]], envir = globalenv())


#####
##### Credentials (SQLite database — run scripts/Shiny/create_credentials_db.R once to create it)
#####
if (use_password) {
  credentials_db = file.path(params$datadir, "credentials.sqlite")
  if (!file.exists(credentials_db))
    stop("Credentials database not found. Run: Rscript scripts/Shiny/create_credentials_db.R")
}

#####
##### UI
#####
logger::log_info('Defining UI')
app_ui = page_fluid(
  theme = theme,

  # Title header
  title = "RNAseq dashboard",
  div(
    class = "text-white p-3 mb-4 d-flex justify-content-between align-items-center flex-wrap",
    style = "background-color: #9c581f;",
    uiOutput("dynamic_title"),
    div(
      style = "min-width: 220px; color: black;",
      selectInput(
        inputId = "dataset_choice",
        label = "Dataset:",
        # With authentication, choices are filled in after login from the user's allowed datasets
        choices = if (use_password) NULL else names(params$dataset_dirs),
        selected = if (use_password) NULL else basename(params$datadir)
      )
    )
  ),

  tabsetPanel(
    id = "main_tabs",

    ###  Selection & Info
    tabPanel('Proband Selection',
             card(
               selectInput(
                 inputId = "proband",
                 label = h4("Select a proband:"),
                 choices = sort(unique(candidates$proband)),
                 selected = 'HSJ_001_03_PAX'),
               reactive_data_UI("reactive_data"),
               div(imageOutput("mainimage"), class = "text-center")
             ),
             card(
               card_header(strong("Information")),
               htmlOutput("description")),
             card(
               card_header(strong("Software Version")),
               'Dashboard is further defined here: https://github.com/Michaud-Lab/raredisease_rnaseq',
               DTOutput("Version")
             )
    ),

    ### Summary
    tabPanel('Summary',
             card(
               card_header(strong("Search genes/probands")),
               reactableOutput("candidates_table"),
               height = "1200px"
             )
    ),

    ### Proband notes (editable, saved to tmp/proband_notes_<dataset>.csv)
    tabPanel('Notes',
             card(
               card_header(strong("Proband notes")),
               "Double-click a cell in the Note column to edit it; changes are saved automatically.",
               DTOutput("proband_notes_table")
             )
    ),

    ### Plot of Expression
    tabPanel("Plot",
             card(plotlyOutput("Expression_tpm",width = "1500px")),
             card(plotlyOutput("Expression_normcounts",width = "1500px"))
    ),

    ### Data table
    tabPanel("OUTRIDER",
             card(
               card_header(strong('OUTlier in RNA-Seq fInDER')),
               'Identification of aberrant gene expression in RNA-seq data, Outliers are identified as read counts that significantly deviate from the population  
               (Note that HB genes, HLA and SELPLG are likely statistical artefacts are therefore filtered out).',
               card_header(strong('Genome-wide significance')),
               plotOutput("gwOUTRIDER", width = '1500px', height = "600px")),
             card(
               fill=FALSE,
               height='200px',
               card_header(strong('Candidate gene')),
               DTOutput("candidates_OUTRIDER")),
             card(
               card_header(strong('Candidate exons')),
               DTOutput("candidates_OUTRIDER_exons")),
             card(
               card_header(strong('All significant genes')),
               selectInput("pvalue", "Select a p-value threshold:",
                           choices = c(0.05,0.01,0.005,0.001,0.0005),
                           selected = 0.005),
               DTOutput("table_OUTRIDER")),
             card(
               card_header(strong('All significant exons (p<0.01)')),
               DTOutput("significant_OUTRIDER_exons")
             )
    ),

    ### Plot of Structural variation
    tabPanel(
      "FRASER",
      card(
        card_header(strong('Find RAre Splicing Events in RNAseq Data')),
        'Identification of aberrant splicing events from RNAseq. Outliers are identified intron retention / exon skipping events that significantly deviate from the population  
        (Note that HB genes, HLA and SELPLG are likely statistical artefacts are therefore filtered out).'),
      card(
        card_header(strong('Genome-wide significance')),
        plotOutput("gwFRASER", width = '1500px', height = "600px")),
      card(
        card_header(strong('Significant splicing events (below adj. p-value < 0.05)')),
        DTOutput("gwFRASER_table")
      ),
      card(
        card_header(strong('Splice site map')),
        'Splice site map on top, with new exons and junctions in proband in yellow or red line.',
        'Splice site map generated in an annotation-free fashion based on RNA-seq coverage of split reads.',
        'As such, introns/exons may differ from actual genome annotation.',
        'In red, proband of interest. In blue, five representative samples of the population.',
        imageOutput("Sashimi",width = "1200px")
      )
    ),
    
    ### Gene model (interactive plotly version)
    tabPanel("Gene model",
             card(
               card_header(strong('Gene model and splicing significance values from FRASER (interactive)')),
               sliderInput(
                 inputId = "sliderConfInt_plotly",
                 label = "Reference coverage interval width (e.g. 0.5 = 25th-75th percentile)",
                 min = 0.5,
                 max = 0.99,
                 value = 0.5,
                 step = 0.01,
                 width = '100%'
               )
             ),
             card(
               # message shown while the figure is (re)computed; hidden as soon as the plot arrives
               div(id = "genemodel_progress", style = "display:none; padding: 20px; font-size: 20px; color: #6c757d;", "Plotting in progress..."),
               tags$script(HTML("
                 $(document).on('shiny:recalculating', function(e) { if (e.target.id === 'Figure_splicing_statistics_plotly') $('#genemodel_progress').show(); });
                 $(document).on('shiny:value shiny:error', function(e) { if (e.target.id === 'Figure_splicing_statistics_plotly') $('#genemodel_progress').hide(); });
               ")),
               plotlyOutput("Figure_splicing_statistics_plotly", width = '1500px', height = "1250px")),
             card(
               htmlOutput('Figure_genemodel_legend'))
    ),

    ### Gene fusions (Arriba)
    tabPanel(
      "Gene fusion",
      card(
        card_header(strong('Gene fusions')),
        'Gene fusions and other structural rearrangements called from RNAseq with Arriba (high-confidence events only).',
        'Select a fusion event to display its plot (numbered as in the table below).'),
      card(
        card_header(strong('Fusion events for the selected proband')),
        DTOutput("fusion_table")),
      uiOutput("fusion_plots")
    ),
    
    ### Plot of Structural variation
    tabPanel("IGV",
             card(
               height = "250px",
               card_header(strong('Integrative Genome Viewer')),
               useShinyjs(), # Initialize shinyjs
               uiOutput("igv_view_ui")),
             card(
               igvShinyOutput('igvShiny', width = "100%", height = "800px") 
             )
    ),

    ### gene prioritisation
    tabPanel(
      "Gene prioritization",
      card(card_header(strong("Gene prioritization")),
           downloadButton("gp_download", "Download CSV"),
           selectInput("geneprior_rm", "Remove missing data in column:",
                       choices = c('gene score','OUTRIDER gene zScore','OUTRIDER gene pValue','FRASER gene pValue','OUTRIDER exon zScore','OUTRIDER exon pValue'),
                       selected = 'gene score'),
           DTOutput("gp"),height = "600px")
    ),

    ### ASE
    tabPanel(
      "ASE",
      card(
        card_header(strong('Allele Specific Expression')),
        htmlOutput('ase_legend')),
      card(
        card_header(strong('Genome-wide significance (Manhattan plot)')),
        plotOutput("gwASE", width = '1500px', height = "600px")),
      card(card_header(strong("Genome-wide significance (table, p<0.01)")),
           DTOutput("gwASE_table"),height = "600px"),
      card(card_header(strong("Known Imprinted genes (table)")),
           DTOutput("gwImprinted_table"),height = "600px"),
      card(card_header(strong("X-chromosome (table)")),
           DTOutput("gwX_table"),height = "600px")
    ),

    ### Plot of Structural variation
    tabPanel("fasta",
             card(
               card_header(strong('Transcribed sequences: reference / alternate')),
               em('dashes (---) in reference/alternate correspond to intron retention/exon skipping events, respectively, variants in ',strong('bold'), 'candidate variant in blue.'),
               htmlOutput("fasta")
             )
    ),

    ### Search expression
    tabPanel("Search expression",
             card(
               card_header(strong("Gene expression across samples (fraction of total reads)")),
               selectizeInput("gene_search", label = "Select a gene:",
                              choices = NULL,
                              selected = NULL,
                              options = list(placeholder = 'Type a gene name...')),
               plotlyOutput("searchExpression", height = "600px")
             ),
             card(
               card_header(strong("Haemoglobin gene expression (fraction of total reads)")),
               plotlyOutput("hb_barplot", height = "600px")
             ),
             card(
               card_header(strong("Total reads assigned to a genic region per sample")),
               plotlyOutput("total_reads_barplot", height = "600px")
             )
    ),

    ### Per-gene OUTRIDER statistics
    tabPanel("Search stats",
             card(
               card_header(strong("OUTRIDER statistics for a gene of interest")),
               'Per-sample OUTRIDER results (all cohort samples) for a single gene, searched by symbol.',
               selectizeInput("stats_gene_search", label = "Select a gene:",
                              choices = NULL,
                              selected = NULL,
                              options = list(placeholder = 'Type a gene name...')),
               selectInput("stats_sample_search", label = "Select a sample:",
                           choices = NULL,
                           selected = NULL),
               DTOutput("table_gene_statistics"),
               height = "800px"
             ),
             card(
               card_header(strong("FRASER splicing statistics for a gene of interest")),
               'Per-sample minimum FRASER splicing p-value/adj. p-value (all cohort samples), exact gene symbol match only.',
               DTOutput("table_gene_fraser"),
               height = "600px"
             )
    ),

    ### multiQC
    tabPanel(
      "MultiQC",
      card(
        card_header(h3('Quality Control metrics')),
        selectInput("multiQCs", "Select a multiQC:",
                    choices = c(1,2),
                    selected = 1),
        height = "200px"),
      card(
        htmlOutput("htmlViewer"))
    )
  )
)
ui = if (use_password) secure_app(app_ui) else app_ui



#####
##### server
#####
logger::log_info('Defining back-end server')
server = function(input, output, session) {

  ### Currently logged-in user, used to tag every log_info() call below; "local" when auth is disabled
  logged_user = reactiveVal(if (use_password) NA_character_ else "local")

  if (use_password) {
    # timeout = minutes of inactivity before shinymanager logs the user out (shinymanager default is 15; 0 = never)
    auth = secure_server(check_credentials = check_credentials(credentials_db), timeout = 240)

    ### Log which user logged in (once per session)
    user_logged = reactiveVal(FALSE)
    observeEvent(auth$user, {
      req(auth$user)
      if (!user_logged()) {
        logged_user(auth$user)
        logger::log_info(paste0("[", logged_user(), "] User logged in"))
        user_logged(TRUE)
      }
    })
  }

  ### Log every tab switch
  observeEvent(input$main_tabs, {
    logger::log_info(paste0("[", logged_user(), "] ", input$main_tabs, ' tab selected'))
  })

  ##### datasets the logged-in user may access: "datasets" column of the credentials DB
  ##### ("*" = all, otherwise comma-separated names, e.g. "data,data_PBMC"). No column / empty = none.
  allowed_ds = reactive({
    if (!use_password) return(names(params$dataset_dirs))
    req(auth$user)
    a = trimws(strsplit(as.character(auth$datasets), ",")[[1]])
    if ("*" %in% a) names(params$dataset_dirs) else intersect(a, names(params$dataset_dirs))
  })

  observeEvent(allowed_ds(), {
    default = if (basename(params$datadir) %in% allowed_ds()) basename(params$datadir) else allowed_ds()[1]
    updateSelectInput(session, "dataset_choice", choices = allowed_ds(), selected = default)
  })

  ##### active dataset ("data" / "data_PBMC"), driven by the "Dataset" selector.
  ##### load_rnaseq_dataset() is called here, already-loaded datasets are cached so
  ##### switching back to one doesn't re-read it from disk.
  loaded_datasets = reactiveVal(all_datasets)

  active_ds = reactive({
    req(input$dataset_choice, input$dataset_choice %in% allowed_ds())  # server-side enforcement
    cache = loaded_datasets()
    if (is.null(cache[[input$dataset_choice]])) {
      logger::log_info(paste0("[", logged_user(), "] Loading dataset ~ ", input$dataset_choice))
      cache[[input$dataset_choice]] = load_rnaseq_dataset(params$dataset_dirs[[input$dataset_choice]])
      loaded_datasets(cache)
    }
    cache[[input$dataset_choice]]
  })

  ### Refresh every dataset-dependent choice list when the user switches datasets
  observeEvent(input$dataset_choice, {
    ds = active_ds()
    logger::log_info(paste0("[", logged_user(), "] Dataset switched to ", input$dataset_choice))

    probands = sort(unique(ds$candidates$proband))
    updateSelectInput(session, "proband", choices = probands,
                       selected = probands[1])

    updateSelectizeInput(session, "gene_search",
                         choices = sort(unique(ds$fc_genes_raw_ALL$geneID)),
                         selected = 'LDHA',
                         server = TRUE)

    updateSelectizeInput(session, "stats_gene_search",
                         choices = sort(unique(ds$table_genes_OUTRIDER$geneID)),
                         selected = 'MCM5',
                         server = TRUE)

    updateSelectInput(session, "stats_sample_search",
                      choices = c('All samples' = 'All', sort(unique(ds$table_genes_OUTRIDER$sampleID))),
                      selected = 'All')

    updateSelectInput(session, "multiQCs",
                      choices = seq_along(ds$html_files),
                      selected = 1)
  }, ignoreNULL = TRUE)

  #####
  ##### reactive data (module)
  #####
  rd = reactive_data_server(
    id           = "reactive_data",
    proband      = reactive(input$proband),
    pvalue       = reactive(input$pvalue),
    geneprior_rm = reactive(input$geneprior_rm),
    active_ds    = active_ds
  )

  #####
  ##### outputs
  #####
  ### dynamic title
  output$dynamic_title = renderUI({
    candidates = active_ds()$candidates
    titlePanel(
      paste0("RNAseq dashboard ~~~ ",ifelse(grepl('PAX',candidates$proband[rd$i()]),"PAXgene (Proband: ","PBMC (Proband: "),candidates$proband[rd$i()], ', geneID: ',candidates$geneID[rd$i()],')')
       )
  })

  ### Image
  output$mainimage = renderImage({
    list(
      src = file.path(params$datadir,'input/CHUSJ_CR_Bioinformatique_V2.png'), #path to the file
      contentType = "image/png",
      width = 400,
      alt = "My Figure"
    )},deleteFile = FALSE)

  ### Plotly expression: TPM and OUTRIDER normcounts
  output$Expression_tpm = renderPlotly({
    sp = rd$reactive_inputs()$tpm_split
    plot_expression_cohort(sp$child, sp$adults, sp$patient, unit = 'TPM')
  })
  output$Expression_normcounts = renderPlotly({
    sp = rd$reactive_inputs()$nc_split
    if (is.null(sp)) return(plotly_message('OUTRIDER normcounts not available for this dataset'))
    plot_expression_cohort(sp$child, sp$adults, sp$patient, unit = 'OUTRIDER normcounts')
  })

  ### OUTRIDER table
  output$table_OUTRIDER = renderDT({
    data = omim_link_geneID(rd$reactive_inputs()$table_OUTRIDER[rd$reactive_inputs()$table_OUTRIDER$pValue < as.numeric(input$pvalue),])
    datatable(
      data,
      rownames = FALSE,
      escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 100)
    )
  })

  ### OUTRIDER candidate gene table
  output$candidates_OUTRIDER = renderDT({
    data = omim_link_geneID(rd$reactive_inputs()$table_OUTRIDER_candidate)
    datatable(
      data,
      rownames = FALSE,
      escape = -which(colnames(data) == 'geneID'),
      options = list(dom = 'tir',info = FALSE)
    )
  })

  ### OUTRIDER candidate exon table
  output$candidates_OUTRIDER_exons = renderDT({
    data = omim_link_geneID(rd$reactive_inputs()$table_perexons_OUTRIDER_candidate)
    datatable(
      data,
      rownames = FALSE,
      escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 50)
    )
  })

  ### OUTRIDER significant exon table
  output$significant_OUTRIDER_exons = renderDT({
    data = omim_link_geneID(rd$reactive_inputs()$table_perexons_OUTRIDER_significant)
    datatable(
      data,
      rownames = FALSE,
      escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 50)
    )
  })

  ### Sashimi plots FRASER
  output$Sashimi = renderImage({
    candidates = active_ds()$candidates
    list(
      src = paste0(active_ds()$datadir,"/sashimis/gene_",candidates$geneID[rd$i()],"_",candidates$proband[rd$i()],'_sashimi.png')[1], #path to the file
      contentType = "image/png",
      width = 900,
      alt = "My Figure"
    )}, deleteFile = FALSE)

  ### gene prioritization Table
  output$gp = renderDT({
    datatable(rd$gene_prioritization_data(),
              rownames = TRUE,options = list(pageLength = 100,columnDefs = list(list(className = 'dt-center', targets = "_all"))))
  })

  ### DOWNLOAD gene prioritization Table
  output$gp_download = downloadHandler(
    filename = function() {
      candidates = active_ds()$candidates
      paste0("gene_prioritization_", candidates$geneID[rd$i()],'_',candidates$proband[rd$i()], ".csv")
    },
    content = function(file) {write.csv(rd$gene_prioritization_data(),file,row.names = FALSE)}
  )

  ### genome-wide OUTRIDER
  output$gwOUTRIDER = renderPlot({
    manhattan_plot(res_dt=active_ds()$gwOUTRIDER,sample = active_ds()$candidates$proband[rd$i()],geneID = 'geneID',pvalue = 'pValue',pcutoff = 0.01,shape = TRUE)
  })

  ### genome-wide FRASER
  output$gwFRASER = renderPlot({
    manhattan_plot(res_dt=active_ds()$gwFRASER,sample = active_ds()$candidates$proband[rd$i()])
  })

  output$gwFRASER_table = renderDT({
    datatable(
      gwFRASER_table(res_dt=active_ds()$gwFRASER,sample = active_ds()$candidates$proband[rd$i()]),
      rownames = FALSE,options = list(pageLength = 100,columnDefs = list(list(className = 'dt-center', targets = "_all"))))
  })

  ### Gene fusions (Arriba), filled by scripts/cp_and_cleanup.R:
  ###   <datadir>/arriba/fusions_filtered.tsv                           the fusion table of all probands (see global.R)
  ###   <datadir>/arriba/fusions_<proband>_<row>_<gene1>_<gene2>.pdf    one plot per table row
  # The PDFs are served to the browser through a resource path (one per dataset, so sessions
  # on different datasets don't overwrite each other's mapping)
  fusion_prefix = reactive({
    ds = active_ds()
    prefix = paste0("fusions_", basename(ds$datadir))
    fusion_dir = file.path(ds$datadir, "arriba")
    if (dir.exists(fusion_dir)) addResourcePath(prefix, fusion_dir)
    prefix
  })

  # Fusion events of the selected proband (NULL if there are none): the cohort-wide table
  # active_ds()$fusions_filtered is read once with the dataset, here only its rows for this
  # proband are kept. "plot" numbers them in file order, the numbering used in the PDF names.
  fusion_data = reactive({
    req(input$proband)
    all_fusions = active_ds()$fusions_filtered
    d = all_fusions[all_fusions$sample == input$proband, , drop = FALSE]
    if (nrow(d) == 0) return(NULL)
    cbind(plot = seq_len(nrow(d)), d)
  })

  output$fusion_table = renderDT({
    d = fusion_data()
    if (is.null(d))
      return(datatable(data.frame(Message = paste0("No high-confidence fusion events detected for ", input$proband)),
                       rownames = FALSE, options = list(dom = 't')))
    # Long sequence / read-name columns are left out of the table
    keep = intersect(c('plot', 'gene1', 'gene2', 'type', 'breakpoint1', 'breakpoint2', 'site1', 'site2',
                       'split_reads1', 'split_reads2', 'discordant_mates', 'coverage1', 'coverage2',
                       'confidence', 'reading_frame', 'tags', 'retained_protein_domains'), colnames(d))
    data = omim_link_geneID(d[, keep, drop = FALSE])
    datatable(data, rownames = FALSE,
              escape = -which(colnames(data) %in% c('gene1', 'gene2')),
              options = list(pageLength = 50, columnDefs = list(list(className = 'dt-center', targets = "_all"))))
  })

  # Selector of the fusion event to plot (rebuilt, and reset to the first event, when the proband changes)
  output$fusion_plots = renderUI({
    d = fusion_data()
    if (is.null(d)) return(NULL)
    choices = setNames(seq_len(nrow(d)), paste0(seq_len(nrow(d)), ". ", d$gene1, " :: ", d$gene2, " (", d$type, ")"))
    tagList(
      selectInput("fusion_select", "Select a fusion event to plot:", choices = choices, selected = 1, width = "500px"),
      uiOutput("fusion_plot_one"))
  })

  # Only the PDF of the selected fusion is embedded
  output$fusion_plot_one = renderUI({
    d = fusion_data()
    req(d, input$fusion_select)
    i = as.integer(input$fusion_select)
    req(i %in% seq_len(nrow(d)))
    prefix = fusion_prefix()
    pdfs = list.files(file.path(active_ds()$datadir, "arriba"), pattern = "\\.pdf$")
    stem = paste0("fusions_", input$proband, "_")
    pdfs = pdfs[startsWith(pdfs, stem)]
    # file name is fusions_<proband>_<row>_<gene1>_<gene2>.pdf: pull out <row>
    row_of_pdf = suppressWarnings(as.integer(sub("_.*", "", substring(pdfs, nchar(stem) + 1))))
    pdf = pdfs[which(row_of_pdf == i)]
    card(
      if (length(pdf) == 0) {
        em("Plot not found for this event.")
      } else {
        tags$iframe(src = paste0(prefix, "/", URLencode(pdf[1])),
                    width = "100%", height = "800px", style = "border: 0;")
      },
      full_screen = TRUE
    )
  })

  ### IGV: selector of what to show: the candidate gene (default) or a breakpoint of one of the proband's Arriba fusions.
  ###   Breakpoint BAMs: <datadir>/arriba/breakpoint_bams/<sample>_<k>_<gene1>_<gene2>_bp1.bam / _bp2.bam (see scripts/arriba/arriba.R; k = the fusion's "plot" number)
  ###   Gene BAMs:       <datadir>/bams_subset/gene<gene>_chr<chr>_<start-5000>_<stop+5000>/<proband>_sorted_chrN.bam
  ### The BAMs (+ their .bai) are not read into R: they are served to igv.js through resource paths, one per dataset (like
  ### the fusion PDFs), and igv.js fetches only the region it displays.
  breakpoint_bam = function(d, i, n) {
    tag = gsub("[^A-Za-z0-9._-]", "_", paste(d$sample[i], d$plot[i], d$gene1[i], d$gene2[i], sep = "_"))
    file.path(active_ds()$datadir, "arriba", "breakpoint_bams", paste0(tag, "_bp", n, ".bam"))
  }
  igv_gene_prefix = reactive({
    ds = active_ds()
    prefix = paste0("igvgenebams_", basename(ds$datadir))
    gene_bams_dir = file.path(ds$datadir, "bams_subset")
    if (dir.exists(gene_bams_dir)) addResourcePath(prefix, gene_bams_dir)
    prefix
  })

  output$igv_view_ui = renderUI({
    candidates = active_ds()$candidates
    choices = setNames("gene", paste0("Gene: ", candidates$geneID[rd$i()]))
    d = fusion_data()
    if (!is.null(d)) {
      for (i in seq_len(nrow(d))) for (n in 1:2) {
        if (file.exists(breakpoint_bam(d, i, n)))
          choices = c(choices, setNames(paste0(i, "_", n),
            paste0("Fusion ", i, ": ", d$gene1[i], " :: ", d$gene2[i], " - breakpoint ", n, " (chr", d[[paste0("breakpoint", n)]][i], ")")))
      }
    }
    selectInput("igv_view", "Show in IGV:", choices = choices, selected = "gene", width = "600px")
  })

  # The alignment is loaded as soon as the viewer is ready (igvReady fires each time the widget is (re)rendered)
  # and each time the selector changes.
  igv_loaded = reactiveVal(character(0))   # track names currently loaded
  observeEvent(list(input$igvReady, input$igv_view), {
    req(input$igv_view)
    ds = active_ds()
    candidates = ds$candidates
    if (input$igv_view == "gene") {
      gene_subdir = paste0('gene',candidates$geneID[rd$i()],'_chr',candidates$chromosome[rd$i()],'_',candidates$start[rd$i()]-5000,'_',candidates$stop[rd$i()]+5000)
      bam_name = paste0(candidates$proband[rd$i()],"_sorted_chrN.bam")
      bamFile = file.path(ds$datadir, "bams_subset", gene_subdir, bam_name)
      bamURL = paste0(igv_gene_prefix(), "/", URLencode(gene_subdir), "/", URLencode(bam_name))
      region = paste0("chr",candidates$chromosome[rd$i()],":",candidates$start[rd$i()],"-",candidates$stop[rd$i()])
      trackName = input$proband
      msg = paste0(candidates$proband[rd$i()], " ~ ", candidates$geneID[rd$i()])
    } else {
      d = fusion_data()
      req(d)
      idx = as.integer(strsplit(input$igv_view, "_")[[1]])
      req(idx[1] <= nrow(d))
      bamFile = breakpoint_bam(d, idx[1], idx[2])
      bamURL = paste0(fusion_prefix(), "/breakpoint_bams/", URLencode(basename(bamFile)))   # fusion_prefix() serves <datadir>/arriba
      bp = strsplit(d[[paste0("breakpoint", idx[2])]][idx[1]], ":")[[1]]
      region = paste0("chr", bp[1], ":", max(1, as.integer(bp[2]) - 500), "-", as.integer(bp[2]) + 500)
      trackName = paste0(d$gene1[idx[1]], "::", d$gene2[idx[1]], " bp", idx[2])
      msg = paste0(d$sample[idx[1]], " ~ ", trackName)
    }
    if (!file.exists(bamFile) || !file.exists(paste0(bamFile, ".bai"))) {
      showNotification(paste0("No indexed BAM file found for ", msg), type = "warning")
      return()
    }
    if (length(igv_loaded()) > 0) removeTracksByName(session, id = "igvShiny", trackNames = igv_loaded())
    showGenomicRegion(session, id="igvShiny", region)
    # igvShiny builds the BAM track config without 'showSoftClips' (igv.js then hides soft clips). Wrap the browser's
    # loadTrack (once per browser) so every alignment track is created with showSoftClips: true.
    runjs("var b = document.getElementById('igvShiny').igvBrowser;
           if (b && !b.softClipsPatched) {
             var orig = b.loadTrack.bind(b);
             b.loadTrack = function(cfg) { if (cfg && cfg.type === 'alignment') cfg.showSoftClips = true; return orig(cfg); };
             b.softClipsPatched = true;
           }")
    # (breakpoint BAMs use contigs without the 'chr' prefix, e.g. '16': igv.js maps them to hg38's 'chr16' itself)
    loadBamTrackFromURL(session, id="igvShiny", trackName=trackName, bamURL=bamURL, indexURL=paste0(bamURL, ".bai"))
    igv_loaded(trackName)
  })

  ### Default hg38 view
  output$igvShiny = renderIgvShiny({
    candidates = active_ds()$candidates
    genomeOptions = parseAndValidateGenomeSpec('hg38',initialLocus=paste0("chr",candidates$chromosome[rd$i()],":",candidates$start[rd$i()],"-",candidates$stop[rd$i()]))
    igvShiny(genomeOptions)
  })

  ### genome-wide ASE table
  output$gwASE_table = renderDT({
    req(!is.null(active_ds()$gwASE))
    data = omim_link_geneID(rd$reactive_inputs()$gwASE_table)
    datatable(
      data,
      rownames = FALSE, escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 100,lengthChange = FALSE,info = FALSE,columnDefs = list(list(className = 'dt-left', targets = "_all"))))
  })

  ### genome-wide ASE Imprinted table
  output$gwImprinted_table = renderDT({
    req(!is.null(active_ds()$gwASE_IMX))
    data = omim_link_geneID(rd$reactive_inputs()$gwIMX_table[rd$reactive_inputs()$gwIMX_table$Type == 'I', colnames(rd$reactive_inputs()$gwIMX_table) != 'Type'])
    datatable(
      data,
      rownames = FALSE, escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 100,lengthChange = FALSE,info = FALSE,columnDefs = list(list(className = 'dt-left', targets = "_all"))))
  })

  ### genome-wide ASE X table
  output$gwX_table = renderDT({
    req(!is.null(active_ds()$gwASE_IMX))
    data = omim_link_geneID(rd$reactive_inputs()$gwIMX_table[rd$reactive_inputs()$gwIMX_table$Type == 'X', colnames(rd$reactive_inputs()$gwIMX_table) != 'Type'])
    datatable(
      data,
      rownames = FALSE, escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 100,lengthChange = FALSE,info = FALSE,columnDefs = list(list(className = 'dt-left', targets = "_all"))))
  })

  ### genome-wide ASE manhattan
  output$gwASE = renderPlot({
    req(!is.null(active_ds()$gwASE))
    manhattan_plot(res_dt=active_ds()$gwASE,sample = active_ds()$candidates$proband[rd$i()],end= 'pos',pcutoff=0.01, pvalue='pvalue',geneID = 'geneID')
  })

  ### FASTA
  output$fasta = renderUI({
    ds = active_ds()
    candidates = ds$candidates
    fasta.file = paste0(ds$datadir,"/consensus/","gene",candidates$geneID[rd$i()],'_',candidates$proband[rd$i()],'.fasta')
    if(file.exists(fasta.file)) {lines = readLines(fasta.file)} else {lines = 'No gene specified'}
    HTML(paste0("<span style='color: black; font-family: Courier New; font-size: 16px;'>",paste0(lines,collapse = '<br>'),"</span>",collapse = "\n"))
  })

  ### Description
  output$description = renderUI({
    ds = active_ds()
    candidates = ds$candidates
    clinical = ds$clinical
    req(candidates$proband[rd$i()]!="")
    selected_ensembl = candidates$ensembl[rd$i()]
    selected_geneID = candidates$geneID[rd$i()]
    selected_patient = candidates$proband[rd$i()]
    selected_origin = candidates$Criteria[rd$i()]
    selected_clinical = clinical[clinical$`Patient ID` == selected_patient,]
    selected_bam = paste0(ds$datadir,'/bams_subset/gene',selected_geneID,'_chr',candidates$chromosome[rd$i()],'_',candidates$start[rd$i()]-5000,'_',candidates$stop[rd$i()]+5000,'/',selected_patient,"_sorted_chrN.bam")
    if(selected_geneID == "") selected_bam = ''
    log_info(paste0("[", logged_user(), "] Selecting ~~~ ",selected_patient,' ~~~ ',selected_geneID,' ~~~ ',rd$i()))
    omim_url = paste0("https://www.omim.org/search/?search=", selected_geneID, "&type=entry")
    HTML(
      paste0("<span><b>Notes: </b>",selected_origin,', ',selected_clinical$Notes,
             "<br><br><b>OMIM entry for ",selected_geneID,": </b> <a href='", omim_url, "' target='_blank'>",selected_geneID,"</a>",
             "<br><br><b>Mutations: </b>",selected_clinical$Mutation,
             "<br><br><b>Candidate Gene hypothesis: </b>",selected_clinical$Hypothèse,
             "<br><br><b>HPO terms: </b>",selected_clinical$`HPO terms`,
             "<br><br><b>Sex: </b>",selected_clinical$Sexe,
             "<br><br><b>Age: </b>",ifelse(is.na(selected_clinical$age),"unknown",paste0(selected_clinical$age," years")),
             "<br><br><b>Gene .bam location: </b>",selected_bam,
             "<br><br><b>Complete .bam location (Fir): </b>",system('echo ${HOME}',intern = TRUE),"/project/def-rallard/COMMUN/raredisease_rnaseq/results_nextflow_rnasplice_09_05_2026/star_salmon/",selected_patient,".sorted.bam<span>")
    )
  })

  observeEvent(rd$i(), {
    updateSliderInput(session, "sliderConfInt_plotly", value = 0.5)
  })

  output$Figure_splicing_statistics_plotly = renderPlotly({
    ds = active_ds()
    candidates = ds$candidates
    req(candidates$geneID[rd$i()]!="")
    {
      # no window slider: always show the whole gene with a 5 Kb buffer on each side
      xlims_plotly = c(floor(candidates$start[rd$i()]/1000) - 5, ceiling(candidates$stop[rd$i()]/1000) + 5)
      gene_dir = paste0(ds$datadir,'/bams_subset/gene',candidates$geneID[rd$i()],'_chr',candidates$chromosome[rd$i()],'_',candidates$start[rd$i()]-5000,'_',candidates$stop[rd$i()]+5000,'/')

      genemodel = splicing_statistics_plotly(
        candidate = candidates[rd$i(),],
        depth_file = paste0(gene_dir,"gene_",candidates$geneID[rd$i()],"_",candidates$proband[rd$i()],"_depth5.csv"),
        res_dt_candidate_gene_file = paste0(gene_dir,"gene_",candidates$geneID[rd$i()],"_",candidates$proband[rd$i()],"_res_dt_candidate_gene.csv"),
        bam_file = paste0(gene_dir,candidates$proband[rd$i()],"_sorted_chrN.bam"),
        colmean_genes_counts_file = paste0(ds$datadir,'/colmean_genes_counts.tsv'),
        gene_annotations=ds$gene_annotations,
        xlims = xlims_plotly,
        conf.int = input$sliderConfInt_plotly)}

    genemodel
  })

  ### Figure legends
  output$Figure_genemodel_legend = renderUI({
    candidates = active_ds()$candidates
    HTML(
      paste0("<span><b>Figure 2:</b> Visualisation des altérations d’épissage détectées par l'outil FRASER.
        <br><b>A:</b> Carte des introns/exons du gène ",candidates$geneID[rd$i()]," et localisation du/des variant.s (ligne bleue pointillée).
        <br><b>B:</b> Évènements d’épissage aberrant pour chaque région détectée (−log₁₀ p-value, min. p-value: pvaleur la plus basse dans la région couverte, max. deltaPSI: proportion d'épissage observé moins attendu).
        <br><b>C:</b>  Couverture de séquençage normalisée pour le probant ainsi que 25-75ième percentile de la population de référence (en orange).</span>")
    )
  })

  output$ase_legend = renderUI({
    HTML(
      paste0("<span>Identification of Allele Specific Expression based on SNV genotypes (.vcf) and short read RNAseq alignement (.bam) files.
                <br>Called with GATK - ASEReadCounter. Significance tested with binomial t-tests. Visualised as Manhattan plots and dynamic table.
                <br><b>ref/alt: </b>RNAseq reference/alternate count.
                <br><b>chr: </b>Chromosome.
		<br><b>pos: </b>Position.
		<br><b>RNA_DP: </b>RNA read depth for reference,alternate allele.
		<br><b>RNA_ratio: </b>RNA alternate allele/ (ref+alt).
		<br><b>WGS_GT: </b>WGS genotype.
		<br><b>WGS_DP: </b>WGS read depth for reference,alternate allele.
		<br><b>WGS_GQ: </b>WGS genotype quality.
                <b>WGSratio: </b>WGS alternate allele/ (ref+alt).</span>")
    )
  })

  ### Versioning
  output$Version = renderDT({
    report_version = active_ds()$report_version
    datatable(
      data.frame(Parameter=names(unlist(report_version)),Value=unlist(report_version)),
      rownames = FALSE,options = list(pageLength = 50, searching = F, lengthChange = F))

  })

  ### Proband notes: one row per proband, stored per dataset in tmp/proband_notes_<dataset>.csv
  proband_notes = reactiveVal(NULL)
  proband_notes_file = reactive(file.path(getwd(), "tmp", paste0("proband_notes_", basename(active_ds()$datadir), ".csv")))

  observeEvent(active_ds(), {
    probands = sort(unique(active_ds()$candidates$proband))
    notes = data.frame(proband = probands, Note = "", `Last edited by` = "", `Last edited` = "", check.names = FALSE, stringsAsFactors = FALSE)
    if (file.exists(proband_notes_file())) {
      saved = read.csv(proband_notes_file(), check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
      saved[is.na(saved)] = ""
      # Undo the formula-injection guard added when saving (leading ' before = + - @ or tab)
      if ("Note" %in% colnames(saved)) saved$Note = sub("^'(?=[-=+@\t])", "", saved$Note, perl = TRUE)
      idx = match(notes$proband, saved$proband)
      for (col in setdiff(colnames(notes), "proband")) {
        if (col %in% colnames(saved)) notes[[col]][!is.na(idx)] = saved[[col]][idx[!is.na(idx)]]
      }
    }
    proband_notes(notes)
  })

  output$proband_notes_table = renderDT({
    req(proband_notes())
    datatable(
      proband_notes(), rownames = FALSE, selection = "none",
      editable = list(target = "cell", disable = list(columns = c(0, 2, 3))),
      options = list(
        pageLength = 100, lengthChange = FALSE, autoWidth = TRUE,
        columnDefs = list(
          list(targets = 0, width = "100px"),   # proband
          list(targets = 1),   # Note
          list(targets = 2, width = "150px"),   # Last edited by
          list(targets = 3, width = "150px")    # Last edited
        )
      )
    )
  })
  proband_notes_proxy = dataTableProxy("proband_notes_table")

  observeEvent(input$proband_notes_table_cell_edit, {
    info = input$proband_notes_table_cell_edit
    notes = proband_notes()
    # Validate client-supplied input: row must be a single valid index, only the Note column (index 1) is editable
    row = suppressWarnings(as.integer(info$row))
    if (length(row) != 1 || is.na(row) || row < 1 || row > nrow(notes) || !identical(as.integer(info$col), 1L)) {
      logger::log_warn(paste0("[", logged_user(), "] Rejected invalid note edit"))
      return()
    }
    info$row = row
    value = if (is.null(info$value) || length(info$value) != 1 || is.na(info$value)) "" else as.character(info$value)
    value = substr(gsub("[\r\n]+", " ", value), 1, 500)   # single line, max 500 characters
    notes[info$row, "Note"] = value
    notes[info$row, "Last edited by"] = as.character(logged_user())
    notes[info$row, "Last edited"] = format(Sys.time(), "%Y-%m-%d %H:%M")
    proband_notes(notes)
    # Neutralise spreadsheet formula injection (cells starting with = + - @ ) in the saved file only
    to_save = notes
    to_save$Note = ifelse(grepl("^[-=+@\t]", to_save$Note), paste0("'", to_save$Note), to_save$Note)
    dir.create(dirname(proband_notes_file()), showWarnings = FALSE, recursive = TRUE)
    write.csv(to_save, proband_notes_file(), row.names = FALSE)
    replaceData(proband_notes_proxy, notes, resetPaging = FALSE, rownames = FALSE)
    logger::log_info(paste0("[", logged_user(), "] Note saved ~~~ ", notes$proband[info$row]))
  })

  ### Candidate genes table
  output$candidates_table = renderReactable({
    candidates_summary_reactable(active_ds()$candidates)
  })

  # Search gene expression choices are (re)populated server-side by the
  # dataset-switch observer above (avoids sending 20k options to the browser)
  output$searchExpression = renderPlotly({
    req(input$gene_search)
    plot_hb_fraction(active_ds()$fc_genes_raw_ALL, hb_genes = input$gene_search)
  })


  ### Haemoglobin barplot
  output$hb_barplot = renderPlotly({
    plot_hb_fraction(active_ds()$fc_genes_raw_ALL)
  })

  ### Per-gene OUTRIDER statistics table
  output$table_gene_statistics = renderDT({
    req(input$stats_gene_search)
    req(!is.null(active_ds()$table_genes_OUTRIDER))
    data = active_ds()$table_genes_OUTRIDER
    data = data[data$geneID == input$stats_gene_search, ]
    if (!is.null(input$stats_sample_search) && input$stats_sample_search != 'All') {
      data = data[data$sampleID == input$stats_sample_search, ]
    }
    data = omim_link_geneID(data)
    datatable(
      data,
      rownames = FALSE,
      escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 50)
    )
  })
  
  ### Per-gene FRASER splicing statistics table (exact gene symbol match only)
  output$table_gene_fraser = renderDT({
    req(input$stats_gene_search)
    req(!is.null(active_ds()$gwFRASER_min))
    data = active_ds()$gwFRASER_min
    data = data[data$geneID == input$stats_gene_search, ]
    if (!is.null(input$stats_sample_search) && input$stats_sample_search != 'All') {
      data = data[data$sampleID == input$stats_sample_search, ]
    }
    data = omim_link_geneID(data)
    datatable(
      data,
      rownames = FALSE,
      escape = -which(colnames(data) == 'geneID'),
      options = list(pageLength = 50)
    )
  })

  ### Total reads barplot
  output$total_reads_barplot = renderPlotly({
    plot_total_reads(active_ds()$fc_genes_raw_ALL)
  })

  ### multiQC
  output$htmlViewer = renderUI({
    req(input$multiQCs)
    HTML(paste(readLines(active_ds()$html_files[as.numeric(input$multiQCs)]), collapse = "\n"))
  })
}
  
###### shiny app
logger::log_info('Deploying app')

if (!use_server) {
  app = shinyApp(ui, server, options = list(height = 900));
  runApp(app, launch.browser = TRUE)
}

