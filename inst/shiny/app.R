# GeneCpGFinder web app. Start it with GeneCpGFinder::run_app().

library(shiny)
library(bslib)
library(GeneCpGFinder)

cohorts <- tcga_cohorts()
with_normals <- cohorts$cohort[cohorts$n_normal >= 10]
cohort_choices <- stats::setNames(
  cohorts$cohort,
  sprintf("%s - %s (%d T / %d N)", cohorts$cohort, cohorts$cancer,
          cohorts$n_tumour, cohorts$n_normal)
)
marker_choices <- cohort_choices[cohorts$cohort %in% with_normals]
has_genome <- !isTRUE(getOption("GeneCpGFinder.lite")) &&
  requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)
has_online <- all(vapply(c("curl", "jsonlite"), requireNamespace, logical(1), quietly = TRUE))
options(shiny.maxRequestSize = 500 * 1024^2)
promoter <- c("TSS1500", "TSS200", "5'UTR", "1stExon")
size_defaults <- list(MSP = c(80, 200), BSP = c(150, 400), qMSP = c(70, 150))
cfdna_sizes <- list(MSP = c(60, 100), BSP = c(80, 150), qMSP = c(60, 100))
tm_defaults <- list(MSP = c(52, 64), BSP = c(52, 64), qMSP = c(55, 65))

parse_genes <- function(x) {
  g <- unique(trimws(unlist(strsplit(x, "[,;[:space:]]+"))))
  g[nzchar(g)]
}

# Plain or FASTA text to one DNA string: header lines and non-bases removed.
parse_sequence <- function(x) {
  lines <- unlist(strsplit(x, "\r?\n"))
  lines <- lines[!grepl("^\\s*[>;]", lines)]
  toupper(gsub("[^ACGTNacgtn]", "", paste(lines, collapse = "")))
}

# Runs `expr`; errors and warnings become notifications. Returns NULL on error.
safely <- function(expr) {
  withCallingHandlers(
    tryCatch(expr, error = function(e) {
      showNotification(conditionMessage(e), type = "error", duration = 12)
      NULL
    }),
    warning = function(w) {
      showNotification(conditionMessage(w), type = "warning", duration = 8)
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage")
  )
}

table_output <- function(df, digits = 3, filter = "top") {
  if (is.null(df)) return(NULL)
  df <- as.data.frame(df)
  num <- vapply(df, is.double, logical(1))
  DT::datatable(df, rownames = FALSE, filter = filter,
                options = list(pageLength = 15, scrollX = TRUE)) |>
    DT::formatRound(names(df)[num], digits)
}

csv_download <- function(data, name) {
  downloadHandler(
    filename = function() paste0(name, "-", Sys.Date(), ".csv"),
    content = function(file) {
      d <- tryCatch(data(), error = function(e) NULL)
      if (is.null(d) || !is.data.frame(d) || nrow(d) == 0L) {
        d <- data.frame(message = "No results yet: run the analysis first.")
      }
      utils::write.csv(as.data.frame(d), file, row.names = FALSE)
    }
  )
}

data_status <- function() {
  n_local <- sum(cohorts$downloaded)
  if (n_local == nrow(cohorts)) {
    return(sprintf("TCGA data: all %d cohorts available offline.", n_local))
  }
  sprintf(paste("TCGA data: %d of %d cohorts available offline; the others are",
                "downloaded on first use (needs internet)."), n_local, nrow(cohorts))
}

# Beta-value table: first column probe IDs, one column per sample.
read_beta <- function(path) {
  d <- if (requireNamespace("data.table", quietly = TRUE)) {
    as.data.frame(data.table::fread(path, showProgress = FALSE))
  } else {
    sep <- if (grepl("csv", path, ignore.case = TRUE)) "," else "\t"
    utils::read.delim(path, sep = sep, check.names = FALSE)
  }
  ids <- as.character(d[[1]])
  m <- as.matrix(d[-1])
  storage.mode(m) <- "double"
  rownames(m) <- ids
  m
}

# Mean tumour beta of markers across the 33 TCGA cohorts, as a heatmap.
pancancer_heatmap <- function(markers, code) {
  pc <- pan_cancer_methylation(markers$probe_id)
  ids <- markers$probe_id[markers$probe_id %in% pc$probe_id]
  cohorts <- unique(pc$cohort)
  z <- sapply(cohorts, function(cc) pc$mean_tumour[pc$cohort == cc][match(ids, pc$probe_id[pc$cohort == cc])])
  z <- matrix(z, length(ids), dimnames = list(ids, cohorts))
  nz <- vapply(ids, function(id) {
    v <- pc$mean_normal[pc$probe_id == id]
    if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
  }, numeric(1))
  z <- cbind(z, `max normal` = nz)
  labs <- paste(markers$gene[match(ids, markers$probe_id)], ids)
  op <- par(mar = c(6, 13, 3, 1))
  on.exit(par(op))
  pal <- grDevices::colorRampPalette(c("#f7f7f7", "#f5b041", "#c0392b"))(101)
  image(seq_len(ncol(z)), seq_len(nrow(z)), t(z[nrow(z):1, , drop = FALSE]), col = pal,
        zlim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
        main = "Mean tumour beta in 33 TCGA cancer types")
  axis(1, seq_len(ncol(z)), colnames(z), las = 2, tick = FALSE, cex.axis = 0.8)
  axis(2, seq_len(nrow(z)), rev(labs), las = 1, tick = FALSE, cex.axis = 0.8)
  k <- match(code, colnames(z))
  rect(k - 0.5, 0.5, k + 0.5, nrow(z) + 0.5, border = "#1a5276", lwd = 3)
}

call_colours <- c(hypermethylated = "#f5b7b1", hypomethylated = "#aed6f1",
                  mixed = "#d7bde2", unchanged = "#ecf0f1", `no normals` = "#ffffff")

# Primer sets as readable cards: one small table of primers per set.
primer_cards <- function(d, type) {
  d <- as.data.frame(d)
  rows_for <- function(r) {
    if (type == "MSP") {
      data.frame(
        Primer = c("Methylated forward", "Methylated reverse",
                   "Unmethylated forward", "Unmethylated reverse"),
        Sequence = c(r$m_forward, r$m_reverse, r$u_forward, r$u_reverse),
        Tm = c(r$m_tm_forward, r$m_tm_reverse, r$u_tm_forward, r$u_tm_reverse))
    } else if (type == "BSP") {
      data.frame(Primer = c("Forward", "Reverse"),
                 Sequence = c(r$forward, r$reverse),
                 Tm = c(r$tm_forward, r$tm_reverse))
    } else {
      data.frame(Primer = c("Forward", "Probe (5' dye - 3' quencher)", "Reverse"),
                 Sequence = c(r$forward, r$probe, r$reverse),
                 Tm = c(r$tm_forward, r$tm_probe, r$tm_reverse))
    }
  }
  lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]
    p <- rows_for(r)
    loc <- if (!is.null(r$chromosome)) {
      sprintf("%s:%s-%s (hg38, %s strand) | probe %s", r$chromosome,
              format(r$amplicon_start, big.mark = ","), format(r$amplicon_end, big.mark = ","),
              r$strand, r$probe_id)
    } else {
      sprintf("positions %d-%d of your sequence", r$start, r$end)
    }
    extra <- if (type == "MSP") sprintf(" | U product %d bp", r$u_product_size) else ""
    checks <- tags$div(
      class = "px-3 pt-2",
      if (!is.null(r$dimer_dg)) tags$span(class = "badge bg-light text-dark me-1",
        sprintf("strongest 3' dimer %.1f kcal/mol", r$dimer_dg)),
      if (!is.null(r$snp_ok)) tags$span(
        class = paste("badge me-1", if (isTRUE(r$snp_ok)) "bg-success" else "bg-danger"),
        if (isTRUE(r$snp_ok)) {
          sprintf("no common SNP at primer 3' ends (%d SNP(s) under primers)", r$n_snps)
        } else {
          "common SNP near a primer 3' end - choose another set"
        }))
    card(
      card_header(tags$strong(sprintf("Set %d", i)), " - ",
                  sprintf("%d bp, %d CpGs%s", r$product_size, r$n_cpg_product, extra),
                  tags$span(class = "text-muted small ms-2", loc)),
      checks,
      tags$table(
        class = "table table-sm mb-0",
        tags$thead(tags$tr(tags$th("Primer"), tags$th("Sequence (5' to 3')"),
                           tags$th("Length"), tags$th("Tm (C)"))),
        tags$tbody(lapply(seq_len(nrow(p)), function(j) tags$tr(
          tags$td(p$Primer[j]),
          tags$td(tags$code(style = "font-size:1rem; letter-spacing:.05em", p$Sequence[j])),
          tags$td(nchar(p$Sequence[j])),
          tags$td(sprintf("%.1f", p$Tm[j])))))
      )
    )
  })
}

ui <- page_navbar(
  title = "GeneCpGFinder",
  fillable = FALSE,
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  header = tags$style(HTML(".shiny-notification { width: 420px; }")),

  nav_panel(
    "Cancer methylation",
    layout_sidebar(
      sidebar = sidebar(
        width = 320,
        textAreaInput("ev_genes", "Genes (symbols)", "GSTP1 APC RARB RASSF1 GAPDH",
                      rows = 4),
        selectizeInput("ev_cancers", "TCGA cohorts", cohort_choices,
                       selected = c("PRAD", "COAD", "BRCA", "LUSC"), multiple = TRUE),
        checkboxInput("ev_promoter", "Promoter probes only (TSS1500/TSS200/5'UTR/1st exon)",
                      TRUE),
        sliderInput("ev_delta", "Minimum delta beta", 0.05, 0.5, 0.2, 0.05),
        actionButton("ev_go", "Analyse", class = "btn-primary"),
        hr(),
        helpText("Calls compare primary tumours with adjacent normal tissue.",
                 "Cohorts with fewer than 10 normals give no call.")
      ),
      navset_card_tab(
        id = "ev_tabs",
        nav_panel("Overview", plotOutput("ev_heat", height = "520px")),
        nav_panel("Gene summary", DT::DTOutput("ev_table"),
                  downloadButton("ev_dl", "Download CSV")),
        nav_panel("Probes",
                  uiOutput("ev_probe_gene"),
                  uiOutput("ev_probe_plot_ui"),
                  DT::DTOutput("ev_probe_table"),
                  downloadButton("ev_probe_dl", "Download CSV")),
        nav_panel("Blood background",
                  helpText("Methylation of the same probes in healthy blood cells",
                           "(GSE35069). Blood tests need probes unmethylated in blood."),
                  DT::DTOutput("ev_blood_table"),
                  downloadButton("ev_blood_dl", "Download CSV")),
        nav_panel("Expression",
                  helpText("Does methylation silence the gene? Live query of TCGA",
                           "methylation and RNA-seq (UCSC Xena, needs internet)."),
                  layout_columns(
                    selectInput("ex_cancer", "Cohort", marker_choices, selected = "PRAD"),
                    uiOutput("ex_gene_ui"),
                    actionButton("ex_go", "Fetch expression", class = "btn-primary mt-4")
                  ),
                  plotOutput("ex_plot", height = "460px"),
                  DT::DTOutput("ex_table"),
                  downloadButton("ex_dl", "Download CSV"))
      )
    )
  ),

  nav_panel(
    "Marker discovery",
    layout_sidebar(
      sidebar = sidebar(
        width = 330,
        selectInput("mk_cancer", "TCGA cohort (>= 10 normals)", marker_choices,
                    selected = "COAD"),
        sliderInput("mk_normal", "Max 90th percentile beta in normals", 0.05, 0.5, 0.2, 0.05),
        sliderInput("mk_delta", "Min delta beta", 0.1, 0.7, 0.3, 0.05),
        sliderInput("mk_frac", "Min fraction of tumours methylated", 0.1, 1, 0.5, 0.05),
        checkboxInput("mk_promoter", "Promoter probes only", TRUE),
        checkboxInput("mk_blood", "For a blood test: unmethylated in blood cells", FALSE),
        conditionalPanel("input.mk_blood",
                         sliderInput("mk_blood_max", "Max mean beta in any blood cell type",
                                     0.02, 0.3, 0.1, 0.02)),
        checkboxInput("mk_other",
                      "Specific to this cancer type (low in other cancers and normal tissues)",
                      FALSE),
        conditionalPanel("input.mk_other",
                         sliderInput("mk_other_max", "Max mean beta in other cancers / tissues",
                                     0.1, 0.5, 0.25, 0.05)),
        numericInput("mk_n", "Number of markers", 50, 1, 1000),
        actionButton("mk_go", "Search", class = "btn-primary"),
        hr(),
        actionButton("mk_expr", "Check silencing of top 20 (needs internet)"),
        helpText("Adds the methylation-expression correlation from TCGA RNA-seq."),
        actionButton("mk_panel_go", "Build a marker panel (needs internet)"),
        helpText("Picks 2-5 complementary markers from the top 30, with",
                 "cross-validated AUC on per-patient TCGA data.")
      ),
      navset_card_tab(
        id = "mk_tabs",
        nav_panel("Markers", DT::DTOutput("mk_table"), downloadButton("mk_dl", "Download CSV")),
        nav_panel("Pan-cancer view",
                  helpText("Is the marker specific to this cancer, or methylated in many",
                           "cancer types? Top 25 markers of the current search; the",
                           "selected cancer is outlined, the last column is the most",
                           "methylated normal tissue. White = unmethylated, red = methylated."),
                  plotOutput("mk_pan", height = "640px")),
        nav_panel("Marker panel",
                  helpText("Each step adds the marker that most improves the AUC of the",
                           "panel (mean beta of its markers). cv_auc is measured on",
                           "held-out patients (5-fold cross-validation)."),
                  DT::DTOutput("mk_panel_table"),
                  downloadButton("mk_panel_dl", "Download CSV"),
                  hr(),
                  h5("One-tube multiplex assay for this panel"),
                  helpText("Chooses one assay per marker so that all work in the same tube:",
                           "no cross-dimers, similar primer Tm, one dye per qMSP probe",
                           "(MSP: product sizes that separate on a gel)."),
                  layout_columns(
                    radioButtons("mx_type", NULL, c("qMSP (real-time)" = "qMSP",
                                                    "MSP (gel)" = "MSP"), inline = TRUE),
                    checkboxInput("mx_cfdna", "Plasma cfDNA (short amplicons)", FALSE),
                    actionButton("mx_go", "Design multiplex", class = "btn-primary")
                  ),
                  tableOutput("mx_summary"),
                  DT::DTOutput("mx_table"),
                  downloadButton("mx_dl", "Download CSV"),
                  downloadButton("mx_order", "Order sheet (IDT format)"))
      )
    )
  ),

  nav_panel(
    "Primer design",
    layout_sidebar(
      sidebar = sidebar(
        width = 340,
        radioButtons("pr_mode", NULL,
                     c("Gene + cancer (TCGA best probe)" = "gene",
                       "Gene + 450K probe" = "probe",
                       "My own sequence" = "seq")),
        conditionalPanel("input.pr_mode != 'seq'",
                         textInput("pr_gene", "Gene", "GSTP1")),
        conditionalPanel("input.pr_mode == 'gene'",
                         selectInput("pr_cancer", "TCGA cohort", marker_choices,
                                     selected = "PRAD")),
        conditionalPanel("input.pr_mode == 'probe'",
                         textInput("pr_probe", "450K probe ID", "cg26250609")),
        conditionalPanel("input.pr_mode == 'seq'",
                         textAreaInput("pr_seq", "Genomic sequence (plain or FASTA, unconverted)",
                                       rows = 6)),
        radioButtons("pr_type", "Assay",
                     c("MSP" = "MSP", "BSP (sequencing)" = "BSP",
                       "qMSP / MethyLight" = "qMSP"), inline = FALSE),
        sliderInput("pr_size", "Product size (bp)", 50, 600, c(80, 200), 10),
        sliderInput("pr_tm", "Primer Tm (C)", 45, 72, c(52, 64), 1),
        checkboxInput("pr_cfdna", "Plasma cfDNA (short amplicons)", FALSE),
        conditionalPanel("input.pr_mode != 'seq'",
                         checkboxInput("pr_snps", "Check common SNPs (dbSNP, needs internet)",
                                       has_online)),
        numericInput("pr_n", "Primer sets", 3, 1, 20),
        actionButton("pr_go", "Design", class = "btn-primary"),
        if (!has_genome) helpText("Genome sequences are read from the UCSC Genome",
                                  "Browser (internet needed).")
      ),
      navset_card_tab(
        nav_panel("Primers", uiOutput("pr_cards")),
        nav_panel("Table", DT::DTOutput("pr_table"), downloadButton("pr_dl", "Download CSV")),
        nav_panel("Genome-wide specificity",
                  helpText("In-silico PCR on the whole bisulfite-converted hg38 genome",
                           "(both strands). Takes 1-2 minutes."),
                  if (!has_genome) helpText(tags$strong(
                    "Needs BSgenome.Hsapiens.UCSC.hg38: run GeneCpGFinder on your own",
                    "computer for this check.")),
                  actionButton("sp_go", "Check all designed primer pairs", class = "btn-primary"),
                  DT::DTOutput("sp_table"),
                  downloadButton("sp_dl", "Download CSV"))
      )
    )
  ),

  nav_panel(
    "Your data",
    layout_sidebar(
      sidebar = sidebar(
        width = 340,
        fileInput("ud_beta", "Beta values (CSV/TSV: probe IDs in column 1, one column per sample)",
                  accept = c(".csv", ".tsv", ".txt", ".gz")),
        fileInput("ud_groups", "Sample sheet (CSV with columns 'sample' and 'group')",
                  accept = c(".csv", ".txt")),
        uiOutput("ud_case_ui"),
        actionButton("ud_go", "Find markers in my data", class = "btn-primary"),
        hr(),
        selectInput("ud_tcga", "Validate TCGA markers of", marker_choices, selected = "COAD"),
        actionButton("ud_val", "Check TCGA top-50 markers in my data"),
        helpText("450K or EPIC beta values (0-1) or M-values. Only samples present in",
                 "both files are used.")
      ),
      navset_card_tab(
        id = "ud_tabs",
        nav_panel("Markers in my data", DT::DTOutput("ud_table"),
                  downloadButton("ud_dl", "Download CSV")),
        nav_panel("TCGA markers in my data",
                  plotOutput("ud_val_plot", height = "380px"),
                  tableOutput("ud_val_summary"),
                  DT::DTOutput("ud_val_table"),
                  downloadButton("ud_val_dl", "Download CSV"))
      )
    )
  ),

  nav_panel(
    "Gene & CpG",
    layout_sidebar(
      sidebar = sidebar(
        width = 320,
        textAreaInput("cg_genes", "Genes (symbols or Ensembl IDs)",
                      "TP53 MLH1 CDKN2A GAPDH", rows = 4),
        numericInput("cg_up", "Upstream of TSS (bp)", 1500, 0, 10000),
        numericInput("cg_down", "Downstream of TSS (bp)", 500, 0, 10000),
        actionButton("cg_go", "Look up", class = "btn-primary")
      ),
      card(DT::DTOutput("cg_table"), downloadButton("cg_dl", "Download CSV"))
    )
  ),

  nav_panel(
    "About",
    card(markdown(paste(
      "**GeneCpGFinder** links human genes to their promoter CpG content,",
      "their DNA methylation in 33 TCGA cancer types, methylation in healthy",
      "blood, expression silencing, and primers for methylation-specific PCR",
      "(MSP), quantitative MSP (MethyLight) and bisulfite sequencing (BSP).",
      "",
      "* Genes: Ensembl release 113 (GRCh38).",
      "* Methylation: TCGA HumanMethylation450 level-3 data via UCSC Xena;",
      "  primary tumours vs adjacent normal tissue, one sample per patient.",
      "  Probe coordinates are hg19; primers are designed on hg38.",
      "* Blood background: GSE35069 (whole blood and sorted leukocytes).",
      "* Expression: TCGA RNA-seq via the UCSC Xena hub (live query).",
      "* Primer Tm and primer-dimer free energy: nearest-neighbour model (SantaLucia 1998).",
      "* Common SNPs: dbSNP 155 via the UCSC Genome Browser API (live query).",
      "* Pan-cancer view: mean methylation of each probe in all 33 TCGA cohorts.",
      "",
      "Results are for research use. Validate primers experimentally.",
      sep = "\n")), tags$p(tags$strong(data_status())))
  )
)

server <- function(input, output, session) {

  # Cancer methylation ------------------------------------------------------
  ev <- eventReactive(input$ev_go, {
    genes <- parse_genes(input$ev_genes)
    validate(need(length(genes) > 0, "Enter at least one gene."),
             need(length(input$ev_cancers) > 0, "Choose at least one cohort."))
    region <- if (input$ev_promoter) promoter else NULL
    withProgress(message = "Loading TCGA data...", {
      safely(list(
        summary = promoter_methylation(genes, input$ev_cancers, region = region,
                                       min_delta = input$ev_delta),
        probes = suppressWarnings(methylation_evidence(genes, input$ev_cancers, region = region)),
        region = region, genes = genes
      ))
    })
  }, ignoreNULL = FALSE)

  output$ev_heat <- renderPlot({
    s <- ev()$summary
    validate(need(!is.null(s) && nrow(s) > 0, "No results."))
    genes <- unique(s$gene)
    cancers <- unique(s$cancer)
    z <- matrix(NA_real_, length(genes), length(cancers), dimnames = list(genes, cancers))
    z[cbind(match(s$gene, genes), match(s$cancer, cancers))] <- s$best_delta_beta
    op <- par(mar = c(6, 8, 3, 9), xpd = TRUE)
    on.exit(par(op))
    pal <- grDevices::colorRampPalette(c("#2471a3", "#f7f7f7", "#c0392b"))(101)
    zc <- pmax(pmin(t(z), 0.6), -0.6)
    image(seq_along(cancers), seq_along(genes), zc, col = pal, zlim = c(-0.6, 0.6),
          axes = FALSE, xlab = "", ylab = "",
          main = "Best-probe delta beta (tumour - normal)")
    axis(1, seq_along(cancers), cancers, las = 2, tick = FALSE)
    axis(2, seq_along(genes), genes, las = 1, tick = FALSE, font = 3)
    lab <- c(hypermethylated = "HYPER", hypomethylated = "hypo", mixed = "mixed",
             unchanged = "", `no normals` = "no normals")[s$call]
    text(match(s$cancer, cancers), match(s$gene, genes),
         paste0(lab, ifelse(is.na(s$best_auc), "", sprintf("\nAUC %.2f", s$best_auc))),
         cex = 0.85, font = ifelse(s$call == "hypermethylated", 2, 1))
    legend(length(cancers) + 0.6, length(genes) + 0.5, c("+0.6", "0", "-0.6"),
           fill = pal[c(101, 51, 1)], bty = "n", title = "delta beta")
  })

  output$ev_table <- DT::renderDT({
    s <- ev()$summary
    req(s)
    table_output(s) |>
      DT::formatStyle("call", backgroundColor = DT::styleEqual(
        names(call_colours), unname(call_colours)))
  })
  output$ev_dl <- csv_download(reactive(ev()$summary), "promoter-methylation")

  output$ev_probe_gene <- renderUI({
    s <- ev()$summary
    req(s)
    selectInput("ev_gene_pick", "Gene", unique(s$gene))
  })
  probe_rows <- reactive({
    p <- ev()$probes
    req(p, nrow(p) > 0)
    pick <- input$ev_gene_pick
    if (is.null(pick) || !pick %in% p$gene) pick <- p$gene[1]
    p[p$gene == pick, , drop = FALSE]
  })
  probe_plot_height <- reactive({
    n <- length(input$ev_cancers)
    s <- tryCatch(ev()$summary, error = function(e) NULL)
    if (!is.null(s)) n <- length(unique(s$cancer))
    max(300, 280 * n)
  })
  output$ev_probe_plot_ui <- renderUI({
    plotOutput("ev_probe_plot", height = paste0(probe_plot_height(), "px"), fill = FALSE)
  })
  output$ev_probe_plot <- renderPlot({
    p <- probe_rows()
    validate(need(nrow(p) > 0, "No probes for this gene."))
    p <- p[order(p$cancer, p$position), ]
    p <- p[!duplicated(p[c("cancer", "probe_id")]), ]
    cancers <- unique(p$cancer)
    op <- par(mfrow = c(length(cancers), 1), mar = c(7, 4.5, 2.5, 1))
    on.exit(par(op))
    for (cc in cancers) {
      q <- p[p$cancer == cc, ]
      x <- seq_len(nrow(q))
      plot(x, q$mean_tumour, ylim = c(0, 1), pch = 19, col = "#c0392b", xaxt = "n",
           xlab = "", ylab = "Mean beta", main = cc, xlim = c(0.5, nrow(q) + 0.5),
           cex = 1.3)
      points(x, q$mean_normal, pch = 17, col = "#2471a3", cex = 1.3)
      segments(x, q$mean_normal, x, q$mean_tumour, col = "grey60")
      axis(1, x, paste(q$probe_id, q$gene_region, sep = "\n"), las = 2, cex.axis = 0.75,
           padj = 0.5)
      legend("topleft", c("tumour", "normal"), pch = c(19, 17),
             col = c("#c0392b", "#2471a3"), bty = "n", horiz = TRUE)
    }
  }, res = 100)
  output$ev_probe_table <- DT::renderDT(table_output(probe_rows()))
  output$ev_probe_dl <- csv_download(probe_rows, "probe-methylation")

  blood_rows <- reactive({
    e <- ev()
    req(e)
    withProgress(message = "Loading blood reference...", {
      safely(blood_methylation(e$genes, region = e$region))
    })
  })
  output$ev_blood_table <- DT::renderDT({
    b <- blood_rows()
    req(b)
    cols <- c("probe_id", "gene", "gene_region", "relation_to_island", "blood_mean",
              "blood_max", "blood_max_cell", "blood_max_cell_type", "blood_ok")
    table_output(b[cols]) |>
      DT::formatStyle("blood_ok", backgroundColor = DT::styleEqual(
        c(TRUE, FALSE), c("#d5f5e3", "#fadbd8")))
  })
  output$ev_blood_dl <- csv_download(blood_rows, "blood-methylation")

  output$ex_gene_ui <- renderUI({
    g <- tryCatch(ev()$genes, error = function(e) NULL)
    selectInput("ex_gene", "Genes", g %||% character(), selected = g, multiple = TRUE)
  })
  ex <- eventReactive(input$ex_go, {
    validate(need(length(input$ex_gene) > 0, "Choose at least one gene."))
    region <- tryCatch(ev()$region, error = function(e) promoter)
    withProgress(message = "Querying UCSC Xena...", {
      safely(methylation_expression(input$ex_gene, input$ex_cancer, region = region))
    })
  })
  output$ex_plot <- renderPlot({
    x <- ex()
    validate(need(!is.null(x), "Press 'Fetch expression' (if you did, see the message at the bottom right)."))
    g <- x$genes$gene[!is.na(x$genes$best_rho)]
    validate(need(length(g) > 0, "No gene with paired data."))
    n <- min(length(g), 4)
    op <- par(mfrow = c(1, n), mar = c(4.5, 4.5, 3, 1))
    on.exit(par(op))
    for (gg in g[seq_len(n)]) plot_methylation_expression(x, gg)
  }, res = 100)
  output$ex_table <- DT::renderDT({
    x <- ex()
    req(x)
    table_output(x$genes) |>
      DT::formatStyle("silencing", backgroundColor = DT::styleEqual(
        c(TRUE, FALSE), c("#d5f5e3", "#ffffff")))
  })
  output$ex_dl <- csv_download(reactive(ex()$genes), "methylation-expression")

  # Marker discovery --------------------------------------------------------
  mk_base <- eventReactive(input$mk_go, {
    region <- if (input$mk_promoter) promoter else NULL
    withProgress(message = "Searching all probes...", {
      safely(find_methylation_markers(
        input$mk_cancer, region = region, max_normal = input$mk_normal,
        min_delta = input$mk_delta, min_tumour_frac = input$mk_frac, n = input$mk_n,
        max_blood = if (isTRUE(input$mk_blood)) input$mk_blood_max else NULL,
        max_other = if (isTRUE(input$mk_other)) input$mk_other_max else NULL))
    })
  })
  mk_expr <- reactiveVal(NULL)
  observeEvent(mk_base(), mk_expr(NULL))
  observeEvent(input$mk_expr, {
    m <- mk_base()
    if (is.null(m) || nrow(m) == 0L) {
      showNotification("Run the search first.", type = "warning")
      return()
    }
    top <- utils::head(m, 20)
    withProgress(message = "Querying UCSC Xena...", {
      x <- safely(methylation_expression(top$gene, input$mk_cancer,
                                         region = if (input$mk_promoter) promoter else NULL))
    })
    if (!is.null(x)) mk_expr(x$genes[c("gene", "best_rho", "log2fc", "silencing")])
  })
  mk <- reactive({
    m <- mk_base()
    e <- mk_expr()
    if (is.null(m) || is.null(e)) return(m)
    merge(m, e, by = "gene", all.x = TRUE, sort = FALSE)[, c(names(m), names(e)[-1])]
  })
  output$mk_table <- DT::renderDT(table_output(mk()))
  output$mk_dl <- csv_download(mk, "methylation-markers")
  output$mk_pan <- renderPlot({
    m <- mk_base()
    validate(need(!is.null(m) && nrow(m) > 0, "Run a search first."))
    withProgress(message = "Loading pan-cancer data...", {
      safely(pancancer_heatmap(utils::head(m, 25), isolate(input$mk_cancer)))
    })
  }, res = 100)
  mk_panel <- eventReactive(input$mk_panel_go, {
    m <- mk_base()
    validate(need(!is.null(m) && nrow(m) > 1, "Run a search with at least 2 markers first."))
    withProgress(message = "Fetching per-patient TCGA data and selecting a panel...", {
      safely(select_marker_panel(input$mk_cancer, candidates = utils::head(m, 30),
                                 size = min(5, nrow(m))))
    })
  })
  observeEvent(input$mk_panel_go, nav_select("mk_tabs", "Marker panel"))
  output$mk_panel_table <- DT::renderDT({
    p <- mk_panel()
    validate(need(!is.null(p), "Press 'Build a marker panel' in the sidebar."))
    table_output(p, digits = 4, filter = "none")
  })
  output$mk_panel_dl <- csv_download(mk_panel, "marker-panel")
  mx <- eventReactive(input$mx_go, {
    p <- tryCatch(mk_panel(), error = function(e) NULL)
    validate(need(!is.null(p) && nrow(p) >= 2,
                  "Build a marker panel first (button in the sidebar)."))
    withProgress(message = "Designing candidate assays and choosing a compatible set...", {
      safely(design_multiplex(p, type = input$mx_type, cfdna = isTRUE(input$mx_cfdna)))
    })
  })
  output$mx_summary <- renderTable({
    m <- mx()
    req(m)
    s <- attr(m, "summary")
    s[c("n_markers", "tm_min", "tm_max", "tm_range", "worst_cross_dimer_dg", "compatible")]
  }, digits = 1)
  output$mx_table <- DT::renderDT({
    m <- mx()
    validate(need(!is.null(m), "Press 'Design multiplex'."))
    cols <- intersect(c("gene", "probe_id", "dye", "product_size", "forward", "probe", "reverse",
                        "m_forward", "m_reverse", "tm_forward", "tm_probe", "tm_reverse",
                        "m_tm_forward", "m_tm_reverse", "worst_cross_dimer_dg",
                        "chromosome", "amplicon_start", "amplicon_end"), names(m))
    table_output(m[cols], digits = 1, filter = "none")
  })
  output$mx_dl <- csv_download(mx, "multiplex-assay")
  output$mx_order <- downloadHandler(
    filename = function() paste0("multiplex-order-", Sys.Date(), ".csv"),
    content = function(file) {
      m <- tryCatch(mx(), error = function(e) NULL)
      if (is.null(m)) {
        utils::write.csv(data.frame(message = "Design the multiplex first."), file, row.names = FALSE)
      } else {
        primer_order_sheet(m, file = file, format = "IDT")
      }
    })

  # Primer design -----------------------------------------------------------
  observeEvent(list(input$pr_type, input$pr_cfdna), {
    sizes <- if (isTRUE(input$pr_cfdna)) cfdna_sizes else size_defaults
    updateSliderInput(session, "pr_size", value = sizes[[input$pr_type]])
    updateSliderInput(session, "pr_tm", value = tm_defaults[[input$pr_type]])
  }, ignoreInit = TRUE)

  pr <- eventReactive(input$pr_go, {
    args <- list(product_size = input$pr_size, tm = input$pr_tm)
    type <- input$pr_type
    res <- withProgress(message = "Designing primers...", {
      safely(switch(
        input$pr_mode,
        gene = do.call(marker_primers, c(list(trimws(input$pr_gene), cancer = input$pr_cancer,
                                              type = type, n = input$pr_n,
                                              check_snps = isTRUE(input$pr_snps)), args)),
        probe = do.call(marker_primers, c(list(trimws(input$pr_gene),
                                               probe = trimws(input$pr_probe),
                                               type = type, n = input$pr_n,
                                               check_snps = isTRUE(input$pr_snps)), args)),
        seq = {
          s <- parse_sequence(input$pr_seq)
          validate(need(nchar(s) >= 100, "Paste at least 100 bases."))
          f <- switch(type, MSP = design_msp_primers, BSP = design_bsp_primers,
                      qMSP = design_qmsp_primers)
          do.call(f, c(list(s, n = input$pr_n), args))
        }
      ))
    })
    if (is.null(res)) return(NULL)
    list(design = as.data.frame(res), type = type, mode = input$pr_mode,
         gene = trimws(input$pr_gene), cancer = input$pr_cancer)
  })
  output$pr_cards <- renderUI({
    p <- pr()
    validate(need(!is.null(p), "No primers yet. Press 'Design' (if you did, see the message at the bottom right)."))
    validate(need(nrow(p$design) > 0,
                  "No primer set meets the rules; widen the product size or Tm range."))
    tagList(primer_cards(p$design, p$type),
            downloadButton("pr_dl2", "Download CSV"),
            downloadButton("pr_order", "Order sheet (IDT format)"),
            if (p$mode == "gene") downloadButton("pr_report", "Marker report (HTML)"),
            helpText("Check genome-wide specificity (tab above) before ordering primers."))
  })
  output$pr_table <- DT::renderDT({
    p <- pr()
    req(p, nrow(p$design) > 0)
    table_output(p$design, digits = 1, filter = "none")
  })
  output$pr_dl <- csv_download(reactive(pr()$design), "primers")
  output$pr_dl2 <- csv_download(reactive(pr()$design), "primers")
  output$pr_order <- downloadHandler(
    filename = function() paste0("primer-order-", Sys.Date(), ".csv"),
    content = function(file) {
      p <- tryCatch(pr(), error = function(e) NULL)
      if (is.null(p) || nrow(p$design) == 0L) {
        utils::write.csv(data.frame(message = "Design primers first."), file, row.names = FALSE)
      } else {
        primer_order_sheet(p$design, file = file, format = "IDT")
      }
    })
  output$pr_report <- downloadHandler(
    filename = function() sprintf("%s-%s-report.html", pr()$gene, pr()$cancer),
    content = function(file) {
      withProgress(message = "Writing the marker report (about 30 seconds)...", {
        marker_report(pr()$gene, pr()$cancer, file = file,
                      cfdna = isTRUE(input$pr_cfdna), expression = has_online,
                      check_snps = isTRUE(input$pr_snps) && has_online, open = FALSE)
      })
    })

  sp <- eventReactive(input$sp_go, {
    p <- pr()
    validate(need(!is.null(p) && nrow(p$design) > 0, "Design primers first."),
             need(has_genome, "This check needs BSgenome.Hsapiens.UCSC.hg38 (local installation)."))
    d <- p$design
    pairs <- if (p$type == "MSP") {
      data.frame(set = rep(seq_len(nrow(d)), 2),
                 pair = rep(c("methylated", "unmethylated"), each = nrow(d)),
                 forward = c(d$m_forward, d$u_forward),
                 reverse = c(d$m_reverse, d$u_reverse))
    } else {
      data.frame(set = seq_len(nrow(d)), pair = p$type, forward = d$forward,
                 reverse = d$reverse)
    }
    withProgress(message = "Searching the bisulfite-converted genome (1-2 min)...", {
      res <- safely(primer_specificity(pairs$forward, pairs$reverse))
    })
    if (is.null(res)) return(NULL)
    cbind(pairs[c("set", "pair")], res[c("forward", "reverse", "n_strong_products",
                                         "n_products", "specific", "products")])
  })
  output$sp_table <- DT::renderDT({
    s <- sp()
    req(s)
    table_output(s, filter = "none") |>
      DT::formatStyle("specific", backgroundColor = DT::styleEqual(
        c(TRUE, FALSE), c("#d5f5e3", "#fadbd8")))
  })
  output$sp_dl <- csv_download(sp, "primer-specificity")

  # Your data ---------------------------------------------------------------
  ud_data <- reactive({
    req(input$ud_beta, input$ud_groups)
    safely({
      beta <- read_beta(input$ud_beta$datapath)
      sheet <- utils::read.csv(input$ud_groups$datapath, stringsAsFactors = FALSE)
      names(sheet) <- tolower(names(sheet))
      if (!all(c("sample", "group") %in% names(sheet))) {
        stop("The sample sheet needs columns 'sample' and 'group'.")
      }
      common <- intersect(colnames(beta), sheet$sample)
      if (length(common) < 6L) stop("Fewer than 6 samples match between the two files.")
      list(beta = beta[, common, drop = FALSE],
           group = sheet$group[match(common, sheet$sample)])
    })
  })
  output$ud_case_ui <- renderUI({
    d <- ud_data()
    req(d)
    lv <- unique(stats::na.omit(d$group))
    is_case <- grepl("tum|canc|case|disease", lv, ignore.case = TRUE)
    tagList(
      selectInput("ud_case", "Case group (e.g. tumour)", lv,
                  selected = if (any(is_case)) lv[is_case][1] else lv[1]),
      selectInput("ud_control", "Control group", lv,
                  selected = if (any(!is_case)) lv[!is_case][1] else lv[2]))
  })
  ud_groups <- reactive({
    d <- ud_data()
    req(d, input$ud_case, input$ud_control)
    validate(need(input$ud_case != input$ud_control, "Choose two different groups."))
    g <- d$group
    g[!g %in% c(input$ud_case, input$ud_control)] <- NA
    g
  })
  ud_markers <- eventReactive(input$ud_go, {
    d <- ud_data()
    validate(need(!is.null(d), "Upload a beta-value file and a sample sheet."))
    withProgress(message = "Computing statistics for every probe...", {
      safely({
        st <- methylation_stats(d$beta, ud_groups(), case = input$ud_case)
        find_methylation_markers(st, n = 100)
      })
    })
  })
  output$ud_table <- DT::renderDT({
    m <- ud_markers()
    validate(need(!is.null(m), "Upload your data and press 'Find markers in my data'."))
    table_output(m)
  })
  output$ud_dl <- csv_download(ud_markers, "my-markers")
  ud_val <- eventReactive(input$ud_val, {
    d <- ud_data()
    validate(need(!is.null(d), "Upload a beta-value file and a sample sheet."))
    withProgress(message = "Checking TCGA markers in your data...", {
      safely({
        mk <- find_methylation_markers(input$ud_tcga, n = 50)
        ev <- evaluate_markers(mk, d$beta, ud_groups(), case = input$ud_case)
        list(ev = ev, summary = attr(ev, "summary"), code = input$ud_tcga)
      })
    })
  })
  observeEvent(input$ud_val, nav_select("ud_tabs", "TCGA markers in my data"))
  output$ud_val_plot <- renderPlot({
    v <- ud_val()
    validate(need(!is.null(v), "Press 'Check TCGA top-50 markers in my data'."))
    op <- par(mar = c(4, 4.5, 3, 1))
    on.exit(par(op))
    stripchart(v$ev$auc, method = "jitter", vertical = TRUE, pch = 19,
               col = grDevices::adjustcolor("#c0392b", 0.7), ylim = c(0, 1),
               ylab = "AUC in your data",
               main = sprintf("TCGA-%s top markers in your data", v$code))
    abline(h = c(0.5, v$summary$median_auc_random), lty = c(2, 3),
           col = c("grey40", "#2471a3"))
    legend("bottomright", c("chance", "random probes (median)"), lty = c(2, 3),
           col = c("grey40", "#2471a3"), bty = "n")
  }, res = 100)
  output$ud_val_summary <- renderTable({
    v <- ud_val()
    req(v)
    s <- v$summary
    s$p_value <- format(s$p_value, digits = 2)
    s
  }, digits = 3)
  output$ud_val_table <- DT::renderDT({
    v <- ud_val()
    req(v)
    table_output(v$ev)
  })
  output$ud_val_dl <- csv_download(reactive(ud_val()$ev), "tcga-markers-in-my-data")

  # Gene & CpG --------------------------------------------------------------
  cg <- eventReactive(input$cg_go, {
    genes <- parse_genes(input$cg_genes)
    validate(need(length(genes) > 0, "Enter at least one gene."))
    withProgress(message = "Reading genome...", {
      safely(if (has_genome || has_online) {
        gene_cpg_profile(genes, upstream = input$cg_up, downstream = input$cg_down)
      } else {
        gene_promoters(genes, upstream = input$cg_up, downstream = input$cg_down)
      })
    })
  }, ignoreNULL = FALSE)
  output$cg_table <- DT::renderDT(table_output(cg()))
  output$cg_dl <- csv_download(cg, "gene-cpg")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

shinyApp(ui, server)
