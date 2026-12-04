#' One-page report for a methylation marker
#'
#' Collects everything GeneCpGFinder knows about a gene as a marker for one
#' cancer type into a single self-contained HTML file that can be shared or
#' printed: the TCGA evidence (summary call and per-probe tumour/normal
#' methylation), healthy-blood background, methylation of the best probe
#' across all 33 cancer types, optionally expression silencing, and
#' ready-to-order MSP and qMSP primers (optionally checked for common SNPs
#' and genome-wide specificity).
#'
#' @param gene A single gene symbol.
#' @param cancer A single TCGA cohort code.
#' @param file Path of the HTML file to write. Default: a file named after
#'   the gene and cancer in the temporary directory.
#' @param region Gene regions considered, as in [promoter_methylation()].
#' @param cfdna Design short amplicons for plasma cfDNA. Default `FALSE`.
#' @param expression Add methylation-expression correlation from TCGA
#'   RNA-seq (internet). Default `FALSE`.
#' @param check_snps Check primers for common SNPs (internet). Default
#'   `FALSE`.
#' @param check_genome Check primer specificity in the whole
#'   bisulfite-converted genome (1-2 minutes). Default `FALSE`.
#' @param open Open the report in the browser. Default: when interactive.
#'
#' @return The path of the report, invisibly.
#' @seealso [promoter_methylation()], [marker_primers()],
#'   [primer_order_sheet()].
#' @export
#' @examples
#' if (interactive()) {
#' marker_report("GSTP1", "PRAD", expression = TRUE, check_snps = TRUE)
#' }
marker_report <- function(gene, cancer, file = NULL, region = promoter_regions,
                          cfdna = FALSE, expression = FALSE, check_snps = FALSE,
                          check_genome = FALSE, open = interactive()) {
  require_suggested("jsonlite", "marker_report()")
  for (f in list(list(cfdna, "cfdna"), list(expression, "expression"),
                 list(check_snps, "check_snps"), list(check_genome, "check_genome"),
                 list(open, "open"))) check_flag(f[[1]], f[[2]])
  if (!is.character(gene) || length(gene) != 1L) {
    stop("`gene` must be a single gene symbol.", call. = FALSE)
  }
  code <- check_cohorts(cancer)
  if (length(code) != 1L) stop("`cancer` must be a single cohort.", call. = FALSE)
  if (is.null(file)) {
    file <- file.path(tempdir(), sprintf("GeneCpGFinder_%s_%s.html", gene, code))
  }
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))
  try_or_null <- function(expr) tryCatch(quiet(expr), error = function(e) {
    structure(conditionMessage(e), class = "report_error")
  })

  pm <- try_or_null(promoter_methylation(gene, code, region = region))
  ev <- try_or_null(methylation_evidence(gene, code, region = region))
  blood <- try_or_null(blood_methylation(gene, region = region))
  best <- if (is.data.frame(pm) && nrow(pm)) pm$best_probe[1] else NA_character_
  pan <- if (!is.na(best)) try_or_null(pan_cancer_methylation(best)) else NULL
  spec <- if (!is.na(best)) try_or_null(tissue_specificity(best, code)) else NULL
  expr <- if (expression) try_or_null(methylation_expression(gene, code, region = region)) else NULL
  primers <- lapply(c(MSP = "MSP", qMSP = "qMSP"), function(t) {
    try_or_null(marker_primers(gene, cancer = code, type = t, n = 2, region = region,
                               cfdna = cfdna, check_snps = check_snps))
  })
  if (check_genome) {
    for (t in names(primers)) {
      d <- primers[[t]]
      if (!is.data.frame(d) || nrow(d) == 0L) next
      f <- if (t == "MSP") d$m_forward else d$forward
      r <- if (t == "MSP") d$m_reverse else d$reverse
      sp <- try_or_null(primer_specificity(f, r))
      if (is.data.frame(sp)) {
        primers[[t]]$genome_specific <- sp$specific
        primers[[t]]$genome_products <- sp$products
      }
    }
  }

  # Plots as embedded PNG images.
  png_tag <- function(width, height, draw) {
    tmp <- tempfile(fileext = ".png")
    grDevices::png(tmp, width = width, height = height, res = 110)
    ok <- tryCatch({ draw(); TRUE }, error = function(e) FALSE)
    grDevices::dev.off()
    if (!ok) return("")
    raw <- readBin(tmp, "raw", file.size(tmp))
    unlink(tmp)
    sprintf('<img alt="plot" style="max-width:100%%" src="data:image/png;base64,%s">',
            jsonlite::base64_enc(raw))
  }
  probe_plot <- if (is.data.frame(ev) && nrow(ev)) png_tag(900, 380, function() {
    p <- ev[!duplicated(ev$probe_id), ]
    p <- p[order(p$position), ]
    x <- seq_len(nrow(p))
    op <- graphics::par(mar = c(7, 4.5, 2, 1))
    on.exit(graphics::par(op))
    graphics::plot(x, p$mean_tumour, ylim = c(0, 1), pch = 19, col = "#c0392b",
                   xaxt = "n", xlab = "", ylab = "Mean beta",
                   main = sprintf("%s probes in TCGA-%s", gene, code))
    graphics::points(x, p$mean_normal, pch = 17, col = "#2471a3")
    graphics::segments(x, p$mean_normal, x, p$mean_tumour, col = "grey60")
    graphics::axis(1, x, p$probe_id, las = 2, cex.axis = 0.7)
    graphics::legend("topleft", c("tumour", "normal"), pch = c(19, 17),
                     col = c("#c0392b", "#2471a3"), bty = "n", horiz = TRUE)
  }) else ""
  pan_plot <- if (is.data.frame(pan) && nrow(pan)) png_tag(900, 360, function() {
    op <- graphics::par(mar = c(5, 4.5, 2, 1))
    on.exit(graphics::par(op))
    cols <- ifelse(pan$cohort == code, "#c0392b", "grey70")
    graphics::barplot(pan$mean_tumour, names.arg = pan$cohort, las = 2, col = cols,
                      border = NA, ylim = c(0, 1), cex.names = 0.7,
                      ylab = "Mean tumour beta",
                      main = sprintf("%s (%s) in 33 cancer types", best, gene))
    graphics::abline(h = 0.3, lty = 2, col = "grey40")
  }) else ""
  expr_plot <- if (is.list(expr) && !inherits(expr, "report_error")) {
    png_tag(600, 480, function() plot_methylation_expression(expr, gene))
  } else ""

  esc <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  tbl <- function(d, cols = names(d), digits = 3) {
    if (inherits(d, "report_error")) return(sprintf('<p class="err">%s</p>', esc(d)))
    if (!is.data.frame(d) || nrow(d) == 0L) return('<p class="muted">No data.</p>')
    cols <- intersect(cols, names(d))
    d <- d[cols]
    for (k in cols) if (is.double(d[[k]])) {
      d[[k]] <- if (k %in% c("p_value", "fdr")) format(signif(d[[k]], 2)) else round(d[[k]], digits)
    }
    head <- paste0("<th>", esc(cols), "</th>", collapse = "")
    body <- apply(d, 1, function(r) paste0("<td>", esc(r), "</td>", collapse = ""))
    sprintf("<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>", head,
            paste0("<tr>", body, "</tr>", collapse = ""))
  }
  verdict <- if (is.data.frame(pm) && nrow(pm)) {
    sprintf("%s is <b>%s</b> in TCGA-%s (%d of %d promoter probes hypermethylated; best probe %s, AUC %.3f, tumour - normal %.2f).",
            esc(gene), esc(pm$call[1]), code, pm$n_hyper[1], pm$n_probes[1],
            esc(best), pm$best_auc[1], pm$best_delta_beta[1])
  } else if (inherits(pm, "report_error")) esc(pm) else "No TCGA probes found."
  blood_txt <- if (is.data.frame(blood) && !is.na(best) && best %in% blood$probe_id) {
    b <- blood[blood$probe_id == best, ][1, ]
    sprintf("Best probe in healthy blood: highest cell-type mean beta %.2f (%s) - %s.",
            b$blood_max_cell, esc(b$blood_max_cell_type),
            if (isTRUE(b$blood_ok)) "<b>usable in plasma</b>" else "<b>methylated in blood; not suitable for a plasma test</b>")
  } else ""
  spec_txt <- if (is.data.frame(spec) && nrow(spec)) {
    sprintf("Most methylated other cancer: %s (%.2f); most methylated normal tissue: %s (%.2f); margin %.2f.",
            esc(spec$max_other_cancer), spec$max_other_tumour, esc(spec$max_normal_tissue),
            spec$max_normal, spec$margin)
  } else ""
  primer_html <- vapply(names(primers), function(t) {
    d <- primers[[t]]
    if (inherits(d, "report_error")) return(sprintf("<h3>%s</h3><p class='err'>%s</p>", t, esc(d)))
    if (!is.data.frame(d) || nrow(d) == 0L) return(sprintf("<h3>%s</h3><p class='muted'>No assay meets the design rules.</p>", t))
    cols <- if (t == "MSP") {
      c("strand", "amplicon_start", "amplicon_end", "product_size", "m_forward", "m_reverse",
        "u_forward", "u_reverse", "m_tm_forward", "m_tm_reverse", "dimer_dg", "snp_ok",
        "genome_specific")
    } else {
      c("strand", "amplicon_start", "amplicon_end", "product_size", "forward", "probe",
        "reverse", "tm_forward", "tm_probe", "tm_reverse", "dimer_dg", "snp_ok", "genome_specific")
    }
    sprintf("<h3>%s</h3>%s", t, tbl(d, cols, 1))
  }, character(1))

  css <- paste(
    "body{font:15px/1.5 system-ui,-apple-system,'Segoe UI',Roboto,sans-serif;color:#1d2733;",
    "max-width:1000px;margin:24px auto;padding:0 16px;background:#fff}",
    "h1{margin-bottom:0}h2{border-bottom:1px solid #e1e6ec;padding-bottom:4px;margin-top:28px}",
    "table{border-collapse:collapse;font-size:12px;margin:8px 0;display:block;overflow-x:auto}",
    "th,td{border-bottom:1px solid #e1e6ec;padding:4px 8px;text-align:left;white-space:nowrap}",
    "th{color:#5d6b7a}.muted{color:#5d6b7a}.err{color:#a33a2b}",
    ".verdict{background:#eef5f8;border-left:4px solid #1f6f8b;padding:10px 14px}",
    "@media print{h2{page-break-after:avoid}}")
  html <- c(
    "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
    "<meta name='viewport' content='width=device-width, initial-scale=1'>",
    sprintf("<title>%s marker report</title><style>%s</style></head><body>", esc(gene), css),
    sprintf("<h1><i>%s</i> in %s</h1>", esc(gene), esc(tcga_cancer_names[[code]])),
    sprintf("<p class='muted'>GeneCpGFinder %s &middot; %s</p>",
            utils::packageVersion("GeneCpGFinder"), Sys.Date()),
    sprintf("<p class='verdict'>%s<br>%s<br>%s</p>", verdict, blood_txt, spec_txt),
    "<h2>Tumour versus normal (TCGA)</h2>", probe_plot,
    tbl(if (is.data.frame(ev)) ev[!duplicated(ev$probe_id), ] else ev,
        c("probe_id", "gene_region", "relation_to_island", "mean_tumour", "mean_normal",
          "delta_beta", "normal_p90", "frac_tumour_methylated", "auc", "fdr")),
    "<h2>Healthy blood (liquid biopsy)</h2>",
    tbl(blood, c("probe_id", "gene_region", "blood_mean", "blood_max_cell",
                 "blood_max_cell_type", "blood_ok")),
    "<h2>Other cancer types</h2>", pan_plot,
    if (expression) c("<h2>Expression silencing</h2>", expr_plot,
                      tbl(if (is.list(expr) && !inherits(expr, "report_error")) expr$genes else expr,
                          c("gene", "log2fc", "p_value", "best_probe", "best_rho", "silencing"))),
    sprintf("<h2>Primers%s</h2>", if (cfdna) " (cfDNA, short amplicons)" else ""),
    "<p class='muted'>Sequences 5' to 3'. Coordinates hg38. Validate primers experimentally.</p>",
    primer_html,
    "<h2>Methods</h2><p class='muted'>TCGA HumanMethylation450 data via UCSC Xena (primary tumours vs adjacent normal tissue); blood reference GSE35069; primer Tm and dimer energies by the nearest-neighbour model (SantaLucia 1998); SNPs from dbSNP 155.</p>",
    "</body></html>")
  writeLines(html, file, useBytes = TRUE)
  if (open) utils::browseURL(file)
  invisible(file)
}
