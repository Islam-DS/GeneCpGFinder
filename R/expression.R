#' Does promoter methylation silence the gene?
#'
#' Fetches, for one TCGA cohort, the methylation (450K beta values) of each
#' gene's probes and the gene's expression (RNA-seq, log2(RSEM + 1)) in the
#' same samples, and tests whether methylation goes with lower expression.
#' Hypermethylation that silences a gene is the classic mechanism behind
#' tumour-suppressor inactivation, and a strong negative correlation adds
#' biological support to a methylation marker.
#'
#' Data are queried live from the UCSC Xena TCGA hub (only the requested
#' probes and genes are transferred, typically a few kilobytes), so an
#' internet connection is needed. Results are cached for the session.
#' Samples are selected as for [methylation_evidence()]: primary tumours and
#' adjacent normal tissue, one sample per patient.
#'
#' @inheritParams methylation_evidence
#' @param cancer A single TCGA cohort code, e.g. `"PRAD"`.
#'
#' @return A list with three data frames:
#'   * `probes`: one row per probe and gene, with `rho` (Spearman correlation
#'     between beta value and expression in tumours), `p_value` and `n`
#'     (tumours with both measurements);
#'   * `genes`: one row per gene with `mean_expr_tumour`,
#'     `mean_expr_normal`, `log2fc` (tumour minus normal), `p_value`
#'     (Wilcoxon), `n_tumour`, `n_normal`, `best_probe` (the probe with the
#'     most negative `rho`), `best_rho` and `silencing` (`TRUE` when
#'     `best_rho <= -0.3` with `p < 0.05`);
#'   * `samples`: per-sample values (`sample`, `group`, `gene`, `probe_id`,
#'     `beta`, `expression`) for plotting.
#' @references Goldman MJ, Craft B, Hastie M, et al. (2020). Visualizing and
#'   interpreting cancer genomics data via the Xena platform. *Nat
#'   Biotechnol* 38:675-678. \doi{10.1038/s41587-020-0546-8}
#' @export
#' @examples
#' if (interactive()) {
#' me <- methylation_expression(c("GSTP1", "RARB"), "PRAD")
#' me$genes
#' plot_methylation_expression(me, "GSTP1")
#' }
methylation_expression <- function(genes, cancer, region = promoter_regions,
                                   ignore_case = TRUE) {
  require_suggested(c("curl", "jsonlite"), "methylation_expression()")
  if (!is.character(cancer) || length(cancer) != 1L) {
    stop("`cancer` must be a single TCGA cohort code.", call. = FALSE)
  }
  code <- check_cohorts(cancer)
  probes <- gene_probes(genes, array = "450k", region = region, ignore_case = ignore_case)
  probes <- probes[!duplicated(probes[c("probe_id", "gene")]), , drop = FALSE]
  if (nrow(probes) == 0L) stop("No 450K probes found for these genes.", call. = FALSE)

  meth_ds <- sprintf("TCGA.%s.sampleMap/HumanMethylation450", code)
  expr_ds <- sprintf("TCGA.%s.sampleMap/HiSeqV2", code)
  samples <- intersect(xena_samples(meth_ds), xena_samples(expr_ds))
  groups <- classify_tcga_samples(samples)
  keep <- c(groups$tumour, groups$normal)
  samples <- samples[keep]
  group <- rep(c("tumour", "normal"), c(length(groups$tumour), length(groups$normal)))
  if (length(groups$tumour) < 10L) {
    stop("Fewer than 10 tumours with both methylation and expression data in ",
         code, ".", call. = FALSE)
  }

  beta <- xena_fetch(meth_ds, unique(probes$probe_id), samples)
  gene_names <- unique(probes$gene)
  expr <- xena_fetch(expr_ds, gene_names, samples)
  missing_expr <- gene_names[rowSums(!is.na(expr)) == 0L]
  if (length(missing_expr) > 0L) {
    warning("No expression data in ", code, " for: ", format_list(missing_expr),
            call. = FALSE)
  }

  tum <- group == "tumour"
  probe_rows <- lapply(seq_len(nrow(probes)), function(i) {
    b <- beta[probes$probe_id[i], tum]
    e <- expr[probes$gene[i], tum]
    ok <- !is.na(b) & !is.na(e)
    rho <- p <- NA_real_
    if (sum(ok) >= 10L && stats::sd(b[ok]) > 0 && stats::sd(e[ok]) > 0) {
      ct <- suppressWarnings(stats::cor.test(b[ok], e[ok], method = "spearman",
                                             exact = FALSE))
      rho <- unname(ct$estimate)
      p <- ct$p.value
    }
    data.frame(rho = round(rho, 3), p_value = signif(p, 3), n = sum(ok))
  })
  probe_out <- cbind(probes[c("gene", "probe_id", "gene_region", "relation_to_island")],
                     do.call(rbind, probe_rows))
  rownames(probe_out) <- NULL

  gene_out <- do.call(rbind, lapply(gene_names, function(g) {
    e <- expr[g, ]
    et <- e[tum & !is.na(e)]
    en <- e[!tum & !is.na(e)]
    p <- if (length(et) >= 3L && length(en) >= 3L) {
      suppressWarnings(stats::wilcox.test(et, en, exact = FALSE)$p.value)
    } else NA_real_
    pr <- probe_out[probe_out$gene == g & !is.na(probe_out$rho), , drop = FALSE]
    best <- if (nrow(pr) > 0L) pr[which.min(pr$rho), ] else NULL
    data.frame(
      gene = g, cancer = code,
      mean_expr_tumour = round(if (length(et)) mean(et) else NA_real_, 3),
      mean_expr_normal = round(if (length(en)) mean(en) else NA_real_, 3),
      log2fc = round(if (length(et) && length(en)) mean(et) - mean(en) else NA_real_, 3),
      p_value = signif(p, 3), n_tumour = length(et), n_normal = length(en),
      best_probe = if (is.null(best)) NA_character_ else best$probe_id,
      best_rho = if (is.null(best)) NA_real_ else best$rho,
      silencing = !is.null(best) && best$rho <= -0.3 && best$p_value < 0.05,
      stringsAsFactors = FALSE
    )
  }))

  long <- do.call(rbind, lapply(seq_len(nrow(probes)), function(i) {
    data.frame(sample = samples, group = group, gene = probes$gene[i],
               probe_id = probes$probe_id[i],
               beta = unname(beta[probes$probe_id[i], ]),
               expression = unname(expr[probes$gene[i], ]),
               stringsAsFactors = FALSE)
  }))
  list(probes = probe_out, genes = gene_out, samples = long)
}

#' Plot methylation against expression
#'
#' Scatter plot of beta value against expression for one gene from
#' [methylation_expression()], using the probe with the most negative
#' correlation unless `probe` is given. Tumours are red, normals blue.
#'
#' @param x Result of [methylation_expression()].
#' @param gene Gene to plot.
#' @param probe Optional probe ID.
#' @return `x`, invisibly.
#' @export
#' @examples
#' if (interactive()) {
#' me <- methylation_expression("GSTP1", "PRAD")
#' plot_methylation_expression(me, "GSTP1")
#' }
plot_methylation_expression <- function(x, gene, probe = NULL) {
  if (!is.list(x) || is.null(x$samples) || is.null(x$genes)) {
    stop("`x` must be the result of methylation_expression().", call. = FALSE)
  }
  g <- x$genes[x$genes$gene == gene, , drop = FALSE]
  if (nrow(g) == 0L) stop("Gene ", gene, " is not in `x`.", call. = FALSE)
  if (is.null(probe)) probe <- g$best_probe
  if (is.na(probe)) stop("No probe with a correlation for ", gene, ".", call. = FALSE)
  d <- x$samples[x$samples$gene == gene & x$samples$probe_id == probe, , drop = FALSE]
  d <- d[!is.na(d$beta) & !is.na(d$expression), , drop = FALSE]
  rho <- x$probes$rho[x$probes$gene == gene & x$probes$probe_id == probe][1]
  col <- ifelse(d$group == "tumour", grDevices::adjustcolor("#c0392b", 0.6),
                grDevices::adjustcolor("#2471a3", 0.8))
  graphics::plot(d$beta, d$expression, pch = 19, cex = 0.7, col = col, xlim = c(0, 1),
                 xlab = paste("Methylation (beta),", probe),
                 ylab = paste(gene, "expression, log2(RSEM + 1)"),
                 main = sprintf("%s in %s: rho = %.2f (tumours)", gene, g$cancer, rho))
  graphics::legend("topright", c("tumour", "normal"), pch = 19, bty = "n",
                   col = c("#c0392b", "#2471a3"))
  invisible(x)
}

# Internal ------------------------------------------------------------------

xena_url <- function() getOption("GeneCpGFinder.xena_url", "https://tcga.xenahubs.net/data/")

xena_query <- function(query) {
  cache <- .gcf_cache$xena %||% list()
  if (!is.null(cache[[query]])) return(cache[[query]])
  h <- curl::new_handle()
  curl::handle_setopt(h, postfields = query, timeout = 120, connecttimeout = 30)
  curl::handle_setheaders(h, "Content-Type" = "text/plain")
  res <- tryCatch(curl::curl_fetch_memory(xena_url(), handle = h),
                  error = function(e) {
                    stop("Could not reach the UCSC Xena hub (", conditionMessage(e),
                         "). An internet connection is needed.", call. = FALSE)
                  })
  if (res$status_code != 200L) {
    stop("UCSC Xena hub returned HTTP ", res$status_code, ".", call. = FALSE)
  }
  out <- jsonlite::fromJSON(rawToChar(res$content), simplifyVector = TRUE)
  cache[[query]] <- out
  .gcf_cache$xena <- cache
  out
}

xena_samples <- function(dataset) {
  q <- sprintf(paste0(
    "(map :value (query {:select [:value] :from [:dataset] ",
    ":join [:field [:= :dataset.id :dataset_id] :code [:= :field.id :field_id]] ",
    ":where [:and [:= :dataset.name \"%s\"] [:= :field.name \"sampleID\"]]}))"), dataset)
  as.character(xena_query(q))
}

# Matrix of values: rows = `ids` (probes or genes), columns = `samples`.
xena_fetch <- function(dataset, ids, samples) {
  q <- sprintf("(fetch [{:table \"%s\" :start 0 :columns [%s] :samples [%s]}])",
               dataset, paste0("\"", ids, "\"", collapse = " "),
               paste0("\"", samples, "\"", collapse = " "))
  v <- xena_query(q)
  if (is.list(v)) v <- do.call(rbind, lapply(v, unlist))
  m <- matrix(suppressWarnings(as.numeric(v)), nrow = length(ids),
              dimnames = list(ids, samples))
  m[is.nan(m)] <- NA_real_
  m
}

# TCGA barcode: TCGA-XX-XXXX-<sample type>. 01/03 primary tumour, 06
# metastatic, 11 solid tissue normal. One sample per patient and group.
classify_tcga_samples <- function(samples) {
  type <- substr(samples, 14, 15)
  patient <- substr(samples, 1, 12)
  pick <- function(codes) {
    idx <- which(type %in% codes)
    idx[!duplicated(patient[idx])]
  }
  tumour <- pick(c("01", "03"))
  if (length(tumour) < 10L) tumour <- pick(c("01", "03", "06"))
  list(tumour = tumour, normal = pick("11"))
}
