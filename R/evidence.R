promoter_regions <- c("TSS1500", "TSS200", "5'UTR", "1stExon")

evidence_columns <- c("n_tumour", "n_normal", "mean_tumour", "mean_normal",
                      "delta_beta", "normal_p90", "frac_tumour_methylated",
                      "frac_normal_methylated", "auc", "p_value", "fdr")

#' Tumour-vs-normal methylation of gene probes in TCGA
#'
#' For each gene and TCGA cohort, returns every Illumina 450K probe annotated
#' to the gene together with its methylation in primary tumours versus
#' adjacent normal tissue.
#'
#' Statistics are precomputed from TCGA level-3 beta values (UCSC Xena), one
#' sample per patient:
#' * `mean_tumour`, `mean_normal`, `delta_beta` (tumour minus normal);
#' * `normal_p90`: 90th percentile of normal beta values. A low value means
#'   the site is unmethylated in nearly all normal samples, which is what a
#'   methylation-specific PCR assay needs;
#' * `frac_tumour_methylated`, `frac_normal_methylated`: fraction of samples
#'   with beta >= 0.3;
#' * `auc`: probability that a random tumour has higher methylation than a
#'   random normal (0.5 = no difference, 1 = perfect separation);
#' * `p_value` (two-sided Wilcoxon rank-sum, normal approximation) and `fdr`
#'   (Benjamini-Hochberg across all probes of the cohort).
#'
#' Statistics that compare with normals are `NA` when a cohort has fewer than
#' 3 normal samples, and a warning is given when it has fewer than 10.
#'
#' The first call for a cohort downloads its summary file (see
#' [download_tcga_evidence()]). Probe coordinates are hg19.
#'
#' @inheritParams gene_probes
#' @param cancer One or more TCGA cohort codes, e.g. `"COAD"`; see
#'   [tcga_cohorts()].
#' @param region Gene regions to keep. Default: promoter regions
#'   (`TSS1500`, `TSS200`, `5'UTR`, `1stExon`). `NULL` keeps all.
#'
#' @return A data frame with one row per cohort, probe, gene and gene region:
#'   `cancer`, the probe columns of [gene_probes()] and the statistics above.
#' @seealso [promoter_methylation()] for one summary row per gene,
#'   [find_methylation_markers()] for a genome-wide search.
#' @export
#' @examples
#' if (interactive()) {
#' ev <- methylation_evidence("GSTP1", cancer = "PRAD")
#' ev[, c("probe_id", "gene_region", "mean_tumour", "mean_normal", "auc")]
#' }
methylation_evidence <- function(genes, cancer, region = promoter_regions,
                                 ignore_case = TRUE) {
  codes <- check_cohorts(cancer)
  probes <- gene_probes(genes, array = "450k", region = region,
                        ignore_case = ignore_case)
  probes$genome_build <- NULL

  out <- lapply(codes, function(code) {
    ev <- load_evidence(code)
    warn_few_normals(code, ev)
    rows <- match(probes$probe_id, ev$probe_id)
    res <- cbind(data.frame(cancer = rep(code, nrow(probes)), stringsAsFactors = FALSE),
                 probes, ev[rows, evidence_columns, drop = FALSE])
    res[!is.na(rows), , drop = FALSE]
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

#' Promoter methylation summary per gene
#'
#' Summarises [methylation_evidence()] to one row per gene and TCGA cohort,
#' and calls the promoter hypermethylated, hypomethylated or unchanged in
#' tumours.
#'
#' A probe is *hypermethylated* when `delta_beta >= min_delta` and
#' `fdr < max_fdr` (*hypomethylated*: `delta_beta <= -min_delta`). The gene is
#' called `"hypermethylated"` when at least `min_probes` promoter probes are
#' hypermethylated and they outnumber the hypomethylated ones,
#' `"hypomethylated"` in the opposite case, `"mixed"` when both are equally
#' frequent, and `"unchanged"` when no probe changes. Cohorts with fewer than
#' 3 normal samples give `"no normals"`. Always check `n_hyper` and `n_hypo`
#' alongside the call.
#'
#' Some well-known markers sit outside the promoter: the lung cancer marker
#' SHOX2, for example, is hypermethylated in a CpG island in the gene body and
#' is `"unchanged"` with the default regions. Use `region = NULL` to include
#' every probe annotated to the gene.
#'
#' A promoter methylated in only a subgroup of tumours (for example MLH1 in
#' the ~15% of colorectal cancers with microsatellite instability) can be
#' `"unchanged"` on average; `best_frac_tumour_methylated` reveals such cases.
#'
#' The *best probe* is the hypermethylated probe with the highest AUC (or,
#' when none is hypermethylated, the probe with the largest `delta_beta`).
#'
#' @inheritParams methylation_evidence
#' @param min_delta Minimum absolute tumour-normal difference in beta.
#'   Default 0.2.
#' @param max_fdr Maximum FDR. Default 0.05.
#' @param min_probes Minimum number of changed probes for a call. Default 1.
#'
#' @return A data frame with one row per gene and cohort: `gene`, `cancer`,
#'   `n_probes`, `n_hyper`, `n_hypo`, `mean_delta_beta`, `call`,
#'   `best_probe`, `best_delta_beta`, `best_auc`, `best_mean_normal`,
#'   `best_normal_p90`, `best_frac_tumour_methylated`, `n_tumour`, `n_normal`.
#'   Genes with no 450K promoter probe are reported in a warning.
#' @export
#' @examples
#' if (interactive()) {
#' promoter_methylation(c("GSTP1", "RASSF1", "GAPDH"), cancer = "PRAD")
#' promoter_methylation("MLH1", cancer = c("COAD", "READ", "UCEC"))
#' }
promoter_methylation <- function(genes, cancer, region = promoter_regions,
                                 min_delta = 0.2, max_fdr = 0.05, min_probes = 1,
                                 ignore_case = TRUE) {
  check_fraction(min_delta, "min_delta")
  check_fraction(max_fdr, "max_fdr")
  min_probes <- check_count(min_probes, "min_probes", min = 1)

  ev <- methylation_evidence(genes, cancer, region = region, ignore_case = ignore_case)
  if (nrow(ev) == 0L) return(empty_promoter_summary())
  # A probe can be listed under several regions of the same gene; count it once.
  ev <- ev[!duplicated(ev[c("cancer", "gene", "probe_id")]), , drop = FALSE]

  sig <- !is.na(ev$fdr) & ev$fdr < max_fdr
  ev$hyper <- sig & ev$delta_beta >= min_delta
  ev$hypo <- sig & ev$delta_beta <= -min_delta

  groups <- split(ev, list(ev$gene, ev$cancer), drop = TRUE)
  rows <- lapply(groups, function(g) {
    n_hyper <- sum(g$hyper)
    n_hypo <- sum(g$hypo)
    has_normals <- any(g$n_normal >= 3L, na.rm = TRUE)
    best <- if (n_hyper > 0L) {
      h <- g[g$hyper, , drop = FALSE]
      h[which.max(h$auc), , drop = FALSE]
    } else {
      g[which.max(g$delta_beta), , drop = FALSE]
    }
    if (nrow(best) == 0L) best <- g[1L, , drop = FALSE]
    call <- if (!has_normals) "no normals"
      else if (n_hyper >= min_probes && n_hyper > n_hypo) "hypermethylated"
      else if (n_hypo >= min_probes && n_hypo > n_hyper) "hypomethylated"
      else if (n_hyper > 0L && n_hyper == n_hypo) "mixed"
      else "unchanged"
    data.frame(
      gene = g$gene[1L], cancer = g$cancer[1L], n_probes = nrow(g),
      n_hyper = n_hyper, n_hypo = n_hypo,
      mean_delta_beta = round(mean(g$delta_beta, na.rm = TRUE), 4),
      call = call,
      best_probe = best$probe_id, best_delta_beta = best$delta_beta,
      best_auc = best$auc, best_mean_normal = best$mean_normal,
      best_normal_p90 = best$normal_p90,
      best_frac_tumour_methylated = best$frac_tumour_methylated,
      n_tumour = max(g$n_tumour), n_normal = max(g$n_normal),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  query_order <- match(toupper(out$gene), toupper(check_genes(genes)))
  out <- out[order(query_order, out$cancer), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Find candidate methylation biomarkers in a TCGA cohort
#'
#' Searches all 450K promoter probes of a cohort for sites that are
#' methylated in tumours but unmethylated in normal tissue, the pattern a
#' methylation-specific PCR (MSP) assay detects. A probe qualifies when
#' * `delta_beta >= min_delta` and `fdr < max_fdr`,
#' * `normal_p90 <= max_normal` (unmethylated in at least 90% of normals),
#' * `frac_tumour_methylated >= min_tumour_frac`.
#'
#' Qualifying probes are ranked by AUC, then `delta_beta`, and the best probe
#' per gene is kept.
#'
#' **Markers for blood tests (liquid biopsy).** Cell-free DNA in plasma comes
#' mostly from blood cells, so a marker for a blood test must also be
#' unmethylated in every blood cell type. Set `max_blood` (e.g. `0.1`) to
#' keep only probes whose highest mean beta across whole blood and sorted
#' leukocytes (see [blood_methylation()]) is at most that value.
#'
#' **Cancer-type-specific markers.** Set `max_other` (e.g. `0.2`) to keep
#' only probes whose mean methylation is at most that value in the tumours of
#' every other TCGA cancer type and in every normal tissue (see
#' [tissue_specificity()]); useful when a test should also tell where a
#' tumour comes from.
#'
#' **Your own data.** Pass the result of [methylation_stats()] as `cancer` to
#' search your own 450K or EPIC data set (cases versus controls) with the same
#' rules.
#'
#' @inheritParams promoter_methylation
#' @param cancer A single TCGA cohort code (it must have at least 10 normal
#'   samples), or the result of [methylation_stats()] for your own data.
#' @param max_normal Maximum 90th percentile of normal beta values. Default
#'   0.2.
#' @param min_delta Minimum tumour-normal difference in mean beta. Default 0.3.
#' @param min_tumour_frac Minimum fraction of tumours with beta >= 0.3.
#'   Default 0.5.
#' @param n Number of genes to return. Default 50.
#' @param max_blood `NULL` (default, no blood filter) or the maximum mean beta
#'   allowed in any blood cell type. When set, the blood columns of
#'   [blood_methylation()] are added to the result.
#' @param max_other `NULL` (default, no filter) or the maximum mean beta
#'   allowed in other cancer types and in normal tissues. When set, the
#'   columns `max_other_tumour`, `max_other_cancer`, `max_normal`,
#'   `max_normal_tissue` and `margin` of [tissue_specificity()] are added.
#'
#' @return A data frame with one row per gene (best probe), sorted by AUC:
#'   `gene`, `probe_id`, `gene_region`, `chromosome`, `position` (hg19),
#'   `relation_to_island` and the statistics of [methylation_evidence()].
#' @export
#' @examples
#' if (interactive()) {
#' markers <- find_methylation_markers("COAD", n = 20)
#' markers[, c("gene", "probe_id", "mean_tumour", "mean_normal", "auc")]
#'
#' # candidates for a blood-based test
#' find_methylation_markers("COAD", max_blood = 0.1, n = 20)
#'
#' # markers that are specific to colorectal cancer
#' find_methylation_markers("COAD", max_blood = 0.1, max_other = 0.2)
#' }
find_methylation_markers <- function(cancer, region = promoter_regions,
                                     max_normal = 0.2, min_delta = 0.3,
                                     min_tumour_frac = 0.5, max_fdr = 0.05,
                                     n = 50, max_blood = NULL, max_other = NULL) {
  if (!is.null(max_blood)) check_fraction(max_blood, "max_blood")
  if (!is.null(max_other)) check_fraction(max_other, "max_other")
  check_fraction(max_normal, "max_normal")
  check_fraction(min_delta, "min_delta")
  check_fraction(min_tumour_frac, "min_tumour_frac")
  check_fraction(max_fdr, "max_fdr")
  n <- check_count(n, "n", min = 1)

  if (is.data.frame(cancer)) {
    missing_cols <- setdiff(c("probe_id", evidence_columns), names(cancer))
    if (length(missing_cols) > 0L) {
      stop("`cancer` must be a TCGA code or the result of methylation_stats(); ",
           "missing column(s): ", format_list(missing_cols), ".", call. = FALSE)
    }
    if (!is.null(max_other)) {
      stop("`max_other` compares with TCGA cohorts and needs a TCGA `cancer` code.",
           call. = FALSE)
    }
    ev <- as.data.frame(cancer)
    code <- NULL
  } else {
    code <- check_cohorts(cancer)
    if (length(code) != 1L) stop("`cancer` must be a single cohort.", call. = FALSE)
    ev <- load_evidence(code)
    n_normal <- evidence_manifest()$n_normal_samples[evidence_manifest()$cohort == code]
    if (n_normal < 10L) {
      stop("TCGA-", code, " has only ", n_normal, " normal samples; at least 10 ",
           "are needed to find biomarkers reliably.", call. = FALSE)
    }
  }

  keep <- !is.na(ev$fdr) & ev$fdr < max_fdr & ev$delta_beta >= min_delta &
    !is.na(ev$normal_p90) & ev$normal_p90 <= max_normal &
    ev$frac_tumour_methylated >= min_tumour_frac
  ev <- ev[keep, , drop = FALSE]
  if (!is.null(max_blood)) {
    blood <- load_blood()
    ev <- merge(ev, blood[blood_columns_all], by = "probe_id")
    ev <- ev[!is.na(ev$blood_max_cell) & ev$blood_max_cell <= max_blood, , drop = FALSE]
  }
  if (!is.null(max_other) && nrow(ev) > 0L) {
    ts <- tissue_specificity(ev$probe_id, code)
    ev <- merge(ev, ts[c("probe_id", specificity_columns)], by = "probe_id")
    other <- pmax(ev$max_other_tumour, ev$max_normal, na.rm = TRUE)
    ev <- ev[!is.na(other) & other <= max_other, , drop = FALSE]
  }

  ann <- marker_annotation(ev$probe_id)
  if (!is.null(region)) ann <- ann[ann$gene_region %in% region, , drop = FALSE]
  ann <- ann[!duplicated(ann[c("probe_id", "gene")]), , drop = FALSE]
  hits <- merge(ann, ev, by = "probe_id")
  out_cols <- c(evidence_columns, if (!is.null(max_blood)) blood_columns,
                if (!is.null(max_other)) specificity_columns)
  if (nrow(hits) == 0L) {
    return(cbind(ann[0, c("gene", "probe_id", "gene_region", "chromosome",
                          "position", "relation_to_island")], ev[0, out_cols]))
  }
  hits <- hits[order(-hits$auc, -hits$delta_beta), , drop = FALSE]
  hits <- hits[!duplicated(hits$gene), , drop = FALSE]
  hits <- utils::head(hits, n)
  out <- hits[, c("gene", "probe_id", "gene_region", "chromosome", "position",
                  "relation_to_island", out_cols)]
  rownames(out) <- NULL
  out
}

# Internal ------------------------------------------------------------------

specificity_columns <- c("max_other_tumour", "max_other_cancer", "max_normal",
                         "max_normal_tissue", "margin")

# 450K annotation, or EPIC when most probes are EPIC-only (own data).
marker_annotation <- function(ids) {
  ann <- probe_annotation("450k")
  if (length(ids) > 0L && mean(ids %in% ann$probe_id) < 0.5 &&
      requireNamespace("IlluminaHumanMethylationEPICanno.ilm10b4.hg19", quietly = TRUE)) {
    ann <- probe_annotation("EPIC")
  }
  ann
}

warn_few_normals <- function(code, ev) {
  n_normal <- attr(ev, "cohort_info")$n_normal_samples
  if (!is.null(n_normal) && n_normal < 10L) {
    warning("TCGA-", code, " has only ", n_normal, " normal samples; ",
            "tumour-vs-normal statistics are ",
            if (n_normal < 3L) "not available." else "unreliable.", call. = FALSE)
  }
}

empty_promoter_summary <- function() {
  data.frame(gene = character(), cancer = character(), n_probes = integer(),
             n_hyper = integer(), n_hypo = integer(), mean_delta_beta = numeric(),
             call = character(), best_probe = character(),
             best_delta_beta = numeric(), best_auc = numeric(),
             best_mean_normal = numeric(), best_normal_p90 = numeric(),
             best_frac_tumour_methylated = numeric(), n_tumour = integer(),
             n_normal = integer(), stringsAsFactors = FALSE)
}
