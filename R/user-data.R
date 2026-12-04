#' Case-versus-control methylation statistics for your own data
#'
#' Computes, for every probe of a methylation array data set, the same
#' statistics that are precomputed for TCGA (see [methylation_evidence()]),
#' comparing cases (e.g. tumours) with controls (e.g. normal tissue or
#' plasma of healthy donors). Pass the result to
#' [find_methylation_markers()] instead of a TCGA code to search your data
#' for markers.
#'
#' @param beta Beta values: a numeric matrix or data frame with probes in
#'   rows (probe IDs as row names) and samples in columns, or a
#'   `SummarizedExperiment` (the assay named `"beta"` or `"Beta"` is used,
#'   otherwise the first assay). M-values (any value below 0) are converted
#'   to beta values.
#' @param group The group of each sample (same order as the columns of
#'   `beta`): a vector with two distinct values (other samples `NA`), or a
#'   logical vector (`TRUE` = case). For a `SummarizedExperiment`, it can be
#'   the name of a column of `colData(beta)`.
#' @param case The value of `group` that marks cases. Not needed when the
#'   groups are named in a recognisable way (`"tumour"`/`"tumor"`,
#'   `"cancer"`, `"case"`, `"disease"` versus `"normal"`, `"control"`,
#'   `"healthy"`, `"benign"`).
#' @param meth_threshold Beta value at or above which a sample counts as
#'   methylated (for `frac_tumour_methylated`). Default 0.3.
#'
#' @return A data frame with one row per probe: `probe_id` and the columns of
#'   [methylation_evidence()] (`n_tumour` and `mean_tumour` refer to cases,
#'   `n_normal` and `mean_normal` to controls). The `cohort_info` attribute
#'   records the group sizes.
#' @seealso [find_methylation_markers()], [evaluate_markers()],
#'   [select_marker_panel()].
#' @export
#' @examples
#' set.seed(1)
#' beta <- matrix(runif(200 * 20, 0, 0.2), 200,
#'                dimnames = list(sprintf("cg%08d", 1:200), NULL))
#' beta[1:10, 11:20] <- runif(100, 0.5, 0.9)     # 10 markers in cases
#' group <- rep(c("normal", "tumour"), each = 10)
#' st <- methylation_stats(beta, group)
#' head(st[order(-st$auc), c("probe_id", "mean_tumour", "mean_normal", "auc")])
methylation_stats <- function(beta, group, case = NULL, meth_threshold = 0.3) {
  check_fraction(meth_threshold, "meth_threshold")
  group <- sample_groups(beta, group)
  X <- as_beta_matrix(beta)
  g <- split_groups(group, case, ncol(X))
  res <- summarise_beta(X, g$case, g$control, meth_threshold)
  out <- cbind(probe_id = rownames(X), res, stringsAsFactors = FALSE)
  out$fdr <- stats::p.adjust(out$p_value, method = "BH")
  for (col in c("mean_tumour", "mean_normal", "delta_beta", "normal_p90",
                "frac_tumour_methylated", "frac_normal_methylated", "auc")) {
    out[[col]] <- round(out[[col]], 4)
  }
  out$p_value <- signif(out$p_value, 3)
  out$fdr <- signif(out$fdr, 3)
  rownames(out) <- NULL
  attr(out, "cohort_info") <- data.frame(
    cohort = "user data", n_tumour_samples = length(g$case),
    n_normal_samples = length(g$control), n_probes = nrow(out),
    case = g$case_label, control = g$control_label, stringsAsFactors = FALSE)
  class(out) <- c("gcf_stats", "data.frame")
  out
}

#' Check markers in an independent data set
#'
#' Measures how well each marker separates cases from controls in another
#' data set (for example a GEO cohort, or your own samples), and compares the
#' markers with randomly chosen probes. This is the usual way to show that
#' markers found in TCGA are not specific to one study.
#'
#' @param markers Probe IDs, or a data frame with a `probe_id` column such as
#'   the result of [find_methylation_markers()].
#' @inheritParams methylation_stats
#' @param n_random Number of random probes for the baseline. Default 1000.
#'
#' Random probes are drawn with the current random-number generator; call
#' [set.seed()] first for reproducible results.
#'
#' @return A data frame with one row per marker found in `beta`: `probe_id`
#'   (and `gene` when `markers` has it), `auc`, `mean_case`, `mean_control`,
#'   `delta_beta`. The `summary` attribute is a one-row data frame with the
#'   number of markers, their median AUC, how many reach AUC 0.8 and 0.9, the
#'   median AUC of random probes and a Wilcoxon p-value for markers versus
#'   random probes.
#' @export
#' @examples
#' set.seed(1)
#' beta <- matrix(runif(500 * 20, 0, 0.2), 500,
#'                dimnames = list(sprintf("cg%08d", 1:500), NULL))
#' beta[1:10, 11:20] <- runif(100, 0.4, 0.9)
#' group <- rep(c("normal", "tumour"), each = 10)
#' ev <- evaluate_markers(sprintf("cg%08d", 1:10), beta, group)
#' attr(ev, "summary")
evaluate_markers <- function(markers, beta, group, case = NULL, n_random = 1000) {
  ids <- probe_ids(markers)
  n_random <- check_count(n_random, "n_random")
  group <- sample_groups(beta, group)
  X <- as_beta_matrix(beta)
  g <- split_groups(group, case, ncol(X))
  found <- ids[ids %in% rownames(X)]
  if (length(found) == 0L) stop("None of the markers are in `beta`.", call. = FALSE)
  if (length(found) < length(ids)) {
    message(length(ids) - length(found), " marker(s) not in `beta` were skipped.")
  }
  M <- X[found, , drop = FALSE]
  mc <- rowMeans(M[, g$case, drop = FALSE], na.rm = TRUE)
  mn <- rowMeans(M[, g$control, drop = FALSE], na.rm = TRUE)
  out <- data.frame(probe_id = found,
                    auc = round(row_auc(M, g$case, g$control), 4),
                    mean_case = round(mc, 3), mean_control = round(mn, 3),
                    delta_beta = round(mc - mn, 3), stringsAsFactors = FALSE)
  if (is.data.frame(markers) && "gene" %in% names(markers)) {
    out <- cbind(gene = markers$gene[match(found, markers$probe_id)], out,
                 stringsAsFactors = FALSE)
  }
  pool <- setdiff(rownames(X), found)
  rand <- numeric()
  if (n_random > 0L && length(pool) > 0L) {
    rand_ids <- sample(pool, min(n_random, length(pool)))
    rand <- row_auc(X[rand_ids, , drop = FALSE], g$case, g$control)
  }
  p <- if (length(rand) >= 3L && sum(!is.na(out$auc)) >= 3L) {
    suppressWarnings(stats::wilcox.test(out$auc, rand)$p.value)
  } else NA_real_
  attr(out, "summary") <- data.frame(
    n_markers = nrow(out), n_case = length(g$case), n_control = length(g$control),
    median_auc = round(stats::median(out$auc, na.rm = TRUE), 3),
    n_auc_0.8 = sum(out$auc >= 0.8, na.rm = TRUE),
    n_auc_0.9 = sum(out$auc >= 0.9, na.rm = TRUE),
    median_auc_random = if (length(rand)) round(stats::median(rand, na.rm = TRUE), 3) else NA,
    p_value = signif(p, 3))
  rownames(out) <- NULL
  out
}

#' Choose a small panel of complementary markers
#'
#' Diagnostic methylation tests usually combine a few markers, because one
#' marker is rarely methylated in every tumour. This function builds a panel
#' by greedy forward selection: it starts with the single best probe and
#' repeatedly adds the probe that most improves the AUC of the panel score
#' (the mean beta value of the panel's probes in each sample).
#'
#' To avoid an optimistic estimate, the whole selection is repeated within
#' `folds`-fold cross-validation and the AUC of each panel size is measured on
#' the held-out samples (`cv_auc`). Prefer the smallest panel whose `cv_auc`
#' is close to the best. Folds are drawn with the current random-number
#' generator; call [set.seed()] first for reproducible results.
#'
#' @param x A TCGA cohort code (e.g. `"COAD"`; per-sample data are fetched
#'   from the UCSC Xena hub, internet needed), or beta values as in
#'   [methylation_stats()].
#' @param group Sample groups when `x` is beta values (see
#'   [methylation_stats()]). Ignored for TCGA.
#' @param candidates Candidate probes (IDs or a marker table). Default: the
#'   top `n_candidates` markers of [find_methylation_markers()] (TCGA) or the
#'   probes with the highest AUC (own data).
#' @param size Largest panel size. Default 4.
#' @inheritParams methylation_stats
#' @param folds Number of cross-validation folds. Default 5.
#' @param n_candidates Number of candidates when `candidates` is `NULL`.
#'   Default 30.
#' @param ... Passed to [find_methylation_markers()] when `x` is a TCGA code
#'   and `candidates` is `NULL`, e.g. `max_blood = 0.1`.
#'
#' @return A data frame with one row per step: `step` (panel size),
#'   `probe_id` (probe added), `gene`, `auc_probe` (AUC of that probe alone),
#'   `panel_auc` (AUC of the panel so far, all samples) and `cv_auc`
#'   (cross-validated AUC for a panel of this size).
#' @export
#' @examples
#' set.seed(2)
#' beta <- matrix(runif(50 * 40, 0, 0.2), 50,
#'                dimnames = list(sprintf("cg%08d", 1:50), NULL))
#' # two markers, each methylated in a different half of the tumours
#' beta[1, 21:30] <- runif(10, 0.5, 0.9)
#' beta[2, 31:40] <- runif(10, 0.5, 0.9)
#' group <- rep(c("normal", "tumour"), each = 20)
#' select_marker_panel(beta, group, size = 3)
#' if (interactive()) {
#' select_marker_panel("COAD", size = 4, max_blood = 0.1)
#' }
select_marker_panel <- function(x, group = NULL, candidates = NULL, size = 4,
                                case = NULL, folds = 5, n_candidates = 30,
                                ...) {
  size <- check_count(size, "size", min = 1)
  folds <- check_count(folds, "folds", min = 2)
  n_candidates <- check_count(n_candidates, "n_candidates", min = 1)
  genes <- NULL
  if (is.character(x) && length(x) == 1L && is.null(dim(x))) {
    code <- check_cohorts(x)
    if (is.null(candidates)) {
      candidates <- find_methylation_markers(code, n = n_candidates, ...)
      if (nrow(candidates) == 0L) stop("No markers found in ", code, ".", call. = FALSE)
    }
    ids <- probe_ids(candidates)
    data <- tcga_methylation_data(code, ids)
    X <- data$beta
    g <- split_groups(data$group, "tumour", ncol(X))
  } else {
    group <- sample_groups(x, group)
    X <- as_beta_matrix(x)
    g <- split_groups(group, case, ncol(X))
    if (is.null(candidates)) {
      a <- row_auc(X, g$case, g$control)
      ids <- rownames(X)[order(-a)][seq_len(min(n_candidates, nrow(X)))]
    } else {
      ids <- probe_ids(candidates)
    }
  }
  if (is.data.frame(candidates) && "gene" %in% names(candidates)) {
    genes <- stats::setNames(candidates$gene, candidates$probe_id)
  }
  ids <- intersect(ids, rownames(X))
  if (length(ids) == 0L) stop("No candidate probe is in the data.", call. = FALSE)
  size <- min(size, length(ids))
  X <- X[ids, c(g$case, g$control), drop = FALSE]
  y <- rep(c(TRUE, FALSE), c(length(g$case), length(g$control)))

  path <- greedy_panel(X, y, size)
  panel_auc <- vapply(seq_len(size), function(k) {
    score_auc(panel_score(X, path[seq_len(k)]), y)
  }, numeric(1))

  # Cross-validation: stratified folds, selection repeated on training data.
  fold_id <- integer(length(y))
  fold_id[y] <- sample(rep_len(seq_len(folds), sum(y)))
  fold_id[!y] <- sample(rep_len(seq_len(folds), sum(!y)))
  test_scores <- matrix(NA_real_, length(y), size)
  for (k in seq_len(folds)) {
    tr <- fold_id != k
    p <- greedy_panel(X[, tr, drop = FALSE], y[tr], size)
    for (s in seq_len(size)) {
      test_scores[!tr, s] <- panel_score(X[, !tr, drop = FALSE], p[seq_len(s)])
    }
  }
  cv_auc <- apply(test_scores, 2, score_auc, y = y)

  single <- row_auc(X, which(y), which(!y))
  names(single) <- rownames(X)
  out <- data.frame(
    step = seq_len(size), probe_id = path,
    gene = if (is.null(genes)) NA_character_ else unname(genes[path]),
    auc_probe = round(unname(single[path]), 4),
    panel_auc = round(panel_auc, 4), cv_auc = round(cv_auc, 4),
    stringsAsFactors = FALSE)
  if (all(is.na(out$gene))) {
    ann <- tryCatch(suppressMessages(probe_annotation("450k")), error = function(e) NULL)
    if (!is.null(ann)) out$gene <- ann$gene[match(out$probe_id, ann$probe_id)]
  }
  out
}

#' Per-sample TCGA methylation for a few probes
#'
#' Fetches 450K beta values of the given probes for the primary tumours and
#' adjacent normal samples of a TCGA cohort (one sample per patient) from the
#' UCSC Xena hub. Internet needed.
#'
#' @param cancer A single TCGA cohort code.
#' @inheritParams pan_cancer_methylation
#'
#' @return A list: `beta` (matrix, probes x samples) and `group` (character,
#'   `"tumour"` or `"normal"` for each column).
#' @export
#' @examples
#' if (interactive()) {
#' d <- tcga_methylation_data("PRAD", c("cg02879662", "cg06928838"))
#' boxplot(d$beta[1, ] ~ d$group)
#' }
tcga_methylation_data <- function(cancer, probes) {
  require_suggested(c("curl", "jsonlite"), "tcga_methylation_data()")
  code <- check_cohorts(cancer)
  if (length(code) != 1L) stop("`cancer` must be a single cohort.", call. = FALSE)
  ids <- probe_ids(probes)
  ds <- sprintf("TCGA.%s.sampleMap/HumanMethylation450", code)
  samples <- xena_samples(ds)
  grp <- classify_tcga_samples(samples)
  keep <- c(grp$tumour, grp$normal)
  samples <- samples[keep]
  chunks <- split(ids, ceiling(seq_along(ids) / 200))
  beta <- do.call(rbind, lapply(chunks, xena_fetch, dataset = ds, samples = samples))
  list(beta = beta,
       group = rep(c("tumour", "normal"), c(length(grp$tumour), length(grp$normal))))
}

# Internal ------------------------------------------------------------------

sample_groups <- function(beta, group) {
  if (is.character(group) && length(group) == 1L &&
      methods::is(beta, "SummarizedExperiment")) {
    cd <- SummarizedExperiment::colData(beta)
    if (!group %in% names(cd)) {
      stop("`group` \"", group, "\" is not a column of colData(beta).", call. = FALSE)
    }
    group <- cd[[group]]
  }
  group
}

as_beta_matrix <- function(beta) {
  if (methods::is(beta, "SummarizedExperiment")) {
    require_suggested("SummarizedExperiment", "Reading a SummarizedExperiment")
    an <- SummarizedExperiment::assayNames(beta)
    which_assay <- if (any(an %in% c("beta", "Beta"))) an[an %in% c("beta", "Beta")][1] else 1L
    beta <- SummarizedExperiment::assay(beta, which_assay)
  }
  if (is.data.frame(beta)) beta <- as.matrix(beta)
  if (!is.matrix(beta) || !is.numeric(beta)) {
    stop("`beta` must be a numeric matrix, data frame or SummarizedExperiment.",
         call. = FALSE)
  }
  if (is.null(rownames(beta))) stop("`beta` needs probe IDs as row names.", call. = FALSE)
  if (any(beta < 0, na.rm = TRUE)) {
    message("Negative values found: treating `beta` as M-values and converting ",
            "to beta values.")
    beta <- 2^beta / (1 + 2^beta)
  }
  if (any(beta > 1, na.rm = TRUE)) {
    stop("`beta` has values above 1; give beta values (0-1) or M-values.",
         call. = FALSE)
  }
  storage.mode(beta) <- "double"
  beta
}

split_groups <- function(group, case, n) {
  if (length(group) != n) {
    stop("`group` must have one value per sample (", n, ").", call. = FALSE)
  }
  if (is.logical(group)) {
    group <- ifelse(group, "case", "control")
    case <- "case"
  }
  group <- as.character(group)
  lv <- unique(group[!is.na(group)])
  if (length(lv) != 2L) {
    stop("`group` must have exactly two distinct values (other samples NA); found ",
         length(lv), ".", call. = FALSE)
  }
  if (is.null(case)) {
    case_words <- "^(tumou?r|cancer|case|disease|carcinoma|malignant)"
    hit <- grepl(case_words, lv, ignore.case = TRUE)
    if (sum(hit) != 1L) {
      stop("Cannot tell which group is the case group; set `case` to one of: ",
           paste0("\"", lv, "\"", collapse = ", "), ".", call. = FALSE)
    }
    case <- lv[hit]
  }
  if (!case %in% lv) stop("`case` must be one of the values of `group`.", call. = FALSE)
  ci <- which(group == case)
  ni <- which(!is.na(group) & group != case)
  if (length(ci) < 3L || length(ni) < 3L) {
    stop("Each group needs at least 3 samples.", call. = FALSE)
  }
  list(case = ci, control = ni, case_label = case,
       control_label = setdiff(lv, case))
}

# Per-probe statistics, as in data-raw/build_tcga_evidence.R.
summarise_beta <- function(X, ti, ni, meth_threshold = 0.3) {
  tum <- X[, ti, drop = FALSE]
  nor <- X[, ni, drop = FALSE]
  n_t <- rowSums(!is.na(tum))
  n_n <- rowSums(!is.na(nor))
  mean_t <- rowMeans(tum, na.rm = TRUE)
  mean_n <- rowMeans(nor, na.rm = TRUE)
  mean_t[n_t == 0] <- NA
  mean_n[n_n == 0] <- NA
  frac_t <- rowSums(tum >= meth_threshold, na.rm = TRUE) / n_t
  frac_n <- rowSums(nor >= meth_threshold, na.rm = TRUE) / n_n
  p90_n <- row_quantile(nor, 0.9)
  r <- row_ranks(cbind(tum, nor))
  u <- rowSums(r[, seq_len(ncol(tum)), drop = FALSE], na.rm = TRUE) - n_t * (n_t + 1) / 2
  ok <- n_t >= 3 & n_n >= 3
  auc <- p <- rep(NA_real_, nrow(X))
  auc[ok] <- u[ok] / (n_t[ok] * n_n[ok])
  z <- (u - n_t * n_n / 2) / sqrt(n_t * n_n * (n_t + n_n + 1) / 12)
  p[ok] <- 2 * stats::pnorm(-abs(z[ok]))
  data.frame(
    n_tumour = as.integer(n_t), n_normal = as.integer(n_n),
    mean_tumour = mean_t, mean_normal = mean_n, delta_beta = mean_t - mean_n,
    normal_p90 = p90_n, frac_tumour_methylated = frac_t,
    frac_normal_methylated = frac_n, auc = auc, p_value = p,
    row.names = NULL
  )
}

row_ranks <- function(M) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    return(matrixStats::rowRanks(M, ties.method = "average"))
  }
  r <- t(apply(M, 1, rank, ties.method = "average", na.last = "keep"))
  dim(r) <- dim(M)
  r
}

row_quantile <- function(M, prob) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    return(unname(matrixStats::rowQuantiles(M, probs = prob, na.rm = TRUE)))
  }
  apply(M, 1, function(v) {
    v <- v[!is.na(v)]
    if (length(v)) stats::quantile(v, prob, names = FALSE) else NA_real_
  })
}

# AUC of each row: P(case value > control value).
row_auc <- function(M, ci, ni) {
  r <- row_ranks(M[, c(ci, ni), drop = FALSE])
  A <- r[, seq_along(ci), drop = FALSE]
  na <- rowSums(!is.na(M[, ci, drop = FALSE]))
  nb <- rowSums(!is.na(M[, ni, drop = FALSE]))
  u <- rowSums(A, na.rm = TRUE) - na * (na + 1) / 2
  out <- u / (na * nb)
  out[na == 0 | nb == 0] <- NA_real_
  out
}

score_auc <- function(score, y) {
  ok <- !is.na(score)
  s <- score[ok]
  yy <- y[ok]
  n1 <- sum(yy)
  n0 <- sum(!yy)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  (sum(rank(s)[yy]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

panel_score <- function(X, ids) colMeans(X[ids, , drop = FALSE], na.rm = TRUE)

greedy_panel <- function(X, y, size) {
  chosen <- character()
  for (s in seq_len(size)) {
    cand <- setdiff(rownames(X), chosen)
    aucs <- vapply(cand, function(id) score_auc(panel_score(X, c(chosen, id)), y),
                   numeric(1))
    chosen <- c(chosen, cand[which.max(aucs)])
  }
  chosen
}
