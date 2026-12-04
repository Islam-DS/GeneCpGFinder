organ_groups <- list(
  colorectal = c("COAD", "READ"),
  lung = c("LUAD", "LUSC"),
  kidney = c("KICH", "KIRC", "KIRP"),
  uterus = c("UCEC", "UCS"),
  brain = c("GBM", "LGG")
)

#' Methylation of probes across all 33 TCGA cancer types
#'
#' Returns the mean tumour and mean normal methylation of probes in every
#' TCGA cohort. Use it to see whether a marker is specific to one cancer or
#' shared by many, which matters for blood tests that aim to tell where a
#' tumour comes from (multi-cancer early detection), and for tissue tests
#' where other tissues could contaminate the sample.
#'
#' The data (one ~30 MB file for all cohorts) are downloaded once, like the
#' TCGA evidence.
#'
#' @param probes Character vector of 450K probe IDs, or a data frame with a
#'   `probe_id` column such as the result of [find_methylation_markers()].
#'
#' @return A data frame with one row per probe and cohort: `probe_id`,
#'   `cohort`, `mean_tumour`, `mean_normal` (`NA` when the cohort has fewer
#'   than 3 normal samples), `n_tumour`, `n_normal`.
#' @seealso [tissue_specificity()] for a one-row-per-probe summary.
#' @export
#' @examples
#' if (interactive()) {
#' pc <- pan_cancer_methylation("cg02879662")   # GSTP1
#' pc[order(-pc$mean_tumour), ][1:5, ]
#' }
pan_cancer_methylation <- function(probes) {
  ids <- probe_ids(probes)
  pc <- load_pancancer()
  rows <- match(ids, rownames(pc$mean_tumour))
  if (anyNA(rows)) {
    warning(sum(is.na(rows)), " probe(s) not in the TCGA 450K data: ",
            format_list(ids[is.na(rows)]), call. = FALSE)
  }
  ids <- ids[!is.na(rows)]
  rows <- rows[!is.na(rows)]
  cohorts <- colnames(pc$mean_tumour)
  nor <- pc$mean_normal[rows, , drop = FALSE] / 1000
  nor[, pc$n_normal[cohorts] < 3L] <- NA_real_
  out <- data.frame(
    probe_id = rep(ids, times = length(cohorts)),
    cohort = rep(cohorts, each = length(ids)),
    mean_tumour = as.vector(pc$mean_tumour[rows, , drop = FALSE]) / 1000,
    mean_normal = as.vector(nor),
    n_tumour = rep(unname(pc$n_tumour[cohorts]), each = length(ids)),
    n_normal = rep(unname(pc$n_normal[cohorts]), each = length(ids)),
    stringsAsFactors = FALSE
  )
  out <- out[order(match(out$probe_id, ids), out$cohort), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Is a marker specific to one cancer type?
#'
#' Summarises [pan_cancer_methylation()] for a target cancer: how methylated
#' each probe is in the target tumours compared with the most methylated
#' *other* cancer type and the most methylated normal tissue of any type.
#'
#' Cohorts of the same organ as the target (colon and rectum; lung
#' adenocarcinoma and squamous carcinoma; the three kidney cancers; the two
#' uterine cancers; the two brain tumours) are not counted as "other"
#' cancers unless `same_organ = TRUE`.
#'
#' @inheritParams pan_cancer_methylation
#' @param cancer The target TCGA cohort code, e.g. `"COAD"`.
#' @param same_organ Count cohorts of the same organ as other cancers.
#'   Default `FALSE`.
#'
#' @return A data frame with one row per probe: `probe_id`, `cancer`,
#'   `mean_tumour` (target), `max_other_tumour` and `max_other_cancer` (the
#'   most methylated other cancer type), `max_normal` and `max_normal_tissue`
#'   (the most methylated normal tissue among cohorts with at least 3 normal
#'   samples), `margin` (`mean_tumour` minus the larger of `max_other_tumour`
#'   and `max_normal`; positive means the marker is highest in the target
#'   cancer) and `n_other_methylated` (other cancer types with mean tumour
#'   beta >= 0.3).
#' @seealso [find_methylation_markers()] with `max_other` to search for
#'   cancer-type-specific markers.
#' @export
#' @examples
#' if (interactive()) {
#' mk <- find_methylation_markers("PRAD", n = 10)
#' tissue_specificity(mk, "PRAD")
#' }
tissue_specificity <- function(probes, cancer, same_organ = FALSE) {
  code <- check_cohorts(cancer)
  if (length(code) != 1L) stop("`cancer` must be a single cohort.", call. = FALSE)
  check_flag(same_organ, "same_organ")
  pc <- pan_cancer_methylation(probes)
  ids <- unique(pc$probe_id)
  excluded <- code
  if (!same_organ) {
    for (g in organ_groups) if (code %in% g) excluded <- union(excluded, g)
  }
  rows <- lapply(ids, function(id) {
    x <- pc[pc$probe_id == id, , drop = FALSE]
    target <- x$mean_tumour[x$cohort == code]
    other <- x[!x$cohort %in% excluded & !is.na(x$mean_tumour), , drop = FALSE]
    nor <- x[!is.na(x$mean_normal), , drop = FALSE]
    io <- if (nrow(other)) which.max(other$mean_tumour) else integer()
    inr <- if (nrow(nor)) which.max(nor$mean_normal) else integer()
    max_o <- if (length(io)) other$mean_tumour[io] else NA_real_
    max_n <- if (length(inr)) nor$mean_normal[inr] else NA_real_
    data.frame(
      probe_id = id, cancer = code, mean_tumour = round(target, 3),
      max_other_tumour = round(max_o, 3),
      max_other_cancer = if (length(io)) other$cohort[io] else NA_character_,
      max_normal = round(max_n, 3),
      max_normal_tissue = if (length(inr)) nor$cohort[inr] else NA_character_,
      margin = round(target - max(max_o, max_n, na.rm = TRUE), 3),
      n_other_methylated = sum(other$mean_tumour >= 0.3),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.data.frame(probes) && "gene" %in% names(probes)) {
    out <- cbind(gene = probes$gene[match(out$probe_id, probes$probe_id)], out,
                 stringsAsFactors = FALSE)
  }
  rownames(out) <- NULL
  out
}

# Internal ------------------------------------------------------------------

probe_ids <- function(probes) {
  if (is.data.frame(probes)) {
    if (!"probe_id" %in% names(probes)) {
      stop("`probes` must have a `probe_id` column.", call. = FALSE)
    }
    probes <- probes$probe_id
  }
  if (!is.character(probes) || length(probes) == 0L || anyNA(probes)) {
    stop("`probes` must be a character vector of probe IDs.", call. = FALSE)
  }
  unique(probes)
}

load_pancancer <- function() {
  if (is.null(.gcf_cache$pancancer)) {
    .gcf_cache$pancancer <- readRDS(data_file("pancancer_450k.rds",
                                              "pan-cancer methylation summary"))
  }
  .gcf_cache$pancancer
}
