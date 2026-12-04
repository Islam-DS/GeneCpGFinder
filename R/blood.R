blood_columns <- c("blood_mean", "blood_max", "blood_max_cell", "blood_max_cell_type")
blood_columns_all <- c("probe_id", blood_columns)

#' Methylation of gene probes in healthy blood
#'
#' Reports how methylated each 450K probe of the genes is in healthy blood.
#' This matters for blood-based tests (liquid biopsy): cell-free DNA in
#' plasma comes mostly from blood cells, so a tumour marker can only be
#' detected in plasma if blood cells do not carry the same methylation.
#'
#' The reference is GEO GSE35069 (Reinius et al. 2012): 450K profiles of
#' whole blood, PBMC, granulocytes and seven sorted leukocyte types
#' (CD4+ and CD8+ T cells, CD14+ monocytes, CD19+ B cells, CD56+ NK cells,
#' neutrophils, eosinophils) from six healthy donors. The file (about
#' 10 MB) is downloaded once, like the TCGA evidence.
#'
#' @inheritParams methylation_evidence
#'
#' @return The probe table of [gene_probes()] with `blood_mean` and
#'   `blood_max` (mean and maximum beta in whole blood), `blood_max_cell`
#'   (highest mean beta of any blood cell type), `blood_max_cell_type` and
#'   `blood_ok` (`TRUE` when `blood_max_cell <= 0.1`, i.e. unmethylated in
#'   all blood cell types).
#' @references Reinius LE, Acevedo N, Joerink M, et al. (2012). Differential
#'   DNA methylation in purified human blood cells: implications for cell
#'   lineage and studies on disease susceptibility. *PLoS One* 7(7):e41361.
#'   \doi{10.1371/journal.pone.0041361}
#' @seealso [find_methylation_markers()] with `max_blood` to search for
#'   blood-test markers.
#' @export
#' @examples
#' if (interactive()) {
#' blood_methylation(c("SEPT9", "GSTP1"))
#' }
blood_methylation <- function(genes, region = promoter_regions, ignore_case = TRUE) {
  probes <- gene_probes(genes, array = "450k", region = region, ignore_case = ignore_case)
  probes$genome_build <- NULL
  blood <- load_blood()
  out <- cbind(probes, blood[match(probes$probe_id, blood$probe_id), blood_columns])
  out$blood_ok <- !is.na(out$blood_max_cell) & out$blood_max_cell <= 0.1
  rownames(out) <- NULL
  out
}
