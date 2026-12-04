#' CpG profile of gene promoters
#'
#' One call that combines [gene_promoters()], [promoter_sequences()],
#' [cpg_stats()], [find_cpg_islands()] and [classify_promoter()]: for each gene
#' it reads the promoter sequence from GRCh38 and reports its CpG content,
#' number of CpG islands and promoter class.
#'
#' Sequences come from `BSgenome.Hsapiens.UCSC.hg38` when it is installed,
#' otherwise from the UCSC Genome Browser API (internet needed).
#'
#' @inheritParams promoter_sequences
#'
#' @return The data frame from [gene_promoters()] with extra columns
#'   `n_cpg`, `gc_content`, `cpg_oe`, `n_cpg_islands` and `promoter_class`
#'   (`"HCP"`, `"ICP"` or `"LCP"`).
#' @export
#' @examplesIf requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)
#' gene_cpg_profile(c("GAPDH", "TP53", "MLH1", "INS"))
gene_cpg_profile <- function(genes, upstream = 1500, downstream = 500,
                             genome = NULL, ignore_case = TRUE) {
  prom <- gene_promoters(genes, upstream = upstream, downstream = downstream,
                         ignore_case = ignore_case)
  if (nrow(prom) == 0L) {
    stop("None of the genes were found, so there is nothing to profile.", call. = FALSE)
  }
  seqs <- fetch_promoter_sequences(prom, genome)

  stats <- cpg_stats(unname(seqs))
  prom$n_cpg <- stats$n_cpg
  prom$gc_content <- stats$gc_content
  prom$cpg_oe <- stats$cpg_oe
  prom$n_cpg_islands <- vapply(seqs, function(s) nrow(find_cpg_islands(s)),
                               integer(1), USE.NAMES = FALSE)
  prom$promoter_class <- unname(classify_promoter(unname(seqs)))
  prom
}
