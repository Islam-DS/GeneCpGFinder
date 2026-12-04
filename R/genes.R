#' Look up genes by symbol or Ensembl ID
#'
#' Finds genes in the bundled GRCh38 table ([genes_hg38]) and returns their
#' coordinates, strand and biotype. Works offline. Accepts any mix of HGNC
#' symbols and Ensembl gene IDs (a version suffix such as `.17` is ignored).
#'
#' @param genes Character vector of HGNC symbols (e.g. `"TP53"`) and/or
#'   Ensembl gene IDs (e.g. `"ENSG00000141510"`). Duplicates, empty strings
#'   and `NA` are dropped.
#' @param ignore_case Match symbols regardless of case (default `TRUE`), so
#'   `"tp53"` finds TP53. Ensembl IDs always match regardless of case.
#' @param keep_missing If `TRUE`, a query that matches nothing still gets a
#'   row, with `NA` in every gene column. Default `FALSE`.
#'
#' @return A data frame with a `query` column followed by the columns of
#'   [genes_hg38]. A query usually matches one gene; a few symbols belong to
#'   more than one Ensembl gene and return several rows. Queries that match
#'   nothing are reported in a single warning.
#'
#' @seealso [genes_in_region()], [gene_promoters()]
#' @export
#' @examples
#' gene_info("TP53")
#' gene_info(c("brca1", "ENSG00000133703", "EGFR"))
#'
#' # Unknown names give a warning, not an error
#' gene_info(c("TP53", "NOT_A_GENE"), keep_missing = TRUE)
gene_info <- function(genes, ignore_case = TRUE, keep_missing = FALSE) {
  queries <- check_genes(genes)
  check_flag(ignore_case, "ignore_case")
  check_flag(keep_missing, "keep_missing")

  hits <- lapply(queries, match_gene, ignore_case = ignore_case)
  not_found <- lengths(hits) == 0L
  if (any(not_found)) {
    warning(sprintf("%d of %d queries matched no gene: %s",
                    sum(not_found), length(queries), format_list(queries[not_found])),
            call. = FALSE)
    if (keep_missing) hits[not_found] <- list(NA_integer_)
  }

  db <- gene_table()
  rows <- unlist(hits, use.names = FALSE)
  out <- data.frame(query = rep(queries, lengths(hits)), stringsAsFactors = FALSE)
  out <- cbind(out, db[rows, , drop = FALSE])
  rownames(out) <- NULL
  out
}

#' List genes in a genomic region
#'
#' Returns every gene in [genes_hg38] that overlaps the interval
#' `chromosome:start-end` (GRCh38, 1-based, inclusive).
#'
#' @param chromosome Chromosome name, with or without the `"chr"` prefix:
#'   `"chr17"`, `"17"`, `"X"`, `"MT"`.
#' @param start,end Interval bounds (1-based, inclusive).
#' @param biotype Optional character vector of biotypes to keep, e.g.
#'   `"protein_coding"`.
#'
#' @return A data frame with the columns of [genes_hg38], ordered by start.
#' @export
#' @examples
#' # Genes around TP53
#' genes_in_region("chr17", 7650000, 7700000)
#' genes_in_region("17", 7650000, 7700000, biotype = "protein_coding")
genes_in_region <- function(chromosome, start, end, biotype = NULL) {
  chromosome <- normalize_chromosome(chromosome)
  start <- check_count(start, "start", min = 1)
  end <- check_count(end, "end", min = 1)
  if (start > end) stop("`start` must be <= `end`.", call. = FALSE)
  if (!is.null(biotype) && !is.character(biotype)) {
    stop("`biotype` must be NULL or a character vector.", call. = FALSE)
  }

  db <- gene_table()
  keep <- db$chromosome == chromosome & db$start <= end & db$end >= start
  if (!is.null(biotype)) keep <- keep & db$gene_biotype %in% biotype
  out <- db[keep, , drop = FALSE]
  out <- out[order(out$start), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Information about the bundled gene table
#'
#' Reports the genome build, Ensembl release and size of [genes_hg38].
#'
#' @return An object of class `gcf_database_info` (a list) with elements
#'   `genome_build`, `ensembl_release`, `created`, `n_genes`,
#'   `n_with_symbol`, `chromosomes` and `biotypes` (gene counts per biotype).
#'   It prints a short summary.
#' @export
#' @examples
#' database_info()
#' database_info()$n_genes
database_info <- function() {
  db <- gene_table()
  structure(
    list(
      genome_build    = attr(db, "genome_build"),
      ensembl_release = attr(db, "ensembl_release"),
      created         = attr(db, "created"),
      n_genes         = nrow(db),
      n_with_symbol   = sum(!is.na(db$hgnc_symbol)),
      chromosomes     = unique(db$chromosome),
      biotypes        = sort(table(db$gene_biotype), decreasing = TRUE)
    ),
    class = "gcf_database_info"
  )
}

#' @export
print.gcf_database_info <- function(x, ...) {
  cat("GeneCpGFinder gene table\n")
  cat("  Genome build:    ", x$genome_build, "\n", sep = "")
  cat("  Ensembl release: ", x$ensembl_release, " (table built ", x$created, ")\n", sep = "")
  cat("  Genes:           ", format(x$n_genes, big.mark = ","), " (",
      format(x$n_with_symbol, big.mark = ","), " with an HGNC symbol)\n", sep = "")
  cat("  Chromosomes:     ", length(x$chromosomes),
      " (chr1-chr22, chrX, chrY, chrM)\n", sep = "")
  top <- utils::head(x$biotypes, 5L)
  counts <- format(as.integer(top), big.mark = ",", trim = TRUE)
  cat("  Top biotypes:    ", paste0(names(top), " (", counts, ")", collapse = ", "),
      "\n", sep = "")
  invisible(x)
}

#' A small set of well-known cancer genes
#'
#' Ten frequently studied cancer driver genes, handy for examples and quick
#' tests. This is an illustrative list, not a curated census; for that, see
#' the COSMIC Cancer Gene Census.
#'
#' @return Character vector of HGNC symbols.
#' @export
#' @examples
#' get_cancer_genes()
#' gene_info(get_cancer_genes())
get_cancer_genes <- function() {
  c("TP53", "BRCA1", "BRCA2", "EGFR", "KRAS",
    "MYC", "PTEN", "PIK3CA", "ALK", "BRAF")
}
