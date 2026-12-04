#' Convert results to GRanges
#'
#' Converts the tables returned by GeneCpGFinder into Bioconductor
#' `GRanges` objects, for use with other genomics packages (overlaps with
#' peaks, export to BED, genome browsers):
#'
#' * primer tables from [marker_primers()]: one range per amplicon (hg38),
#'   strand `+` or `-` for the converted strand the primers amplify;
#' * probe and marker tables ([gene_probes()], [methylation_evidence()],
#'   [find_methylation_markers()], [blood_methylation()]): one range per
#'   probe CpG (2 bases), in hg19 as annotated by Illumina, or in hg38 with
#'   `build = "hg38"` (positions from the package's probe table);
#' * gene tables ([gene_info()], [gene_promoters()]): one range per gene,
#'   or per promoter when the promoter columns are present (hg38).
#'
#' All other columns become metadata columns.
#'
#' @param x A data frame returned by one of the functions above.
#' @param build For probe tables: `"hg19"` (default, Illumina coordinates)
#'   or `"hg38"`.
#'
#' @return A `GRanges` object.
#' @export
#' @examplesIf requireNamespace("GenomicRanges", quietly = TRUE)
#' as_granges(gene_promoters(c("GSTP1", "MLH1")))
as_granges <- function(x, build = c("hg19", "hg38")) {
  build <- match.arg(build)
  require_suggested(c("GenomicRanges", "IRanges", "S4Vectors", "GenomeInfoDb"),
                    "as_granges()")
  if (!is.data.frame(x)) stop("`x` must be a data frame.", call. = FALSE)
  nm <- names(x)
  if (all(c("chromosome", "amplicon_start", "amplicon_end", "strand") %in% nm)) {
    chr <- x$chromosome
    start <- x$amplicon_start
    end <- x$amplicon_end
    strand <- ifelse(x$strand == "plus", "+", "-")
    genome <- "hg38"
    drop <- c("chromosome", "amplicon_start", "amplicon_end", "strand")
  } else if (all(c("chromosome", "promoter_start", "promoter_end") %in% nm)) {
    chr <- x$chromosome
    start <- x$promoter_start
    end <- x$promoter_end
    strand <- x$strand
    genome <- "hg38"
    drop <- c("chromosome", "promoter_start", "promoter_end", "strand")
  } else if (all(c("probe_id", "chromosome", "position") %in% nm)) {
    drop <- c("chromosome", "position", "strand")
    if (build == "hg38") {
      pos <- probe_hg38(x$probe_id)
      if (is.null(pos)) stop("hg38 probe positions are not available.", call. = FALSE)
      if (anyNA(pos$position)) {
        warning(sum(is.na(pos$position)), " probe(s) without an hg38 position ",
                "were dropped.", call. = FALSE)
        keep <- !is.na(pos$position)
        x <- x[keep, , drop = FALSE]
        pos <- pos[keep, , drop = FALSE]
      }
      chr <- pos$chromosome
      start <- pos$position
    } else {
      chr <- x$chromosome
      start <- x$position
    }
    end <- start + 1L
    strand <- "*"
    genome <- build
  } else if (all(c("chromosome", "start", "end", "strand") %in% nm)) {
    chr <- x$chromosome
    start <- x$start
    end <- x$end
    strand <- x$strand
    genome <- "hg38"
    drop <- c("chromosome", "start", "end", "strand")
  } else {
    stop("`x` has no recognised coordinate columns.", call. = FALSE)
  }
  gr <- GenomicRanges::GRanges(
    seqnames = chr, ranges = IRanges::IRanges(start = start, end = end),
    strand = strand)
  S4Vectors::mcols(gr) <- S4Vectors::DataFrame(x[setdiff(nm, drop)], check.names = FALSE)
  GenomeInfoDb::genome(gr) <- genome
  gr
}
