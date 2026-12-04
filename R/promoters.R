#' Promoter regions of genes
#'
#' Builds a strand-aware promoter window around each gene's transcription
#' start site (TSS). The TSS is the 5' end of the gene: `start` on the `+`
#' strand, `end` on the `-` strand. The window covers `upstream` bases before
#' the TSS and `downstream` bases from the TSS onwards (the TSS itself counts
#' as downstream), so its width is `upstream + downstream`.
#'
#' The gene-level TSS is the most 5' transcript start of the gene. Genes with
#' several alternative promoters are represented by that one site only.
#'
#' @inheritParams gene_info
#' @param upstream Bases upstream (5') of the TSS. Default 1500.
#' @param downstream Bases downstream (3') of the TSS, including the TSS.
#'   Default 500.
#'
#' @return The data frame from [gene_info()] (genes that matched) with three
#'   extra columns: `tss`, `promoter_start` and `promoter_end` (GRCh38,
#'   1-based, inclusive, `promoter_start <= promoter_end`).
#' @export
#' @examples
#' # TP53 is on the minus strand: the window extends to the right of its end
#' gene_promoters("TP53")
#' gene_promoters(c("GAPDH", "TP53"), upstream = 1000, downstream = 200)
gene_promoters <- function(genes, upstream = 1500, downstream = 500,
                           ignore_case = TRUE) {
  upstream <- check_count(upstream, "upstream")
  downstream <- check_count(downstream, "downstream")
  if (upstream + downstream == 0L) {
    stop("`upstream` and `downstream` cannot both be 0.", call. = FALSE)
  }

  out <- gene_info(genes, ignore_case = ignore_case)
  plus <- out$strand == "+"
  tss <- ifelse(plus, out$start, out$end)
  out$tss <- as.integer(tss)
  out$promoter_start <- as.integer(pmax(1L, ifelse(plus, tss - upstream, tss - downstream + 1L)))
  out$promoter_end <- as.integer(ifelse(plus, tss + downstream - 1L, tss + upstream))
  out
}

#' Promoter DNA sequences
#'
#' Reads the promoter sequence of each gene from the human reference genome
#' (`BSgenome.Hsapiens.UCSC.hg38`, or the UCSC Genome Browser API when that
#' package is not installed). Sequences on the `-` strand are
#' reverse-complemented, so every sequence reads 5' to 3' in the direction of
#' transcription and ends `downstream` bases after the TSS.
#'
#' @inheritParams gene_promoters
#' @param genome A `BSgenome` object for GRCh38/hg38 with UCSC chromosome
#'   names, or `"online"` to read sequences from the UCSC Genome Browser API.
#'   `NULL` (default) uses `BSgenome.Hsapiens.UCSC.hg38` when installed and
#'   the UCSC API otherwise.
#'
#' @return A named character vector of upper-case DNA sequences, one per
#'   matched gene. Names are the HGNC symbol (or Ensembl ID when the gene has
#'   no symbol).
#' @export
#' @examplesIf requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)
#' seq <- promoter_sequences("TP53", upstream = 100, downstream = 20)
#' seq
#' cpg_stats(seq)
promoter_sequences <- function(genes, upstream = 1500, downstream = 500,
                               genome = NULL, ignore_case = TRUE) {
  prom <- gene_promoters(genes, upstream = upstream, downstream = downstream,
                         ignore_case = ignore_case)
  fetch_promoter_sequences(prom, genome)
}

fetch_promoter_sequences <- function(prom, genome = NULL) {
  if (nrow(prom) == 0L) return(stats_named_character())
  genome <- resolve_genome(genome)
  seq_len_chr <- genome_seqlengths(genome, prom$chromosome)
  if (anyNA(seq_len_chr)) {
    stop("The genome has no sequence named ",
         format_list(unique(prom$chromosome[is.na(seq_len_chr)])), ".", call. = FALSE)
  }
  out <- genome_sequence(genome, prom$chromosome, prom$promoter_start,
                         pmin(prom$promoter_end, seq_len_chr), prom$strand)
  names(out) <- make.unique(ifelse(is.na(prom$hgnc_symbol),
                                   prom$ensembl_gene_id, prom$hgnc_symbol))
  out
}

stats_named_character <- function() stats::setNames(character(), character())
