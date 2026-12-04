#' GeneCpGFinder: offline gene lookup and promoter CpG analysis
#'
#' GeneCpGFinder answers two questions about human genes without an internet
#' connection: where is the gene (coordinates, strand, biotype on GRCh38), and
#' what does the CpG landscape of its promoter look like.
#'
#' @section Gene lookup (base R, offline):
#' * [gene_info()]: look up genes by HGNC symbol or Ensembl ID.
#' * [genes_in_region()]: list genes overlapping a genomic interval.
#' * [gene_promoters()]: strand-aware promoter coordinates.
#' * [database_info()]: version and size of the bundled gene table.
#'
#' @section CpG analysis of any DNA sequence (base R):
#' * [cpg_stats()]: CpG count, GC content, observed/expected CpG ratio.
#' * [find_cpg_islands()]: CpG islands (Gardiner-Garden and Frommer criteria).
#' * [classify_promoter()]: HCP / ICP / LCP promoter class (Weber et al. 2007).
#'
#' @section Functions that need Bioconductor packages:
#' * [promoter_sequences()] and [gene_cpg_profile()] read the genome from
#'   `BSgenome.Hsapiens.UCSC.hg38`.
#' * [gene_probes()] reads the Illumina 450K or EPIC annotation packages.
#'
#' @keywords internal
"_PACKAGE"

.gcf_cache <- new.env(parent = emptyenv())
