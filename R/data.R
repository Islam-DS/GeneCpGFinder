#' Human genes on GRCh38 (Ensembl release 113)
#'
#' Every Ensembl gene on the primary human chromosomes (1-22, X, Y and the
#' mitochondrial genome), one row per Ensembl gene ID. About half of the genes
#' (mostly lncRNAs and pseudogenes) have no HGNC symbol; for those
#' `hgnc_symbol` is `NA`, and they can be looked up by Ensembl ID.
#'
#' @format A data frame with 78,724 rows and 7 columns:
#' \describe{
#'   \item{ensembl_gene_id}{Ensembl gene ID without version, e.g. `"ENSG00000141510"`.}
#'   \item{hgnc_symbol}{HGNC gene symbol, or `NA` when the gene has none.}
#'   \item{chromosome}{UCSC-style chromosome name: `"chr1"` ... `"chr22"`,
#'     `"chrX"`, `"chrY"`, `"chrM"`.}
#'   \item{start, end}{Gene start and end, 1-based and inclusive, GRCh38.
#'     `start < end` on both strands.}
#'   \item{strand}{`"+"` or `"-"`.}
#'   \item{gene_biotype}{Ensembl biotype, e.g. `"protein_coding"`, `"lncRNA"`.}
#' }
#'
#' The attributes `genome_build`, `ensembl_release` and `created` record the
#' provenance; see [database_info()].
#'
#' @source Ensembl BioMart, release 113 (October 2024),
#'   <https://oct2024.archive.ensembl.org>. The script that builds the table is
#'   `data-raw/build_genes_hg38.R` in the package source.
#' @examples
#' data("genes_hg38", package = "GeneCpGFinder")
#' head(genes_hg38)
#' table(genes_hg38$chromosome)[1:5]
"genes_hg38"
