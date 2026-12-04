# Builds data/genes_hg38.rda from Ensembl BioMart (GRCh38, Ensembl release 113).
#
# Run from the package root:
#   Rscript data-raw/build_genes_hg38.R
#
# The query goes straight to the BioMart REST endpoint of the pinned Ensembl
# archive, so the result is reproducible and needs no biomaRt installation.
# Requires: usethis (only to write the .rda file).

ensembl_release <- 113
archive_host    <- "https://oct2024.archive.ensembl.org"  # = Ensembl 113

attributes <- c("ensembl_gene_id", "hgnc_symbol", "chromosome_name",
                "start_position", "end_position", "strand", "gene_biotype")

query <- paste0(
  '<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>',
  '<Query virtualSchemaName="default" formatter="TSV" header="0" ',
  'uniqueRows="1" datasetConfigVersion="0.6">',
  '<Dataset name="hsapiens_gene_ensembl" interface="default">',
  paste0('<Attribute name="', attributes, '"/>', collapse = ""),
  "</Dataset></Query>"
)

url <- paste0(archive_host, "/biomart/martservice?query=",
              utils::URLencode(query, reserved = TRUE))
tmp <- tempfile(fileext = ".tsv")
utils::download.file(url, tmp, mode = "wb", quiet = TRUE)

raw <- utils::read.delim(tmp, header = FALSE, col.names = attributes,
                         colClasses = "character", quote = "", na.strings = "")
if (any(grepl("ERROR", raw[[1]], fixed = TRUE)) || nrow(raw) < 50000) {
  stop("BioMart query failed or returned too few rows (", nrow(raw), ").")
}

main_chr <- c(as.character(1:22), "X", "Y", "MT")
genes <- raw[raw$chromosome_name %in% main_chr, ]

# One row per Ensembl gene; a gene with several HGNC symbols keeps the first.
genes <- genes[order(genes$ensembl_gene_id, is.na(genes$hgnc_symbol)), ]
genes <- genes[!duplicated(genes$ensembl_gene_id), ]

genes <- data.frame(
  ensembl_gene_id  = genes$ensembl_gene_id,
  hgnc_symbol      = genes$hgnc_symbol,
  chromosome       = paste0("chr", sub("^MT$", "M", genes$chromosome_name)),
  start            = as.integer(genes$start_position),
  end              = as.integer(genes$end_position),
  strand           = ifelse(genes$strand == "1", "+", "-"),
  gene_biotype     = genes$gene_biotype,
  stringsAsFactors = FALSE
)

chr_order <- paste0("chr", c(1:22, "X", "Y", "M"))
genes <- genes[order(match(genes$chromosome, chr_order), genes$start), ]
rownames(genes) <- NULL

attr(genes, "genome_build")    <- "GRCh38/hg38"
attr(genes, "ensembl_release") <- ensembl_release
attr(genes, "created")         <- as.character(Sys.Date())

genes_hg38 <- genes
usethis::use_data(genes_hg38, overwrite = TRUE, compress = "xz")
