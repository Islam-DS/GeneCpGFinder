test_that("bundled table is well formed", {
  db <- GeneCpGFinder:::gene_table()
  expect_s3_class(db, "data.frame")
  expect_named(db, c("ensembl_gene_id", "hgnc_symbol", "chromosome", "start",
                     "end", "strand", "gene_biotype"))
  expect_false(anyDuplicated(db$ensembl_gene_id) > 0)
  expect_false(any(db$hgnc_symbol == "", na.rm = TRUE))
  expect_true(all(db$start <= db$end))
  expect_true(all(db$strand %in% c("+", "-")))
  expect_setequal(unique(db$chromosome), paste0("chr", c(1:22, "X", "Y", "M")))
  expect_equal(attr(db, "genome_build"), "GRCh38/hg38")
})

test_that("gene_info finds genes by symbol, any case, and Ensembl ID", {
  res <- gene_info(c("TP53", "brca1", "ENSG00000133703.12"))
  expect_equal(res$hgnc_symbol, c("TP53", "BRCA1", "KRAS"))
  expect_equal(res$query, c("TP53", "brca1", "ENSG00000133703.12"))

  tp53 <- res[1, ]
  expect_equal(tp53$chromosome, "chr17")
  expect_equal(tp53$start, 7661779L)
  expect_equal(tp53$end, 7687546L)
  expect_equal(tp53$strand, "-")
})

test_that("ignore_case = FALSE requires the exact symbol", {
  expect_warning(res <- gene_info("tp53", ignore_case = FALSE), "matched no gene")
  expect_equal(nrow(res), 0L)
})

test_that("unknown genes warn once and keep_missing keeps them", {
  expect_warning(res <- gene_info(c("TP53", "NOT_A_GENE")), "1 of 2 queries")
  expect_equal(nrow(res), 1L)

  res <- suppressWarnings(gene_info(c("TP53", "NOT_A_GENE"), keep_missing = TRUE))
  expect_equal(nrow(res), 2L)
  expect_true(is.na(res$ensembl_gene_id[2]))
})

test_that("empty symbols never match (regression: v1 matched 37k rows)", {
  expect_error(gene_info(""), "only missing or empty")
  expect_error(gene_info(NA_character_), "only missing or empty")
  expect_error(gene_info(42), "character vector")
  # duplicates and blanks are dropped, valid entries kept
  expect_equal(nrow(gene_info(c("TP53", "TP53", "", NA))), 1L)
})

test_that("genes_in_region returns overlapping genes", {
  res <- genes_in_region("17", 7661779, 7687546)
  expect_true("TP53" %in% res$hgnc_symbol)
  expect_true(all(res$chromosome == "chr17"))
  expect_true(all(res$start <= 7687546 & res$end >= 7661779))

  pc <- genes_in_region("chr17", 7650000, 7700000, biotype = "protein_coding")
  expect_true(all(pc$gene_biotype == "protein_coding"))

  expect_equal(genes_in_region("MT", 1, 20000)$chromosome[1], "chrM")
  expect_error(genes_in_region("chr99", 1, 10), "Unknown chromosome")
  expect_error(genes_in_region("1", 10, 1), "start")
})

test_that("database_info reports provenance", {
  info <- database_info()
  expect_s3_class(info, "gcf_database_info")
  expect_equal(info$n_genes, nrow(GeneCpGFinder:::gene_table()))
  expect_equal(info$ensembl_release, 113)
  expect_output(print(info), "GRCh38/hg38")
})

test_that("get_cancer_genes are all in the table", {
  expect_length(get_cancer_genes(), 10L)
  expect_silent(res <- gene_info(get_cancer_genes()))
  expect_setequal(res$hgnc_symbol, get_cancer_genes())
})
