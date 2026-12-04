test_that("gene_probes maps 450K probes to genes", {
  skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")
  res <- suppressMessages(gene_probes("MLH1"))
  expect_gt(nrow(res), 10L)
  expect_true(all(res$gene == "MLH1"))
  expect_true(all(grepl("^c[gh]", res$probe_id)))
  expect_true(all(res$chromosome == "chr3"))
  expect_true(all(res$genome_build == "hg19"))
  expect_named(res, c("probe_id", "gene", "gene_region", "chromosome", "position",
                      "strand", "relation_to_island", "island", "genome_build"))
})

test_that("gene_probes filters regions and warns on missing genes", {
  skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")
  res <- suppressMessages(gene_probes("mlh1", region = c("TSS200", "TSS1500")))
  expect_true(all(res$gene_region %in% c("TSS200", "TSS1500")))
  expect_warning(gene_probes(c("MLH1", "NOT_A_GENE")), "1 of 2 genes")
  expect_error(gene_probes("MLH1", region = "Promoter"), "Unknown `region`")
})

test_that("the v1 hardcoded probe IDs are not on the 450K array", {
  skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")
  ann <- suppressMessages(GeneCpGFinder:::probe_annotation("450k"))
  v1_ids <- c("cg10432219", "cg16673649", "cg27373794", "cg02382406", "cg11680037")
  expect_false(any(v1_ids %in% ann$probe_id))
})
