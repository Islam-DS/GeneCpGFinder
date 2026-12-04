skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")

test_that("tcga_cohorts lists the bundled manifest", {
  co <- tcga_cohorts()
  expect_named(co, c("cohort", "cancer", "n_tumour", "n_normal", "n_probes",
                     "size_mb", "downloaded"))
  expect_true(all(co$cohort %in% names(GeneCpGFinder:::tcga_cancer_names)))
  expect_false(anyNA(co$cancer))
})

test_that("cohort codes are normalised and validated", {
  local_fake_evidence()
  expect_equal(GeneCpGFinder:::check_cohorts(c("coad", "TCGA-COAD")), "COAD")
  expect_error(GeneCpGFinder:::check_cohorts("XYZ"), "Unknown or unavailable")
  expect_error(GeneCpGFinder:::check_cohorts(1), "character vector")
})

test_that("methylation_evidence joins probes with cohort statistics", {
  fake <- local_fake_evidence()
  ev <- suppressMessages(methylation_evidence(c("MLH1", "GAPDH"), cancer = "coad"))
  expect_true(all(ev$cancer == "COAD"))
  expect_setequal(unique(ev$probe_id), c(fake$mlh1, fake$gapdh))
  expect_true(all(ev$gene_region %in% c("TSS1500", "TSS200", "5'UTR", "1stExon")))
  expect_true(all(ev$delta_beta[ev$gene == "MLH1"] > 0.5))
  expect_false("genome_build" %in% names(ev))
})

test_that("promoter_methylation calls hyper- and unchanged promoters", {
  fake <- local_fake_evidence()
  pm <- suppressMessages(promoter_methylation(c("MLH1", "GAPDH"), cancer = "COAD"))
  expect_equal(pm$gene, c("MLH1", "GAPDH"))
  expect_equal(pm$call, c("hypermethylated", "unchanged"))
  expect_equal(pm$best_probe[1], fake$best)
  expect_equal(pm$best_auc[1], 0.99)
  expect_equal(pm$n_hyper[1], length(fake$mlh1))
})

test_that("cohorts with too few normals are flagged", {
  local_fake_evidence(n_normal = 2L)
  expect_warning(pm <- suppressMessages(promoter_methylation("MLH1", "COAD")),
                 "only 2 normal")
  expect_equal(pm$call, "no normals")
  expect_error(suppressMessages(find_methylation_markers("COAD")), "only 2 normal")
})

test_that("find_methylation_markers keeps MSP-friendly probes, one per gene", {
  local_fake_evidence()
  mk <- suppressMessages(find_methylation_markers("COAD", n = 10))
  # MLH1 shares a bidirectional promoter with EPM2AIP1, so the same probe
  # qualifies for both genes; each gene appears once with its best probe.
  expect_true("MLH1" %in% mk$gene)
  expect_false(anyDuplicated(mk$gene) > 0)
  expect_false("GAPDH" %in% mk$gene)
  expect_equal(mk$auc[mk$gene == "MLH1"], 0.99)

  none <- suppressMessages(find_methylation_markers("COAD", max_normal = 0.01))
  expect_equal(nrow(none), 0L)
  expect_error(find_methylation_markers(c("COAD", "READ")), "single cohort|Unknown")
})

test_that("a corrupt cached file is not used", {
  fake <- local_fake_evidence()
  writeLines("corrupt", file.path(fake$dir, "TCGA-COAD_450k.rds"))
  expect_error(suppressMessages(GeneCpGFinder:::evidence_file("COAD")),
               "Could not download a valid copy")
})
