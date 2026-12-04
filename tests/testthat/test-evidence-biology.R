# Checks the real TCGA summaries against well-established cancer methylation
# markers. Runs only when GCF_EVIDENCE_DIR points to the evidence files.

expect_hyper <- function(gene, cancer, region = c("TSS1500", "TSS200", "5'UTR", "1stExon")) {
  pm <- suppressMessages(suppressWarnings(promoter_methylation(gene, cancer, region = region)))
  expect_equal(pm$call, "hypermethylated", label = paste(gene, "in", cancer))
  expect_gt(pm$best_auc, 0.8)
}

test_that("classic markers are hypermethylated in the expected cancers", {
  local_real_evidence()
  expect_hyper("GSTP1", "PRAD")   # prostate cancer, Lee et al. 1994
  expect_hyper("SEPT9", "COAD")   # colorectal screening marker (Epi proColon)
  expect_hyper("SDC2", "COAD")    # colorectal stool DNA marker
  expect_hyper("NDRG4", "COAD")   # colorectal stool DNA marker (Cologuard)
  expect_hyper("VIM", "COAD")
  # Lung cancer marker. Its differentially methylated CpG island lies in the
  # gene body, so the default promoter-only regions miss it.
  expect_hyper("SHOX2", "LUSC", region = NULL)
  pm <- suppressMessages(promoter_methylation("SHOX2", "LUSC"))
  expect_equal(pm$call, "unchanged")
  expect_hyper("RASSF1", "PRAD")
})

test_that("MLH1 is methylated only in a colorectal subgroup", {
  local_real_evidence()
  pm <- suppressMessages(promoter_methylation("MLH1", "COAD"))
  expect_equal(pm$call, "unchanged")
  expect_gt(pm$best_frac_tumour_methylated, 0.1)
  expect_lt(pm$best_frac_tumour_methylated, 0.4)
})

test_that("housekeeping promoters stay unmethylated", {
  local_real_evidence()
  pm <- suppressMessages(promoter_methylation(c("GAPDH", "ACTB"), "COAD"))
  expect_true(all(pm$call == "unchanged"))
})

test_that("the genome-wide search recovers known colorectal markers", {
  local_real_evidence()
  mk <- suppressMessages(find_methylation_markers("COAD", n = 500))
  expect_true(all(mk$normal_p90 <= 0.2))
  expect_true(any(c("SEPT9", "SDC2", "VIM", "NDRG4", "BMP3") %in% mk$gene))
})
