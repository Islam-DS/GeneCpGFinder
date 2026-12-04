
test_that("design_qmsp_primers puts a CpG-rich probe between the primers", {
  skip_if_not_installed("Biostrings")
  seq <- gstp1()
  q <- design_qmsp_primers(seq, n = 3)
  expect_gt(nrow(q), 0L)
  expect_true(all(q$product_size >= 70 & q$product_size <= 150))
  expect_true(all(q$cpg_probe >= 2))
  expect_false(any(grepl("^G", q$probe)))
  mean_primer <- (q$tm_forward + q$tm_reverse) / 2
  expect_true(all(q$tm_probe - mean_primer >= 6 - 0.11 & q$tm_probe - mean_primer <= 12 + 0.11))
  m_tmpl <- bisulfite_convert(seq)
  for (i in seq_len(nrow(q))) {
    fwd_end <- q$start[i] + nchar(q$forward[i]) - 1L
    rev_start <- q$end[i] - nchar(q$reverse[i]) + 1L
    probe_end <- q$probe_start[i] + nchar(q$probe[i]) - 1L
    expect_gt(q$probe_start[i], fwd_end)          # probe between the primers
    expect_lt(probe_end, rev_start)
    expect_equal(substring(m_tmpl, q$probe_start[i], probe_end), q$probe[i])
    pcr <- bisulfite_pcr(q$forward[i], q$reverse[i], seq, max_mismatch = 0)
    expect_equal(pcr$template[!is.na(pcr$product_size)], "methylated")
  }
  expect_equal(nrow(design_qmsp_primers(paste(rep("AT", 300), collapse = ""))), 0L)
  expect_error(design_qmsp_primers(seq, probe_length = c(30, 20)), "probe_length")
})

test_that("primer_specificity finds the single GSTP1 product on chr11", {
  skip_on_cran()
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  s <- primer_specificity(c("TTCGGGGTGTAGCGGTCGTC", "TTTTTTTTTTTTTTTTTTTT"),
                          c("GCCCCAATACTAAATCACGACG", "AAAAAAAAAAAAAAAAAAAA"),
                          chromosomes = "chr11")
  expect_equal(s$n_strong_products[1], 1L)
  expect_true(s$specific[1])
  p <- attr(s, "products")
  expect_equal(p$start[p$pair == 1][1], 67583672L)
  expect_equal(p$size[p$pair == 1][1], 91L)
  expect_true(is.na(s$n_products[2]))            # poly-T: repetitive
  expect_false(s$specific[2])
  expect_error(primer_specificity("ACGT", "ACGT"), "anchor")
  expect_error(primer_specificity("ACGTRACGTACGTACGTAC", "ACGTACGTACGTACGTACGT"),
               "A, C, G, T or Y")
})

test_that("methylation_expression links GSTP1 methylation to silencing", {
  skip_on_cran()
  skip_if_offline("tcga.xenahubs.net")
  local_real_evidence()
  me <- suppressMessages(methylation_expression(c("GSTP1", "GAPDH"), "PRAD"))
  expect_named(me, c("probes", "genes", "samples"))
  g <- me$genes
  expect_true(g$silencing[g$gene == "GSTP1"])
  expect_lt(g$best_rho[g$gene == "GSTP1"], -0.5)
  expect_lt(g$log2fc[g$gene == "GSTP1"], -1)
  expect_false(g$silencing[g$gene == "GAPDH"])
  expect_true(all(c("tumour", "normal") %in% me$samples$group))
  expect_error(methylation_expression("GSTP1", c("PRAD", "COAD")), "single")
  tmp <- withr::local_tempfile(fileext = ".png")
  grDevices::png(tmp)
  expect_silent(plot_methylation_expression(me, "GSTP1"))
  grDevices::dev.off()
  expect_error(plot_methylation_expression(me, "TP53"), "not in")
})

test_that("blood reference filters markers for blood tests", {
  dir <- local_real_evidence()
  skip_if_not(file.exists(file.path(dir, "blood_450k.rds")), "no blood reference file")
  b <- blood_methylation("SEPT9")
  expect_true(all(c("blood_mean", "blood_max_cell", "blood_ok") %in% names(b)))
  mk <- suppressMessages(find_methylation_markers("COAD", max_blood = 0.1, n = 30))
  expect_true(all(mk$blood_max_cell <= 0.1))
  expect_true("blood_max_cell_type" %in% names(mk))
})

test_that("parse helpers for TCGA barcodes pick one sample per patient", {
  s <- c("TCGA-AA-0001-01", "TCGA-AA-0001-11", "TCGA-AA-0002-01", "TCGA-AA-0002-01",
         "TCGA-AA-0003-06")
  g <- GeneCpGFinder:::classify_tcga_samples(s)
  expect_equal(g$normal, 2L)
  expect_equal(g$tumour, c(1L, 3L, 5L))   # fewer than 10 tumours: 06 included
})
