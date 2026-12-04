sim_data <- function(ids, n = 20L, markers = 1:10, seed = 1) {
  set.seed(seed)
  beta <- matrix(stats::runif(length(ids) * 2 * n, 0, 0.2), length(ids),
                 dimnames = list(ids, paste0("s", seq_len(2 * n))))
  beta[markers, n + seq_len(n)] <- stats::runif(length(markers) * n, 0.5, 0.9)
  list(beta = beta, group = rep(c("normal", "tumour"), each = n))
}

test_that("thermodynamic dimer and hairpin checks", {
  expect_lt(GeneCpGFinder:::dimer_dg("TTTTTTTTTTGACGCGTC", "TTTTTTTTTTGACGCGTC"), -9)
  expect_equal(GeneCpGFinder:::dimer_dg("ATTTGTTTAGTTTAA", "GGTGGTGGTGGTTGG"), 0)
  expect_lt(GeneCpGFinder:::hairpin_dg("GACGCGTTTTTTACGCGTC"), -5)
  expect_equal(GeneCpGFinder:::hairpin_dg("TTAGTTTTGGTTTAGGTTTG"), 0)
  seq <- gstp1()
  d <- design_msp_primers(seq, n = 5)
  expect_true(all(d$dimer_dg >= -6 & d$hairpin_dg >= -3))
  strict <- design_msp_primers(seq, n = 5, max_dimer_dg = -2)
  expect_true(all(strict$dimer_dg >= -2))
  expect_true(all(c("dimer_dg", "hairpin_dg") %in% names(design_bsp_primers(seq, n = 1))))
  expect_true(all(c("dimer_dg", "hairpin_dg") %in% names(design_qmsp_primers(seq, n = 1))))
  expect_error(design_msp_primers(seq, max_dimer_dg = NA), "max_dimer_dg")
})

test_that("methylation_stats and evaluate_markers work on own data", {
  ids <- sprintf("cg%08d", 1:300)
  d <- sim_data(ids)
  st <- methylation_stats(d$beta, d$group)
  expect_s3_class(st, "data.frame")
  expect_true(all(c("probe_id", GeneCpGFinder:::evidence_columns) %in% names(st)))
  expect_true(all(st$auc[1:10] == 1))
  expect_true(all(st$delta_beta[1:10] > 0.3))
  expect_equal(attr(st, "cohort_info")$case, "tumour")
  # logical groups and explicit case labels
  st2 <- methylation_stats(d$beta, d$group == "tumour")
  expect_equal(st2$auc, st$auc)
  expect_error(methylation_stats(d$beta, rep(c("a", "b"), each = 20)), "case")
  expect_equal(methylation_stats(d$beta, rep(c("a", "b"), each = 20), case = "b")$auc, st$auc)
  # M-values are converted
  m <- log2(d$beta / (1 - d$beta))
  expect_message(st3 <- methylation_stats(m, d$group), "M-values")
  expect_equal(st3$auc, st$auc, tolerance = 1e-6)
  expect_error(methylation_stats(d$beta * 5, d$group), "above 1")

  ev <- evaluate_markers(ids[1:10], d$beta, d$group, n_random = 100)
  expect_equal(nrow(ev), 10L)
  s <- attr(ev, "summary")
  expect_equal(s$median_auc, 1)
  expect_lt(s$median_auc_random, 0.75)
  expect_lt(s$p_value, 0.001)
  expect_message(evaluate_markers(c(ids[1:3], "cg_missing"), d$beta, d$group), "skipped")
})

test_that("find_methylation_markers searches own data with real probe IDs", {
  skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")
  ann <- suppressMessages(GeneCpGFinder:::probe_annotation("450k"))
  prom <- ann[ann$gene_region %in% c("TSS200", "TSS1500"), ]
  ids <- unique(prom$probe_id)[1:400]
  d <- sim_data(ids, markers = 1:15)
  st <- methylation_stats(d$beta, d$group)
  mk <- find_methylation_markers(st, n = 100)
  expect_gt(nrow(mk), 0L)
  expect_true(all(mk$probe_id %in% ids[1:15]))
  expect_false(anyDuplicated(mk$gene) > 0)
  expect_error(find_methylation_markers(st, max_other = 0.2), "TCGA")
  expect_error(find_methylation_markers(data.frame(probe_id = "x")), "missing column")
})

test_that("select_marker_panel combines complementary markers", {
  set.seed(2)
  ids <- sprintf("cg%08d", 1:40)
  beta <- matrix(stats::runif(40 * 40, 0, 0.2), 40, dimnames = list(ids, NULL))
  beta[1, 21:30] <- stats::runif(10, 0.5, 0.9)
  beta[2, 31:40] <- stats::runif(10, 0.5, 0.9)
  group <- rep(c("normal", "tumour"), each = 20)
  p <- select_marker_panel(beta, group, size = 3, folds = 4)
  expect_named(p, c("step", "probe_id", "gene", "auc_probe", "panel_auc", "cv_auc"))
  expect_setequal(p$probe_id[1:2], c("cg00000001", "cg00000002"))
  expect_gt(p$panel_auc[2], p$auc_probe[1])
  expect_gt(p$cv_auc[2], 0.8)
})

test_that("as_granges converts promoters, primers and probes", {
  skip_if_not_installed("GenomicRanges")
  gr <- as_granges(gene_promoters(c("GSTP1", "TP53")))
  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), 2L)
  expect_equal(unname(GenomeInfoDb::genome(gr)[1]), "hg38")
  expect_equal(as.character(GenomicRanges::strand(gr)), c("+", "-"))
  pr <- data.frame(gene = "X", chromosome = "chr11", strand = c("plus", "minus"),
                   amplicon_start = c(100L, 200L), amplicon_end = c(180L, 290L))
  g2 <- as_granges(pr)
  expect_equal(GenomicRanges::width(g2), c(81L, 91L))
  expect_equal(as.character(GenomicRanges::strand(g2)), c("+", "-"))
  expect_error(as_granges(data.frame(a = 1)), "coordinate")
})

test_that("tissue_specificity separates organ-specific markers", {
  dir <- local_real_evidence()
  skip_if_not(file.exists(file.path(dir, "pancancer_450k.rds")))
  ts <- tissue_specificity(c("cg02879662", "cg13096260"), "PRAD")
  expect_equal(nrow(ts), 2L)
  expect_true(all(c("max_other_tumour", "max_normal", "margin") %in% names(ts)))
  pc <- pan_cancer_methylation("cg02879662")
  expect_equal(nrow(pc), 33L)
  mk <- find_methylation_markers("COAD", n = 20, max_other = 0.25)
  expect_true(all(pmax(mk$max_other_tumour, mk$max_normal, na.rm = TRUE) <= 0.25))
  expect_false(any(mk$max_other_cancer %in% c("COAD", "READ")))
})

test_that("genome sequences can be read from the UCSC API", {
  skip_on_cran()
  skip_if_offline("api.genome.ucsc.edu")
  s <- promoter_sequences("GSTP1", upstream = 100, downstream = 20, genome = "online")
  expect_equal(nchar(s[[1]]), 120L)
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  expect_equal(s, promoter_sequences("GSTP1", upstream = 100, downstream = 20))
  tp <- promoter_sequences("TP53", upstream = 50, downstream = 10, genome = "online")
  expect_equal(tp, promoter_sequences("TP53", upstream = 50, downstream = 10))
  expect_error(primer_specificity("ACGTACGTACGTACGTAC", "ACGTACGTACGTACGTAC",
                                  genome = "online"), "BSgenome")
})

test_that("primer_snps finds a common SNP near a primer 3' end", {
  skip_on_cran()
  skip_if_offline("api.genome.ucsc.edu")
  # rs11227840 (chr11:67583317, common) lies 2 bases from the 3' end of a
  # 20-base forward primer at 67583300-67583319.
  x <- data.frame(chromosome = "chr11", strand = "plus",
                  amplicon_start = 67583300L, amplicon_end = 67583420L,
                  forward = strrep("A", 20), reverse = strrep("T", 20),
                  stringsAsFactors = FALSE)
  s <- primer_snps(x)
  expect_match(s$snps_forward, "rs11227840")
  expect_match(s$snps_forward, "3'-2")
  expect_true(s$snp_3prime)
  expect_false(s$snp_ok)
  # same primer read on the minus strand: the SNP is now at its 5' end
  y <- x
  y$strand <- "minus"
  y$amplicon_start <- 67583200L
  y$amplicon_end <- 67583317L + 2L   # primer covers 67583300-67583319
  s2 <- primer_snps(y)
  expect_match(s2$snps_forward, "3'-17")
  expect_false(s2$snp_3prime)
  expect_error(primer_snps(data.frame(a = 1)), "marker_primers")
})

test_that("cfDNA mode designs short amplicons", {
  local_real_evidence()
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  pr <- suppressWarnings(marker_primers("GSTP1", cancer = "PRAD", type = "qMSP",
                                        cfdna = TRUE, n = 3))
  expect_gt(nrow(pr), 0L)
  expect_true(all(pr$product_size <= 100))
  expect_true(all(!is.na(pr$probe_offset)))
})

test_that("lite mode uses the probe table and the online genome", {
  skip_on_cran()
  skip_if_offline("api.genome.ucsc.edu")
  dir <- local_real_evidence()
  skip_if_not(file.exists(file.path(dir, "probes_450k.rds")))
  cache <- GeneCpGFinder:::.gcf_cache
  full <- suppressMessages(gene_probes("GSTP1", region = c("TSS200", "TSS1500")))
  old <- cache[["probes_450k"]]
  rm("probes_450k", envir = cache)
  withr::defer(assign("probes_450k", old, envir = cache))
  withr::local_options(GeneCpGFinder.lite = TRUE)
  lite <- gene_probes("GSTP1", region = c("TSS200", "TSS1500"))
  expect_equal(lite, full)
  expect_identical(GeneCpGFinder:::resolve_genome(NULL), "online")
  rm("probes_450k", envir = cache)
})

test_that("primer_order_sheet writes generic and IDT orders", {
  seq <- gstp1()
  q <- design_qmsp_primers(seq, n = 2)
  o <- primer_order_sheet(q)
  expect_equal(nrow(o), 6L)
  expect_equal(sum(o$type == "probe"), 2L)
  expect_true(all(o$purification[o$type == "probe"] == "HPLC"))
  expect_equal(unique(o$modification_5[o$type == "probe"]), "FAM")
  idt <- primer_order_sheet(q, format = "IDT", prefix = "GSTP1_")
  expect_named(idt, c("Name", "Sequence", "Scale", "Purification"))
  expect_match(idt$Sequence[3], "^/56-FAM/[ACGT]+/3IABkFQ/$")
  m <- design_msp_primers(seq, n = 1)
  expect_equal(nrow(primer_order_sheet(m)), 4L)
  expect_equal(nrow(primer_order_sheet(m, unmethylated = FALSE)), 2L)
  tmp <- withr::local_tempfile(fileext = ".csv")
  primer_order_sheet(m, file = tmp)
  expect_true(file.exists(tmp))
  expect_error(primer_order_sheet(q, dye = "Purple"), "Unknown dye")
  expect_error(primer_order_sheet(data.frame(a = 1)), "primer columns")
})

test_that("design_multiplex picks compatible assays", {
  local_real_evidence()
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  mk <- suppressMessages(find_methylation_markers("COAD", n = 3, max_blood = 0.1))
  mx <- design_multiplex(mk, type = "qMSP", n_candidates = 4)
  s <- attr(mx, "summary")
  expect_equal(nrow(mx), 3L)
  expect_equal(mx$dye, c("FAM", "HEX", "Cy5"))
  expect_true(s$compatible)
  expect_gte(s$worst_cross_dimer_dg, -6)
  tm <- c(mx$tm_forward, mx$tm_reverse)
  expect_equal(s$tm_range, round(diff(range(tm)), 1))
  msp <- design_multiplex(mk, type = "MSP", n_candidates = 4)
  expect_gte(attr(msp, "summary")$min_size_gap, 15)
  expect_error(design_multiplex(mk[1, ]), "at least 2")
  expect_error(design_multiplex(c("GSTP1", "APC")), "cancer")
})

test_that("marker_report writes a self-contained HTML page", {
  local_real_evidence()
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  tmp <- withr::local_tempfile(fileext = ".html")
  f <- suppressWarnings(marker_report("GSTP1", "PRAD", file = tmp, open = FALSE))
  expect_equal(f, tmp)
  html <- paste(readLines(tmp, warn = FALSE), collapse = "\n")
  expect_match(html, "hypermethylated")
  expect_match(html, "data:image/png;base64")
  expect_match(html, "<h3>qMSP</h3>")
  expect_false(grepl("http", sub("https?://[^\"' ]*", "", html), fixed = TRUE) &&
                 grepl("<script src", html))
})
