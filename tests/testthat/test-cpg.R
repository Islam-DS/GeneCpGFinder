test_that("cpg_stats matches hand-computed values", {
  # CGCG: C=2, G=2, CpG=2, N=4 -> GC = 1, o/e = 2*4/(2*2) = 2
  res <- cpg_stats(c(a = "CGCG", b = "AATT", c = "ccgg"))
  expect_equal(res$id, c("a", "b", "c"))
  expect_equal(res$n_cpg, c(2L, 0L, 1L))
  expect_equal(res$gc_content, c(1, 0, 1))
  expect_equal(res$cpg_oe, c(2, NA, 1))
})

test_that("cpg_stats leaves N out of length-based terms", {
  res <- cpg_stats("CGNNNNCG")
  expect_equal(res$length, 8L)
  expect_equal(res$gc_content, 1)
  expect_equal(res$cpg_oe, 2 * 4 / (2 * 2))
})

test_that("cpg_stats accepts Biostrings input", {
  skip_if_not_installed("Biostrings")
  res <- cpg_stats(Biostrings::DNAStringSet(c(x = "ACGT", y = "CCGG")))
  expect_equal(res$n_cpg, c(1L, 1L))
})

test_that("invalid DNA is rejected", {
  expect_error(cpg_stats("ACGX"), "only contain A, C, G, T or N")
  expect_error(cpg_stats(NA_character_), "NA")
  expect_error(cpg_stats(123), "character vector")
})

make_test_seq <- function() {
  set.seed(42)
  flank <- function(n) paste(sample(c("A", "T"), n, replace = TRUE), collapse = "")
  island <- paste(rep("CGGCGCAT", 40), collapse = "")  # 320 bp, starts with CG
  list(seq = paste0(flank(300), island, flank(300)),
       island_start = 301L, island_end = 620L)
}

test_that("find_cpg_islands finds a planted island and trims it", {
  x <- make_test_seq()
  res <- find_cpg_islands(x$seq)
  expect_equal(nrow(res), 1L)
  expect_equal(res$start, x$island_start)
  # the block ends "...CGCAT": its last CpG ends 3 bases before the block end
  expect_equal(res$end, x$island_end - 3L)
  expect_true(res$length >= 200L)
  expect_true(res$gc_content >= 0.5 && res$cpg_oe >= 0.6)
})

test_that("find_cpg_islands returns zero rows when there is no island", {
  set.seed(1)
  at <- paste(sample(c("A", "T"), 1000, replace = TRUE), collapse = "")
  res <- find_cpg_islands(at)
  expect_equal(nrow(res), 0L)
  expect_named(res, c("start", "end", "length", "n_cpg", "gc_content", "cpg_oe"))
  expect_equal(nrow(find_cpg_islands("CGCG")), 0L)  # shorter than the window
})

test_that("find_cpg_islands respects min_length and validates input", {
  x <- make_test_seq()
  expect_equal(nrow(find_cpg_islands(x$seq, min_length = 1000)), 0L)
  expect_error(find_cpg_islands(c("ACGT", "ACGT")), "single DNA sequence")
})

test_that("classify_promoter follows the Weber thresholds", {
  hcp <- paste(rep("CGGCGCAT", 70), collapse = "")  # GC 0.75, high o/e
  lcp <- paste(rep("ATGCATTA", 70), collapse = "")  # no CpG at all
  # One CpG per 8 bp at GC 0.375 -> high o/e but GC too low for HCP
  icp <- paste(rep("CGATATTA", 70), collapse = "")
  res <- classify_promoter(c(h = hcp, l = lcp, i = icp))
  expect_equal(res, c(h = "HCP", l = "LCP", i = "ICP"))
  expect_true(is.na(classify_promoter("")))
})
