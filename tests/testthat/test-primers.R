test_that("bisulfite_convert keeps only CpG cytosines when methylated", {
  expect_equal(bisulfite_convert("ACGTCCGA"), "ACGTTCGA")
  expect_equal(bisulfite_convert("ACGTCCGA", methylated = FALSE), "ATGTTTGA")
  # minus strand: reverse complement TCGGACGT, then convert
  expect_equal(bisulfite_convert("ACGTCCGA", strand = "minus"), "TCGGACGT")
  expect_equal(bisulfite_convert("acgc"), "ACGT")            # trailing C converts
  expect_equal(names(bisulfite_convert(c(a = "CG", b = "CC"))), c("a", "b"))
  expect_error(bisulfite_convert("ACGU"), "A, C, G, T or N")
})

test_that("primer_tm follows nearest-neighbour behaviour", {
  tm <- primer_tm(c("ATATATATATATATATATAT", "GCGCGCGCGCGCGCGCGCGC",
                    "ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGTACGT"))
  expect_true(tm[1] < tm[3] && tm[3] < tm[2])          # GC raises Tm
  expect_true(tm[4] > tm[3])                           # length raises Tm
  expect_true(all(tm > 20 & tm < 100))
  # more salt and more primer raise Tm
  expect_gt(primer_tm("ACGTACGTACGTACGTACGT", na = 200), tm[3])
  expect_gt(primer_tm("ACGTACGTACGTACGTACGT", primer_conc = 1000), tm[3])
  expect_true(is.na(primer_tm("ACGTN")))
  expect_error(primer_tm(1), "character")
  expect_error(primer_tm("ACGT", na = -1), "non-negative")
})

test_that("bisulfite_pcr reproduces published GSTP1 MSP products", {
  skip_if_not_installed("Biostrings")
  seq <- gstp1()
  m <- bisulfite_pcr("TTCGGGGTGTAGCGGTCGTC", "GCCCCAATACTAAATCACGACG", seq)
  u <- bisulfite_pcr("GATGTTTGGGGTGTAGTGGTTGTT", "CCACCCCAATACTAAATCACAACA", seq)
  expect_equal(m$product_size[m$strand == "plus" & m$template == "methylated"], 91L)
  expect_equal(u$product_size[u$strand == "plus" & u$template == "unmethylated"], 97L)
  # each pair is specific to its template
  expect_equal(sum(!is.na(m$product_size)), 1L)
  expect_equal(sum(!is.na(u$product_size)), 1L)
  expect_equal(m$mismatch_forward[!is.na(m$product_size)], 0L)
})

test_that("design_msp_primers follows the MSP rules", {
  skip_if_not_installed("Biostrings")
  seq <- gstp1()
  d <- design_msp_primers(seq, n = 3)
  expect_equal(nrow(d), 3L)
  expect_equal(d$rank, 1:3)
  expect_true(all(d$product_size >= 80 & d$product_size <= 200))
  expect_true(all(d$cpg_forward >= 2 & d$cpg_reverse >= 2))
  expect_true(all(d$non_cpg_c_forward >= 2 & d$non_cpg_c_reverse >= 2))
  tms <- unlist(d[c("m_tm_forward", "m_tm_reverse")])
  expect_true(all(tms >= 52 & tms <= 64))
  expect_true(all(abs(d$m_tm_forward - d$m_tm_reverse) <= 5))
  expect_true(all(grepl("C$", d$m_forward) & grepl("C$", d$m_reverse)))  # 3' CpG
  expect_false(is.unsorted(d$penalty))

  m_tmpl <- bisulfite_convert(seq)
  u_tmpl <- bisulfite_convert(seq, methylated = FALSE)
  for (i in seq_len(nrow(d))) {
    expect_equal(substring(m_tmpl, d$start[i], d$end[i]) |> nchar(), d$product_size[i])
    expect_true(grepl(d$m_forward[i], m_tmpl, fixed = TRUE))
    expect_true(grepl(GeneCpGFinder:::reverse_complement(d$m_reverse[i]), m_tmpl, fixed = TRUE))
    expect_true(grepl(d$u_forward[i], u_tmpl, fixed = TRUE))
    # M primers amplify only methylated DNA, U primers only unmethylated
    pm <- bisulfite_pcr(d$m_forward[i], d$m_reverse[i], seq, max_mismatch = 0)
    pu <- bisulfite_pcr(d$u_forward[i], d$u_reverse[i], seq, max_mismatch = 0)
    expect_equal(pm$product_size[pm$strand == "plus" & pm$template == "methylated"],
                 d$product_size[i])
    expect_true(is.na(pm$product_size[pm$strand == "plus" & pm$template == "unmethylated"]))
    expect_equal(pu$product_size[pu$strand == "plus" & pu$template == "unmethylated"],
                 d$u_product_size[i])
  }
})

test_that("design_msp_primers respects target and returns empty when impossible", {
  seq <- gstp1()
  d <- design_msp_primers(seq, target = 800, n = 2)
  expect_true(all(d$start <= 800 & d$end >= 800))
  none <- design_msp_primers(paste(rep("AT", 300), collapse = ""))
  expect_equal(nrow(none), 0L)
  expect_named(none, names(d))
  expect_error(design_msp_primers(seq, product_size = c(200, 100)), "min <= max")
  expect_error(design_msp_primers(seq, target = 5000), "beyond the end")
})

test_that("design_bsp_primers avoids CpGs in primers", {
  skip_if_not_installed("Biostrings")
  seq <- gstp1()
  d <- design_bsp_primers(seq, n = 3)
  expect_gt(nrow(d), 0L)
  expect_true(all(d$n_cpg_product >= 5))
  expect_true(all(d$product_size >= 150 & d$product_size <= 400))
  expect_false(any(grepl("CG", d$forward)))
  expect_false(any(grepl("CG", d$reverse)))
  for (i in seq_len(nrow(d))) {
    p <- bisulfite_pcr(d$forward[i], d$reverse[i], seq, max_mismatch = 0)
    plus <- p[p$strand == "plus", ]
    expect_equal(plus$product_size, rep(d$product_size[i], 2))  # both M and U
  }
})

test_that("marker_primers designs around the probe in hg38", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")
  mp <- suppressMessages(marker_primers("GSTP1", probe = "cg26250609", n = 2))
  expect_equal(nrow(mp), 2L)
  expect_true(all(mp$chromosome == "chr11"))
  expect_true(all(mp$amplicon_start <= mp$probe_position &
                    mp$amplicon_end >= mp$probe_position))
  expect_true(all(mp$strand %in% c("plus", "minus")))
  expect_error(marker_primers("GSTP1"), "single `cancer`")
  expect_error(suppressMessages(marker_primers("GSTP1", probe = "cgXXX")),
               "Unknown 450K probe")
})
