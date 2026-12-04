test_that("promoters are strand aware", {
  p <- gene_promoters(c("GAPDH", "TP53"), upstream = 1000, downstream = 200)

  plus <- p[p$hgnc_symbol == "GAPDH", ]
  expect_equal(plus$strand, "+")
  expect_equal(plus$tss, plus$start)
  expect_equal(plus$promoter_start, plus$tss - 1000L)
  expect_equal(plus$promoter_end, plus$tss + 199L)

  minus <- p[p$hgnc_symbol == "TP53", ]
  expect_equal(minus$strand, "-")
  expect_equal(minus$tss, minus$end)
  expect_equal(minus$promoter_start, minus$tss - 199L)
  expect_equal(minus$promoter_end, minus$tss + 1000L)

  expect_true(all(p$promoter_end - p$promoter_start + 1L == 1200L))
})

test_that("promoter arguments are validated", {
  expect_error(gene_promoters("TP53", upstream = -1), "upstream")
  expect_error(gene_promoters("TP53", upstream = 1.5), "upstream")
  expect_error(gene_promoters("TP53", upstream = 0, downstream = 0), "both be 0")
})

test_that("promoter sequences come from hg38 in transcription orientation", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  s <- promoter_sequences(c("GAPDH", "TP53"), upstream = 100, downstream = 50)
  expect_named(s, c("GAPDH", "TP53"))
  expect_equal(unname(nchar(s)), c(150L, 150L))
  expect_true(all(grepl("^[ACGTN]+$", s)))

  # minus strand = reverse complement of the forward-strand sequence
  genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
  p <- gene_promoters("TP53", upstream = 100, downstream = 50)
  fwd <- as.character(BSgenome::getSeq(genome, "chr17", p$promoter_start, p$promoter_end))
  expect_equal(unname(s["TP53"]),
               as.character(Biostrings::reverseComplement(Biostrings::DNAString(fwd))))
})

test_that("gene_cpg_profile classifies known promoters", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  prof <- gene_cpg_profile(c("MLH1", "CDKN2A", "INS"))
  expect_named(prof, c(names(gene_promoters("TP53")), "n_cpg", "gc_content",
                       "cpg_oe", "n_cpg_islands", "promoter_class"))
  cls <- stats::setNames(prof$promoter_class, prof$hgnc_symbol)
  # MLH1 and CDKN2A have classic CpG-island promoters; insulin does not
  expect_equal(unname(cls[c("MLH1", "CDKN2A", "INS")]), c("HCP", "HCP", "LCP"))
  expect_gte(prof$n_cpg_islands[prof$hgnc_symbol == "MLH1"], 1L)
  expect_equal(prof$n_cpg_islands[prof$hgnc_symbol == "INS"], 0L)
})
