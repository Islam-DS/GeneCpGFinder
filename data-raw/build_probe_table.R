# Builds probes_450k.rds: the Illumina 450K probe annotation used by
# gene_probes(), with the hg38 position of every probe CpG.
#
# The hg38 position is found by exact matching of the probe's genomic context
# (25 bases on each side of the CpG, from the Illumina Forward_Sequence) in
# BSgenome.Hsapiens.UCSC.hg38, on both strands, so no liftover is involved.
# Probes whose context matches nowhere or more than once get NA.
#
# The file lets the package (and the online app) work without the
# IlluminaHumanMethylation450kanno.ilmn12.hg19 package and the hg38 genome.
#
# Usage (package root, package installed):
#   Rscript data-raw/build_probe_table.R <out_dir>

suppressPackageStartupMessages({
  library(GeneCpGFinder)
  library(Biostrings)
  library(BSgenome.Hsapiens.UCSC.hg38)
})
out_dir <- commandArgs(trailingOnly = TRUE)[1]
genome <- BSgenome.Hsapiens.UCSC.hg38
k <- 25L

ann <- GeneCpGFinder:::probe_annotation("450k")
ctx <- GeneCpGFinder:::probe_context_sequences()
ids <- unique(ann$probe_id)
ctx <- toupper(ctx[ids])
left <- sub("\\[.*$", "", ctx)
right <- sub("^.*\\]", "", ctx)
ok <- !is.na(ctx) & nchar(left) >= k & nchar(right) >= k
pat <- paste0(substring(left, nchar(left) - k + 1L), "CG", substring(right, 1L, k))
ok <- ok & !grepl("[^ACGT]", pat)
ids_ok <- ids[ok]
pat <- pat[ok]
message(length(ids_ok), " of ", length(ids), " probes have a usable context")

dict_f <- PDict(DNAStringSet(pat))
dict_r <- PDict(reverseComplement(DNAStringSet(pat)))
hits <- list()
for (chr in paste0("chr", c(1:22, "X", "Y"))) {
  dna <- genome[[chr]]
  for (s in c("+", "-")) {
    m <- matchPDict(if (s == "+") dict_f else dict_r, dna)
    st <- startIndex(m)
    n <- lengths(st)
    if (sum(n) == 0L) next
    hits[[length(hits) + 1L]] <- data.frame(
      i = rep(seq_along(n), n), chr = chr, start = unlist(st, use.names = FALSE))
  }
  message(chr, " done")
}
hits <- do.call(rbind, hits)
# The C of the CpG on the plus strand: position k + 1 of the forward match;
# for a reverse-complement match the plus-strand C is at k + 1 as well
# because the CpG is palindromic.
hits$pos <- hits$start + k
n_hits <- tabulate(hits$i, nbins = length(ids_ok))
unique_hit <- hits[n_hits[hits$i] == 1L, ]
chr_hg38 <- pos_hg38 <- rep(NA, length(ids))
names(chr_hg38) <- names(pos_hg38) <- ids
chr_hg38[ids_ok[unique_hit$i]] <- unique_hit$chr
pos_hg38[ids_ok[unique_hit$i]] <- unique_hit$pos
message(sum(!is.na(pos_hg38)), " probes placed uniquely in hg38; ",
        sum(n_hits > 1L), " with several matches; ", sum(n_hits == 0L), " unmatched")

ann$chromosome_hg38 <- unname(chr_hg38[ann$probe_id])
ann$position_hg38 <- as.integer(pos_hg38[ann$probe_id])
attr(ann, "source") <- paste(
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  as.character(packageVersion("IlluminaHumanMethylation450kanno.ilmn12.hg19")),
  "; hg38 positions by context matching in BSgenome.Hsapiens.UCSC.hg38")
attr(ann, "built") <- as.character(Sys.Date())
saveRDS(ann, file.path(out_dir, "probes_450k.rds"), compress = "xz")
print(table(same_chr = ann$chromosome == ann$chromosome_hg38, useNA = "ifany"))
