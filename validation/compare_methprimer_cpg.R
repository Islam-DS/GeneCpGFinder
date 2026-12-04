# Adds 3'-end CpG measures to the MethPrimer comparison (12_methprimer_*),
# from the genomic sequence of each region:
#   three_prime_cpg_both: the 3'-terminal base of both methylated primers is
#     a CpG cytosine (forward: C followed by G; reverse: the G of a CpG on the
#     top strand), the position that discriminates best (Herman et al. 1996);
#   three_prime_cpg_within3_both: a CpG within the 3 terminal bases of both
#     primers (MethPrimer's own CG_3_POSITION rule).
#
# Usage: Rscript validation/compare_methprimer_cpg.R

suppressPackageStartupMessages(library(GeneCpGFinder))
genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
res_dir <- "validation/results"
cmp <- utils::read.csv(file.path(res_dir, "12_methprimer_comparison.csv"),
                       stringsAsFactors = FALSE)
flank <- 400L
cmp$three_prime_cpg_both <- NA
cmp$three_prime_cpg_within3_both <- NA
for (k in which(cmp$designed)) {
  r0 <- cmp$position[k] - flank
  s <- strsplit(toupper(as.character(BSgenome::getSeq(
    genome, cmp$chromosome[k], r0, cmp$position[k] + 1L + flank))), "")[[1]]
  is_cpg_c <- function(i) i >= 1 && i < length(s) && s[i] == "C" && s[i + 1] == "G"
  is_cpg_g <- function(i) i > 1 && i <= length(s) && s[i] == "G" && s[i - 1] == "C"
  f3 <- cmp$start[k] + nchar(cmp$forward[k]) - 1L     # forward 3' end
  r3 <- cmp$end[k] - nchar(cmp$reverse[k]) + 1L       # reverse 3' end (top strand)
  cmp$three_prime_cpg_both[k] <- is_cpg_c(f3) && is_cpg_g(r3)
  f_near <- any(vapply(f3 - 0:2, is_cpg_c, logical(1)) | vapply(f3 - 0:2 + 1L, is_cpg_g, logical(1)))
  r_near <- any(vapply(r3 + 0:2, is_cpg_g, logical(1)) | vapply(r3 + 0:2 - 1L, is_cpg_c, logical(1)))
  cmp$three_prime_cpg_within3_both[k] <- f_near && r_near
}
cmp$three_prime_cpg <- NULL
utils::write.csv(cmp, file.path(res_dir, "12_methprimer_comparison.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(split(cmp, cmp$tool), function(x) {
  d <- x[x$designed, ]
  data.frame(tool = x$tool[1], regions = nrow(x), designed = nrow(d),
             genome_specific = sum(d$specific, na.rm = TRUE),
             median_cpg_in_primers = stats::median(d$cpg_primers),
             min_cpg_per_primer_ge2 = sum(d$min_cpg_primer >= 2),
             three_prime_cpg_both = sum(d$three_prime_cpg_both),
             three_prime_cpg_within3_both = sum(d$three_prime_cpg_within3_both),
             snp_at_3prime = sum(d$snp_3prime, na.rm = TRUE),
             median_tm_diff = stats::median(d$tm_diff),
             dimer_below_minus6 = sum(d$dimer_dg < -6))
}))
utils::write.csv(summ, file.path(res_dir, "12_methprimer_summary.csv"), row.names = FALSE)
print(summ, row.names = FALSE)
