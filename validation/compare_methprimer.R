# Head-to-head comparison with MethPrimer (Li & Dahiya 2002), the most widely
# used MSP primer design tool, on the same marker regions.
#
# For the two best TCGA markers of each cohort with >= 10 normals, the 801 bp
# around the probe CpG (plus strand) is sent to MethPrimer
# (https://methprimer.com, MSP mode, its default rules, target = probe CpG,
# product 80-200 bp) and given to design_msp_primers() with the same target
# and product size. The top-ranked set of each tool is then assessed with the
# same independent checks:
#   * genome-wide specificity of the methylated pair (primer_specificity);
#   * common SNPs within 5 bases of a primer 3' end (dbSNP 155);
#   * CpG sites in the methylated primers (more = better discrimination);
#   * whether the 3' end of each methylated primer is a CpG;
#   * strongest 3'-end primer-dimer free energy;
#   * Tm difference within the pair (nearest-neighbour model, same
#     conditions for both tools).
#
# MethPrimer is a free public service: requests are spaced by 5 seconds.
#
# Usage (package root, package installed, internet):
#   Rscript validation/compare_methprimer.R <evidence_dir>

suppressPackageStartupMessages(library(GeneCpGFinder))
options(GeneCpGFinder.evidence_dir = commandArgs(trailingOnly = TRUE)[1])
res_dir <- "validation/results"
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
flank <- 400L

methprimer_msp <- function(seq, target) {
  h <- curl::new_handle()
  fields <- list(
    SEQUENCE = seq, `Pick Primers` = "Submit", PRIMER_TASK = "PICK_MSP_PRIMERS",
    TARGET = sprintf("%d,2", target), PRIMER_NUM_RETURN = "1",
    PRODUCT_MIN_SIZE = "80", PRIMER_PRODUCT_OPT_SIZE = "150", PRODUCT_MAX_SIZE = "200",
    PRIMER_MIN_TM = "50", PRIMER_OPT_TM = "55", PRIMER_MAX_TM = "60",
    PRIMER_MIN_SIZE = "20", PRIMER_OPT_SIZE = "25", PRIMER_MAX_SIZE = "30",
    PROD_CG_MIN = "4", PRIMER_MAX_POLY_X = "5", NUM_CS = "4", PRIMER_MAX_POLY_T = "8",
    CG_3_POSITION = "3", NUM_CGS = "1", SET_TA_DIFF = "5")
  body <- paste(vapply(names(fields), utils::URLencode, character(1), reserved = TRUE),
                vapply(fields, utils::URLencode, character(1), reserved = TRUE),
                sep = "=", collapse = "&")
  curl::handle_setopt(h, postfields = body, timeout = 120)
  curl::handle_setheaders(h, "Content-Type" = "application/x-www-form-urlencoded")
  r <- tryCatch(curl::curl_fetch_memory(
    "https://methprimer.com/cgi-bin/methprimer/methprimer_results.cgi", handle = h),
    error = function(e) NULL)
  if (is.null(r) || r$status_code != 200L) return(NULL)
  txt <- gsub("<[^>]*>", "", rawToChar(r$content))
  get <- function(label) {
    l <- regmatches(txt, regexpr(paste0(label, "[^\n]*"), txt))
    if (!length(l)) return(NULL)
    f <- strsplit(trimws(l), "\\s+")[[1]]
    list(start = as.integer(f[length(f) - 5L]), seq = f[length(f)])
  }
  lf <- get("Left  M primer")
  rr <- get("Right M primer")
  if (is.null(lf) || is.null(rr)) return(NULL)
  data.frame(forward = lf$seq, reverse = rr$seq, start = lf$start,
             end = rr$start, stringsAsFactors = FALSE)
}

cohorts <- tcga_cohorts()
codes <- cohorts$cohort[cohorts$n_normal >= 10]
regions <- do.call(rbind, lapply(codes, function(code) {
  mk <- quiet(find_methylation_markers(code, n = 2))
  if (nrow(mk) == 0L) return(NULL)
  data.frame(cohort = code, gene = mk$gene, probe_id = mk$probe_id)
}))
regions <- regions[!duplicated(regions$probe_id), ]
pos <- GeneCpGFinder:::probe_hg38(regions$probe_id)
regions$chromosome <- pos$chromosome
regions$position <- pos$position
regions <- regions[!is.na(regions$position), ]
message(nrow(regions), " marker regions")

rows <- list()
for (i in seq_len(nrow(regions))) {
  r <- regions[i, ]
  r0 <- r$position - flank
  seq <- toupper(as.character(BSgenome::getSeq(genome, r$chromosome, r0, r$position + 1L + flank)))
  target <- flank + 1L
  ours <- quiet(design_msp_primers(seq, target = target, product_size = c(80, 200), n = 1))
  mp <- methprimer_msp(seq, target)
  Sys.sleep(5)
  for (tool in c("GeneCpGFinder", "MethPrimer")) {
    d <- if (tool == "GeneCpGFinder") {
      if (nrow(ours)) data.frame(forward = ours$m_forward, reverse = ours$m_reverse,
                                 start = ours$start, end = ours$end) else NULL
    } else mp
    rows[[length(rows) + 1L]] <- cbind(r, tool = tool, designed = !is.null(d),
      if (is.null(d)) data.frame(forward = NA, reverse = NA, start = NA, end = NA) else d)
  }
  message(i, "/", nrow(regions), " ", r$gene, ": MethPrimer ", if (is.null(mp)) "none" else "ok")
}
cmp <- do.call(rbind, rows)

ok <- cmp$designed
f <- cmp$forward[ok]
rv <- cmp$reverse[ok]
cpg_count <- function(x) lengths(regmatches(x, gregexpr("CG", x)))
cmp$cpg_primers <- NA_integer_
cmp$cpg_primers[ok] <- cpg_count(f) + cpg_count(rv)
cmp$min_cpg_primer <- NA_integer_
cmp$min_cpg_primer[ok] <- pmin(cpg_count(f), cpg_count(rv))
cmp$three_prime_cpg <- NA
cmp$three_prime_cpg[ok] <- grepl("CG$", f) & grepl("CG$", rv)
tm <- function(x) primer_tm(x)
cmp$tm_diff <- NA_real_
cmp$tm_diff[ok] <- round(abs(tm(f) - tm(rv)), 1)
cmp$dimer_dg <- NA_real_
cmp$dimer_dg[ok] <- mapply(function(a, b) {
  min(GeneCpGFinder:::dimer_dg(a, a), GeneCpGFinder:::dimer_dg(a, b),
      GeneCpGFinder:::dimer_dg(b, a), GeneCpGFinder:::dimer_dg(b, b))
}, f, rv)

message("genome-wide specificity...")
sp <- primer_specificity(f, rv)
cmp$n_strong_products <- NA_integer_
cmp$n_strong_products[ok] <- sp$n_strong_products
cmp$specific <- NA
cmp$specific[ok] <- sp$specific

message("SNPs...")
cmp$snp_3prime <- NA
for (k in which(ok)) {
  r0 <- cmp$position[k] - flank
  x <- data.frame(chromosome = cmp$chromosome[k], strand = "plus",
                  amplicon_start = r0 + cmp$start[k] - 1L,
                  amplicon_end = r0 + cmp$end[k] - 1L,
                  forward = cmp$forward[k], reverse = cmp$reverse[k])
  s <- tryCatch(primer_snps(x), error = function(e) NULL)
  if (!is.null(s)) cmp$snp_3prime[k] <- s$snp_3prime
}
utils::write.csv(cmp, file.path(res_dir, "12_methprimer_comparison.csv"), row.names = FALSE)

both <- cmp[cmp$designed, ]
summ <- do.call(rbind, lapply(split(cmp, cmp$tool), function(x) {
  d <- x[x$designed, ]
  data.frame(tool = x$tool[1], regions = nrow(x), designed = nrow(d),
             genome_specific = sum(d$specific, na.rm = TRUE),
             median_cpg_in_primers = stats::median(d$cpg_primers),
             min_cpg_per_primer_ge2 = sum(d$min_cpg_primer >= 2),
             three_prime_on_cpg = sum(d$three_prime_cpg),
             snp_at_3prime = sum(d$snp_3prime, na.rm = TRUE),
             median_tm_diff = stats::median(d$tm_diff),
             dimer_below_minus6 = sum(d$dimer_dg < -6))
}))
utils::write.csv(summ, file.path(res_dir, "12_methprimer_summary.csv"), row.names = FALSE)
print(summ)
