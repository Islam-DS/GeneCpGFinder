# In-silico validation of the features added in GeneCpGFinder 2.3.0.
#
# Usage (package root, package installed):
#   Rscript validation/run_validation_v23.R <evidence_dir> <GSE48684 series matrix.gz> \
#           <GSE76938 series matrix.gz>
#
# 8.  Cancer-type specificity of TCGA markers across 33 cohorts.
# 9.  Marker panels: cross-validated in TCGA, then tested in independent GEO
#     cohorts (colorectal GSE48684, prostate GSE76938).
# 10. Common SNPs under designed primers, with and without SNP-aware ranking.
# 11. cfDNA mode: design success with short amplicons.
#
# Writes validation/results/8_* ... 11_* and summary_v23.txt.

suppressPackageStartupMessages({
  library(GeneCpGFinder)
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
options(GeneCpGFinder.evidence_dir = args[1])
geo <- list(COAD = list(file = args[2], field = "^disease status: ", case = "^cancer$",
                        control = "^normal"),
            PRAD = list(file = args[3], field = "^tissue: ", case = "cancer",
                        control = "benign|normal"))
res_dir <- "validation/results"
fig_dir <- "validation/figures"
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
log_step <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
set.seed(1)

cohorts <- tcga_cohorts()
with_normals <- cohorts$cohort[cohorts$n_normal >= 10]

# 8. Cancer-type specificity -------------------------------------------------
log_step("8. pan-cancer specificity")
spec <- do.call(rbind, lapply(with_normals, function(code) {
  mk <- quiet(find_methylation_markers(code, n = 50))
  if (nrow(mk) == 0L) return(NULL)
  ts <- tissue_specificity(mk, code)
  specific <- quiet(find_methylation_markers(code, n = 5000, max_other = 0.2))
  data.frame(cohort = code, n_markers = nrow(mk),
             median_other_methylated = stats::median(ts$n_other_methylated),
             frac_pan_cancer = mean(ts$n_other_methylated >= 5),
             frac_specific_0.2 = mean(pmax(ts$max_other_tumour, ts$max_normal,
                                           na.rm = TRUE) <= 0.2),
             n_specific_genome_wide = nrow(specific),
             best_specific_gene = if (nrow(specific)) specific$gene[1] else NA,
             best_specific_auc = if (nrow(specific)) specific$auc[1] else NA)
}))
utils::write.csv(spec, file.path(res_dir, "8_cancer_type_specificity.csv"), row.names = FALSE)

png(file.path(fig_dir, "8_cancer_type_specificity.png"), width = 2200, height = 1300, res = 300)
op <- par(mar = c(4.5, 4.5, 2, 1))
o <- order(-spec$frac_pan_cancer)
barplot(100 * spec$frac_pan_cancer[o], names.arg = spec$cohort[o], las = 2,
        col = "#c0392b", ylim = c(0, 100), cex.names = 0.75,
        ylab = "% of top-50 markers methylated\nin >= 5 other cancer types",
        main = "Most tissue markers are shared across cancers")
par(op)
dev.off()

# 9. Marker panels -------------------------------------------------------------
log_step("9. marker panels")
read_geo <- function(g) {
  con <- gzfile(g$file, "r")
  header <- character()
  repeat {
    l <- readLines(con, n = 1L)
    if (!length(l) || startsWith(l, "!series_matrix_table_begin")) break
    header <- c(header, l)
  }
  close(con)
  sp <- function(x) gsub("\"", "", strsplit(x, "\t", fixed = TRUE)[[1]][-1])
  gsm <- sp(header[startsWith(header, "!Sample_geo_accession")])
  lab <- rep(NA_character_, length(gsm))
  for (ch in lapply(header[startsWith(header, "!Sample_characteristics_ch1")], sp)) {
    h <- grepl(g$field, ch, ignore.case = TRUE)
    lab[h] <- sub(g$field, "", ch[h], ignore.case = TRUE)
  }
  grp <- ifelse(grepl(g$case, lab, ignore.case = TRUE), "tumour",
                ifelse(grepl(g$control, lab, ignore.case = TRUE), "normal", NA))
  dt <- fread(file = g$file, skip = "\"ID_REF\"", header = TRUE, showProgress = FALSE,
              na.strings = c("", "NA", "null"))
  dt <- dt[!startsWith(ID_REF, "!")]
  m <- as.matrix(dt[, -1L, with = FALSE])
  storage.mode(m) <- "double"
  rownames(m) <- dt$ID_REF
  list(beta = m, group = grp)
}
panel_auc <- function(beta, group, probes) {
  ok <- probes[probes %in% rownames(beta)]
  score <- colMeans(beta[ok, , drop = FALSE], na.rm = TRUE)
  y <- group == "tumour"
  keep <- !is.na(group) & !is.na(score)
  s <- score[keep]
  yy <- y[keep]
  (sum(rank(s)[yy]) - sum(yy) * (sum(yy) + 1) / 2) / (sum(yy) * sum(!yy))
}
panel_rows <- list()
for (code in c("COAD", "PRAD", "LUAD", "BRCA", "LIHC", "KIRC", "HNSC", "UCEC")) {
  for (blood in c(FALSE, TRUE)) {
    p <- tryCatch(quiet(select_marker_panel(code, size = 4,
                                            max_blood = if (blood) 0.1 else NULL)),
                  error = function(e) NULL)
    if (is.null(p)) next
    row <- data.frame(cohort = code, blood_filter = blood,
                      panel = paste(p$gene, collapse = "+"),
                      probes = paste(p$probe_id, collapse = "+"),
                      cv_auc_1 = p$cv_auc[1], cv_auc_4 = p$cv_auc[4],
                      best_cv_auc = max(p$cv_auc), best_size = which.max(p$cv_auc),
                      geo_auc_single = NA_real_, geo_auc_panel = NA_real_)
    if (code %in% names(geo)) {
      if (is.null(geo[[code]]$data)) geo[[code]]$data <- read_geo(geo[[code]])
      d <- geo[[code]]$data
      row$geo_auc_single <- panel_auc(d$beta, d$group, p$probe_id[1])
      row$geo_auc_panel <- panel_auc(d$beta, d$group, p$probe_id)
    }
    panel_rows[[length(panel_rows) + 1L]] <- row
  }
}
panels <- do.call(rbind, panel_rows)
utils::write.csv(panels, file.path(res_dir, "9_marker_panels.csv"), row.names = FALSE)

# 10. Common SNPs under primers ---------------------------------------------
log_step("10. SNPs")
snp_rows <- list()
for (code in c("COAD", "PRAD", "LUAD", "BRCA")) {
  mk <- quiet(find_methylation_markers(code, n = 10))
  for (i in seq_len(nrow(mk))) {
    plain <- tryCatch(quiet(marker_primers(mk$gene[i], probe = mk$probe_id[i], n = 1)),
                      error = function(e) NULL)
    if (is.null(plain) || nrow(plain) == 0L) next
    plain <- tryCatch(primer_snps(plain), error = function(e) NULL)
    aware <- tryCatch(quiet(marker_primers(mk$gene[i], probe = mk$probe_id[i], n = 1,
                                           check_snps = TRUE)), error = function(e) NULL)
    if (is.null(plain) || is.null(aware)) next
    snp_rows[[length(snp_rows) + 1L]] <- data.frame(
      cohort = code, gene = mk$gene[i], probe_id = mk$probe_id[i],
      snps_under_primers = plain$n_snps, snp_3prime = plain$snp_3prime,
      snp_3prime_after_ranking = aware$snp_3prime)
  }
}
snps <- do.call(rbind, snp_rows)
utils::write.csv(snps, file.path(res_dir, "10_primer_snps.csv"), row.names = FALSE)

# 11. cfDNA mode ------------------------------------------------------------
log_step("11. cfDNA mode")
cf_rows <- list()
for (code in c("COAD", "PRAD", "LUAD", "BRCA", "LIHC")) {
  mk <- quiet(find_methylation_markers(code, n = 10, max_blood = 0.1))
  for (i in seq_len(nrow(mk))) {
    for (type in c("MSP", "qMSP")) {
      d <- tryCatch(quiet(marker_primers(mk$gene[i], probe = mk$probe_id[i], type = type,
                                         cfdna = TRUE, n = 1)), error = function(e) NULL)
      cf_rows[[length(cf_rows) + 1L]] <- data.frame(
        cohort = code, gene = mk$gene[i], type = type,
        designed = !is.null(d) && nrow(d) > 0L,
        product_size = if (!is.null(d) && nrow(d)) d$product_size[1] else NA_integer_)
    }
  }
}
cf <- do.call(rbind, cf_rows)
utils::write.csv(cf, file.path(res_dir, "11_cfdna_design.csv"), row.names = FALSE)

# Summary ----------------------------------------------------------------------
pg <- panels[!is.na(panels$geo_auc_panel), ]
lines <- c(
  sprintf("Cancer-type specificity: median %.0f%% of top-50 tissue markers are methylated in >= 5 other cancer types; genome-wide, %d of %d cohorts have at least one marker with max_other <= 0.2",
          100 * stats::median(spec$frac_pan_cancer), sum(spec$n_specific_genome_wide > 0), nrow(spec)),
  sprintf("Marker panels (up to 4 markers, TCGA 5-fold CV): median best cv AUC %.3f vs %.3f for the best single marker",
          stats::median(panels$best_cv_auc), stats::median(panels$cv_auc_1)),
  sprintf("Panels selected in TCGA, tested in independent GEO cohorts: %s",
          paste(sprintf("%s%s single %.3f -> panel %.3f", pg$cohort,
                        ifelse(pg$blood_filter, " (blood-filtered)", ""),
                        pg$geo_auc_single, pg$geo_auc_panel), collapse = "; ")),
  sprintf("Common SNP (MAF >= 1%%) within 5 bases of a primer 3' end: %d / %d top-ranked MSP sets; after SNP-aware ranking: %d / %d",
          sum(snps$snp_3prime), nrow(snps), sum(snps$snp_3prime_after_ranking), nrow(snps)),
  sprintf("cfDNA mode (60-100 bp amplicons), blood-filtered markers: MSP designed for %.0f%%, qMSP for %.0f%%; median amplicon %d bp",
          100 * mean(cf$designed[cf$type == "MSP"]), 100 * mean(cf$designed[cf$type == "qMSP"]),
          as.integer(stats::median(cf$product_size, na.rm = TRUE)))
)
writeLines(lines, file.path(res_dir, "summary_v23.txt"))
writeLines(lines)
log_step("done")
