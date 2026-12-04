# Does the healthy-blood filter predict which tissue markers work in plasma?
#
# 13a. Healthy plasma cfDNA (GSE122126, EPIC, cfDNA of healthy donors; Moss et
#      al. 2018): for the top-50 TCGA markers of every cohort, compare the
#      methylation in healthy plasma of markers that pass the blood filter
#      (blood_max_cell <= 0.1) with those that fail it. A marker can only be
#      detected in plasma if healthy plasma is unmethylated at that CpG.
# 13b. Liver cancer plasma (GSE129374, 450K, cfDNA of 22 patients with
#      cirrhosis and HCC versus 22 with cirrhosis alone): AUC of TCGA-LIHC
#      markers that pass or fail the blood filter, and of a blood-filtered
#      TCGA-LIHC panel.
#
# Usage (package root, package installed):
#   Rscript validation/plasma_validation.R <evidence_dir> <GSE122126-GPL21145.gz> <GSE129374.gz>

suppressPackageStartupMessages({
  library(GeneCpGFinder)
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
options(GeneCpGFinder.evidence_dir = args[1])
res_dir <- "validation/results"
fig_dir <- "validation/figures"
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
set.seed(1)

read_series <- function(gz) {
  con <- gzfile(gz, "r")
  header <- character()
  repeat {
    l <- readLines(con, n = 1L)
    if (!length(l) || startsWith(l, "!series_matrix_table_begin")) break
    header <- c(header, l)
  }
  close(con)
  sp <- function(x) gsub("\"", "", strsplit(x, "\t", fixed = TRUE)[[1]][-1])
  chars <- lapply(header[startsWith(header, "!Sample_characteristics_ch1")], sp)
  info <- data.frame(gsm = sp(header[startsWith(header, "!Sample_geo_accession")]),
                     title = sp(header[startsWith(header, "!Sample_title")]),
                     source = sp(header[startsWith(header, "!Sample_source_name_ch1")]),
                     chars = vapply(seq_along(sp(header[startsWith(header, "!Sample_geo_accession")])),
                                    function(i) paste(vapply(chars, `[`, "", i), collapse = "; "),
                                    character(1)),
                     stringsAsFactors = FALSE)
  dt <- fread(file = gz, skip = "\"ID_REF\"", header = TRUE, showProgress = FALSE,
              na.strings = c("", "NA", "null"))
  dt <- dt[!startsWith(ID_REF, "!")]
  m <- as.matrix(dt[, -1L, with = FALSE])
  storage.mode(m) <- "double"
  rownames(m) <- dt$ID_REF
  list(beta = m, info = info)
}
auc <- function(x, case, ctrl) {
  a <- x[case]; b <- x[ctrl]
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (!length(a) || !length(b)) return(NA_real_)
  r <- rank(c(a, b))
  (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b))
}

cohorts <- tcga_cohorts()
codes <- cohorts$cohort[cohorts$n_normal >= 10]
blood <- GeneCpGFinder:::load_blood()

# 13a. Healthy plasma ----------------------------------------------------------
message("13a. healthy plasma cfDNA")
hp <- read_series(args[2])
healthy <- grepl("cfDNA", hp$info$source, ignore.case = TRUE) &
  grepl("disease state: Normal", hp$info$chars, ignore.case = TRUE)
message(sum(healthy), " healthy cfDNA samples")
hp_mean <- rowMeans(hp$beta[, healthy, drop = FALSE], na.rm = TRUE)
mk_all <- do.call(rbind, lapply(codes, function(code) {
  mk <- quiet(find_methylation_markers(code, n = 50))
  if (nrow(mk) == 0L) return(NULL)
  data.frame(cohort = code, gene = mk$gene, probe_id = mk$probe_id, auc_tcga = mk$auc)
}))
mk_all$blood_max_cell <- blood$blood_max_cell[match(mk_all$probe_id, blood$probe_id)]
mk_all$blood_ok <- !is.na(mk_all$blood_max_cell) & mk_all$blood_max_cell <= 0.1
mk_all$healthy_plasma_beta <- unname(hp_mean[mk_all$probe_id])
a <- mk_all[!is.na(mk_all$healthy_plasma_beta) & !is.na(mk_all$blood_max_cell), ]
utils::write.csv(a, file.path(res_dir, "13a_markers_in_healthy_plasma.csv"), row.names = FALSE)
rho <- stats::cor(a$blood_max_cell, a$healthy_plasma_beta, method = "spearman")
ok_med <- stats::median(a$healthy_plasma_beta[a$blood_ok])
bad_med <- stats::median(a$healthy_plasma_beta[!a$blood_ok])
p_a <- stats::wilcox.test(a$healthy_plasma_beta[a$blood_ok], a$healthy_plasma_beta[!a$blood_ok])$p.value
frac_low_ok <- mean(a$healthy_plasma_beta[a$blood_ok] <= 0.1)
frac_low_bad <- mean(a$healthy_plasma_beta[!a$blood_ok] <= 0.1)

png(file.path(fig_dir, "13a_blood_filter_healthy_plasma.png"), width = 1800, height = 1400, res = 300)
op <- par(mar = c(4.5, 4.5, 2, 1))
boxplot(healthy_plasma_beta ~ factor(blood_ok, c(TRUE, FALSE), c("pass", "fail")), data = a,
        col = c("#82c09a", "#e6a19a"), ylim = c(0, 1), xlab = "Blood filter (blood cells <= 0.1)",
        ylab = "Mean beta in healthy plasma cfDNA",
        main = "TCGA top markers in healthy plasma (GSE122126)", cex.main = 0.9)
abline(h = 0.1, lty = 2, col = "grey40")
par(op)
dev.off()

# 13c. Cancer patients' plasma in the same series (small groups) -------------
message("13c. cancer plasma vs healthy plasma")
pc_groups <- list(COAD = "Colon adenocarcinoma", LUAD = "Non-small-cell lung carcinoma",
                  BRCA = "Breast adenocarcinoma")
pc_rows <- list()
for (code in names(pc_groups)) {
  pat <- grepl("cfDNA", hp$info$source, ignore.case = TRUE) &
    grepl(pc_groups[[code]], hp$info$chars, fixed = TRUE)
  if (sum(pat) < 2L) next
  mk <- mk_all[mk_all$cohort == code & mk_all$probe_id %in% rownames(hp$beta), ]
  for (ok in c(TRUE, FALSE)) {
    ids <- mk$probe_id[mk$blood_ok == ok]
    if (!length(ids)) next
    d <- rowMeans(hp$beta[ids, pat, drop = FALSE], na.rm = TRUE) -
      rowMeans(hp$beta[ids, healthy, drop = FALSE], na.rm = TRUE)
    aucs <- vapply(ids, function(p) auc(hp$beta[p, ], which(pat), which(healthy)), numeric(1))
    pc_rows[[length(pc_rows) + 1L]] <- data.frame(
      cohort = code, n_patients = sum(pat), n_healthy = sum(healthy), blood_filter = ok,
      n_markers = length(ids), median_delta_beta = round(stats::median(d, na.rm = TRUE), 3),
      median_auc = round(stats::median(aucs, na.rm = TRUE), 3))
  }
}
pc <- do.call(rbind, pc_rows)
utils::write.csv(pc, file.path(res_dir, "13c_cancer_plasma_vs_healthy.csv"), row.names = FALSE)

# 13b. HCC plasma ------------------------------------------------------------
message("13b. HCC plasma")
hcc <- read_series(args[3])
grp <- ifelse(grepl("with_HCC", hcc$info$chars), "tumour",
              ifelse(grepl("Cirrhosis_alone", hcc$info$chars), "normal", NA))
message("groups: ", paste(names(table(grp)), table(grp), collapse = ", "))
li <- quiet(find_methylation_markers("LIHC", n = 200))
li$blood_max_cell <- blood$blood_max_cell[match(li$probe_id, blood$probe_id)]
li$blood_ok <- !is.na(li$blood_max_cell) & li$blood_max_cell <= 0.1
li <- li[li$probe_id %in% rownames(hcc$beta), ]
case <- which(grp == "tumour")
ctrl <- which(grp == "normal")
li$plasma_auc <- vapply(li$probe_id, function(p) auc(hcc$beta[p, ], case, ctrl), numeric(1))
utils::write.csv(li[c("gene", "probe_id", "auc", "blood_max_cell", "blood_ok", "plasma_auc")],
                 file.path(res_dir, "13b_lihc_markers_in_hcc_plasma.csv"), row.names = FALSE)
rand <- sample(rownames(hcc$beta), 2000)
rand_auc <- vapply(rand, function(p) auc(hcc$beta[p, ], case, ctrl), numeric(1))
p_b <- stats::wilcox.test(li$plasma_auc[li$blood_ok], li$plasma_auc[!li$blood_ok])$p.value

panel <- tryCatch(quiet(select_marker_panel("LIHC", size = 4, max_blood = 0.1)),
                  error = function(e) { message("panel failed: ", conditionMessage(e)); NULL })
panel_auc <- NA_real_
if (!is.null(panel)) {
  ids <- intersect(panel$probe_id, rownames(hcc$beta))
  score <- colMeans(hcc$beta[ids, , drop = FALSE], na.rm = TRUE)
  panel_auc <- auc(score, case, ctrl)
}

png(file.path(fig_dir, "13b_lihc_markers_hcc_plasma.png"), width = 1800, height = 1400, res = 300)
op <- par(mar = c(4.5, 4.5, 2, 1))
boxplot(list(`random probes` = rand_auc, `fail blood filter` = li$plasma_auc[!li$blood_ok],
             `pass blood filter` = li$plasma_auc[li$blood_ok]),
        col = c("grey80", "#e6a19a", "#82c09a"), ylim = c(0, 1),
        ylab = "AUC in plasma (HCC vs cirrhosis)",
        main = "TCGA-LIHC markers in plasma (GSE129374)", cex.main = 0.9, cex.axis = 0.8)
abline(h = 0.5, lty = 2, col = "grey40")
par(op)
dev.off()

lines <- c(
  sprintf(paste("Healthy plasma cfDNA (GSE122126, %d donor pools): TCGA top markers that pass the",
                "blood filter have median beta %.3f vs %.3f for those that fail (Wilcoxon p = %.2g);",
                "%.0f%% vs %.0f%% are unmethylated (<= 0.1) in healthy plasma; Spearman rho between",
                "blood-cell and plasma methylation %.2f (%d markers)"),
          sum(healthy), ok_med, bad_med, p_a, 100 * frac_low_ok, 100 * frac_low_bad, rho, nrow(a)),
  sprintf(paste("HCC plasma (GSE129374, %d HCC+cirrhosis vs %d cirrhosis): TCGA-LIHC markers that",
                "pass the blood filter median AUC %.3f (n = %d) vs %.3f for those that fail (n = %d),",
                "p = %.2g; random probes %.3f; blood-filtered 4-marker TCGA panel AUC %.3f"),
          length(case), length(ctrl), stats::median(li$plasma_auc[li$blood_ok], na.rm = TRUE),
          sum(li$blood_ok), stats::median(li$plasma_auc[!li$blood_ok], na.rm = TRUE),
          sum(!li$blood_ok), p_b, stats::median(rand_auc, na.rm = TRUE), panel_auc),
  sprintf("Cancer patients' plasma vs healthy plasma (GSE122126, small groups): %s",
          paste(sprintf("%s (%d vs %d) markers %s the blood filter: median AUC %.2f, delta beta %.3f",
                        pc$cohort, pc$n_patients, pc$n_healthy,
                        ifelse(pc$blood_filter, "passing", "failing"), pc$median_auc,
                        pc$median_delta_beta), collapse = "; "))
)
writeLines(lines, file.path(res_dir, "summary_plasma.txt"))
writeLines(lines)
