# Independent validation: do markers found in TCGA separate cancer from
# normal tissue in an independent 450K cohort from GEO?
#
# Usage (package root, package installed):
#   Rscript validation/geo_validation.R <evidence_dir> <series_matrix.gz> <TCGA code> \
#           <field regex> <case regex> <control regex> [<extra group regex>]
# Example (colorectal, GSE48684):
#   Rscript validation/geo_validation.R data-raw/tcga_evidence GSE48684.txt.gz COAD \
#           "^disease status: " "^cancer$" "^normal" "^adenoma$"
#
# Writes validation/results/7_geo_<code>_*.csv and a figure.

suppressPackageStartupMessages({
  library(GeneCpGFinder)
  library(data.table)
  library(matrixStats)
})
args <- commandArgs(trailingOnly = TRUE)
options(GeneCpGFinder.evidence_dir = args[1])
gz <- args[2]
code <- args[3]
field_re <- args[4]
case_re <- args[5]
control_re <- args[6]
extra_re <- if (length(args) >= 7) args[7] else NA
res_dir <- "validation/results"
fig_dir <- "validation/figures"
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
set.seed(1)

# Sample labels -------------------------------------------------------------
con <- gzfile(gz, "r")
header <- character()
repeat {
  line <- readLines(con, n = 1L)
  if (length(line) == 0L || startsWith(line, "!series_matrix_table_begin")) break
  header <- c(header, line)
}
close(con)
split_line <- function(x) gsub("\"", "", strsplit(x, "\t", fixed = TRUE)[[1]][-1])
gsm <- split_line(header[startsWith(header, "!Sample_geo_accession")])
chars <- lapply(header[startsWith(header, "!Sample_characteristics_ch1")], split_line)
label <- rep(NA_character_, length(gsm))
for (ch in chars) {
  hit <- grepl(field_re, ch, ignore.case = TRUE)
  label[hit] <- sub(field_re, "", ch[hit], ignore.case = TRUE)
}
group <- ifelse(grepl(case_re, label, ignore.case = TRUE), "case",
         ifelse(grepl(control_re, label, ignore.case = TRUE), "control",
         ifelse(!is.na(extra_re) & grepl(extra_re, label, ignore.case = TRUE), "extra", NA)))
message("Groups: ", paste(names(table(group)), table(group), collapse = ", "))
print(table(label, group, useNA = "ifany"))

# Beta values ---------------------------------------------------------------
dt <- fread(file = gz, skip = "\"ID_REF\"", header = TRUE, showProgress = FALSE,
            na.strings = c("", "NA", "null"))
dt <- dt[!startsWith(ID_REF, "!")]
X <- as.matrix(dt[, -1L, with = FALSE])
storage.mode(X) <- "double"
rownames(X) <- dt$ID_REF
stopifnot(identical(colnames(X), gsm))
if (max(X, na.rm = TRUE) > 1.5) stop("Values do not look like beta values.")

auc_rows <- function(M, a, b) {
  A <- M[, a, drop = FALSE]
  B <- M[, b, drop = FALSE]
  r <- rowRanks(cbind(A, B), ties.method = "average")
  na <- rowSums(!is.na(A))
  nb <- rowSums(!is.na(B))
  u <- rowSums(r[, seq_len(ncol(A)), drop = FALSE], na.rm = TRUE) - na * (na + 1) / 2
  u / (na * nb)
}
case <- which(group == "case")
ctrl <- which(group == "control")
extra <- which(group == "extra")

# TCGA markers --------------------------------------------------------------
mk <- quiet(find_methylation_markers(code, n = 50))
mk <- mk[mk$probe_id %in% rownames(X), ]
ann <- GeneCpGFinder:::probe_annotation("450k")
prom <- unique(ann$probe_id[ann$gene_region %in% c("TSS1500", "TSS200", "5'UTR", "1stExon")])
prom <- intersect(prom, rownames(X))
random <- sample(prom, 1000)

res <- data.frame(gene = mk$gene, probe_id = mk$probe_id, tcga_auc = mk$auc,
                  tcga_delta = mk$delta_beta,
                  geo_auc = round(auc_rows(X[mk$probe_id, , drop = FALSE], case, ctrl), 4),
                  geo_mean_case = round(rowMeans(X[mk$probe_id, case, drop = FALSE], na.rm = TRUE), 3),
                  geo_mean_control = round(rowMeans(X[mk$probe_id, ctrl, drop = FALSE], na.rm = TRUE), 3))
if (length(extra) >= 3) {
  res$geo_auc_extra_vs_control <- round(auc_rows(X[mk$probe_id, , drop = FALSE], extra, ctrl), 4)
}
rand_auc <- auc_rows(X[random, , drop = FALSE], case, ctrl)
utils::write.csv(res, file.path(res_dir, sprintf("7_geo_%s_markers.csv", code)), row.names = FALSE)

summary <- data.frame(
  cohort = code, geo_file = basename(gz), n_case = length(case), n_control = length(ctrl),
  n_extra = length(extra), n_markers = nrow(res),
  median_auc_markers = round(stats::median(res$geo_auc, na.rm = TRUE), 3),
  markers_auc_0.8 = sum(res$geo_auc >= 0.8, na.rm = TRUE),
  markers_auc_0.9 = sum(res$geo_auc >= 0.9, na.rm = TRUE),
  median_auc_random_promoter_probes = round(stats::median(rand_auc, na.rm = TRUE), 3),
  wilcox_p_markers_vs_random = signif(stats::wilcox.test(res$geo_auc, rand_auc)$p.value, 3),
  median_auc_extra_vs_control = if (length(extra) >= 3)
    round(stats::median(res$geo_auc_extra_vs_control, na.rm = TRUE), 3) else NA
)
utils::write.csv(summary, file.path(res_dir, sprintf("7_geo_%s_summary.csv", code)),
                 row.names = FALSE)
print(summary)

png(file.path(fig_dir, sprintf("7_geo_%s.png", code)), width = 1800, height = 1400, res = 300)
groups <- list(`Random promoter probes` = rand_auc, `TCGA top-50 markers` = res$geo_auc)
if (length(extra) >= 3) groups[["Markers: early lesion vs normal"]] <- res$geo_auc_extra_vs_control
boxplot(groups, col = c("grey80", "#c0392b", "#f5b7b1")[seq_along(groups)], ylim = c(0, 1),
        ylab = "AUC in independent cohort", cex.axis = 0.7,
        main = sprintf("TCGA-%s markers in %s", code, sub("\\..*$", "", basename(gz))))
abline(h = 0.5, lty = 2, col = "grey40")
dev.off()
