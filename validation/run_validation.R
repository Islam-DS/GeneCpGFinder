# In-silico validation of GeneCpGFinder (for the manuscript).
#
# Usage (from the package root, package installed):
#   Rscript validation/run_validation.R <evidence_dir>
#
# Writes tables to validation/results/ and figures to validation/figures/.
# Needs the TCGA evidence files, BSgenome.Hsapiens.UCSC.hg38 and the 450K
# annotation package.

suppressPackageStartupMessages(library(GeneCpGFinder))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L) options(GeneCpGFinder.evidence_dir = args[1])
res_dir <- "validation/results"
fig_dir <- "validation/figures"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(1)
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
log_step <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
`%||%` <- function(x, y) if (is.null(x)) y else x

cohorts <- tcga_cohorts()
with_normals <- cohorts$cohort[cohorts$n_normal >= 10]
promoter <- c("TSS1500", "TSS200", "5'UTR", "1stExon")

# 1. Benchmark against markers used in clinical methylation assays ---------
log_step("1. marker benchmark")
bench <- utils::read.csv("validation/known_markers.csv", stringsAsFactors = FALSE)
bench_res <- do.call(rbind, lapply(seq_len(nrow(bench)), function(i) {
  b <- bench[i, ]
  region <- if (b$region == "promoter") promoter else NULL
  pm <- quiet(promoter_methylation(b$gene, b$cancer, region = region))
  cbind(b, pm[, c("n_probes", "n_hyper", "call", "best_probe", "best_delta_beta",
                  "best_auc", "best_normal_p90", "best_frac_tumour_methylated")])
}))
bench_res$correct <- bench_res$call == "hypermethylated"
utils::write.csv(bench_res, file.path(res_dir, "1_marker_benchmark.csv"), row.names = FALSE)

housekeeping <- c("GAPDH", "ACTB", "TUBB", "RPLP0", "B2M", "PGK1", "TBP",
                  "PPIA", "GUSB", "HPRT1", "YWHAZ", "SDHA", "HMBS", "UBC")
neg <- quiet(promoter_methylation(housekeeping, with_normals))
neg$correct <- neg$call != "hypermethylated"
utils::write.csv(neg, file.path(res_dir, "1_housekeeping_controls.csv"), row.names = FALSE)

# 2. Genome-wide rank of the known markers ------------------------------------
log_step("2. genome-wide ranks")
ann <- GeneCpGFinder:::probe_annotation("450k")
ann_prom <- ann[ann$gene_region %in% promoter, c("probe_id", "gene")]
ann_prom <- ann_prom[!duplicated(ann_prom), ]
gene_rank <- function(code) {
  ev <- GeneCpGFinder:::load_evidence(code)
  x <- merge(ann_prom, ev[, c("probe_id", "auc", "delta_beta", "normal_p90")],
             by = "probe_id")
  x <- x[!is.na(x$auc), ]
  best <- stats::aggregate(auc ~ gene, x, max)
  best <- best[order(-best$auc), ]
  best$rank <- seq_len(nrow(best))
  best$percentile <- 100 * best$rank / nrow(best)
  best$cancer <- code
  best
}
promoter_bench <- bench[bench$region == "promoter", ]
ranks <- do.call(rbind, lapply(unique(promoter_bench$cancer), function(code) {
  r <- gene_rank(code)
  g <- promoter_bench$gene[promoter_bench$cancer == code]
  out <- r[match(g, r$gene), c("cancer", "gene", "auc", "rank", "percentile")]
  out$gene <- g
  out$cancer <- code
  out$n_genes <- nrow(r)
  out
}))
utils::write.csv(ranks, file.path(res_dir, "2_marker_genome_rank.csv"), row.names = FALSE)

# 3. Replication between related cohorts (independent patients) ------------
log_step("3. cross-cohort replication")
pairs <- data.frame(discovery = c("COAD", "LUAD", "KIRC", "LUSC"),
                    replication = c("READ", "LUSC", "KIRP", "HNSC"))
repl <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  d <- pairs$discovery[i]
  r <- pairs$replication[i]
  a <- GeneCpGFinder:::load_evidence(d)
  b <- GeneCpGFinder:::load_evidence(r)
  m <- merge(a[, c("probe_id", "delta_beta")], b[, c("probe_id", "delta_beta", "auc")],
             by = "probe_id", suffixes = c("_d", "_r"))
  m <- m[stats::complete.cases(m), ]
  mk <- quiet(find_methylation_markers(d, n = 100))
  rep_rows <- b[match(mk$probe_id, b$probe_id), ]
  png(file.path(fig_dir, sprintf("3_replication_%s_%s.png", d, r)),
      width = 1600, height = 1600, res = 300)
  smoothScatter(m$delta_beta_d, m$delta_beta_r, nrpoints = 0,
                xlab = paste("Delta beta,", d), ylab = paste("Delta beta,", r),
                main = sprintf("%s vs %s (r = %.2f)", d, r,
                               stats::cor(m$delta_beta_d, m$delta_beta_r)))
  points(mk$delta_beta, rep_rows$delta_beta, pch = 19, cex = 0.4, col = "red")
  abline(0, 1, lty = 2)
  dev.off()
  data.frame(
    discovery = d, replication = r, n_probes = nrow(m),
    pearson_delta = round(stats::cor(m$delta_beta_d, m$delta_beta_r), 3),
    spearman_delta = round(stats::cor(m$delta_beta_d, m$delta_beta_r, method = "spearman"), 3),
    n_top_markers = nrow(mk),
    top_markers_hyper_in_replication = sum(rep_rows$delta_beta >= 0.2, na.rm = TRUE),
    top_markers_auc_0.8_in_replication = sum(rep_rows$auc >= 0.8, na.rm = TRUE),
    median_auc_in_replication = round(stats::median(rep_rows$auc, na.rm = TRUE), 3)
  )
}))
utils::write.csv(repl, file.path(res_dir, "3_cross_cohort_replication.csv"), row.names = FALSE)

# 4. Primer design: success rate and in-silico specificity -----------------
log_step("4. primer design")
genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
design_rows <- list()
pair_rows <- list()
for (code in with_normals) {
  mk <- quiet(find_methylation_markers(code, n = 20))
  for (i in seq_len(nrow(mk))) {
    for (type in c("MSP", "BSP", "qMSP")) {
      t0 <- Sys.time()
      d <- tryCatch(quiet(marker_primers(mk$gene[i], probe = mk$probe_id[i], type = type,
                                         n = 1, genome = genome)),
                    error = function(e) structure(data.frame(), err = conditionMessage(e)))
      secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      row <- data.frame(cancer = code, gene = mk$gene[i], probe = mk$probe_id[i],
                        type = type, designed = nrow(d) > 0, seconds = round(secs, 2),
                        error = attr(d, "err") %||% NA_character_,
                        product_size = NA_integer_, local_specific = NA)
      if (nrow(d) > 0) {
        row$product_size <- d$product_size[1]
        flank <- 400L
        region <- as.character(BSgenome::getSeq(genome, d$chromosome[1],
                                                d$probe_position[1] - flank,
                                                d$probe_position[1] + 1L + flank))
        tmpl_strand <- d$strand[1]
        if (type == "MSP") {
          pm <- bisulfite_pcr(d$m_forward[1], d$m_reverse[1], region, max_mismatch = 1)
          pu <- bisulfite_pcr(d$u_forward[1], d$u_reverse[1], region, max_mismatch = 1)
          hit_m <- !is.na(pm$product_size)
          hit_u <- !is.na(pu$product_size)
          row$local_specific <- identical(pm$template[hit_m], "methylated") &&
            identical(pm$strand[hit_m], tmpl_strand) &&
            identical(pu$template[hit_u], "unmethylated") &&
            identical(pu$strand[hit_u], tmpl_strand)
          fw <- c(d$m_forward[1], d$u_forward[1])
          rv <- c(d$m_reverse[1], d$u_reverse[1])
        } else if (type == "qMSP") {
          pq <- bisulfite_pcr(d$forward[1], d$reverse[1], region, max_mismatch = 1)
          hit <- !is.na(pq$product_size)
          row$local_specific <- identical(pq$template[hit], "methylated") &&
            identical(pq$strand[hit], tmpl_strand)
          fw <- d$forward[1]
          rv <- d$reverse[1]
        } else {
          pb <- bisulfite_pcr(d$forward[1], d$reverse[1], region, max_mismatch = 1)
          hit <- !is.na(pb$product_size)
          row$local_specific <- all(pb$strand[hit] == tmpl_strand) && sum(hit) == 2L
          fw <- d$forward[1]
          rv <- d$reverse[1]
        }
        pair_rows[[length(pair_rows) + 1L]] <- data.frame(
          cancer = code, gene = mk$gene[i], type = type,
          pair = if (type == "MSP") c("M", "U") else type, forward = fw, reverse = rv,
          chromosome = d$chromosome[1], amplicon_start = d$amplicon_start[1],
          amplicon_end = d$amplicon_end[1])
      }
      design_rows[[length(design_rows) + 1L]] <- row
    }
  }
  log_step("   ", code, " done")
}
design <- do.call(rbind, design_rows)

log_step("4b. genome-wide specificity of all designed pairs")
pairs_all <- do.call(rbind, pair_rows)
spec <- primer_specificity(pairs_all$forward, pairs_all$reverse, genome = genome)
prods <- attr(spec, "products")
pairs_all$n_strong_products <- spec$n_strong_products
pairs_all$genome_specific <- spec$specific
# The intended amplicon must be among the products found genome-wide.
pairs_all$intended_found <- vapply(seq_len(nrow(pairs_all)), function(i) {
  p <- prods[prods$pair == i, , drop = FALSE]
  any(p$chromosome == pairs_all$chromosome[i] &
        abs(p$start - pairs_all$amplicon_start[i]) <= 10 &
        abs(p$end - pairs_all$amplicon_end[i]) <= 10)
}, logical(1))
utils::write.csv(pairs_all, file.path(res_dir, "4_primer_pairs_genome_specificity.csv"),
                 row.names = FALSE)
set_spec <- stats::aggregate(cbind(genome_specific, intended_found) ~ cancer + gene + type,
                             pairs_all, all)
design <- merge(design, set_spec, by = c("cancer", "gene", "type"), all.x = TRUE)
utils::write.csv(design, file.path(res_dir, "4_primer_design.csv"), row.names = FALSE)
design_summary <- do.call(rbind, lapply(split(design, design$type), function(x) {
  ok <- x$designed
  data.frame(type = x$type[1], n_markers = nrow(x),
             designed = sum(ok), success_rate = round(mean(ok), 3),
             local_specificity_rate = round(mean(x$local_specific[ok]), 3),
             intended_product_found = round(mean(x$intended_found[ok], na.rm = TRUE), 3),
             genome_specificity_rate = round(mean(x$genome_specific[ok], na.rm = TRUE), 3),
             median_seconds = round(stats::median(x$seconds), 2),
             median_product = stats::median(x$product_size, na.rm = TRUE))
}))
utils::write.csv(design_summary, file.path(res_dir, "4_primer_design_summary.csv"),
                 row.names = FALSE)

# Published primers: in-silico PCR on hg38 ---------------------------------
pub <- utils::read.csv("validation/published_primers.csv", stringsAsFactors = FALSE)
pub_res <- do.call(rbind, lapply(seq_len(nrow(pub)), function(i) {
  p <- pub[i, ]
  region <- as.character(BSgenome::getSeq(genome, p$chromosome, p$region_start, p$region_end))
  r <- bisulfite_pcr(p$forward, p$reverse, region)
  hit <- r[!is.na(r$product_size), ]
  data.frame(p[c("gene", "set", "expected_template", "expected_size", "source")],
             n_products = nrow(hit),
             template = paste(hit$template, collapse = ";"),
             strand = paste(hit$strand, collapse = ";"),
             product_size = paste(hit$product_size, collapse = ";"),
             mismatches = paste(hit$mismatch_forward + hit$mismatch_reverse, collapse = ";"),
             reproduced = nrow(hit) == 1L && hit$template == p$expected_template &&
               hit$product_size == p$expected_size)
}))
utils::write.csv(pub_res, file.path(res_dir, "4_published_primers.csv"), row.names = FALSE)


# 5. Blood background: markers of blood-based tests should be unmethylated --
log_step("5. blood background")
blood_markers <- data.frame(
  gene = c("SEPT9", "SEPT9", "SHOX2", "PTGER4", "SHOX2", "PTGER4", "SEPT9"),
  cancer = c("COAD", "READ", "LUSC", "LUSC", "LUAD", "LUAD", "LIHC"),
  region = c("promoter", "promoter", "all", "all", "all", "all", "promoter"),
  assay = c("Epi proColon (plasma)", "Epi proColon (plasma)", "Epi proLung (plasma)",
            "Epi proLung (plasma)", "Epi proLung (plasma)", "Epi proLung (plasma)",
            "HCCBloodTest (plasma)"))
blood_res <- do.call(rbind, lapply(seq_len(nrow(blood_markers)), function(i) {
  b <- blood_markers[i, ]
  region <- if (b$region == "promoter") promoter else NULL
  pm <- quiet(promoter_methylation(b$gene, b$cancer, region = region))
  bl <- quiet(blood_methylation(b$gene, region = region))
  bl <- bl[!duplicated(bl$probe_id), ]
  best <- bl[match(pm$best_probe, bl$probe_id), ]
  ev <- quiet(methylation_evidence(b$gene, b$cancer, region = region))
  ev <- ev[!duplicated(ev$probe_id), ]
  hyper_ok <- ev$probe_id[!is.na(ev$fdr) & ev$fdr < 0.05 & ev$delta_beta >= 0.2]
  data.frame(b, best_probe = pm$best_probe, best_auc = pm$best_auc,
             best_probe_blood_max_cell = best$blood_max_cell,
             best_probe_blood_ok = best$blood_ok,
             n_hyper_probes = length(hyper_ok),
             n_hyper_probes_blood_ok = sum(bl$blood_ok[bl$probe_id %in% hyper_ok]))
}))
utils::write.csv(blood_res, file.path(res_dir, "5_blood_test_markers.csv"), row.names = FALSE)

bl_all <- GeneCpGFinder:::load_blood()
blood_filter <- do.call(rbind, lapply(with_normals, function(code) {
  mk <- quiet(find_methylation_markers(code, n = 50))
  bmax <- bl_all$blood_max_cell[match(mk$probe_id, bl_all$probe_id)]
  data.frame(cancer = code, n_top_tissue_markers = nrow(mk),
             n_unmethylated_in_blood = sum(bmax <= 0.1, na.rm = TRUE),
             fraction_blood_ok = round(mean(bmax <= 0.1, na.rm = TRUE), 3))
}))
utils::write.csv(blood_filter, file.path(res_dir, "5_blood_filter_effect.csv"), row.names = FALSE)

# 6. Expression silencing of the benchmark markers (TCGA RNA-seq via Xena) ---
log_step("6. methylation-expression")
silencing <- tryCatch(do.call(rbind, lapply(unique(bench$cancer), function(code) {
  g <- bench$gene[bench$cancer == code & bench$region == "promoter"]
  if (length(g) == 0L) return(NULL)
  quiet(methylation_expression(g, code))$genes
})), error = function(e) { message("skipped: ", conditionMessage(e)); NULL })
if (!is.null(silencing)) {
  utils::write.csv(silencing, file.path(res_dir, "6_marker_silencing.csv"), row.names = FALSE)
  me <- quiet(methylation_expression("GSTP1", "PRAD"))
  png(file.path(fig_dir, "6_GSTP1_PRAD_silencing.png"), width = 1600, height = 1400, res = 300)
  plot_methylation_expression(me, "GSTP1")
  dev.off()
}

# Figure: benchmark --------------------------------------------------------
png(file.path(fig_dir, "1_marker_benchmark.png"), width = 2000, height = 1400, res = 300)
op <- par(mar = c(4, 9, 2, 1))
b <- bench_res[order(bench_res$best_auc), ]
cols <- ifelse(b$correct, "#c0392b", "grey70")
barplot(b$best_auc, names.arg = paste(b$gene, b$cancer), horiz = TRUE, las = 1,
        col = cols, xlim = c(0, 1), xlab = "Best-probe AUC (tumour vs normal)",
        cex.names = 0.7, main = "Known methylation markers in TCGA")
abline(v = c(0.5, 0.8), lty = c(1, 2), col = "grey40")
par(op)
dev.off()

# Summary --------------------------------------------------------------------
summary_lines <- c(
  sprintf("Known markers called hypermethylated: %d / %d (%.0f%%)",
          sum(bench_res$correct), nrow(bench_res), 100 * mean(bench_res$correct)),
  sprintf("Housekeeping gene-cohort pairs NOT called hypermethylated: %d / %d (%.0f%%)",
          sum(neg$correct), nrow(neg), 100 * mean(neg$correct)),
  sprintf("Median genome-wide percentile of promoter markers: %.1f%%",
          stats::median(ranks$percentile, na.rm = TRUE)),
  sprintf("Primer design success: MSP %.0f%%, BSP %.0f%%, qMSP %.0f%%; genome-wide specific: MSP %.0f%%, BSP %.0f%%, qMSP %.0f%%",
          100 * design_summary$success_rate[design_summary$type == "MSP"],
          100 * design_summary$success_rate[design_summary$type == "BSP"],
          100 * design_summary$success_rate[design_summary$type == "qMSP"],
          100 * design_summary$genome_specificity_rate[design_summary$type == "MSP"],
          100 * design_summary$genome_specificity_rate[design_summary$type == "BSP"],
          100 * design_summary$genome_specificity_rate[design_summary$type == "qMSP"]),
  sprintf("Published primer sets reproduced: %d / %d", sum(pub_res$reproduced), nrow(pub_res)),
  sprintf("Blood-test markers whose best probe is unmethylated in blood: %d / %d", sum(blood_res$best_probe_blood_ok), nrow(blood_res)),
  sprintf("Top-50 tissue markers unmethylated in blood (median over cohorts): %.0f%%", 100 * stats::median(blood_filter$fraction_blood_ok, na.rm = TRUE)),
  if (!is.null(silencing)) sprintf("Benchmark markers with expression silencing (rho <= -0.3): %d / %d", sum(silencing$silencing), nrow(silencing)) else "silencing: skipped"
)
writeLines(summary_lines, file.path(res_dir, "summary.txt"))
writeLines(summary_lines)
print(repl)
log_step("done")
