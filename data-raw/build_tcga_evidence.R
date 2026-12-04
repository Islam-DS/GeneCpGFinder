# Builds per-probe tumour-vs-normal methylation summaries for TCGA cohorts.
#
# Input : TCGA HumanMethylation450 level-3 beta values, as redistributed by
#         UCSC Xena (https://tcga.xenahubs.net, "redistribution": true).
# Output: one file per cohort, <out_dir>/TCGA-<CODE>_450k.rds, plus
#         <out_dir>/manifest.csv with sample counts and md5 checksums.
#
# Usage (from the package root):
#   Rscript data-raw/build_tcga_evidence.R <out_dir> <download_dir> [CODE ...]
#
# Without cohort codes all 33 TCGA cohorts are processed. Downloads are
# deleted after processing unless KEEP_DOWNLOADS=1 is set.
#
# Requires: data.table, matrixStats, R.utils

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
})

all_cohorts <- c("ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "DLBC", "ESCA",
                 "GBM", "HNSC", "KICH", "KIRC", "KIRP", "LAML", "LGG", "LIHC",
                 "LUAD", "LUSC", "MESO", "OV", "PAAD", "PCPG", "PRAD", "READ",
                 "SARC", "SKCM", "STAD", "TGCT", "THCA", "THYM", "UCEC", "UCS",
                 "UVM")

meth_threshold <- 0.3   # beta at or above this counts as "methylated"
chunk_size <- 20000L    # probes read per chunk (keeps memory bounded)

xena_url <- function(code) {
  sprintf("https://tcga.xenahubs.net/download/TCGA.%s.sampleMap/HumanMethylation450.gz", code)
}

download_cohort <- function(code, download_dir) {
  dest <- file.path(download_dir, paste0("TCGA-", code, "_450k.gz"))
  if (file.exists(dest) && file.size(dest) > 0) return(dest)
  tmp <- paste0(dest, ".part")
  curl <- Sys.which("curl")
  if (nzchar(curl)) {
    # curl retries on network errors and resumes a partial .part file.
    for (attempt in 1:10) {
      status <- system2(curl, c("-sSL", "--fail", "-C", "-", "--retry", "5",
                                "--retry-delay", "20", "--retry-all-errors",
                                "-o", shQuote(tmp), shQuote(xena_url(code))))
      if (status == 0L) break
      message(code, ": download interrupted (attempt ", attempt, "), retrying...")
      Sys.sleep(30)
    }
    if (status != 0L) stop("download failed after 10 attempts")
  } else {
    old <- options(timeout = 7200)
    on.exit(options(old))
    utils::download.file(xena_url(code), tmp, mode = "wb", quiet = TRUE)
  }
  file.rename(tmp, dest)
  dest
}

# TCGA barcode: TCGA-XX-XXXX-<sample type>. 01/03 primary tumour, 06
# metastatic, 11 solid tissue normal. One sample per patient and group.
classify_samples <- function(samples) {
  type <- substr(samples, 14, 15)
  patient <- substr(samples, 1, 12)
  pick <- function(codes) {
    idx <- which(type %in% codes)
    idx[!duplicated(patient[idx])]
  }
  tumour <- pick(c("01", "03"))
  if (length(tumour) < 10L) tumour <- pick(c("01", "03", "06"))  # e.g. SKCM
  list(tumour = tumour, normal = pick("11"))
}

summarise_chunk <- function(X, ti, ni) {
  tum <- X[, ti, drop = FALSE]
  nor <- X[, ni, drop = FALSE]
  n_t <- rowSums(!is.na(tum))
  n_n <- rowSums(!is.na(nor))

  mean_t <- rowMeans(tum, na.rm = TRUE)
  mean_n <- if (ncol(nor) > 0) rowMeans(nor, na.rm = TRUE) else rep(NA_real_, nrow(X))
  mean_t[n_t == 0] <- NA
  mean_n[n_n == 0] <- NA

  frac_t <- rowSums(tum >= meth_threshold, na.rm = TRUE) / n_t
  frac_n <- if (ncol(nor) > 0) rowSums(nor >= meth_threshold, na.rm = TRUE) / n_n else NA_real_
  p90_n <- if (ncol(nor) > 0) rowQuantiles(nor, probs = 0.9, na.rm = TRUE) else NA_real_

  # AUC = P(tumour beta > normal beta), from Mann-Whitney U on row ranks.
  auc <- p <- rep(NA_real_, nrow(X))
  if (ncol(nor) > 0) {
    r <- rowRanks(cbind(tum, nor), ties.method = "average")
    sum_rt <- rowSums(r[, seq_len(ncol(tum)), drop = FALSE], na.rm = TRUE)
    u <- sum_rt - n_t * (n_t + 1) / 2
    ok <- n_t >= 3 & n_n >= 3
    auc[ok] <- u[ok] / (n_t[ok] * n_n[ok])
    z <- (u - n_t * n_n / 2) / sqrt(n_t * n_n * (n_t + n_n + 1) / 12)
    p[ok] <- 2 * stats::pnorm(-abs(z[ok]))
  }

  data.frame(
    n_tumour = as.integer(n_t), n_normal = as.integer(n_n),
    mean_tumour = mean_t, mean_normal = mean_n, delta_beta = mean_t - mean_n,
    normal_p90 = p90_n, frac_tumour_methylated = frac_t,
    frac_normal_methylated = frac_n, auc = auc, p_value = p
  )
}

process_cohort <- function(code, out_dir, download_dir) {
  out_file <- file.path(out_dir, paste0("TCGA-", code, "_450k.rds"))
  if (file.exists(out_file)) {
    message(code, ": already done")
    return(readRDS(out_file) |> attr("cohort_info"))
  }
  t0 <- Sys.time()
  gz <- download_cohort(code, download_dir)
  message(code, ": downloaded ", round(file.size(gz) / 2^20), " MB")

  con <- gzfile(gz, "r")
  on.exit(close(con))
  samples <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]][-1]
  groups <- classify_samples(samples)

  parts <- list()
  repeat {
    lines <- readLines(con, n = chunk_size)
    if (length(lines) == 0L) break
    dt <- fread(text = lines, header = FALSE, sep = "\t", na.strings = c("NA", ""),
                showProgress = FALSE)
    X <- as.matrix(dt[, -1L, with = FALSE])
    storage.mode(X) <- "double"
    res <- summarise_chunk(X, groups$tumour, groups$normal)
    parts[[length(parts) + 1L]] <- cbind(probe_id = dt[[1L]], res)
  }
  out <- do.call(rbind, parts)
  out <- out[out$n_tumour > 0, ]
  out$fdr <- stats::p.adjust(out$p_value, method = "BH")

  for (col in c("mean_tumour", "mean_normal", "delta_beta", "normal_p90",
                "frac_tumour_methylated", "frac_normal_methylated", "auc")) {
    out[[col]] <- round(out[[col]], 4)
  }
  for (col in c("p_value", "fdr")) out[[col]] <- signif(out[[col]], 3)
  out <- out[order(out$probe_id), ]
  rownames(out) <- NULL

  info <- data.frame(
    cohort = code,
    n_tumour_samples = length(groups$tumour),
    n_normal_samples = length(groups$normal),
    n_probes = nrow(out),
    source = xena_url(code),
    meth_threshold = meth_threshold,
    built = as.character(Sys.Date())
  )
  attr(out, "cohort_info") <- info
  saveRDS(out, out_file, compress = "xz")

  close(con)  # Windows cannot delete a file that is still open
  on.exit()
  if (!identical(Sys.getenv("KEEP_DOWNLOADS"), "1")) unlink(gz)
  message(code, ": ", info$n_tumour_samples, " tumour / ", info$n_normal_samples,
          " normal, ", nrow(out), " probes, ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  info
}

write_manifest <- function(out_dir) {
  files <- list.files(out_dir, pattern = "^TCGA-.*_450k\\.rds$", full.names = TRUE)
  info <- do.call(rbind, lapply(files, function(f) attr(readRDS(f), "cohort_info")))
  info$file <- basename(files)
  info$md5 <- unname(tools::md5sum(files))
  info$size_mb <- round(file.size(files) / 2^20, 1)
  utils::write.csv(info, file.path(out_dir, "manifest.csv"), row.names = FALSE)
  info
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L) stop("Usage: build_tcga_evidence.R <out_dir> <download_dir> [CODE ...]")
  out_dir <- args[1]
  download_dir <- args[2]
  cohorts <- if (length(args) > 2L) toupper(args[-(1:2)]) else all_cohorts
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(download_dir, showWarnings = FALSE, recursive = TRUE)

  for (code in cohorts) {
    tryCatch(process_cohort(code, out_dir, download_dir),
             error = function(e) message(code, ": FAILED - ", conditionMessage(e)))
  }
  print(write_manifest(out_dir))
}
