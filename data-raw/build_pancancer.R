# Builds pancancer_450k.rds: mean tumour and mean normal beta of every 450K
# probe in each of the 33 TCGA cohorts, for pan-cancer and tissue
# specificity (pan_cancer_methylation()).
#
# Values are stored as integers (beta x 1000) to keep the file small.
#
# Usage (package root):
#   Rscript data-raw/build_pancancer.R <evidence_dir>

ev_dir <- commandArgs(trailingOnly = TRUE)[1]
files <- sort(list.files(ev_dir, pattern = "^TCGA-.*_450k\\.rds$", full.names = TRUE))
codes <- sub("^TCGA-(.*)_450k\\.rds$", "\\1", basename(files))
ev <- lapply(files, readRDS)
probes <- sort(unique(unlist(lapply(ev, `[[`, "probe_id"))))
to_int <- function(x) as.integer(round(x * 1000))
tum <- nor <- matrix(NA_integer_, length(probes), length(codes),
                     dimnames = list(probes, codes))
for (i in seq_along(ev)) {
  rows <- match(ev[[i]]$probe_id, probes)
  tum[rows, i] <- to_int(ev[[i]]$mean_tumour)
  nor[rows, i] <- to_int(ev[[i]]$mean_normal)
}
info <- do.call(rbind, lapply(ev, attr, "cohort_info"))
out <- list(mean_tumour = tum, mean_normal = nor,
            n_tumour = stats::setNames(info$n_tumour_samples, info$cohort),
            n_normal = stats::setNames(info$n_normal_samples, info$cohort),
            built = as.character(Sys.Date()))
saveRDS(out, file.path(ev_dir, "pancancer_450k.rds"), compress = "xz")
message("pancancer_450k.rds: ", length(probes), " probes x ", length(codes), " cohorts, ",
        round(file.size(file.path(ev_dir, "pancancer_450k.rds")) / 2^20, 1), " MB")
