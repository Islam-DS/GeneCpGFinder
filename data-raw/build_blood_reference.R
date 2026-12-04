# Builds the blood background reference used to judge whether a methylation
# marker can work in blood (plasma cfDNA comes mostly from blood cells).
#
# Input : GEO GSE35069 series matrix (Reinius et al. 2012, PLoS One
#         7:e41361): Illumina 450K beta values for whole blood, PBMC,
#         granulocytes and seven sorted leukocyte types from six healthy men.
# Output: <out_dir>/blood_450k.rds with, per probe, the mean and maximum beta
#         in whole blood and the highest mean beta of any blood cell type.
#
# Usage: Rscript data-raw/build_blood_reference.R <series_matrix.gz> <out_dir>

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: build_blood_reference.R <series_matrix.gz> <out_dir>")
gz <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

con <- gzfile(gz, "r")
header <- character()
repeat {
  line <- readLines(con, n = 1L)
  if (length(line) == 0L || startsWith(line, "!series_matrix_table_begin")) break
  header <- c(header, line)
}
close(con)
field <- function(name) {
  x <- header[startsWith(header, name)][1]
  gsub("\"", "", strsplit(x, "\t", fixed = TRUE)[[1]][-1])
}
cell_type <- field("!Sample_source_name_ch1")
gsm <- field("!Sample_geo_accession")

dt <- fread(file = gz, skip = "\"ID_REF\"", header = TRUE,
            na.strings = c("", "NA", "null"), showProgress = FALSE)
dt <- dt[!startsWith(ID_REF, "!")]
stopifnot(identical(names(dt)[-1], gsm))
X <- as.matrix(dt[, -1L, with = FALSE])
storage.mode(X) <- "double"
rownames(X) <- dt$ID_REF

types <- unique(cell_type)
type_means <- sapply(types, function(t) rowMeans(X[, cell_type == t, drop = FALSE], na.rm = TRUE))
wb <- X[, cell_type == "Whole blood", drop = FALSE]
max_idx <- max.col(replace(type_means, is.na(type_means), -1), ties.method = "first")

out <- data.frame(
  probe_id = rownames(X),
  blood_mean = round(rowMeans(wb, na.rm = TRUE), 4),
  blood_max = round(suppressWarnings(apply(wb, 1, max, na.rm = TRUE)), 4),
  blood_max_cell = round(type_means[cbind(seq_len(nrow(X)), max_idx)], 4),
  blood_max_cell_type = types[max_idx],
  stringsAsFactors = FALSE
)
out$blood_max[!is.finite(out$blood_max)] <- NA
out <- out[order(out$probe_id), ]
rownames(out) <- NULL
attr(out, "source_info") <- data.frame(
  source = "GEO GSE35069 (Reinius et al. 2012, PLoS One 7:e41361)",
  n_samples = ncol(X), n_donors = sum(cell_type == "Whole blood"),
  cell_types = paste(types, collapse = "; "),
  built = as.character(Sys.Date())
)
saveRDS(out, file.path(out_dir, "blood_450k.rds"), compress = "xz")
message("blood_450k.rds: ", nrow(out), " probes, ", ncol(X), " samples, ",
        round(file.size(file.path(out_dir, "blood_450k.rds")) / 2^20, 1), " MB")
print(table(cut(out$blood_max_cell, c(-Inf, 0.1, 0.2, 0.5, Inf))))
