# Builds the GeneCpGFinder Marker Atlas: a static, single-file website with
# the top methylation markers of every TCGA cancer type (with >= 10 normal
# samples), their blood background, cancer-type specificity, and ready-made
# MSP and qMSP primers with genome-wide specificity.
#
# Usage (package root, package installed, BSgenome.Hsapiens.UCSC.hg38):
#   Rscript atlas/build_atlas.R <evidence_dir> [n_markers]
#
# Output: atlas/site/index.html (open in a browser, or host on GitHub Pages,
# Netlify or Vercel as a static site) and atlas/site/atlas.csv.

suppressPackageStartupMessages(library(GeneCpGFinder))
args <- commandArgs(trailingOnly = TRUE)
options(GeneCpGFinder.evidence_dir = args[1])
n_markers <- if (length(args) >= 2L) as.integer(args[2]) else 20L
out_dir <- "atlas/site"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
log_step <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

cohorts <- tcga_cohorts()
codes <- cohorts$cohort[cohorts$n_normal >= 10]

rows <- list()
for (code in codes) {
  log_step(code)
  mk <- quiet(find_methylation_markers(code, n = n_markers))
  if (nrow(mk) == 0L) next
  bl <- quiet(GeneCpGFinder:::load_blood())
  mk <- cbind(mk, bl[match(mk$probe_id, bl$probe_id),
                     c("blood_max_cell", "blood_max_cell_type")])
  ts <- tissue_specificity(mk, code)
  mk <- cbind(mk, ts[match(mk$probe_id, ts$probe_id),
                     c("max_other_tumour", "max_other_cancer", "max_normal",
                       "max_normal_tissue", "margin")])
  mk$cohort <- code
  mk$cancer <- cohorts$cancer[cohorts$cohort == code]
  for (type in c("MSP", "qMSP")) {
    pr <- lapply(seq_len(nrow(mk)), function(i) {
      d <- tryCatch(quiet(marker_primers(mk$gene[i], probe = mk$probe_id[i],
                                         type = type, n = 1)),
                    error = function(e) NULL)
      if (is.null(d) || nrow(d) == 0L) return(NULL)
      d[1, ]
    })
    key <- tolower(type)
    get <- function(col) vapply(pr, function(d) if (is.null(d)) NA_character_
                                else as.character(d[[col]]), character(1))
    if (type == "MSP") {
      mk$msp_forward <- get("m_forward")
      mk$msp_reverse <- get("m_reverse")
      mk$msp_u_forward <- get("u_forward")
      mk$msp_u_reverse <- get("u_reverse")
      mk$msp_tm <- paste(get("m_tm_forward"), get("m_tm_reverse"), sep = "/")
    } else {
      mk$qmsp_forward <- get("forward")
      mk$qmsp_reverse <- get("reverse")
      mk$qmsp_probe <- get("probe")
      mk$qmsp_tm <- paste(get("tm_forward"), get("tm_probe"), get("tm_reverse"), sep = "/")
    }
    mk[[paste0(key, "_product")]] <- as.integer(get("product_size"))
    mk[[paste0(key, "_location")]] <- ifelse(
      is.na(get("chromosome")), NA,
      sprintf("%s:%s-%s (%s)", get("chromosome"), get("amplicon_start"),
              get("amplicon_end"), get("strand")))
  }
  rows[[code]] <- mk
}
atlas <- do.call(rbind, rows)
rownames(atlas) <- NULL

log_step("genome-wide specificity of all primer pairs")
spec_for <- function(f, r) {
  ok <- !is.na(f) & !is.na(r)
  out <- rep(NA, length(f))
  if (any(ok)) out[ok] <- primer_specificity(f[ok], r[ok])$specific
  out
}
atlas$msp_specific <- spec_for(atlas$msp_forward, atlas$msp_reverse)
atlas$qmsp_specific <- spec_for(atlas$qmsp_forward, atlas$qmsp_reverse)

num <- vapply(atlas, is.double, logical(1))
atlas[num] <- lapply(atlas[num], round, 3)
utils::write.csv(atlas, file.path(out_dir, "atlas.csv"), row.names = FALSE)

log_step("writing index.html")
json <- jsonlite::toJSON(atlas, dataframe = "rows", na = "null", digits = 3)
template <- readLines("atlas/template.html", warn = FALSE)
info <- sprintf("GeneCpGFinder %s &middot; built %s &middot; %d markers in %d cancer types",
                as.character(utils::packageVersion("GeneCpGFinder")), Sys.Date(),
                nrow(atlas), length(unique(atlas$cohort)))
html <- paste(template, collapse = "\n")
html <- sub("__BUILD_INFO__", info, html, fixed = TRUE)
html <- sub("__ATLAS_DATA__", json, html, fixed = TRUE)
writeLines(html, file.path(out_dir, "index.html"), useBytes = TRUE)
log_step("done: ", nrow(atlas), " markers")
