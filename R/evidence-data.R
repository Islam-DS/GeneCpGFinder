# Access to the precomputed TCGA tumour-vs-normal probe summaries.
#
# The summaries (one ~5-40 MB file per cohort) are too large to ship inside
# the package. They are downloaded on first use from a GitHub release, checked
# against the md5 sums in inst/extdata/tcga_manifest.csv, and cached in
# tools::R_user_dir("GeneCpGFinder", "cache").

default_evidence_url <- "https://github.com/Islam-DS/GeneCpGFinder/releases/download/tcga-450k-v1"

tcga_cancer_names <- c(
  ACC = "Adrenocortical carcinoma",
  BLCA = "Bladder urothelial carcinoma",
  BRCA = "Breast invasive carcinoma",
  CESC = "Cervical squamous cell carcinoma and endocervical adenocarcinoma",
  CHOL = "Cholangiocarcinoma",
  COAD = "Colon adenocarcinoma",
  DLBC = "Lymphoid neoplasm diffuse large B-cell lymphoma",
  ESCA = "Esophageal carcinoma",
  GBM = "Glioblastoma multiforme",
  HNSC = "Head and neck squamous cell carcinoma",
  KICH = "Kidney chromophobe",
  KIRC = "Kidney renal clear cell carcinoma",
  KIRP = "Kidney renal papillary cell carcinoma",
  LAML = "Acute myeloid leukemia",
  LGG = "Brain lower grade glioma",
  LIHC = "Liver hepatocellular carcinoma",
  LUAD = "Lung adenocarcinoma",
  LUSC = "Lung squamous cell carcinoma",
  MESO = "Mesothelioma",
  OV = "Ovarian serous cystadenocarcinoma",
  PAAD = "Pancreatic adenocarcinoma",
  PCPG = "Pheochromocytoma and paraganglioma",
  PRAD = "Prostate adenocarcinoma",
  READ = "Rectum adenocarcinoma",
  SARC = "Sarcoma",
  SKCM = "Skin cutaneous melanoma",
  STAD = "Stomach adenocarcinoma",
  TGCT = "Testicular germ cell tumors",
  THCA = "Thyroid carcinoma",
  THYM = "Thymoma",
  UCEC = "Uterine corpus endometrial carcinoma",
  UCS = "Uterine carcinosarcoma",
  UVM = "Uveal melanoma"
)

#' TCGA cohorts with methylation evidence
#'
#' Lists the TCGA cohorts for which tumour-vs-normal methylation summaries
#' are available, with the number of patients in each group. Tumour samples
#' are primary tumours (one per patient); normal samples are adjacent solid
#' tissue normals. Cohorts with few normal samples give unreliable
#' tumour-vs-normal statistics; [methylation_evidence()] warns about them.
#'
#' @return A data frame: `cohort` (TCGA code), `cancer` (full name),
#'   `n_tumour`, `n_normal`, `n_probes`, `size_mb` (download size) and
#'   `downloaded` (whether the file is already in the local cache).
#' @export
#' @examples
#' cohorts <- tcga_cohorts()
#' cohorts[cohorts$n_normal >= 10, c("cohort", "cancer", "n_tumour", "n_normal")]
tcga_cohorts <- function() {
  m <- evidence_manifest()
  data.frame(
    cohort     = m$cohort,
    cancer     = unname(tcga_cancer_names[m$cohort]),
    n_tumour   = m$n_tumour_samples,
    n_normal   = m$n_normal_samples,
    n_probes   = m$n_probes,
    size_mb    = m$size_mb,
    downloaded = vapply(m$file, function(f) !is.null(local_evidence_file(f)),
                        logical(1), USE.NAMES = FALSE),
    stringsAsFactors = FALSE
  )
}

#' Download TCGA methylation evidence
#'
#' Downloads the per-cohort summary files used by [methylation_evidence()],
#' [promoter_methylation()] and [find_methylation_markers()]. Those functions
#' download what they need automatically, so calling this is optional; it is
#' useful to fetch everything once before working offline.
#'
#' Files go to `tools::R_user_dir("GeneCpGFinder", "cache")`. Set
#' `options(GeneCpGFinder.evidence_dir = "path")` to use a folder that already
#' holds the files instead, `options(GeneCpGFinder.evidence_url = "url")`
#' to download from a mirror, or `options(GeneCpGFinder.data_source = "hub")`
#' to get them from Bioconductor's ExperimentHub (package
#' `GeneCpGFinderData`) when available. Every file is checked against its
#' md5 sum.
#'
#' @param cohorts TCGA cohort codes (e.g. `"COAD"`), or `NULL` for all.
#' @param overwrite Download again even if a valid copy is cached.
#' @param blood Also download the other reference files: the blood
#'   background used by [blood_methylation()], the pan-cancer summary used by
#'   [tissue_specificity()] and the 450K probe table. Default `TRUE`.
#' @return Invisibly, the paths of the local files.
#' @export
#' @examples
#' if (interactive()) {
#' download_tcga_evidence(c("COAD", "PRAD"))
#' }
download_tcga_evidence <- function(cohorts = NULL, overwrite = FALSE, blood = TRUE) {
  check_flag(overwrite, "overwrite")
  check_flag(blood, "blood")
  m <- evidence_manifest()
  codes <- if (is.null(cohorts)) m$cohort else check_cohorts(cohorts)
  paths <- vapply(codes, function(code) {
    evidence_file(code, overwrite = overwrite)
  }, character(1))
  if (blood) {
    res <- resource_manifest()
    for (i in seq_len(nrow(res))) {
      paths <- c(paths, stats::setNames(
        data_file(res$file[i], res$description[i], overwrite = overwrite),
        sub(".rds", "", res$file[i], fixed = TRUE)))
    }
  }
  invisible(paths)
}

# Internal ------------------------------------------------------------------

evidence_manifest <- function() {
  if (is.null(.gcf_cache$manifest)) {
    path <- system.file("extdata", "tcga_manifest.csv", package = "GeneCpGFinder")
    if (!nzchar(path)) stop("TCGA manifest is missing from the installation.", call. = FALSE)
    .gcf_cache$manifest <- utils::read.csv(path, stringsAsFactors = FALSE)
  }
  .gcf_cache$manifest
}

check_cohorts <- function(cohorts) {
  if (!is.character(cohorts) || length(cohorts) == 0L || anyNA(cohorts)) {
    stop("`cancer` must be a character vector of TCGA codes, e.g. \"COAD\".",
         call. = FALSE)
  }
  codes <- unique(toupper(sub("^TCGA-", "", trimws(cohorts), ignore.case = TRUE)))
  available <- evidence_manifest()$cohort
  bad <- setdiff(codes, available)
  if (length(bad) > 0L) {
    stop("Unknown or unavailable TCGA cohort(s): ", format_list(bad),
         ". See tcga_cohorts() for the list.", call. = FALSE)
  }
  codes
}

evidence_cache_dir <- function() {
  tools::R_user_dir("GeneCpGFinder", which = "cache")
}

# Other data files hosted next to the TCGA evidence (e.g. the blood
# reference): file, md5, size_mb, description.
resource_manifest <- function() {
  if (is.null(.gcf_cache$resource_manifest)) {
    path <- system.file("extdata", "resource_manifest.csv", package = "GeneCpGFinder")
    .gcf_cache$resource_manifest <- if (nzchar(path)) {
      utils::read.csv(path, stringsAsFactors = FALSE)
    } else {
      data.frame(file = character(), md5 = character(), size_mb = numeric(),
                 description = character())
    }
  }
  .gcf_cache$resource_manifest
}

file_manifest <- function() {
  rbind(evidence_manifest()[c("file", "md5", "size_mb")],
        resource_manifest()[c("file", "md5", "size_mb")])
}

# Returns the path of a valid local copy of `file`, or NULL.
local_evidence_file <- function(file) {
  m <- file_manifest()
  md5 <- m$md5[m$file == file]
  user_dir <- getOption("GeneCpGFinder.evidence_dir")
  candidates <- c(if (!is.null(user_dir)) file.path(user_dir, file),
                  file.path(evidence_cache_dir(), file))
  for (path in candidates) {
    if (file.exists(path) && identical(unname(tools::md5sum(path)), md5)) return(path)
  }
  NULL
}

evidence_file <- function(code, overwrite = FALSE) {
  m <- evidence_manifest()
  data_file(m$file[m$cohort == code], paste0("TCGA-", code, " methylation evidence"),
            overwrite = overwrite)
}

# Path of a valid local copy of a hosted data file, downloading it if needed.
data_file <- function(file, label, overwrite = FALSE) {
  m <- file_manifest()
  row <- m[m$file == file, ]
  if (nrow(row) != 1L) stop("Unknown data file: ", file, ".", call. = FALSE)
  if (!overwrite) {
    path <- local_evidence_file(row$file)
    if (!is.null(path)) return(path)
  }

  if (identical(getOption("GeneCpGFinder.data_source", "github"), "hub")) {
    path <- hub_file(row$file)
    if (!is.null(path) && identical(unname(tools::md5sum(path)), row$md5)) return(path)
    message("Not found on ExperimentHub; downloading from GitHub instead.")
  }

  dir <- evidence_cache_dir()
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(dir, row$file)
  base <- getOption("GeneCpGFinder.evidence_url", default_evidence_url)
  url <- paste0(sub("/$", "", base), "/", row$file)

  message("Downloading ", label, " (", row$size_mb, " MB, once)...")
  tmp <- paste0(dest, ".part")
  old <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  status <- tryCatch(
    suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
    error = function(e) e
  )
  if (inherits(status, "error") || !identical(unname(tools::md5sum(tmp)), row$md5)) {
    unlink(tmp)
    stop("Could not download a valid copy of ", row$file, " from ", url, ".\n",
         "If you have the file locally, set ",
         "options(GeneCpGFinder.evidence_dir = \"<folder>\").", call. = FALSE)
  }
  file.rename(tmp, dest)
  dest
}

# Path of a data file from the GeneCpGFinderData ExperimentHub records, or
# NULL when ExperimentHub is not installed or has no such record.
hub_file <- function(file) {
  if (!requireNamespace("ExperimentHub", quietly = TRUE) ||
      !requireNamespace("AnnotationHub", quietly = TRUE)) {
    return(NULL)
  }
  eh <- tryCatch(ExperimentHub::ExperimentHub(), error = function(e) NULL)
  if (is.null(eh)) return(NULL)
  q <- AnnotationHub::query(eh, c("GeneCpGFinderData", file))
  if (length(q) != 1L) return(NULL)
  tryCatch(unname(AnnotationHub::cache(q)), error = function(e) NULL)
}

load_blood <- function() {
  if (is.null(.gcf_cache$blood)) {
    .gcf_cache$blood <- readRDS(data_file("blood_450k.rds", "blood methylation reference"))
  }
  .gcf_cache$blood
}

load_evidence <- function(code) {
  key <- paste0("evidence_", code)
  if (is.null(.gcf_cache[[key]])) {
    .gcf_cache[[key]] <- readRDS(evidence_file(code))
  }
  .gcf_cache[[key]]
}
