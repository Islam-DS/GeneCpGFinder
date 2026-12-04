# Builds a tiny fake evidence cohort ("COAD") from real 450K probe IDs so the
# evidence functions can be tested without downloading TCGA data.
# MLH1 promoter probes: hypermethylated. GAPDH promoter probes: unchanged.
local_fake_evidence <- function(n_normal = 20L, env = parent.frame()) {
  ann <- suppressMessages(GeneCpGFinder:::probe_annotation("450k"))
  prom <- ann$gene_region %in% c("TSS1500", "TSS200", "5'UTR", "1stExon")
  mlh1 <- unique(ann$probe_id[ann$gene == "MLH1" & prom])
  gapdh <- unique(ann$probe_id[ann$gene == "GAPDH" & prom])
  probes <- c(mlh1, gapdh)
  hyper <- probes %in% mlh1

  ev <- data.frame(
    probe_id = probes,
    n_tumour = 100L, n_normal = n_normal,
    mean_tumour = ifelse(hyper, 0.6, 0.05),
    mean_normal = 0.05,
    delta_beta = ifelse(hyper, 0.55, 0),
    normal_p90 = 0.08,
    frac_tumour_methylated = ifelse(hyper, 0.8, 0),
    frac_normal_methylated = 0,
    auc = ifelse(hyper, 0.95, 0.5),
    p_value = ifelse(hyper, 1e-10, 0.9),
    fdr = ifelse(hyper, 1e-8, 0.95),
    stringsAsFactors = FALSE
  )
  ev$auc[1] <- 0.99  # make the best probe predictable
  attr(ev, "cohort_info") <- data.frame(cohort = "COAD", n_tumour_samples = 100L,
                                        n_normal_samples = n_normal)

  dir <- withr::local_tempdir(.local_envir = env)
  file <- "TCGA-COAD_450k.rds"
  saveRDS(ev, file.path(dir, file))
  manifest <- data.frame(cohort = "COAD", n_tumour_samples = 100L,
                         n_normal_samples = n_normal, n_probes = nrow(ev),
                         file = file, md5 = unname(tools::md5sum(file.path(dir, file))),
                         size_mb = 0.1, stringsAsFactors = FALSE)

  cache <- GeneCpGFinder:::.gcf_cache
  old_manifest <- cache$manifest
  withr::local_options(GeneCpGFinder.evidence_dir = dir,
                       GeneCpGFinder.evidence_url = "http://127.0.0.1:1/none",
                       .local_envir = env)
  clear <- function() if (exists("evidence_COAD", envir = cache)) rm("evidence_COAD", envir = cache)
  cache$manifest <- manifest
  clear()
  withr::defer({
    cache$manifest <- old_manifest
    clear()
  }, envir = env)

  list(dir = dir, mlh1 = mlh1, gapdh = gapdh, best = probes[1])
}

local_real_evidence <- function(env = parent.frame()) {
  dir <- Sys.getenv("GCF_EVIDENCE_DIR")
  if (!nzchar(dir) || !dir.exists(dir)) {
    testthat::skip("Set GCF_EVIDENCE_DIR to the folder of real TCGA evidence files.")
  }
  testthat::skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")
  withr::local_options(GeneCpGFinder.evidence_dir = dir, .local_envir = env)
  invisible(dir)
}

gstp1 <- function() readLines(test_path("fixtures", "gstp1_hg38.txt"))[2]
