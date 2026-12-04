# Writes inst/extdata/metadata.csv from the GeneCpGFinder manifests.
# Usage (GeneCpGFinder source root):
#   Rscript bioc/GeneCpGFinderData/inst/scripts/make-metadata.R
tcga <- read.csv("inst/extdata/tcga_manifest.csv", stringsAsFactors = FALSE)
res <- read.csv("inst/extdata/resource_manifest.csv", stringsAsFactors = FALSE)
cancer <- c(ACC = "adrenocortical carcinoma", BLCA = "bladder urothelial carcinoma",
            BRCA = "breast invasive carcinoma", CESC = "cervical carcinoma",
            CHOL = "cholangiocarcinoma", COAD = "colon adenocarcinoma",
            DLBC = "diffuse large B-cell lymphoma", ESCA = "esophageal carcinoma",
            GBM = "glioblastoma", HNSC = "head and neck squamous cell carcinoma",
            KICH = "kidney chromophobe", KIRC = "kidney renal clear cell carcinoma",
            KIRP = "kidney renal papillary cell carcinoma", LAML = "acute myeloid leukemia",
            LGG = "lower grade glioma", LIHC = "hepatocellular carcinoma",
            LUAD = "lung adenocarcinoma", LUSC = "lung squamous cell carcinoma",
            MESO = "mesothelioma", OV = "ovarian serous cystadenocarcinoma",
            PAAD = "pancreatic adenocarcinoma", PCPG = "pheochromocytoma and paraganglioma",
            PRAD = "prostate adenocarcinoma", READ = "rectum adenocarcinoma",
            SARC = "sarcoma", SKCM = "skin cutaneous melanoma",
            STAD = "stomach adenocarcinoma", TGCT = "testicular germ cell tumors",
            THCA = "thyroid carcinoma", THYM = "thymoma",
            UCEC = "uterine corpus endometrial carcinoma", UCS = "uterine carcinosarcoma",
            UVM = "uveal melanoma")
row <- function(title, description, source_url, rclass, provider, tags,
                genome = "hg19") {
  data.frame(Title = title, Description = description, BiocVersion = "3.23",
             Genome = genome, SourceType = "tab", SourceUrl = source_url,
             SourceVersion = "2026-11", Species = "Homo sapiens", TaxonomyId = 9606L,
             Coordinate_1_based = TRUE, DataProvider = provider,
             Maintainer = "Md. Mahbubul Islam <mahbubulislam331@gmail.com>",
             RDataClass = rclass, DispatchClass = "Rds",
             RDataPath = file.path("GeneCpGFinderData", title), Tags = tags,
             stringsAsFactors = FALSE)
}
desc <- function(f) res$description[res$file == f]
m <- rbind(
  row(tcga$file,
      sprintf(paste("Per-probe tumour-versus-normal methylation statistics of",
                    "Illumina 450K data, TCGA %s (%d tumours, %d normals)"),
              cancer[tcga$cohort], tcga$n_tumour_samples, tcga$n_normal_samples),
      sprintf("https://tcga.xenahubs.net/download/TCGA.%s.sampleMap/HumanMethylation450.gz",
              tcga$cohort),
      "data.frame", "TCGA via UCSC Xena", "TCGA:DNAMethylation:450K:Cancer"),
  row("pancancer_450k.rds", desc("pancancer_450k.rds"), "https://tcga.xenahubs.net",
      "list", "TCGA via UCSC Xena", "TCGA:DNAMethylation:450K:PanCancer"),
  row("blood_450k.rds", desc("blood_450k.rds"),
      "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35069",
      "data.frame", "GEO", "DNAMethylation:450K:Blood:LiquidBiopsy"),
  row("probes_450k.rds", desc("probes_450k.rds"),
      "https://bioconductor.org/packages/IlluminaHumanMethylation450kanno.ilmn12.hg19",
      "data.frame", "Illumina", "DNAMethylation:450K:Annotation", genome = "hg38")
)
write.csv(m, "bioc/GeneCpGFinderData/inst/extdata/metadata.csv", row.names = FALSE)
cat(nrow(m), "resources written\n")
