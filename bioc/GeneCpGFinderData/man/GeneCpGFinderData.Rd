\name{GeneCpGFinderData}
\alias{GeneCpGFinderData}
\alias{GeneCpGFinderData-package}
\title{Reference data for GeneCpGFinder}
\description{
ExperimentHub resources used by the GeneCpGFinder package. Each resource is
an RDS file; \code{inst/extdata/metadata.csv} lists them.
\itemize{
  \item \code{TCGA-<CODE>_450k.rds} (33 files): per-probe tumour-versus-normal
    statistics (mean beta, delta beta, 90th percentile in normals, fraction
    methylated, AUC, Wilcoxon p-value and FDR) for one TCGA cohort.
  \item \code{pancancer_450k.rds}: mean tumour and normal beta (x 1000) of
    every probe in all 33 cohorts.
  \item \code{blood_450k.rds}: methylation in whole blood and sorted
    leukocytes (GSE35069).
  \item \code{probes_450k.rds}: 450K probe annotation with hg38 positions.
}
GeneCpGFinder uses them with \code{options(GeneCpGFinder.data_source = "hub")}.
}
\source{
TCGA HumanMethylation450 level-3 data via UCSC Xena
(\url{https://tcga.xenahubs.net}); GEO GSE35069; Illumina 450K annotation
(IlluminaHumanMethylation450kanno.ilmn12.hg19).
}
\examples{
\dontrun{
library(ExperimentHub)
eh <- ExperimentHub()
q <- query(eh, "GeneCpGFinderData")
blood <- q[["blood_450k.rds"]]
}
}
\keyword{datasets}
