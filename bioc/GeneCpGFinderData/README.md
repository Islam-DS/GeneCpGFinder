# GeneCpGFinderData

ExperimentHub data package for GeneCpGFinder: TCGA 450K methylation summaries
for 33 cancer types, a pan-cancer summary, a healthy-blood reference and the
450K probe annotation with hg38 positions. `inst/scripts/` documents how the
data were made and `inst/extdata/metadata.csv` lists the resources.

## Submitting to Bioconductor

1. Email hubs@bioconductor.org to request upload access to the data bucket.
2. Upload the 36 RDS files from `data-raw/tcga_evidence/` of GeneCpGFinder
   to the folder `GeneCpGFinderData/`.
3. Make this folder its own GitHub repository and submit it to
   https://github.com/Bioconductor/Contributions together with
   GeneCpGFinder (data package first).
4. After acceptance, GeneCpGFinder can switch its default data source to
   ExperimentHub (`options(GeneCpGFinder.data_source = "hub")`).
