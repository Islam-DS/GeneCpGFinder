# How the GeneCpGFinderData resources were made. The scripts live in the
# GeneCpGFinder source repository (https://github.com/Islam-DS/GeneCpGFinder),
# folder data-raw/:
#
#   build_tcga_evidence.R   TCGA-<CODE>_450k.rds for 33 cohorts, from TCGA
#                           HumanMethylation450 level-3 beta values on UCSC
#                           Xena (primary tumours vs solid tissue normals,
#                           one sample per patient).
#   build_pancancer.R       pancancer_450k.rds, from the 33 files above.
#   build_blood_reference.R blood_450k.rds, from the GEO GSE35069 series
#                           matrix (Reinius et al. 2012).
#   build_probe_table.R     probes_450k.rds, from
#                           IlluminaHumanMethylation450kanno.ilmn12.hg19 with
#                           hg38 positions found by exact matching of each
#                           probe's genomic context in
#                           BSgenome.Hsapiens.UCSC.hg38.
#
# Example (GeneCpGFinder source root):
#   Rscript data-raw/build_tcga_evidence.R out downloads
#   Rscript data-raw/build_pancancer.R out
#   Rscript data-raw/build_blood_reference.R GSE35069_series_matrix.txt.gz out
#   Rscript data-raw/build_probe_table.R out
