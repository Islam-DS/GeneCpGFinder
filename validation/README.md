# In-silico validation of GeneCpGFinder

All results in `results/` and figures in `figures/` are produced by the
scripts below (package installed, TCGA evidence files in `<evidence_dir>`,
`BSgenome.Hsapiens.UCSC.hg38` and the 450K annotation package installed).

| Script | What it tests | Outputs |
|---|---|---|
| `run_validation.R <evidence_dir>` | 1. known clinical markers and housekeeping controls; 2. genome-wide rank of known markers; 3. replication between related cohorts; 4. primer design success and genome-wide specificity (MSP, BSP, qMSP), published primers; 5. blood background; 6. expression silencing | `1_*` to `6_*`, `summary.txt` |
| `geo_validation.R <evidence_dir> <series_matrix.gz> <CODE> <field> <case> <control> [extra]` | 7. TCGA markers in an independent GEO cohort | `7_geo_<CODE>_*` |
| `run_validation_v23.R <evidence_dir> <GSE48684.gz> <GSE76938.gz>` | 8. cancer-type specificity; 9. marker panels (TCGA cross-validation and independent GEO cohorts); 10. common SNPs under primers; 11. cfDNA mode | `8_*` to `11_*`, `summary_v23.txt` |
| `compare_methprimer.R <evidence_dir>` then `compare_methprimer_cpg.R` | 12. head-to-head with MethPrimer on the same regions (needs internet) | `12_methprimer_*` |
| `plasma_validation.R <evidence_dir> <GSE122126-GPL21145.gz> <GSE129374.gz>` | 13. blood filter in real plasma: healthy donors' cfDNA (GSE122126), HCC vs cirrhosis plasma (GSE129374), cancer patients' plasma | `13*`, `summary_plasma.txt` |

Independent cohorts: GSE48684 (colorectal cancer, adenoma and normal mucosa)
and GSE76938 (prostate cancer and benign prostate), Illumina 450K series
matrices from GEO.

Commands used for the GEO cohorts:

```sh
Rscript validation/geo_validation.R data-raw/tcga_evidence GSE48684.txt.gz COAD \
  "^disease status: " "^cancer$" "^normal" "^adenoma$"
Rscript validation/geo_validation.R data-raw/tcga_evidence GSE76938.txt.gz PRAD \
  "^tissue: " "cancer" "benign|normal"
```
