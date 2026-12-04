# TCGA cohorts with methylation evidence

Lists the TCGA cohorts for which tumour-vs-normal methylation summaries
are available, with the number of patients in each group. Tumour samples
are primary tumours (one per patient); normal samples are adjacent solid
tissue normals. Cohorts with few normal samples give unreliable
tumour-vs-normal statistics;
[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md)
warns about them.

## Usage

``` r
tcga_cohorts()
```

## Value

A data frame: `cohort` (TCGA code), `cancer` (full name), `n_tumour`,
`n_normal`, `n_probes`, `size_mb` (download size) and `downloaded`
(whether the file is already in the local cache).

## Examples

``` r
cohorts <- tcga_cohorts()
cohorts[cohorts$n_normal >= 10, c("cohort", "cancer", "n_tumour", "n_normal")]
#>    cohort                                cancer n_tumour n_normal
#> 2    BLCA          Bladder urothelial carcinoma      412       21
#> 3    BRCA             Breast invasive carcinoma      785       98
#> 6    COAD                  Colon adenocarcinoma      297       38
#> 8    ESCA                  Esophageal carcinoma      185       16
#> 10   HNSC Head and neck squamous cell carcinoma      528       50
#> 12   KIRC     Kidney renal clear cell carcinoma      319      160
#> 13   KIRP Kidney renal papillary cell carcinoma      275       45
#> 16   LIHC        Liver hepatocellular carcinoma      377       50
#> 17   LUAD                   Lung adenocarcinoma      458       32
#> 18   LUSC          Lung squamous cell carcinoma      372       43
#> 21   PAAD             Pancreatic adenocarcinoma      184       10
#> 23   PRAD               Prostate adenocarcinoma      498       50
#> 29   THCA                     Thyroid carcinoma      507       56
#> 31   UCEC  Uterine corpus endometrial carcinoma      431       46
```
