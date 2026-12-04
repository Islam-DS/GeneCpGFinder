# Download TCGA methylation evidence

Downloads the per-cohort summary files used by
[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md),
[`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md)
and
[`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md).
Those functions download what they need automatically, so calling this
is optional; it is useful to fetch everything once before working
offline.

## Usage

``` r
download_tcga_evidence(cohorts = NULL, overwrite = FALSE, blood = TRUE)
```

## Arguments

- cohorts:

  TCGA cohort codes (e.g. `"COAD"`), or `NULL` for all.

- overwrite:

  Download again even if a valid copy is cached.

- blood:

  Also download the other reference files: the blood background used by
  [`blood_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/blood_methylation.md),
  the pan-cancer summary used by
  [`tissue_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/tissue_specificity.md)
  and the 450K probe table. Default `TRUE`.

## Value

Invisibly, the paths of the local files.

## Details

Files go to `tools::R_user_dir("GeneCpGFinder", "cache")`. Set
`options(GeneCpGFinder.evidence_dir = "path")` to use a folder that
already holds the files instead,
`options(GeneCpGFinder.evidence_url = "url")` to download from a mirror,
or `options(GeneCpGFinder.data_source = "hub")` to get them from
Bioconductor's ExperimentHub (package `GeneCpGFinderData`) when
available. Every file is checked against its md5 sum.

## Examples

``` r
if (interactive()) {
download_tcga_evidence(c("COAD", "PRAD"))
}
```
