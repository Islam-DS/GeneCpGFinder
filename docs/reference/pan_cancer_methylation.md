# Methylation of probes across all 33 TCGA cancer types

Returns the mean tumour and mean normal methylation of probes in every
TCGA cohort. Use it to see whether a marker is specific to one cancer or
shared by many, which matters for blood tests that aim to tell where a
tumour comes from (multi-cancer early detection), and for tissue tests
where other tissues could contaminate the sample.

## Usage

``` r
pan_cancer_methylation(probes)
```

## Arguments

- probes:

  Character vector of 450K probe IDs, or a data frame with a `probe_id`
  column such as the result of
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md).

## Value

A data frame with one row per probe and cohort: `probe_id`, `cohort`,
`mean_tumour`, `mean_normal` (`NA` when the cohort has fewer than 3
normal samples), `n_tumour`, `n_normal`.

## Details

The data (one ~30 MB file for all cohorts) are downloaded once, like the
TCGA evidence.

## See also

[`tissue_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/tissue_specificity.md)
for a one-row-per-probe summary.

## Examples

``` r
if (interactive()) {
pc <- pan_cancer_methylation("cg02879662")   # GSTP1
pc[order(-pc$mean_tumour), ][1:5, ]
}
```
