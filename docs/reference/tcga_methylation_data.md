# Per-sample TCGA methylation for a few probes

Fetches 450K beta values of the given probes for the primary tumours and
adjacent normal samples of a TCGA cohort (one sample per patient) from
the UCSC Xena hub. Internet needed.

## Usage

``` r
tcga_methylation_data(cancer, probes)
```

## Arguments

- cancer:

  A single TCGA cohort code.

- probes:

  Character vector of 450K probe IDs, or a data frame with a `probe_id`
  column such as the result of
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md).

## Value

A list: `beta` (matrix, probes x samples) and `group` (character,
`"tumour"` or `"normal"` for each column).

## Examples

``` r
if (interactive()) {
d <- tcga_methylation_data("PRAD", c("cg02879662", "cg06928838"))
boxplot(d$beta[1, ] ~ d$group)
}
```
