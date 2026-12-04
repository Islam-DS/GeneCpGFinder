# Check markers in an independent data set

Measures how well each marker separates cases from controls in another
data set (for example a GEO cohort, or your own samples), and compares
the markers with randomly chosen probes. This is the usual way to show
that markers found in TCGA are not specific to one study.

## Usage

``` r
evaluate_markers(markers, beta, group, case = NULL, n_random = 1000)
```

## Arguments

- markers:

  Probe IDs, or a data frame with a `probe_id` column such as the result
  of
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md).

- beta:

  Beta values: a numeric matrix or data frame with probes in rows (probe
  IDs as row names) and samples in columns, or a `SummarizedExperiment`
  (the assay named `"beta"` or `"Beta"` is used, otherwise the first
  assay). M-values (any value below 0) are converted to beta values.

- group:

  The group of each sample (same order as the columns of `beta`): a
  vector with two distinct values (other samples `NA`), or a logical
  vector (`TRUE` = case). For a `SummarizedExperiment`, it can be the
  name of a column of `colData(beta)`.

- case:

  The value of `group` that marks cases. Not needed when the groups are
  named in a recognisable way (`"tumour"`/`"tumor"`, `"cancer"`,
  `"case"`, `"disease"` versus `"normal"`, `"control"`, `"healthy"`,
  `"benign"`).

- n_random:

  Number of random probes for the baseline. Default 1000.

  Random probes are drawn with the current random-number generator; call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) first for
  reproducible results.

## Value

A data frame with one row per marker found in `beta`: `probe_id` (and
`gene` when `markers` has it), `auc`, `mean_case`, `mean_control`,
`delta_beta`. The `summary` attribute is a one-row data frame with the
number of markers, their median AUC, how many reach AUC 0.8 and 0.9, the
median AUC of random probes and a Wilcoxon p-value for markers versus
random probes.

## Examples

``` r
set.seed(1)
beta <- matrix(runif(500 * 20, 0, 0.2), 500,
               dimnames = list(sprintf("cg%08d", 1:500), NULL))
beta[1:10, 11:20] <- runif(100, 0.4, 0.9)
group <- rep(c("normal", "tumour"), each = 10)
ev <- evaluate_markers(sprintf("cg%08d", 1:10), beta, group)
attr(ev, "summary")
#>   n_markers n_case n_control median_auc n_auc_0.8 n_auc_0.9 median_auc_random
#> 1        10     10        10          1        10        10              0.51
#>    p_value
#> 1 6.05e-08
```
