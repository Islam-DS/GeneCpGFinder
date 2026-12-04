# Case-versus-control methylation statistics for your own data

Computes, for every probe of a methylation array data set, the same
statistics that are precomputed for TCGA (see
[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md)),
comparing cases (e.g. tumours) with controls (e.g. normal tissue or
plasma of healthy donors). Pass the result to
[`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
instead of a TCGA code to search your data for markers.

## Usage

``` r
methylation_stats(beta, group, case = NULL, meth_threshold = 0.3)
```

## Arguments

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

- meth_threshold:

  Beta value at or above which a sample counts as methylated (for
  `frac_tumour_methylated`). Default 0.3.

## Value

A data frame with one row per probe: `probe_id` and the columns of
[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md)
(`n_tumour` and `mean_tumour` refer to cases, `n_normal` and
`mean_normal` to controls). The `cohort_info` attribute records the
group sizes.

## See also

[`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md),
[`evaluate_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/evaluate_markers.md),
[`select_marker_panel()`](https://islam-ds.github.io/GeneCpGFinder/reference/select_marker_panel.md).

## Examples

``` r
set.seed(1)
beta <- matrix(runif(200 * 20, 0, 0.2), 200,
               dimnames = list(sprintf("cg%08d", 1:200), NULL))
beta[1:10, 11:20] <- runif(100, 0.5, 0.9)     # 10 markers in cases
group <- rep(c("normal", "tumour"), each = 10)
st <- methylation_stats(beta, group)
head(st[order(-st$auc), c("probe_id", "mean_tumour", "mean_normal", "auc")])
#>     probe_id mean_tumour mean_normal auc
#> 1 cg00000001      0.7024      0.0840   1
#> 2 cg00000002      0.7223      0.0843   1
#> 3 cg00000003      0.6523      0.1213   1
#> 4 cg00000004      0.6857      0.1405   1
#> 5 cg00000005      0.6517      0.1061   1
#> 6 cg00000006      0.7402      0.1231   1
```
