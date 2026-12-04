# Choose a small panel of complementary markers

Diagnostic methylation tests usually combine a few markers, because one
marker is rarely methylated in every tumour. This function builds a
panel by greedy forward selection: it starts with the single best probe
and repeatedly adds the probe that most improves the AUC of the panel
score (the mean beta value of the panel's probes in each sample).

## Usage

``` r
select_marker_panel(
  x,
  group = NULL,
  candidates = NULL,
  size = 4,
  case = NULL,
  folds = 5,
  n_candidates = 30,
  ...
)
```

## Arguments

- x:

  A TCGA cohort code (e.g. `"COAD"`; per-sample data are fetched from
  the UCSC Xena hub, internet needed), or beta values as in
  [`methylation_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_stats.md).

- group:

  Sample groups when `x` is beta values (see
  [`methylation_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_stats.md)).
  Ignored for TCGA.

- candidates:

  Candidate probes (IDs or a marker table). Default: the top
  `n_candidates` markers of
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
  (TCGA) or the probes with the highest AUC (own data).

- size:

  Largest panel size. Default 4.

- case:

  The value of `group` that marks cases. Not needed when the groups are
  named in a recognisable way (`"tumour"`/`"tumor"`, `"cancer"`,
  `"case"`, `"disease"` versus `"normal"`, `"control"`, `"healthy"`,
  `"benign"`).

- folds:

  Number of cross-validation folds. Default 5.

- n_candidates:

  Number of candidates when `candidates` is `NULL`. Default 30.

- ...:

  Passed to
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
  when `x` is a TCGA code and `candidates` is `NULL`, e.g.
  `max_blood = 0.1`.

## Value

A data frame with one row per step: `step` (panel size), `probe_id`
(probe added), `gene`, `auc_probe` (AUC of that probe alone),
`panel_auc` (AUC of the panel so far, all samples) and `cv_auc`
(cross-validated AUC for a panel of this size).

## Details

To avoid an optimistic estimate, the whole selection is repeated within
`folds`-fold cross-validation and the AUC of each panel size is measured
on the held-out samples (`cv_auc`). Prefer the smallest panel whose
`cv_auc` is close to the best. Folds are drawn with the current
random-number generator; call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first for
reproducible results.

## Examples

``` r
set.seed(2)
beta <- matrix(runif(50 * 40, 0, 0.2), 50,
               dimnames = list(sprintf("cg%08d", 1:50), NULL))
# two markers, each methylated in a different half of the tumours
beta[1, 21:30] <- runif(10, 0.5, 0.9)
beta[2, 31:40] <- runif(10, 0.5, 0.9)
group <- rep(c("normal", "tumour"), each = 20)
select_marker_panel(beta, group, size = 3)
#>   step   probe_id gene auc_probe panel_auc cv_auc
#> 1    1 cg00000050 <NA>    0.7375    0.7375  0.525
#> 2    2 cg00000001 <NA>    0.6575    0.8225  0.530
#> 3    3 cg00000002 <NA>    0.6550    1.0000  0.980
if (interactive()) {
select_marker_panel("COAD", size = 4, max_blood = 0.1)
}
```
