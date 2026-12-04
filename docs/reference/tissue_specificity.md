# Is a marker specific to one cancer type?

Summarises
[`pan_cancer_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/pan_cancer_methylation.md)
for a target cancer: how methylated each probe is in the target tumours
compared with the most methylated *other* cancer type and the most
methylated normal tissue of any type.

## Usage

``` r
tissue_specificity(probes, cancer, same_organ = FALSE)
```

## Arguments

- probes:

  Character vector of 450K probe IDs, or a data frame with a `probe_id`
  column such as the result of
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md).

- cancer:

  The target TCGA cohort code, e.g. `"COAD"`.

- same_organ:

  Count cohorts of the same organ as other cancers. Default `FALSE`.

## Value

A data frame with one row per probe: `probe_id`, `cancer`, `mean_tumour`
(target), `max_other_tumour` and `max_other_cancer` (the most methylated
other cancer type), `max_normal` and `max_normal_tissue` (the most
methylated normal tissue among cohorts with at least 3 normal samples),
`margin` (`mean_tumour` minus the larger of `max_other_tumour` and
`max_normal`; positive means the marker is highest in the target cancer)
and `n_other_methylated` (other cancer types with mean tumour beta \>=
0.3).

## Details

Cohorts of the same organ as the target (colon and rectum; lung
adenocarcinoma and squamous carcinoma; the three kidney cancers; the two
uterine cancers; the two brain tumours) are not counted as "other"
cancers unless `same_organ = TRUE`.

## See also

[`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
with `max_other` to search for cancer-type-specific markers.

## Examples

``` r
if (interactive()) {
mk <- find_methylation_markers("PRAD", n = 10)
tissue_specificity(mk, "PRAD")
}
```
