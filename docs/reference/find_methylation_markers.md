# Find candidate methylation biomarkers in a TCGA cohort

Searches all 450K promoter probes of a cohort for sites that are
methylated in tumours but unmethylated in normal tissue, the pattern a
methylation-specific PCR (MSP) assay detects. A probe qualifies when

- `delta_beta >= min_delta` and `fdr < max_fdr`,

- `normal_p90 <= max_normal` (unmethylated in at least 90% of normals),

- `frac_tumour_methylated >= min_tumour_frac`.

## Usage

``` r
find_methylation_markers(
  cancer,
  region = promoter_regions,
  max_normal = 0.2,
  min_delta = 0.3,
  min_tumour_frac = 0.5,
  max_fdr = 0.05,
  n = 50,
  max_blood = NULL,
  max_other = NULL
)
```

## Arguments

- cancer:

  A single TCGA cohort code (it must have at least 10 normal samples),
  or the result of
  [`methylation_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_stats.md)
  for your own data.

- region:

  Gene regions to keep. Default: promoter regions (`TSS1500`, `TSS200`,
  `5'UTR`, `1stExon`). `NULL` keeps all.

- max_normal:

  Maximum 90th percentile of normal beta values. Default 0.2.

- min_delta:

  Minimum tumour-normal difference in mean beta. Default 0.3.

- min_tumour_frac:

  Minimum fraction of tumours with beta \>= 0.3. Default 0.5.

- max_fdr:

  Maximum FDR. Default 0.05.

- n:

  Number of genes to return. Default 50.

- max_blood:

  `NULL` (default, no blood filter) or the maximum mean beta allowed in
  any blood cell type. When set, the blood columns of
  [`blood_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/blood_methylation.md)
  are added to the result.

- max_other:

  `NULL` (default, no filter) or the maximum mean beta allowed in other
  cancer types and in normal tissues. When set, the columns
  `max_other_tumour`, `max_other_cancer`, `max_normal`,
  `max_normal_tissue` and `margin` of
  [`tissue_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/tissue_specificity.md)
  are added.

## Value

A data frame with one row per gene (best probe), sorted by AUC: `gene`,
`probe_id`, `gene_region`, `chromosome`, `position` (hg19),
`relation_to_island` and the statistics of
[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md).

## Details

Qualifying probes are ranked by AUC, then `delta_beta`, and the best
probe per gene is kept.

**Markers for blood tests (liquid biopsy).** Cell-free DNA in plasma
comes mostly from blood cells, so a marker for a blood test must also be
unmethylated in every blood cell type. Set `max_blood` (e.g. `0.1`) to
keep only probes whose highest mean beta across whole blood and sorted
leukocytes (see
[`blood_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/blood_methylation.md))
is at most that value.

**Cancer-type-specific markers.** Set `max_other` (e.g. `0.2`) to keep
only probes whose mean methylation is at most that value in the tumours
of every other TCGA cancer type and in every normal tissue (see
[`tissue_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/tissue_specificity.md));
useful when a test should also tell where a tumour comes from.

**Your own data.** Pass the result of
[`methylation_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_stats.md)
as `cancer` to search your own 450K or EPIC data set (cases versus
controls) with the same rules.

## Examples

``` r
if (interactive()) {
markers <- find_methylation_markers("COAD", n = 20)
markers[, c("gene", "probe_id", "mean_tumour", "mean_normal", "auc")]

# candidates for a blood-based test
find_methylation_markers("COAD", max_blood = 0.1, n = 20)

# markers that are specific to colorectal cancer
find_methylation_markers("COAD", max_blood = 0.1, max_other = 0.2)
}
```
