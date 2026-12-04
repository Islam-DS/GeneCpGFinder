# Tumour-vs-normal methylation of gene probes in TCGA

For each gene and TCGA cohort, returns every Illumina 450K probe
annotated to the gene together with its methylation in primary tumours
versus adjacent normal tissue.

## Usage

``` r
methylation_evidence(
  genes,
  cancer,
  region = promoter_regions,
  ignore_case = TRUE
)
```

## Arguments

- genes:

  Character vector of gene symbols.

- cancer:

  One or more TCGA cohort codes, e.g. `"COAD"`; see
  [`tcga_cohorts()`](https://islam-ds.github.io/GeneCpGFinder/reference/tcga_cohorts.md).

- region:

  Gene regions to keep. Default: promoter regions (`TSS1500`, `TSS200`,
  `5'UTR`, `1stExon`). `NULL` keeps all.

- ignore_case:

  Match gene symbols regardless of case. Default `TRUE`.

## Value

A data frame with one row per cohort, probe, gene and gene region:
`cancer`, the probe columns of
[`gene_probes()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_probes.md)
and the statistics above.

## Details

Statistics are precomputed from TCGA level-3 beta values (UCSC Xena),
one sample per patient:

- `mean_tumour`, `mean_normal`, `delta_beta` (tumour minus normal);

- `normal_p90`: 90th percentile of normal beta values. A low value means
  the site is unmethylated in nearly all normal samples, which is what a
  methylation-specific PCR assay needs;

- `frac_tumour_methylated`, `frac_normal_methylated`: fraction of
  samples with beta \>= 0.3;

- `auc`: probability that a random tumour has higher methylation than a
  random normal (0.5 = no difference, 1 = perfect separation);

- `p_value` (two-sided Wilcoxon rank-sum, normal approximation) and
  `fdr` (Benjamini-Hochberg across all probes of the cohort).

Statistics that compare with normals are `NA` when a cohort has fewer
than 3 normal samples, and a warning is given when it has fewer than 10.

The first call for a cohort downloads its summary file (see
[`download_tcga_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/download_tcga_evidence.md)).
Probe coordinates are hg19.

## See also

[`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md)
for one summary row per gene,
[`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
for a genome-wide search.

## Examples

``` r
if (interactive()) {
ev <- methylation_evidence("GSTP1", cancer = "PRAD")
ev[, c("probe_id", "gene_region", "mean_tumour", "mean_normal", "auc")]
}
```
