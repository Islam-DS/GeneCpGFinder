# Does promoter methylation silence the gene?

Fetches, for one TCGA cohort, the methylation (450K beta values) of each
gene's probes and the gene's expression (RNA-seq, log2(RSEM + 1)) in the
same samples, and tests whether methylation goes with lower expression.
Hypermethylation that silences a gene is the classic mechanism behind
tumour-suppressor inactivation, and a strong negative correlation adds
biological support to a methylation marker.

## Usage

``` r
methylation_expression(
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

  A single TCGA cohort code, e.g. `"PRAD"`.

- region:

  Gene regions to keep. Default: promoter regions (`TSS1500`, `TSS200`,
  `5'UTR`, `1stExon`). `NULL` keeps all.

- ignore_case:

  Match gene symbols regardless of case. Default `TRUE`.

## Value

A list with three data frames:

- `probes`: one row per probe and gene, with `rho` (Spearman correlation
  between beta value and expression in tumours), `p_value` and `n`
  (tumours with both measurements);

- `genes`: one row per gene with `mean_expr_tumour`, `mean_expr_normal`,
  `log2fc` (tumour minus normal), `p_value` (Wilcoxon), `n_tumour`,
  `n_normal`, `best_probe` (the probe with the most negative `rho`),
  `best_rho` and `silencing` (`TRUE` when `best_rho <= -0.3` with
  `p < 0.05`);

- `samples`: per-sample values (`sample`, `group`, `gene`, `probe_id`,
  `beta`, `expression`) for plotting.

## Details

Data are queried live from the UCSC Xena TCGA hub (only the requested
probes and genes are transferred, typically a few kilobytes), so an
internet connection is needed. Results are cached for the session.
Samples are selected as for
[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md):
primary tumours and adjacent normal tissue, one sample per patient.

## References

Goldman MJ, Craft B, Hastie M, et al. (2020). Visualizing and
interpreting cancer genomics data via the Xena platform. *Nat
Biotechnol* 38:675-678.
[doi:10.1038/s41587-020-0546-8](https://doi.org/10.1038/s41587-020-0546-8)

## Examples

``` r
if (interactive()) {
me <- methylation_expression(c("GSTP1", "RARB"), "PRAD")
me$genes
plot_methylation_expression(me, "GSTP1")
}
```
