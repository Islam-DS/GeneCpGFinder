# Methylation of gene probes in healthy blood

Reports how methylated each 450K probe of the genes is in healthy blood.
This matters for blood-based tests (liquid biopsy): cell-free DNA in
plasma comes mostly from blood cells, so a tumour marker can only be
detected in plasma if blood cells do not carry the same methylation.

## Usage

``` r
blood_methylation(genes, region = promoter_regions, ignore_case = TRUE)
```

## Arguments

- genes:

  Character vector of gene symbols.

- region:

  Gene regions to keep. Default: promoter regions (`TSS1500`, `TSS200`,
  `5'UTR`, `1stExon`). `NULL` keeps all.

- ignore_case:

  Match gene symbols regardless of case. Default `TRUE`.

## Value

The probe table of
[`gene_probes()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_probes.md)
with `blood_mean` and `blood_max` (mean and maximum beta in whole
blood), `blood_max_cell` (highest mean beta of any blood cell type),
`blood_max_cell_type` and `blood_ok` (`TRUE` when
`blood_max_cell <= 0.1`, i.e. unmethylated in all blood cell types).

## Details

The reference is GEO GSE35069 (Reinius et al. 2012): 450K profiles of
whole blood, PBMC, granulocytes and seven sorted leukocyte types (CD4+
and CD8+ T cells, CD14+ monocytes, CD19+ B cells, CD56+ NK cells,
neutrophils, eosinophils) from six healthy donors. The file (about 10
MB) is downloaded once, like the TCGA evidence.

## References

Reinius LE, Acevedo N, Joerink M, et al. (2012). Differential DNA
methylation in purified human blood cells: implications for cell lineage
and studies on disease susceptibility. *PLoS One* 7(7):e41361.
[doi:10.1371/journal.pone.0041361](https://doi.org/10.1371/journal.pone.0041361)

## See also

[`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
with `max_blood` to search for blood-test markers.

## Examples

``` r
if (interactive()) {
blood_methylation(c("SEPT9", "GSTP1"))
}
```
