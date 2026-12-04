# One-page report for a methylation marker

Collects everything GeneCpGFinder knows about a gene as a marker for one
cancer type into a single self-contained HTML file that can be shared or
printed: the TCGA evidence (summary call and per-probe tumour/normal
methylation), healthy-blood background, methylation of the best probe
across all 33 cancer types, optionally expression silencing, and
ready-to-order MSP and qMSP primers (optionally checked for common SNPs
and genome-wide specificity).

## Usage

``` r
marker_report(
  gene,
  cancer,
  file = NULL,
  region = promoter_regions,
  cfdna = FALSE,
  expression = FALSE,
  check_snps = FALSE,
  check_genome = FALSE,
  open = interactive()
)
```

## Arguments

- gene:

  A single gene symbol.

- cancer:

  A single TCGA cohort code.

- file:

  Path of the HTML file to write. Default: a file named after the gene
  and cancer in the temporary directory.

- region:

  Gene regions considered, as in
  [`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md).

- cfdna:

  Design short amplicons for plasma cfDNA. Default `FALSE`.

- expression:

  Add methylation-expression correlation from TCGA RNA-seq (internet).
  Default `FALSE`.

- check_snps:

  Check primers for common SNPs (internet). Default `FALSE`.

- check_genome:

  Check primer specificity in the whole bisulfite-converted genome (1-2
  minutes). Default `FALSE`.

- open:

  Open the report in the browser. Default: when interactive.

## Value

The path of the report, invisibly.

## See also

[`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md),
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md),
[`primer_order_sheet()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_order_sheet.md).

## Examples

``` r
if (interactive()) {
marker_report("GSTP1", "PRAD", expression = TRUE, check_snps = TRUE)
}
```
