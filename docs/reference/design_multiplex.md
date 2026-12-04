# Design a multiplex assay for a marker panel

Turns a marker panel (for example from
[`select_marker_panel()`](https://islam-ds.github.io/GeneCpGFinder/reference/select_marker_panel.md))
into one multiplex reaction: it designs several candidate assays per
marker with
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
and chooses one per marker so that all assays work together in the same
tube:

- no stable primer-dimer between any two oligos of different assays
  (3'-end duplex free energy above `max_dimer_dg`, nearest-neighbour
  model), since cross-dimers are the main cause of failure in multiplex
  PCR;

- primer melting temperatures as close as possible across the panel, so
  one annealing temperature suits every assay;

- for MSP, product sizes at least `min_size_gap` bases apart, so the
  bands can be told apart on a gel or capillary;

- for qMSP, a different reporter dye for each probe.

## Usage

``` r
design_multiplex(
  markers,
  cancer = NULL,
  type = c("qMSP", "MSP"),
  n_candidates = 6,
  max_dimer_dg = -6,
  min_size_gap = 15,
  dyes = c("FAM", "HEX", "Cy5", "ROX", "Cy5.5"),
  cfdna = FALSE,
  check_snps = FALSE,
  check_genome = FALSE,
  genome = NULL,
  ...
)
```

## Arguments

- markers:

  A data frame with columns `gene` and `probe_id` (the result of
  [`select_marker_panel()`](https://islam-ds.github.io/GeneCpGFinder/reference/select_marker_panel.md)
  or
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)),
  or a character vector of genes (then `cancer` chooses each gene's best
  probe).

- cancer:

  TCGA cohort code, needed when `markers` is a vector of genes.

- type:

  `"qMSP"` (default; MethyLight primers and probes) or `"MSP"`
  (methylated primer pairs, read on a gel).

- n_candidates:

  Candidate assays designed per marker. Default 6.

- max_dimer_dg:

  Most negative cross-dimer free energy allowed (kcal/mol). Default -6.

- min_size_gap:

  For MSP, minimum difference between product sizes. Default 15.

- dyes:

  Reporter dyes assigned to qMSP probes, in order.

- cfdna:

  Design for plasma cell-free DNA: short amplicons (60-100 bp for MSP
  and qMSP, 80-150 bp for BSP), since cfDNA fragments are about 167 bp
  long. Ignored when `product_size` is given. Default `FALSE`.

- check_snps:

  Check the primers for common SNPs with
  [`primer_snps()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_snps.md)
  (internet needed) and rank sets without a SNP near a primer 3' end
  first. Default `FALSE`.

- check_genome:

  Search all forward/reverse combinations of the panel in the
  bisulfite-converted genome
  ([`primer_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_specificity.md);
  needs `BSgenome.Hsapiens.UCSC.hg38`, 1-2 minutes). Default `FALSE`.

- genome:

  A `BSgenome` for hg38, `"online"` for the UCSC Genome Browser API, or
  `NULL` to use `BSgenome.Hsapiens.UCSC.hg38` when installed and the
  UCSC API otherwise.

- ...:

  Further design settings passed to
  [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md).

## Value

A data frame with one row per marker: the columns of
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
for the chosen assay, plus `dye` (qMSP) and `worst_cross_dimer_dg` (the
most stable dimer this assay forms with any other assay of the panel).
The `summary` attribute is a one-row data frame: `n_markers`, `tm_min`,
`tm_max`, `tm_range` (primer Tm across the panel),
`worst_cross_dimer_dg`, `min_size_gap` (MSP), `n_combinations` searched,
`compatible` (`TRUE` when every rule is met) and, with
`check_genome = TRUE`, `cross_products` (products from primers of
different assays). Markers without any assay are dropped with a warning.

## Details

All combinations are tried when there are at most 100,000; otherwise a
greedy search with local improvement is used. Optionally, every
forward/reverse combination across the panel is searched in the
bisulfite-converted genome to rule out unexpected products between
assays.

## See also

[`select_marker_panel()`](https://islam-ds.github.io/GeneCpGFinder/reference/select_marker_panel.md),
[`primer_order_sheet()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_order_sheet.md).

## Examples

``` r
if (interactive()) {
panel <- select_marker_panel("COAD", size = 3, max_blood = 0.1)
mx <- design_multiplex(panel, type = "qMSP", cfdna = TRUE)
attr(mx, "summary")
primer_order_sheet(mx)
}
```
