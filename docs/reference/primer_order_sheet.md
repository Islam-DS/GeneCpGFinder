# Primer order sheet

Turns designed primers and probes into an order list for an
oligonucleotide supplier: one row per oligo with a systematic name, the
sequence (5' to 3'), synthesis scale and purification. qMSP probes get
their reporter dye and quencher, written in IDT notation with
`format = "IDT"` (e.g. `/56-FAM/...sequence.../3IABkFQ/`).

## Usage

``` r
primer_order_sheet(
  x,
  file = NULL,
  format = c("generic", "IDT"),
  prefix = NULL,
  scale = "25nm",
  purification = "STD",
  dye = "FAM",
  unmethylated = TRUE
)
```

## Arguments

- x:

  Primers from
  [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md),
  [`design_multiplex()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_multiplex.md),
  [`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md),
  [`design_qmsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_qmsp_primers.md)
  or
  [`design_bsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_bsp_primers.md).

- file:

  Optional path of a CSV file to write.

- format:

  `"generic"` (default; dye and quencher in separate columns) or `"IDT"`
  (modifications inside the sequence, IDT bulk-order columns Name,
  Sequence, Scale, Purification).

- prefix:

  Prefix for oligo names. Default: the gene, if present, otherwise
  `"assay"`.

- scale:

  Synthesis scale. Default `"25nm"`.

- purification:

  Purification for primers. Default `"STD"` (desalted); probes always
  get `"HPLC"`.

- dye:

  Reporter dye for probes when `x` has no `dye` column. Default `"FAM"`.

- unmethylated:

  For MSP, also order the unmethylated pair. Default `TRUE`.

## Value

A data frame (written to `file` when given): `name`, `sequence`,
`length`, `scale`, `purification`, `type`, and for the generic format
`modification_5`, `modification_3`.

## Examples

``` r
set.seed(42)
flank <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
island <- paste(sample(c("CG", "A", "C", "G", "T", "CCG", "TCG"), 150, TRUE),
                collapse = "")
q <- design_qmsp_primers(paste0(flank(100), island, flank(100)), n = 1)
primer_order_sheet(q)
#>       name               sequence length scale purification   type
#> 1 assay1_F     CGTCGAGTTCGTATCGTC     18  25nm          STD primer
#> 2 assay1_R     AACGACGACGTTATCGAC     18  25nm          STD primer
#> 3 assay1_P CGTTCGTCGATTCGTCGCGTTC     22  25nm         HPLC  probe
#>   modification_5 modification_3
#> 1                              
#> 2                              
#> 3            FAM           BHQ1
primer_order_sheet(q, format = "IDT")
#>       Name                                Sequence Scale Purification
#> 1 assay1_F                      CGTCGAGTTCGTATCGTC  25nm          STD
#> 2 assay1_R                      AACGACGACGTTATCGAC  25nm          STD
#> 3 assay1_P /56-FAM/CGTTCGTCGATTCGTCGCGTTC/3IABkFQ/  25nm         HPLC
```
