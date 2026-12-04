# Primers for a cancer methylation marker

Goes from a gene and a cancer type to ready-to-order primers in one
step:

## Usage

``` r
marker_primers(
  gene,
  cancer = NULL,
  type = c("MSP", "BSP", "qMSP"),
  probe = NULL,
  region = promoter_regions,
  flank = 400,
  n = 3,
  cfdna = FALSE,
  check_snps = FALSE,
  genome = NULL,
  ...
)
```

## Arguments

- gene:

  A single gene symbol.

- cancer:

  A single TCGA cohort code (e.g. `"PRAD"`), used to choose the probe.
  Not needed when `probe` is given.

- type:

  `"MSP"` (default), `"BSP"` or `"qMSP"` (MethyLight primers and probe,
  see
  [`design_qmsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_qmsp_primers.md)).

- probe:

  Optional 450K probe ID (e.g. `"cg02879662"`) to design around.

- region:

  Gene regions searched for the best probe, as in
  [`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md).
  Use `NULL` for markers in the gene body.

- flank:

  Bases on each side of the probe CpG to design in. Default 400.

- n:

  Number of primer sets to return.

- cfdna:

  Design for plasma cell-free DNA: short amplicons (60-100 bp for MSP
  and qMSP, 80-150 bp for BSP), since cfDNA fragments are about 167 bp
  long. Ignored when `product_size` is given. Default `FALSE`.

- check_snps:

  Check the primers for common SNPs with
  [`primer_snps()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_snps.md)
  (internet needed) and rank sets without a SNP near a primer 3' end
  first. Default `FALSE`.

- genome:

  A `BSgenome` for hg38, `"online"` for the UCSC Genome Browser API, or
  `NULL` to use `BSgenome.Hsapiens.UCSC.hg38` when installed and the
  UCSC API otherwise.

- ...:

  Further design settings passed to
  [`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md),
  [`design_bsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_bsp_primers.md)
  or
  [`design_qmsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_qmsp_primers.md),
  e.g. `product_size` or `tm`.

## Value

A data frame of primer sets, best first: `gene`, `probe_id` (the 450K
probe), `strand` (genomic strand whose converted form the primers
amplify), `chromosome`, `amplicon_start`, `amplicon_end` (hg38),
`probe_position` (hg38 position of the probe CpG), followed by the
columns of the design function (without `rank`, `start`, `end` and
`probe_start`; qMSP gets `probe_offset`, the probe start relative to the
amplicon on the designed strand). The TCGA statistics of the probe are
in the `evidence` attribute when `cancer` was used.

## Details

1.  picks the 450K probe that best separates tumour from normal tissue
    in the TCGA cohort (`best_probe` of
    [`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md)),
    unless `probe` is given;

2.  finds that CpG in the hg38 genome by matching the probe's genomic
    context sequence from the Illumina annotation, so no hg19-to-hg38
    liftover is needed;

3.  designs MSP
    ([`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md)),
    BSP
    ([`design_bsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_bsp_primers.md))
    or qMSP
    ([`design_qmsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_qmsp_primers.md))
    primers on both bisulfite-converted strands of the surrounding
    region, keeping only amplicons that contain the probe CpG.

Primers are designed for the region around the probe only; check their
specificity genome-wide with
[`primer_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_specificity.md)
and for common SNPs with
[`primer_snps()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_snps.md)
before ordering.

## See also

[`bisulfite_pcr()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_pcr.md)
to check primers in silico.

## Examples

``` r
if (interactive()) {
marker_primers("GSTP1", cancer = "PRAD")
marker_primers("SEPT9", cancer = "COAD", type = "BSP")

# short amplicons for plasma cfDNA, checked for common SNPs
marker_primers("SEPT9", cancer = "COAD", type = "qMSP", cfdna = TRUE,
               check_snps = TRUE)
}
```
