# Human genes on GRCh38 (Ensembl release 113)

Every Ensembl gene on the primary human chromosomes (1-22, X, Y and the
mitochondrial genome), one row per Ensembl gene ID. About half of the
genes (mostly lncRNAs and pseudogenes) have no HGNC symbol; for those
`hgnc_symbol` is `NA`, and they can be looked up by Ensembl ID.

## Usage

``` r
data(genes_hg38)
```

## Format

A data frame with 78,724 rows and 7 columns:

- ensembl_gene_id:

  Ensembl gene ID without version, e.g. `"ENSG00000141510"`.

- hgnc_symbol:

  HGNC gene symbol, or `NA` when the gene has none.

- chromosome:

  UCSC-style chromosome name: `"chr1"` ... `"chr22"`, `"chrX"`,
  `"chrY"`, `"chrM"`.

- start, end:

  Gene start and end, 1-based and inclusive, GRCh38. `start < end` on
  both strands.

- strand:

  `"+"` or `"-"`.

- gene_biotype:

  Ensembl biotype, e.g. `"protein_coding"`, `"lncRNA"`.

The attributes `genome_build`, `ensembl_release` and `created` record
the provenance; see
[`database_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/database_info.md).

## Source

Ensembl BioMart, release 113 (October 2024),
<https://oct2024.archive.ensembl.org>. The script that builds the table
is `data-raw/build_genes_hg38.R` in the package source.

## Examples

``` r
data("genes_hg38", package = "GeneCpGFinder")
head(genes_hg38)
#>   ensembl_gene_id hgnc_symbol chromosome start   end strand
#> 1 ENSG00000290825        <NA>       chr1 11121 24894      +
#> 2 ENSG00000223972     DDX11L1       chr1 12010 13670      +
#> 3 ENSG00000310526      WASH7P       chr1 14356 30744      -
#> 4 ENSG00000227232      WASH7P       chr1 14696 24886      -
#> 5 ENSG00000278267   MIR6859-1       chr1 17369 17436      -
#> 6 ENSG00000243485 MIR1302-2HG       chr1 28589 31109      +
#>                         gene_biotype
#> 1                             lncRNA
#> 2 transcribed_unprocessed_pseudogene
#> 3                             lncRNA
#> 4 transcribed_unprocessed_pseudogene
#> 5                              miRNA
#> 6                             lncRNA
table(genes_hg38$chromosome)[1:5]
#> 
#>  chr1 chr10 chr11 chr12 chr13 
#>  7095  3269  4170  3860  2000 
```
