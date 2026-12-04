# Look up genes by symbol or Ensembl ID

Finds genes in the bundled GRCh38 table
([genes_hg38](https://islam-ds.github.io/GeneCpGFinder/reference/genes_hg38.md))
and returns their coordinates, strand and biotype. Works offline.
Accepts any mix of HGNC symbols and Ensembl gene IDs (a version suffix
such as `.17` is ignored).

## Usage

``` r
gene_info(genes, ignore_case = TRUE, keep_missing = FALSE)
```

## Arguments

- genes:

  Character vector of HGNC symbols (e.g. `"TP53"`) and/or Ensembl gene
  IDs (e.g. `"ENSG00000141510"`). Duplicates, empty strings and `NA` are
  dropped.

- ignore_case:

  Match symbols regardless of case (default `TRUE`), so `"tp53"` finds
  TP53. Ensembl IDs always match regardless of case.

- keep_missing:

  If `TRUE`, a query that matches nothing still gets a row, with `NA` in
  every gene column. Default `FALSE`.

## Value

A data frame with a `query` column followed by the columns of
[genes_hg38](https://islam-ds.github.io/GeneCpGFinder/reference/genes_hg38.md).
A query usually matches one gene; a few symbols belong to more than one
Ensembl gene and return several rows. Queries that match nothing are
reported in a single warning.

## See also

[`genes_in_region()`](https://islam-ds.github.io/GeneCpGFinder/reference/genes_in_region.md),
[`gene_promoters()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_promoters.md)

## Examples

``` r
gene_info("TP53")
#>   query ensembl_gene_id hgnc_symbol chromosome   start     end strand
#> 1  TP53 ENSG00000141510        TP53      chr17 7661779 7687546      -
#>     gene_biotype
#> 1 protein_coding
gene_info(c("brca1", "ENSG00000133703", "EGFR"))
#>             query ensembl_gene_id hgnc_symbol chromosome    start      end
#> 1           brca1 ENSG00000012048       BRCA1      chr17 43044295 43170245
#> 2 ENSG00000133703 ENSG00000133703        KRAS      chr12 25205246 25250936
#> 3            EGFR ENSG00000146648        EGFR       chr7 55019017 55211628
#>   strand   gene_biotype
#> 1      - protein_coding
#> 2      - protein_coding
#> 3      + protein_coding

# Unknown names give a warning, not an error
gene_info(c("TP53", "NOT_A_GENE"), keep_missing = TRUE)
#> Warning: 1 of 2 queries matched no gene: NOT_A_GENE
#>        query ensembl_gene_id hgnc_symbol chromosome   start     end strand
#> 1       TP53 ENSG00000141510        TP53      chr17 7661779 7687546      -
#> 2 NOT_A_GENE            <NA>        <NA>       <NA>      NA      NA   <NA>
#>     gene_biotype
#> 1 protein_coding
#> 2           <NA>
```
