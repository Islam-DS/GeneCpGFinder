# Information about the bundled gene table

Reports the genome build, Ensembl release and size of
[genes_hg38](https://islam-ds.github.io/GeneCpGFinder/reference/genes_hg38.md).

## Usage

``` r
database_info()
```

## Value

An object of class `gcf_database_info` (a list) with elements
`genome_build`, `ensembl_release`, `created`, `n_genes`,
`n_with_symbol`, `chromosomes` and `biotypes` (gene counts per biotype).
It prints a short summary.

## Examples

``` r
database_info()
#> GeneCpGFinder gene table
#>   Genome build:    GRCh38/hg38
#>   Ensembl release: 113 (table built 2026-11-24)
#>   Genes:           78,724 (41,269 with an HGNC symbol)
#>   Chromosomes:     25 (chr1-chr22, chrX, chrY, chrM)
#>   Top biotypes:    lncRNA (34,914), protein_coding (20,092), processed_pseudogene (9,488), misc_RNA (2,208), unprocessed_pseudogene (1,957)
database_info()$n_genes
#> [1] 78724
```
