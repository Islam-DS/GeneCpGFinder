# List genes in a genomic region

Returns every gene in
[genes_hg38](https://islam-ds.github.io/GeneCpGFinder/reference/genes_hg38.md)
that overlaps the interval `chromosome:start-end` (GRCh38, 1-based,
inclusive).

## Usage

``` r
genes_in_region(chromosome, start, end, biotype = NULL)
```

## Arguments

- chromosome:

  Chromosome name, with or without the `"chr"` prefix: `"chr17"`,
  `"17"`, `"X"`, `"MT"`.

- start, end:

  Interval bounds (1-based, inclusive).

- biotype:

  Optional character vector of biotypes to keep, e.g.
  `"protein_coding"`.

## Value

A data frame with the columns of
[genes_hg38](https://islam-ds.github.io/GeneCpGFinder/reference/genes_hg38.md),
ordered by start.

## Examples

``` r
# Genes around TP53
genes_in_region("chr17", 7650000, 7700000)
#>   ensembl_gene_id hgnc_symbol chromosome   start     end strand   gene_biotype
#> 1 ENSG00000129244      ATP1B2      chr17 7646627 7657770      + protein_coding
#> 2 ENSG00000141510        TP53      chr17 7661779 7687546      - protein_coding
#> 3 ENSG00000141499      WRAP53      chr17 7686071 7703502      + protein_coding
genes_in_region("17", 7650000, 7700000, biotype = "protein_coding")
#>   ensembl_gene_id hgnc_symbol chromosome   start     end strand   gene_biotype
#> 1 ENSG00000129244      ATP1B2      chr17 7646627 7657770      + protein_coding
#> 2 ENSG00000141510        TP53      chr17 7661779 7687546      - protein_coding
#> 3 ENSG00000141499      WRAP53      chr17 7686071 7703502      + protein_coding
```
