# Promoter regions of genes

Builds a strand-aware promoter window around each gene's transcription
start site (TSS). The TSS is the 5' end of the gene: `start` on the `+`
strand, `end` on the `-` strand. The window covers `upstream` bases
before the TSS and `downstream` bases from the TSS onwards (the TSS
itself counts as downstream), so its width is `upstream + downstream`.

## Usage

``` r
gene_promoters(genes, upstream = 1500, downstream = 500, ignore_case = TRUE)
```

## Arguments

- genes:

  Character vector of HGNC symbols (e.g. `"TP53"`) and/or Ensembl gene
  IDs (e.g. `"ENSG00000141510"`). Duplicates, empty strings and `NA` are
  dropped.

- upstream:

  Bases upstream (5') of the TSS. Default 1500.

- downstream:

  Bases downstream (3') of the TSS, including the TSS. Default 500.

- ignore_case:

  Match symbols regardless of case (default `TRUE`), so `"tp53"` finds
  TP53. Ensembl IDs always match regardless of case.

## Value

The data frame from
[`gene_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_info.md)
(genes that matched) with three extra columns: `tss`, `promoter_start`
and `promoter_end` (GRCh38, 1-based, inclusive,
`promoter_start <= promoter_end`).

## Details

The gene-level TSS is the most 5' transcript start of the gene. Genes
with several alternative promoters are represented by that one site
only.

## Examples

``` r
# TP53 is on the minus strand: the window extends to the right of its end
gene_promoters("TP53")
#>   query ensembl_gene_id hgnc_symbol chromosome   start     end strand
#> 1  TP53 ENSG00000141510        TP53      chr17 7661779 7687546      -
#>     gene_biotype     tss promoter_start promoter_end
#> 1 protein_coding 7687546        7687047      7689046
gene_promoters(c("GAPDH", "TP53"), upstream = 1000, downstream = 200)
#>   query ensembl_gene_id hgnc_symbol chromosome   start     end strand
#> 1 GAPDH ENSG00000111640       GAPDH      chr12 6534512 6538374      +
#> 2  TP53 ENSG00000141510        TP53      chr17 7661779 7687546      -
#>     gene_biotype     tss promoter_start promoter_end
#> 1 protein_coding 6534512        6533512      6534711
#> 2 protein_coding 7687546        7687347      7688546
```
