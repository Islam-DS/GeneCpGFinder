# A small set of well-known cancer genes

Ten frequently studied cancer driver genes, handy for examples and quick
tests. This is an illustrative list, not a curated census; for that, see
the COSMIC Cancer Gene Census.

## Usage

``` r
get_cancer_genes()
```

## Value

Character vector of HGNC symbols.

## Examples

``` r
get_cancer_genes()
#>  [1] "TP53"   "BRCA1"  "BRCA2"  "EGFR"   "KRAS"   "MYC"    "PTEN"   "PIK3CA"
#>  [9] "ALK"    "BRAF"  
gene_info(get_cancer_genes())
#>     query ensembl_gene_id hgnc_symbol chromosome     start       end strand
#> 1    TP53 ENSG00000141510        TP53      chr17   7661779   7687546      -
#> 2   BRCA1 ENSG00000012048       BRCA1      chr17  43044295  43170245      -
#> 3   BRCA2 ENSG00000139618       BRCA2      chr13  32315086  32400268      +
#> 4    EGFR ENSG00000146648        EGFR       chr7  55019017  55211628      +
#> 5    KRAS ENSG00000133703        KRAS      chr12  25205246  25250936      -
#> 6     MYC ENSG00000136997         MYC       chr8 127735434 127742951      +
#> 7    PTEN ENSG00000171862        PTEN      chr10  87862638  87971930      +
#> 8  PIK3CA ENSG00000121879      PIK3CA       chr3 179148114 179240093      +
#> 9     ALK ENSG00000171094         ALK       chr2  29192774  29921586      -
#> 10   BRAF ENSG00000157764        BRAF       chr7 140719327 140924929      -
#>      gene_biotype
#> 1  protein_coding
#> 2  protein_coding
#> 3  protein_coding
#> 4  protein_coding
#> 5  protein_coding
#> 6  protein_coding
#> 7  protein_coding
#> 8  protein_coding
#> 9  protein_coding
#> 10 protein_coding
```
