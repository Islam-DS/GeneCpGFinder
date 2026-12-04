# CpG profile of gene promoters

One call that combines
[`gene_promoters()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_promoters.md),
[`promoter_sequences()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_sequences.md),
[`cpg_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/cpg_stats.md),
[`find_cpg_islands()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_cpg_islands.md)
and
[`classify_promoter()`](https://islam-ds.github.io/GeneCpGFinder/reference/classify_promoter.md):
for each gene it reads the promoter sequence from GRCh38 and reports its
CpG content, number of CpG islands and promoter class.

## Usage

``` r
gene_cpg_profile(
  genes,
  upstream = 1500,
  downstream = 500,
  genome = NULL,
  ignore_case = TRUE
)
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

- genome:

  A `BSgenome` object for GRCh38/hg38 with UCSC chromosome names, or
  `"online"` to read sequences from the UCSC Genome Browser API. `NULL`
  (default) uses `BSgenome.Hsapiens.UCSC.hg38` when installed and the
  UCSC API otherwise.

- ignore_case:

  Match symbols regardless of case (default `TRUE`), so `"tp53"` finds
  TP53. Ensembl IDs always match regardless of case.

## Value

The data frame from
[`gene_promoters()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_promoters.md)
with extra columns `n_cpg`, `gc_content`, `cpg_oe`, `n_cpg_islands` and
`promoter_class` (`"HCP"`, `"ICP"` or `"LCP"`).

## Details

Sequences come from `BSgenome.Hsapiens.UCSC.hg38` when it is installed,
otherwise from the UCSC Genome Browser API (internet needed).

## Examples

``` r
gene_cpg_profile(c("GAPDH", "TP53", "MLH1", "INS"))
#>   query ensembl_gene_id hgnc_symbol chromosome    start      end strand
#> 1 GAPDH ENSG00000111640       GAPDH      chr12  6534512  6538374      +
#> 2  TP53 ENSG00000141510        TP53      chr17  7661779  7687546      -
#> 3  MLH1 ENSG00000076242        MLH1       chr3 36993226 37050896      +
#> 4   INS ENSG00000254647         INS      chr11  2159779  2161221      -
#>     gene_biotype      tss promoter_start promoter_end n_cpg gc_content
#> 1 protein_coding  6534512        6533012      6535011   115     0.6530
#> 2 protein_coding  7687546        7687047      7689046    88     0.5335
#> 3 protein_coding 36993226       36991726     36993725   101     0.5180
#> 4 protein_coding  2161221        2160722      2162721    38     0.6715
#>      cpg_oe n_cpg_islands promoter_class
#> 1 0.5397541             1            HCP
#> 2 0.6188859             1            HCP
#> 3 0.7534530             1            HCP
#> 4 0.1720267             0            LCP
```
