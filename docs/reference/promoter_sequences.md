# Promoter DNA sequences

Reads the promoter sequence of each gene from the human reference genome
(`BSgenome.Hsapiens.UCSC.hg38`, or the UCSC Genome Browser API when that
package is not installed). Sequences on the `-` strand are
reverse-complemented, so every sequence reads 5' to 3' in the direction
of transcription and ends `downstream` bases after the TSS.

## Usage

``` r
promoter_sequences(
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

A named character vector of upper-case DNA sequences, one per matched
gene. Names are the HGNC symbol (or Ensembl ID when the gene has no
symbol).

## Examples

``` r
seq <- promoter_sequences("TP53", upstream = 100, downstream = 20)
seq
#>                                                                                                                       TP53 
#> "CAACTCCATTTCCTTTGCTTCCTCCGGCAGGCGGATTACTTGCCCTTACTTGTCATGGCGACTGTCCAGCTTTGTGCCAGGAGCCTCGCAGGGGTTGATGGGATTGGGGTTTTCCCCTCC" 
cpg_stats(seq)
#>        id length n_cpg gc_content    cpg_oe
#> TP53 TP53    120     4  0.5666667 0.4166667
```
