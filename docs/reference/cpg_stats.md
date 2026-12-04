# CpG statistics of DNA sequences

Counts CpG dinucleotides and computes GC content and the
observed/expected CpG ratio for each sequence:

## Usage

``` r
cpg_stats(sequences)
```

## Arguments

- sequences:

  Character vector of DNA sequences, or a Biostrings
  `DNAString`/`DNAStringSet`. Only A, C, G, T and N are allowed.

## Value

A data frame with one row per sequence: `id` (the names of `sequences`,
or their position), `length`, `n_cpg`, `gc_content` (0-1) and `cpg_oe`
(`NA` when the sequence has no C or no G).

## Details

\$\$CpG\_{o/e} = \frac{n\_{CpG} \times N}{n_C \times n_G}\$\$

where `N` is the number of A, C, G and T bases (ambiguous `N` bases are
left out of `N` and of the GC content). Case is ignored, so soft-masked
sequence works.

## References

Gardiner-Garden M, Frommer M (1987). CpG islands in vertebrate genomes.
*J Mol Biol* 196(2):261-282.
[doi:10.1016/0022-2836(87)90689-9](https://doi.org/10.1016/0022-2836%2887%2990689-9)

## Examples

``` r
cpg_stats(c(island = "CGCGGCGCATCGCGCG", poor = "ATTATAAGCTTAAT"))
#>            id length n_cpg gc_content   cpg_oe
#> island island     16     6  0.8750000 1.959184
#> poor     poor     14     0  0.1428571 0.000000
```
