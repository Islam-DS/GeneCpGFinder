# Classify promoters by CpG content

Assigns each sequence to one of the three promoter classes of Weber et
al. (2007), based on sliding windows of 500 bp:

- `"HCP"` (high-CpG): some window has GC content \>= 0.55 **and** CpG
  o/e \>= 0.75.

- `"LCP"` (low-CpG): no window has CpG o/e \>= 0.48.

- `"ICP"` (intermediate): everything else.

## Usage

``` r
classify_promoter(
  sequences,
  window = 500,
  hcp_gc = 0.55,
  hcp_oe = 0.75,
  lcp_oe = 0.48
)
```

## Arguments

- sequences:

  Character vector of DNA sequences (or a `DNAStringSet`), typically
  from
  [`promoter_sequences()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_sequences.md).

- window:

  Window width in bases. Default 500.

- hcp_gc, hcp_oe:

  GC and o/e thresholds for HCP.

- lcp_oe:

  o/e threshold below which (in every window) a promoter is LCP.

## Value

A character vector of `"HCP"`, `"ICP"` or `"LCP"`, named like
`sequences`. `NA` for an empty sequence.

## Details

A sequence shorter than `window` is scored as a single window.

## References

Weber M, Hellmann I, Stadler MB, et al. (2007). Distribution, silencing
potential and evolutionary impact of promoter DNA methylation in the
human genome. *Nat Genet* 39(4):457-466.
[doi:10.1038/ng1990](https://doi.org/10.1038/ng1990)

## Examples

``` r
classify_promoter(c(
  cpg_rich = paste(rep("CGGCGCAT", 70), collapse = ""),
  cpg_poor = paste(rep("ATGCATTA", 70), collapse = "")
))
#> cpg_rich cpg_poor 
#>    "HCP"    "LCP" 
```
