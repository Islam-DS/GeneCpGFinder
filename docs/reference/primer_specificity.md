# Genome-wide specificity of bisulfite primers

Searches the whole bisulfite-converted human genome (hg38, both strands)
for every site where a primer pair could amplify, like an in-silico PCR.
A pair is specific when it gives exactly one strong product (at most 3
mismatches over both primers): the intended one. Weaker products are
still listed.

## Usage

``` r
primer_specificity(
  forward,
  reverse,
  genome = NULL,
  anchor = 15,
  max_mismatch = 3,
  max_product = 2000,
  chromosomes = NULL
)
```

## Arguments

- forward, reverse:

  Character vectors of primer pairs, 5' to 3'. The degenerate codes `Y`
  (forward) and `R` (reverse) are accepted.

- genome:

  A `BSgenome` for hg38, or `NULL` for `BSgenome.Hsapiens.UCSC.hg38`.

- anchor:

  Number of 3'-terminal bases that must match exactly. Default 15.

- max_mismatch:

  Maximum mismatches over the whole primer. Default 3.

- max_product:

  Longest product considered, bp. Default 2000.

- chromosomes:

  Chromosomes to search. Default: chr1-22, X and Y.

## Value

A data frame with one row per pair: `pair`, `forward`, `reverse`,
`n_products` (`NA` for repetitive primers whose 3' end has more than
100,000 candidate sites), `n_strong_products` (at most 3 mismatches),
`specific` (`TRUE` when exactly one strong product), `n_forward_sites`,
`n_reverse_sites` and `products` (a short text summary, best matches
first). Full product coordinates (hg38) are in the `products` attribute.

## Details

Method (similar in spirit to BiSearch, Tusnady et al. 2005):

- both genomic strands are converted in silico assuming no methylation
  (all C to T). Cytosines in the primers are also read as T, so CpG
  positions match whether or not the off-target site is methylated;

- candidate binding sites are found by exact matching of the 3'-terminal
  `anchor` bases of each primer (a 3' mismatch blocks extension), for
  all primers at once with an Aho-Corasick dictionary;

- a site is kept if the whole primer has at most `max_mismatch`
  mismatches;

- a product is any forward site followed, on the same converted strand
  and within `max_product` bases, by a reverse site.

Products primed by the same primer at both ends are not considered.
Reading and converting the genome takes about one to two minutes, the
same for one pair or a thousand, so check many pairs in one call.

## References

Tusnady GE, Simon I, Varadi A, Aranyi T (2005). BiSearch: primer-design
and search tool for PCR on bisulfite-treated genomes. *Nucleic Acids
Res* 33(1):e9.
[doi:10.1093/nar/gni012](https://doi.org/10.1093/nar/gni012)

## See also

[`bisulfite_pcr()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_pcr.md)
for a single region,
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md).

## Examples

``` r
if (interactive()) {
primer_specificity("TTCGGGGTGTAGCGGTCGTC", "GCCCCAATACTAAATCACGACG")
}
```
