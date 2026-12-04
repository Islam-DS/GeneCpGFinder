# In-silico bisulfite PCR

Checks where a primer pair binds on the four bisulfite-converted
templates of a sequence (both strands, fully methylated and fully
unmethylated) and which product it would amplify. Use it to check
published primers, or primers from other tools, against a region.

## Usage

``` r
bisulfite_pcr(forward, reverse, sequence, max_mismatch = 2, max_product = 2000)
```

## Arguments

- forward, reverse:

  Primer sequences, 5' to 3'.

- sequence:

  The genomic (unconverted) sequence of the region.

- max_mismatch:

  Maximum mismatches per primer. Default 2.

- max_product:

  Longest product considered. Default 2000.

## Value

A data frame with one row per template: `strand`, `template`
(`"methylated"` or `"unmethylated"`), `product_size` (`NA` when nothing
amplifies), `start` and `end` (product on the plus strand of
`sequence`), `mismatch_forward`, `mismatch_reverse`.

## Details

A product is reported when the forward primer matches a template and the
reverse complement of the reverse primer matches the same template
downstream, each with at most `max_mismatch` mismatches. IUPAC codes in
primers (e.g. `Y` for C/T) are allowed. When several products are
possible, the one with fewest mismatches (then the shortest) is shown.

## Examples

``` r
region <- "TTGACGCGTTAGCGATCGATTTCAGCCGCGTACGATCGTTAGGACGTCGTCAATCGCGTTCAGT"
f <- "TTGACGCGTTAGCGATCGAT"                       # methylated, plus strand
r <- "ACTAAACGCGATTAACGACGACG"                    # reverse
bisulfite_pcr(f, r, region)
#>   strand     template product_size start end mismatch_forward mismatch_reverse
#> 1   plus   methylated           64     1  64                0                2
#> 2   plus unmethylated           NA    NA  NA               NA               NA
#> 3  minus   methylated           NA    NA  NA               NA               NA
#> 4  minus unmethylated           NA    NA  NA               NA               NA
```
