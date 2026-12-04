# In-silico bisulfite conversion

Converts DNA the way sodium bisulfite treatment followed by PCR does:
unmethylated cytosines become thymines, methylated cytosines stay
cytosines. With `methylated = TRUE` every CpG cytosine is assumed
methylated (and kept) and every other cytosine is converted; with
`methylated = FALSE` every cytosine is converted.

## Usage

``` r
bisulfite_convert(sequences, methylated = TRUE, strand = c("plus", "minus"))
```

## Arguments

- sequences:

  Character vector of DNA sequences (A, C, G, T, N), or a Biostrings
  `DNAString`/`DNAStringSet`.

- methylated:

  `TRUE` (default) to keep CpG cytosines, `FALSE` to convert all
  cytosines.

- strand:

  `"plus"` (default) to convert `sequences` as given, `"minus"` to
  convert their reverse complement.

## Value

A character vector of converted sequences, named like `sequences`.

## Details

The two strands of DNA are no longer complementary after conversion, so
each strand gives its own template. `strand = "minus"` converts the
reverse complement of `sequences`, i.e. the other genomic strand, read
5' to 3'.

A C at the very end of a sequence has no known next base and is treated
as a non-CpG cytosine.

## References

Frommer M, McDonald LE, Millar DS, et al. (1992). A genomic sequencing
protocol that yields a positive display of 5-methylcytosine residues in
individual DNA strands. *PNAS* 89(5):1827-1831.
[doi:10.1073/pnas.89.5.1827](https://doi.org/10.1073/pnas.89.5.1827)

## Examples

``` r
bisulfite_convert("ACGTCCGA")                      # "ACGTTCGA"
#> [1] "ACGTTCGA"
bisulfite_convert("ACGTCCGA", methylated = FALSE)  # "ATGTTTGA"
#> [1] "ATGTTTGA"
bisulfite_convert("ACGTCCGA", strand = "minus")    # other strand
#> [1] "TCGGACGT"
```
