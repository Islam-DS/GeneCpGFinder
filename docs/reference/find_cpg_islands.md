# Find CpG islands in a DNA sequence

Scans a sequence with a sliding window and reports CpG islands using the
Gardiner-Garden and Frommer (1987) criteria: length at least 200 bp, GC
content at least 50% and observed/expected CpG ratio at least 0.6.

## Usage

``` r
find_cpg_islands(
  sequence,
  min_length = 200,
  min_gc = 0.5,
  min_oe = 0.6,
  window = 200
)
```

## Arguments

- sequence:

  A single DNA sequence (character string or `DNAString`).

- min_length:

  Minimum island length in bases. Default 200.

- min_gc:

  Minimum GC content (0-1). Default 0.5.

- min_oe:

  Minimum observed/expected CpG ratio. Default 0.6.

- window:

  Width of the sliding window in bases. Default 200.

## Value

A data frame with one row per island: `start`, `end` (1-based positions
in `sequence`), `length`, `n_cpg`, `gc_content` and `cpg_oe`. Zero rows
when there is no island.

## Details

Algorithm: every window that meets the GC and o/e thresholds is marked;
overlapping or touching windows are merged into one region; each region
is trimmed so it starts at its first CpG and ends at its last CpG (a
window that only partly covers a CpG-rich stretch would otherwise drag
the edges into the flanking sequence); finally each region is re-checked
against all three thresholds as a whole.

## References

Gardiner-Garden M, Frommer M (1987). CpG islands in vertebrate genomes.
*J Mol Biol* 196(2):261-282.
[doi:10.1016/0022-2836(87)90689-9](https://doi.org/10.1016/0022-2836%2887%2990689-9)

## Examples

``` r
set.seed(1)
at_rich <- paste(sample(c("A", "T"), 300, replace = TRUE), collapse = "")
cg_rich <- paste(rep("CGGCGCAT", 40), collapse = "")
find_cpg_islands(paste0(at_rich, cg_rich, at_rich))
#>   start end length n_cpg gc_content  cpg_oe
#> 1   301 617    317    80  0.7539432 1.77591
```
