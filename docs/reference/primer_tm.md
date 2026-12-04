# Melting temperature of PCR primers

Computes the melting temperature (Tm) of each primer bound to its exact
complement with the nearest-neighbour model of SantaLucia (1998). Salt
is corrected with the entropy term of SantaLucia (1998), using the
sodium equivalent of von Ahsen et al. (2001) for magnesium:
\\\[Na^+\]\_{eq} = \[Na^+\] + 120 \sqrt{\[Mg^{2+}\] - \[dNTP\]}\\ (mM).
The defaults are typical PCR conditions.

## Usage

``` r
primer_tm(primers, na = 50, mg = 1.5, dntp = 0.2, primer_conc = 250)
```

## Arguments

- primers:

  Character vector of primer sequences (A, C, G, T). Primers with other
  characters get `NA`.

- na:

  Monovalent cation (Na+/K+) concentration, mM. Default 50.

- mg:

  Mg2+ concentration, mM. Default 1.5.

- dntp:

  Total dNTP concentration, mM. Default 0.2.

- primer_conc:

  Primer concentration, nM. Default 250.

## Value

A numeric vector of Tm values in degrees Celsius.

## References

SantaLucia J Jr (1998). A unified view of polymer, dumbbell, and
oligonucleotide DNA nearest-neighbor thermodynamics. *PNAS*
95(4):1460-1465.
[doi:10.1073/pnas.95.4.1460](https://doi.org/10.1073/pnas.95.4.1460)

von Ahsen N, Wittwer CT, Schutz E (2001). Oligonucleotide melting
temperatures under PCR conditions. *Clin Chem* 47(11):1956-1961.

## Examples

``` r
primer_tm(c("TTACGGTCGCGGTTCGGGGTC", "TTATTAGAGGGTGGGGTGGATTGT"))
#> [1] 69.80498 63.79312
```
