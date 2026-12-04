# Design bisulfite sequencing (BSP) primers

Designs primers that amplify a bisulfite-converted region regardless of
its methylation, for bisulfite sequencing or pyrosequencing. The primers
contain no CpG site (so methylated and unmethylated copies amplify
equally) and enough non-CpG cytosines to select converted DNA; the
amplicon should contain many CpG sites to measure.

## Usage

``` r
design_bsp_primers(
  sequence,
  target = NULL,
  product_size = c(150, 400),
  primer_length = c(20, 30),
  tm = c(52, 64),
  tm_opt = mean(tm),
  max_tm_diff = 5,
  min_cpg_product = 5,
  min_non_cpg_c = 3,
  max_run = 5,
  n = 5,
  max_dimer_dg = -6,
  max_hairpin_dg = -3,
  na = 50,
  mg = 1.5,
  dntp = 0.2,
  primer_conc = 250
)
```

## Arguments

- sequence:

  A single genomic DNA sequence (not converted), 5' to 3'. Primers are
  designed on the bisulfite-converted form of this strand; to design on
  the other strand, pass the reverse complement.

- target:

  Optional position (1-based) in `sequence` that the amplicon must
  contain, e.g. the CpG measured by an array probe.

- product_size:

  Allowed amplicon length, `c(min, max)`.

- primer_length:

  Allowed primer length, `c(min, max)`.

- tm:

  Allowed primer Tm, `c(min, max)`, degrees C.

- tm_opt:

  Optimal Tm. Default: middle of `tm`.

- max_tm_diff:

  Maximum Tm difference between forward and reverse primer.

- min_cpg_product:

  Minimum CpG sites in the amplicon.

- min_non_cpg_c:

  Minimum non-CpG cytosines per primer.

- max_run:

  Maximum homopolymer length in a primer.

- n:

  Number of primer sets to return.

- max_dimer_dg:

  Most negative free energy (kcal/mol, 37 C) allowed for a duplex that
  includes the 3' end of a primer (self- and cross-dimers). Default -6.

- max_hairpin_dg:

  Most negative free energy (kcal/mol) allowed for a hairpin at the 3'
  end of a primer. Default -3.

- na:

  Monovalent cation (Na+/K+) concentration, mM. Default 50.

- mg:

  Mg2+ concentration, mM. Default 1.5.

- dntp:

  Total dNTP concentration, mM. Default 0.2.

- primer_conc:

  Primer concentration, nM. Default 250.

## Value

A data frame with one row per primer pair, best first: `rank`, `start`,
`end`, `product_size`, `n_cpg_product`, `forward`, `reverse`,
`tm_forward`, `tm_reverse`, `non_cpg_c_forward`, `non_cpg_c_reverse`,
`dimer_dg`, `hairpin_dg` (see
[`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md))
and `penalty`.

## Details

Ranking penalty (lower is better): distance of each Tm from `tm_opt`, Tm
difference within the pair, minus 0.2 per CpG in the amplicon, 0.25 per
non-CpG cytosine in the primers and 0.5 for each primer whose 3' base is
a converted cytosine. Other rules as in
[`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md).

## References

Li LC, Dahiya R (2002). MethPrimer: designing primers for methylation
PCRs. *Bioinformatics* 18(11):1427-1431.
[doi:10.1093/bioinformatics/18.11.1427](https://doi.org/10.1093/bioinformatics/18.11.1427)

## See also

[`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md),
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md),
[`bisulfite_pcr()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_pcr.md).

## Examples

``` r
set.seed(7)
flank <- function(n) paste(sample(c("A", "C", "T", "G"), n, TRUE, c(.3, .2, .3, .2)),
                           collapse = "")
island <- paste(sample(c("CG", "A", "C", "G", "T"), 120, TRUE), collapse = "")
design_bsp_primers(paste0(flank(150), island, flank(150)), n = 2)
#>  [1] rank              start             end               product_size     
#>  [5] n_cpg_product     forward           reverse           tm_forward       
#>  [9] tm_reverse        non_cpg_c_forward non_cpg_c_reverse dimer_dg         
#> [13] hairpin_dg        penalty          
#> <0 rows> (or 0-length row.names)
```
