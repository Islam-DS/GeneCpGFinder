# Design methylation-specific PCR (MSP) primers

Designs primer sets for methylation-specific PCR (Herman et al. 1996) on
the bisulfite-converted `sequence`. Each set has a pair for methylated
DNA (`m_forward`, `m_reverse`) and a pair for unmethylated DNA
(`u_forward`, `u_reverse`) that cover the same CpG sites.

## Usage

``` r
design_msp_primers(
  sequence,
  target = NULL,
  product_size = c(80, 200),
  primer_length = c(20, 30),
  tm = c(52, 64),
  tm_opt = mean(tm),
  max_tm_diff = 5,
  min_cpg = 2,
  min_non_cpg_c = 2,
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

- min_cpg:

  Minimum CpG sites per primer.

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

A data frame with one row per primer set, best first: `rank`, `start`,
`end` (amplicon of the methylated pair, positions in `sequence`),
`product_size`, `n_cpg_product`, the four primers, their Tm values
(`m_tm_forward`, ...), `u_product_size`, `cpg_forward`, `cpg_reverse`,
`non_cpg_c_forward`, `non_cpg_c_reverse`, `dimer_dg` and `hairpin_dg`
(most stable 3'-end dimer and hairpin of the methylated pair, kcal/mol;
0 = none) and `penalty`. Zero rows when no primer set meets the rules;
relaxing `tm`, `product_size` or `min_cpg` usually helps.

## Details

Design rules, following common MSP practice (Herman et al. 1996; Li and
Dahiya 2002):

- the 3' end of each methylated primer sits on a CpG, which gives the
  strongest discrimination between methylated and unmethylated
  templates;

- each primer covers at least `min_cpg` CpG sites;

- each primer contains at least `min_non_cpg_c` non-CpG cytosines, so it
  only amplifies bisulfite-converted DNA;

- Tm (see
  [`primer_tm()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_tm.md))
  within `tm`, forward and reverse within `max_tm_diff` of each other;

- no homopolymer longer than `max_run`;

- no stable primer-dimer: the most stable duplex that the 3' end of
  either primer can form with either primer (nearest-neighbour free
  energy at 37 C, SantaLucia 1998) is above `max_dimer_dg`, and no
  3'-end hairpin is more stable than `max_hairpin_dg`.

The unmethylated primers share the 3' end of their methylated partners
and are extended at the 5' end (up to 6 bases) to bring their Tm close
to that of the methylated primer, since converting cytosines to thymines
lowers Tm.

Candidates are ranked by a penalty (lower is better) that adds the
distance of each Tm from `tm_opt` and the Tm difference within the pair,
and rewards CpG sites in the primers. Near-duplicate sets (both 3' ends
within 10 bases of a better set) are dropped.

## References

Herman JG, Graff JR, Myohanen S, Nelkin BD, Baylin SB (1996).
Methylation-specific PCR: a novel PCR assay for methylation status of
CpG islands. *PNAS* 93(18):9821-9826.
[doi:10.1073/pnas.93.18.9821](https://doi.org/10.1073/pnas.93.18.9821)

Li LC, Dahiya R (2002). MethPrimer: designing primers for methylation
PCRs. *Bioinformatics* 18(11):1427-1431.
[doi:10.1093/bioinformatics/18.11.1427](https://doi.org/10.1093/bioinformatics/18.11.1427)

## See also

[`design_bsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_bsp_primers.md),
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
to go from a gene and cancer type to primers,
[`bisulfite_pcr()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_pcr.md)
to check primers.

## Examples

``` r
set.seed(42)
flank <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
island <- paste(sample(c("CG", "A", "C", "G", "T", "CCG", "TCG"), 150, TRUE),
                collapse = "")
design_msp_primers(paste0(flank(100), island, flank(100)), n = 2)
#>   rank start end product_size n_cpg_product                      m_forward
#> 1    1    76 188          113            22     GAAATAGTTGAATAAATCGTGTGAAC
#> 2    2    32 188          157            24 TGATTTTCGTGTATTATAAAGTTTTAAGTC
#>              m_reverse                           u_forward
#> 1 CGATTACGCGAATTCACATC        TTGAAATAGTTGAATAAATTGTGTGAAT
#> 2 CGATTACGCGAATTCACATC TTTTATGATTTTTGTGTATTATAAAGTTTTAAGTT
#>                   u_reverse m_tm_forward m_tm_reverse u_tm_forward u_tm_reverse
#> 1 CTCAACAATTACACAAATTCACATC         58.2         58.2         57.9         58.2
#> 2 CTCAACAATTACACAAATTCACATC         58.5         58.2         58.5         58.2
#>   u_product_size cpg_forward cpg_reverse non_cpg_c_forward non_cpg_c_reverse
#> 1            120           2           4                 2                 2
#> 2            167           2           4                10                 2
#>   dimer_dg hairpin_dg penalty
#> 1     -0.5          0   -2.61
#> 2     -0.2          0   -2.08
```
