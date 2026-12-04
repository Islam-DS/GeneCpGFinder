# Design quantitative MSP (MethyLight) primers and probe

Designs methylation-specific primers plus a TaqMan hydrolysis probe for
real-time quantitative MSP (qMSP / MethyLight; Eads et al. 2000).
Primers and probe all target the methylated, bisulfite-converted
sequence and cover CpG sites, so only methylated DNA is detected.

## Usage

``` r
design_qmsp_primers(
  sequence,
  target = NULL,
  product_size = c(70, 150),
  primer_length = c(18, 30),
  tm = c(55, 65),
  tm_opt = mean(tm),
  max_tm_diff = 4,
  min_cpg = 2,
  min_non_cpg_c = 2,
  probe_length = c(18, 32),
  probe_tm_offset = c(6, 12),
  probe_min_cpg = 2,
  max_run = 5,
  n = 5,
  max_dimer_dg = -6,
  max_hairpin_dg = -3,
  na = 50,
  mg = 3,
  dntp = 0.8,
  primer_conc = 600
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

  Allowed amplicon length. Short amplicons (70-150 bp) suit real-time
  PCR and degraded DNA such as plasma cfDNA.

- primer_length:

  Allowed primer length, `c(min, max)`.

- tm:

  Allowed primer Tm, `c(min, max)`, degrees C.

- tm_opt:

  Optimal Tm. Default: middle of `tm`.

- max_tm_diff:

  Maximum Tm difference between forward and reverse primer.

- min_cpg:

  Minimum CpG sites per primer. Default 2, so that a single mismatch
  cannot let a primer anneal to unmethylated DNA.

- min_non_cpg_c:

  Minimum non-CpG cytosines per primer.

- probe_length:

  Allowed probe length, `c(min, max)`.

- probe_tm_offset:

  Probe Tm minus mean primer Tm, `c(min, max)`.

- probe_min_cpg:

  Minimum CpG sites in the probe.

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

A data frame with one row per assay, best first: `rank`, `start`, `end`,
`product_size`, `n_cpg_product`, `forward`, `reverse`, `probe` (5' to
3', same strand as `forward`), `tm_forward`, `tm_reverse`, `tm_probe`,
`cpg_forward`, `cpg_reverse`, `cpg_probe`, `probe_start`, `dimer_dg`,
`hairpin_dg` (see
[`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md))
and `penalty`.

## Details

Rules in addition to those of
[`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md)
(applied to the methylated primers):

- the probe lies between the primers, on the same strand as the forward
  primer, and does not start with G at its 5' end (G quenches the
  reporter dye);

- the probe covers at least `probe_min_cpg` complete CpG sites;

- probe Tm is `probe_tm_offset` degrees above the mean primer Tm.

Normalise qMSP results to a reference assay that does not contain CpGs
(e.g. ACTB or ALU in bisulfite-converted DNA).

## References

Eads CA, Danenberg KD, Kawakami K, et al. (2000). MethyLight: a
high-throughput assay to measure DNA methylation. *Nucleic Acids Res*
28(8):E32.
[doi:10.1093/nar/28.8.e32](https://doi.org/10.1093/nar/28.8.e32)

## See also

[`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md),
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
with `type = "qMSP"`.

## Examples

``` r
set.seed(42)
flank <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
island <- paste(sample(c("CG", "A", "C", "G", "T", "CCG", "TCG"), 150, TRUE),
                collapse = "")
design_qmsp_primers(paste0(flank(100), island, flank(100)), n = 2)
#>   rank start end product_size n_cpg_product            forward
#> 1    1   187 320          134            33 CGTCGAGTTCGTATCGTC
#> 2    2   224 320           97            24 CGTTTTGTCGTGTCGAAC
#>              reverse                  probe tm_forward tm_reverse tm_probe
#> 1 AACGACGACGTTATCGAC CGTTCGTCGATTCGTCGCGTTC       60.4       60.3     69.4
#> 2 AACGACGACGTTATCGAC  CGTCGATTCGTCGCGTTCGTC       60.1       60.3     69.2
#>   cpg_forward cpg_reverse cpg_probe probe_start dimer_dg hairpin_dg penalty
#> 1           5           5         6         278     -4.2          0   -7.12
#> 2           4           5         6         282     -4.2          0   -6.92
```
