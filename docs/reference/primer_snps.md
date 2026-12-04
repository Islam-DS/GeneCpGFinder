# Common SNPs under primers

Looks up common single-nucleotide polymorphisms (dbSNP 155 "common"
variants, via the UCSC Genome Browser API) that fall under the primers
(and qMSP probe) of
[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md).
A SNP under a primer can stop the primer from binding in people who
carry the other allele, and one within the 5 bases at the primer's 3'
end is the most harmful. SNPs that remove a CpG also change the
methylation readout.

## Usage

``` r
primer_snps(x, maf = 0.01, three_prime = 5)
```

## Arguments

- x:

  A primer table from
  [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
  (columns `chromosome`, `strand`, `amplicon_start`, `amplicon_end` and
  the primer sequences).

- maf:

  Minimum minor allele frequency, in any population reported by dbSNP,
  for a SNP to count. Default 0.01.

- three_prime:

  Number of 3'-terminal bases where a SNP makes the primer unsafe.
  Default 5.

## Value

`x` with extra columns: one `snps_<primer>` column per primer (e.g.
`snps_m_forward`) listing SNPs as `rsID(MAF, distance from the 3' end)`,
`n_snps` (SNPs under any primer or probe), `snp_3prime` (`TRUE` when a
SNP lies within `three_prime` bases of a primer's 3' end) and `snp_ok`
(`TRUE` when no SNP is under a primer's 3' end).

## Details

Needs an internet connection.

## References

Sherry ST, Ward MH, Kholodov M, et al. (2001). dbSNP: the NCBI database
of genetic variation. *Nucleic Acids Res* 29(1):308-311.
[doi:10.1093/nar/29.1.308](https://doi.org/10.1093/nar/29.1.308)

## See also

[`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
with `check_snps = TRUE`.

## Examples

``` r
if (interactive()) {
pr <- marker_primers("GSTP1", cancer = "PRAD")
primer_snps(pr)
}
```
