# Convert results to GRanges

Converts the tables returned by GeneCpGFinder into Bioconductor
`GRanges` objects, for use with other genomics packages (overlaps with
peaks, export to BED, genome browsers):

## Usage

``` r
as_granges(x, build = c("hg19", "hg38"))
```

## Arguments

- x:

  A data frame returned by one of the functions above.

- build:

  For probe tables: `"hg19"` (default, Illumina coordinates) or
  `"hg38"`.

## Value

A `GRanges` object.

## Details

- primer tables from
  [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md):
  one range per amplicon (hg38), strand `+` or `-` for the converted
  strand the primers amplify;

- probe and marker tables
  ([`gene_probes()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_probes.md),
  [`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md),
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md),
  [`blood_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/blood_methylation.md)):
  one range per probe CpG (2 bases), in hg19 as annotated by Illumina,
  or in hg38 with `build = "hg38"` (positions from the package's probe
  table);

- gene tables
  ([`gene_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_info.md),
  [`gene_promoters()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_promoters.md)):
  one range per gene, or per promoter when the promoter columns are
  present (hg38).

All other columns become metadata columns.

## Examples

``` r
as_granges(gene_promoters(c("GSTP1", "MLH1")))
#> GRanges object with 2 ranges and 7 metadata columns:
#>       seqnames            ranges strand |       query ensembl_gene_id
#>          <Rle>         <IRanges>  <Rle> | <character>     <character>
#>   [1]    chr11 67582242-67584241      + |       GSTP1 ENSG00000084207
#>   [2]     chr3 36991726-36993725      + |        MLH1 ENSG00000076242
#>       hgnc_symbol     start       end   gene_biotype       tss
#>       <character> <integer> <integer>    <character> <integer>
#>   [1]       GSTP1  67583742  67586656 protein_coding  67583742
#>   [2]        MLH1  36993226  37050896 protein_coding  36993226
#>   -------
#>   seqinfo: 2 sequences from hg38 genome; no seqlengths
```
