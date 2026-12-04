# Illumina methylation array probes for genes

Lists the CpG probes of the Illumina HumanMethylation450 (450K) or
MethylationEPIC array that Illumina annotates to each gene, with the
gene region (TSS1500, TSS200, 5'UTR, 1stExon, Body, 3'UTR, ...) and the
probe's position relative to a CpG island (Island, N/S_Shore, N/S_Shelf,
OpenSea).

## Usage

``` r
gene_probes(
  genes,
  array = c("450k", "EPIC"),
  region = NULL,
  ignore_case = TRUE
)
```

## Arguments

- genes:

  Character vector of gene symbols.

- array:

  `"450k"` (default) or `"EPIC"`.

- region:

  Optional character vector of gene regions to keep, e.g.
  `c("TSS200", "TSS1500")` for promoter probes.

- ignore_case:

  Match gene symbols regardless of case. Default `TRUE`.

## Value

A data frame with one row per probe-gene-region combination: `probe_id`,
`gene`, `gene_region`, `chromosome`, `position`, `strand`,
`relation_to_island`, `island` (island coordinates, or `NA`) and
`genome_build` (`"hg19"`). Genes without probes are reported in a
warning.

## Details

**Coordinates are hg19 (GRCh37)**, as in Illumina's annotation, unlike
the rest of this package (hg38). Gene names come from the UCSC RefGene
field of the annotation, which can lag behind current HGNC symbols.

Reads `IlluminaHumanMethylation450kanno.ilmn12.hg19` (450K) or
`IlluminaHumanMethylationEPICanno.ilm10b4.hg19` (EPIC) from
Bioconductor. Without the 450K package, the same annotation is
downloaded once (about 10 MB) like the TCGA evidence. The annotation is
parsed once per session and then cached.

## Examples

``` r
probes <- gene_probes("MLH1", region = c("TSS200", "TSS1500"))
#> Reading the 450k annotation (once per session, a few seconds)...
head(probes)
#>     probe_id gene gene_region chromosome position strand relation_to_island
#> 1 cg02103401 MLH1     TSS1500       chr3 37033373      -            N_Shore
#> 2 cg24607398 MLH1     TSS1500       chr3 37033625      -            N_Shore
#> 3 cg10990993 MLH1     TSS1500       chr3 37033632      -            N_Shore
#> 4 cg04726821 MLH1     TSS1500       chr3 37033791      +            N_Shore
#> 5 cg11291081 MLH1     TSS1500       chr3 37033894      +            N_Shore
#> 6 cg05670953 MLH1     TSS1500       chr3 37033903      +            N_Shore
#>                   island genome_build
#> 1 chr3:37034228-37035356         hg19
#> 2 chr3:37034228-37035356         hg19
#> 3 chr3:37034228-37035356         hg19
#> 4 chr3:37034228-37035356         hg19
#> 5 chr3:37034228-37035356         hg19
#> 6 chr3:37034228-37035356         hg19
table(probes$relation_to_island)
#> 
#>  Island N_Shore 
#>      35      13 
```
