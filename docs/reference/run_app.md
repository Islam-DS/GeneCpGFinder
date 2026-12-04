# Start the GeneCpGFinder web app

Opens a point-and-click interface to the package in the browser: TCGA
methylation of genes across cancers (heatmap, per-probe plots, blood
background, expression), genome-wide marker discovery (blood filter,
cancer-type specificity, pan-cancer view, marker panels), MSP, qMSP and
BSP primer design (cfDNA mode, SNP check, genome-wide specificity),
marker search and validation in your own data, and promoter CpG
profiles. All tables can be downloaded as CSV.

## Usage

``` r
run_app(lite = FALSE, ...)
```

## Arguments

- lite:

  Run in lite mode (large Bioconductor packages are not used, see
  above), e.g. on a small web server. Default `FALSE`.

- ...:

  Passed to
  [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html), e.g.
  `port` or `launch.browser`.

## Value

Called for its side effect; does not return until the app stops.

## Details

Needs the `shiny`, `bslib` and `DT` packages. Without
`BSgenome.Hsapiens.UCSC.hg38` and the Illumina annotation packages the
app reads sequences from the UCSC Genome Browser and the probe
annotation from a hosted file (internet needed); only the genome-wide
primer specificity check then becomes unavailable.

## Examples

``` r
if (interactive()) {
  run_app()
}
```
