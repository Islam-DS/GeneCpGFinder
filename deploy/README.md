# Hosting the GeneCpGFinder app online

The app runs in **lite mode** online (`options(GeneCpGFinder.lite = TRUE)`):
genome sequences come from the UCSC Genome Browser API and the 450K probe
annotation from the hosted `probes_450k.rds`, so no multi-gigabyte
Bioconductor package is needed. Only the genome-wide primer specificity check
is unavailable online; it runs in the local installation.

Memory: about 600 MB once a TCGA cohort is loaded, so the free tiers of
Posit Connect Cloud and shinyapps.io (1 GB) are enough.

## Posit Connect Cloud (free, deploys from GitHub)

1. Push the package to GitHub and create the data release `tcga-450k-v1`
   with all files of `data-raw/tcga_evidence/` (see `inst/extdata/*.csv`).
2. In R, install the package from GitHub (so the manifest records it as a
   GitHub package) and write the manifest for this folder:

   ```r
   remotes::install_github("Islam-DS/GeneCpGFinder")
   install.packages("rsconnect")
   rsconnect::writeManifest("deploy", appPrimaryDoc = "app.R")
   ```

3. Commit `deploy/manifest.json`, then on https://connect.posit.cloud
   choose *Publish > Shiny*, select the repository, the `deploy` folder and
   `app.R`.

## shinyapps.io

```r
remotes::install_github("Islam-DS/GeneCpGFinder")
rsconnect::setAccountInfo(name = "<account>", token = "<token>", secret = "<secret>")
rsconnect::deployApp("deploy", appName = "GeneCpGFinder")
```

## Test lite mode locally

```r
GeneCpGFinder::run_app(lite = TRUE)
```
