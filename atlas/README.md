# Methylation Marker Atlas

A static website listing the best DNA methylation markers of every TCGA
cancer type with at least 10 normal samples: AUC and methylation levels,
blood background (for plasma tests), the most methylated other cancer type,
and ready-made MSP and qMSP primers with their genome-wide specificity.

Build (package installed, TCGA evidence files, BSgenome.Hsapiens.UCSC.hg38):

```sh
Rscript atlas/build_atlas.R data-raw/tcga_evidence 20
```

Output in `atlas/site/`:

* `index.html`: the whole site in one file (data embedded), no server
  needed;
* `atlas.csv`: the same table for download.

## Hosting for free

* **GitHub Pages**: copy `atlas/site/` to a `gh-pages` branch (or a `docs/`
  folder) and enable Pages in the repository settings.
* **Vercel / Netlify**: create a project from the repository with output
  directory `atlas/site` and no build command, or drag the folder onto
  https://app.netlify.com/drop.
