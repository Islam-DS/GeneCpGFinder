# Submitting GeneCpGFinder to Bioconductor

Status on 2026-11-27 (Bioconductor 3.20 tools, R 4.4.2):

* `R CMD check`: Status OK.
* `BiocCheck`: 0 errors, 2 warnings, 6 notes (see below).

## Before submitting

1. **Version.** New packages must start at `0.99.0`. Set `Version: 0.99.0`
   in `DESCRIPTION` on the submission branch (the GitHub release history can
   stay at 2.x). This removes the BiocCheck warning "y of x.y.z version
   should be even in release".
2. **R and Bioconductor versions.** Bioconductor checks new packages on the
   *devel* branch, which uses the newest R release. Install the current R and
   `BiocManager::install(version = "devel")`, then rerun
   `R CMD check` and `BiocCheck::BiocCheck()` there.
3. **ORCID.** Add your ORCID iD to `Authors@R`:
   `person(..., comment = c(ORCID = "0000-..."))`.
4. **Data package first.** Submit `bioc/GeneCpGFinderData` (see its
   README): email hubs@bioconductor.org for upload access, upload the 36 RDS
   files of `data-raw/tcga_evidence/`, then open its submission issue at
   https://github.com/Bioconductor/Contributions. After it is accepted, set
   the default `GeneCpGFinder.data_source` to `"hub"` in
   `R/evidence-data.R` and add `GeneCpGFinderData` to `Suggests`.
5. **Git repository.** Bioconductor builds from a GitHub repository whose
   default branch holds the package; `bioc/`, `validation/`, `atlas/`,
   `deploy/` and `data-raw/` are excluded from the build by `.Rbuildignore`.
6. **Mailing list.** Subscribe the maintainer email to the bioc-devel
   mailing list and register on https://support.bioconductor.org (required).

## Remaining BiocCheck messages

* WARNING "No Bioconductor dependencies detected". Bioconductor classes are
  supported (`SummarizedExperiment` input, `as_granges()` output), but the
  Bioconductor packages are in `Suggests` so the package installs quickly
  with base R. If the reviewer asks, move `GenomicRanges`, `IRanges`,
  `S4Vectors` and `SummarizedExperiment` to `Imports`.
* NOTEs about function length, line length and 4-space indentation are
  style suggestions; reviewers may ask for some of them.

## Commands

```r
# in the package root
devtools::document()
rcmdcheck::rcmdcheck(args = "--no-manual")
BiocCheck::BiocCheck(".")      # needs a git repository, or pass the tarball
```
