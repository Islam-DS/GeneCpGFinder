# Promoter methylation summary per gene

Summarises
[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md)
to one row per gene and TCGA cohort, and calls the promoter
hypermethylated, hypomethylated or unchanged in tumours.

## Usage

``` r
promoter_methylation(
  genes,
  cancer,
  region = promoter_regions,
  min_delta = 0.2,
  max_fdr = 0.05,
  min_probes = 1,
  ignore_case = TRUE
)
```

## Arguments

- genes:

  Character vector of gene symbols.

- cancer:

  One or more TCGA cohort codes, e.g. `"COAD"`; see
  [`tcga_cohorts()`](https://islam-ds.github.io/GeneCpGFinder/reference/tcga_cohorts.md).

- region:

  Gene regions to keep. Default: promoter regions (`TSS1500`, `TSS200`,
  `5'UTR`, `1stExon`). `NULL` keeps all.

- min_delta:

  Minimum absolute tumour-normal difference in beta. Default 0.2.

- max_fdr:

  Maximum FDR. Default 0.05.

- min_probes:

  Minimum number of changed probes for a call. Default 1.

- ignore_case:

  Match gene symbols regardless of case. Default `TRUE`.

## Value

A data frame with one row per gene and cohort: `gene`, `cancer`,
`n_probes`, `n_hyper`, `n_hypo`, `mean_delta_beta`, `call`,
`best_probe`, `best_delta_beta`, `best_auc`, `best_mean_normal`,
`best_normal_p90`, `best_frac_tumour_methylated`, `n_tumour`,
`n_normal`. Genes with no 450K promoter probe are reported in a warning.

## Details

A probe is *hypermethylated* when `delta_beta >= min_delta` and
`fdr < max_fdr` (*hypomethylated*: `delta_beta <= -min_delta`). The gene
is called `"hypermethylated"` when at least `min_probes` promoter probes
are hypermethylated and they outnumber the hypomethylated ones,
`"hypomethylated"` in the opposite case, `"mixed"` when both are equally
frequent, and `"unchanged"` when no probe changes. Cohorts with fewer
than 3 normal samples give `"no normals"`. Always check `n_hyper` and
`n_hypo` alongside the call.

Some well-known markers sit outside the promoter: the lung cancer marker
SHOX2, for example, is hypermethylated in a CpG island in the gene body
and is `"unchanged"` with the default regions. Use `region = NULL` to
include every probe annotated to the gene.

A promoter methylated in only a subgroup of tumours (for example MLH1 in
the ~15% of colorectal cancers with microsatellite instability) can be
`"unchanged"` on average; `best_frac_tumour_methylated` reveals such
cases.

The *best probe* is the hypermethylated probe with the highest AUC (or,
when none is hypermethylated, the probe with the largest `delta_beta`).

## Examples

``` r
if (interactive()) {
promoter_methylation(c("GSTP1", "RASSF1", "GAPDH"), cancer = "PRAD")
promoter_methylation("MLH1", cancer = c("COAD", "READ", "UCEC"))
}
```
