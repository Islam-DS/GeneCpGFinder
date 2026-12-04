# Changelog

## GeneCpGFinder 2.3.0

### New features

- Your own data:
  [`methylation_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_stats.md)
  computes the TCGA-style tumour-vs-normal statistics for any 450K or
  EPIC data set (matrix, data frame or `SummarizedExperiment`; M-values
  are converted), and
  [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
  accepts the result instead of a TCGA code.
  [`evaluate_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/evaluate_markers.md)
  checks markers in an independent cohort against random probes.
- Marker panels:
  [`select_marker_panel()`](https://islam-ds.github.io/GeneCpGFinder/reference/select_marker_panel.md)
  combines complementary markers by greedy forward selection with
  cross-validated AUC, on per-patient TCGA data
  ([`tcga_methylation_data()`](https://islam-ds.github.io/GeneCpGFinder/reference/tcga_methylation_data.md),
  UCSC Xena) or on your own data.
- Cancer-type specificity:
  [`pan_cancer_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/pan_cancer_methylation.md)
  and
  [`tissue_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/tissue_specificity.md)
  report a probe’s methylation in all 33 TCGA cancer types and normal
  tissues; `find_methylation_markers(max_other = )` keeps markers that
  are low everywhere else.
- Primer checks: every design now reports `dimer_dg` and `hairpin_dg`,
  the nearest-neighbour free energies of the most stable 3’-end
  primer-dimer and hairpin, and rejects sets beyond `max_dimer_dg` /
  `max_hairpin_dg` (this replaces the 5-base complementarity rule).
  [`primer_snps()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_snps.md)
  and `marker_primers(check_snps = TRUE)` find common dbSNP variants
  under the primers and rank sets without a SNP near a 3’ end first.
- `marker_primers(cfdna = TRUE)`: short amplicons for plasma cell-free
  DNA.
- [`design_multiplex()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_multiplex.md):
  turns a marker panel into one multiplex reaction, choosing one assay
  per marker with no cross-dimers, matched primer Tm, distinct product
  sizes (MSP) or one reporter dye per probe (qMSP), and optionally no
  cross-products in the bisulfite-converted genome.
- [`primer_order_sheet()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_order_sheet.md):
  order lists for oligo suppliers (generic, or IDT bulk format with dye
  and quencher codes for probes).
- [`marker_report()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_report.md):
  a one-page, self-contained HTML report per gene and cancer type
  (evidence, blood background, other cancers, expression, primers).
- No large downloads needed: without `BSgenome.Hsapiens.UCSC.hg38`,
  genome sequences are read from the UCSC Genome Browser API
  (`genome = "online"`), and without the 450K annotation package a
  hosted probe table (with precomputed hg38 positions) is used.
  `run_app(lite = TRUE)` and the `deploy/` folder host the app online.
- [`as_granges()`](https://islam-ds.github.io/GeneCpGFinder/reference/as_granges.md)
  converts promoter, probe, marker and primer tables to `GRanges`.
- Web app: “Your data” tab (upload beta values, find markers, validate
  TCGA markers), pan-cancer heatmap, cancer-type specificity filter and
  marker panels in marker discovery, cfDNA mode and SNP badges in primer
  design.
- Data can come from Bioconductor’s ExperimentHub
  (`options(GeneCpGFinder.data_source = "hub")`, package
  GeneCpGFinderData, prepared in `bioc/`).

### Changes

- The deprecated 1.x functions `fast_gene_search()`,
  `search_multiple_genes()`, `check_database()` and `quick_start()` were
  removed.
- `genes_hg38` is no longer lazy-loaded; use
  `data("genes_hg38", package = "GeneCpGFinder")`.
- Requires R \>= 4.4.0.
- [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
  returns `probe_offset` for qMSP designs.

## GeneCpGFinder 2.2.0

### New features

- Blood background for liquid-biopsy markers:
  [`blood_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/blood_methylation.md)
  reports each probe’s methylation in whole blood and seven sorted
  leukocyte types (GSE35069), and
  `find_methylation_markers(max_blood = )` keeps only probes
  unmethylated in every blood cell type.
- [`methylation_expression()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_expression.md)
  and
  [`plot_methylation_expression()`](https://islam-ds.github.io/GeneCpGFinder/reference/plot_methylation_expression.md):
  does methylation silence the gene? Live query of TCGA methylation and
  RNA-seq from the UCSC Xena hub (only the requested genes are
  transferred).
- [`design_qmsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_qmsp_primers.md)
  and `marker_primers(type = "qMSP")`: quantitative MSP / MethyLight
  primers with a TaqMan probe.
- [`primer_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_specificity.md):
  in-silico PCR on both strands of the whole bisulfite-converted hg38
  genome, for any number of primer pairs at once.
- Web app: blood background and expression tabs, blood filter and
  silencing check in marker discovery, qMSP design, primer sets shown as
  readable cards, genome-wide specificity check, assay-specific default
  settings.
- A vignette,
  [`vignette("GeneCpGFinder")`](https://islam-ds.github.io/GeneCpGFinder/articles/GeneCpGFinder.md),
  walks from gene to assay.

### Changes

- [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
  now names the array probe column `probe_id` (was `probe`), so it no
  longer clashes with the qMSP probe sequence.

### Bug fixes

- Web app: FASTA header lines are removed before design (their letters
  were previously read as bases); download buttons give a clear message
  instead of an empty file before an analysis is run; plots no longer
  shrink to the window height.

## GeneCpGFinder 2.1.0

### New features

- TCGA methylation evidence for all 33 cancer types (450K array, 8,562
  tumour and 749 normal samples). Per-probe tumour-vs-normal summaries
  (mean beta, delta beta, 90th percentile in normals, fraction of
  tumours methylated, AUC, Wilcoxon p-value, BH FDR) are downloaded on
  first use, md5-checked and cached.
- [`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md):
  hyper/hypo/unchanged call per gene and cancer.
- [`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md):
  the per-probe statistics behind the calls.
- [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md):
  genome-wide search for probes unmethylated in normal tissue and
  methylated in tumours.
- [`tcga_cohorts()`](https://islam-ds.github.io/GeneCpGFinder/reference/tcga_cohorts.md)
  and
  [`download_tcga_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/download_tcga_evidence.md).
- Options `GeneCpGFinder.evidence_dir` (use local files) and
  `GeneCpGFinder.evidence_url` (download from a mirror).
- Primer design:
  [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
  goes from a gene and TCGA cohort to MSP or BSP primers around the best
  probe (located in hg38 by sequence, no liftover);
  [`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md)
  and
  [`design_bsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_bsp_primers.md)
  work on any sequence;
  [`bisulfite_convert()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_convert.md),
  [`primer_tm()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_tm.md)
  (nearest-neighbour Tm) and
  [`bisulfite_pcr()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_pcr.md)
  (in-silico PCR on the four bisulfite templates).
- [`run_app()`](https://islam-ds.github.io/GeneCpGFinder/reference/run_app.md):
  a shiny web app for all of the above.

### Validation

- Tests check the calls against established markers: GSTP1, APC, RARB
  and RASSF1 in prostate cancer; SEPT9, SDC2, NDRG4 and VIM in
  colorectal cancer; SHOX2 (gene body) in lung squamous cell carcinoma;
  housekeeping promoters (GAPDH, ACTB) unchanged.

## GeneCpGFinder 2.0.0

A rewrite that makes the package work after installation and adds the
CpG analysis its name promises.

### Fixes

- The package now works on any machine. 1.x read the gene table from a
  hard-coded path on the author’s computer (`D:/All R language/...`) or
  from `data/` relative to the working directory, so after
  `install_github()` every lookup returned “Database not found”. The
  table now ships as lazy-loaded package data (`genes_hg38`).
- An empty query no longer matches. In 1.x, 37,114 rows had an empty
  symbol, so `fast_gene_search("")` returned all of them.
- The table is no longer re-read from disk on every call; lookups use a
  hashed index built once per session.
- Symbol search is case-insensitive by default (`"tp53"` finds TP53).
- Removed the 1.x “real cancer CpG database” draft code. Its five probe
  IDs do not exist on the Illumina 450K array, and its coordinates mixed
  hg19 and hg38. Real probe annotation is now available via
  [`gene_probes()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_probes.md).
- `R CMD check` is clean: ASCII-only code, a valid `MIT + file LICENSE`,
  a correct `Authors@R`, and declared dependencies.

### New features

- Gene table rebuilt from Ensembl release 113 (GRCh38) with Ensembl IDs,
  strand and biotype. The build script is in `data-raw/`.
- [`gene_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_info.md):
  vectorised lookup by symbol or Ensembl ID.
- [`genes_in_region()`](https://islam-ds.github.io/GeneCpGFinder/reference/genes_in_region.md):
  genes overlapping an interval.
- [`gene_promoters()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_promoters.md):
  strand-aware promoter coordinates.
- [`cpg_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/cpg_stats.md),
  [`find_cpg_islands()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_cpg_islands.md),
  [`classify_promoter()`](https://islam-ds.github.io/GeneCpGFinder/reference/classify_promoter.md):
  CpG analysis of any sequence, in base R.
- [`promoter_sequences()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_sequences.md)
  and
  [`gene_cpg_profile()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_cpg_profile.md):
  promoter CpG profile from the hg38 reference genome (needs
  `BSgenome.Hsapiens.UCSC.hg38`).
- [`gene_probes()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_probes.md):
  Illumina 450K / EPIC probes per gene (needs the Illumina annotation
  packages).
- [`database_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/database_info.md):
  provenance of the bundled table.
- A testthat suite with 99 expectations.

### Deprecated

- `fast_gene_search()`, `search_multiple_genes()`, `check_database()`
  and `quick_start()` still work but warn. Use
  [`gene_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_info.md)
  and
  [`database_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/database_info.md).

## GeneCpGFinder 1.0.0

- First release: gene coordinate lookup from a local table.
