# Package index

## Cancer methylation evidence (TCGA)

- [`tcga_cohorts()`](https://islam-ds.github.io/GeneCpGFinder/reference/tcga_cohorts.md)
  : TCGA cohorts with methylation evidence
- [`download_tcga_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/download_tcga_evidence.md)
  : Download TCGA methylation evidence
- [`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md)
  : Tumour-vs-normal methylation of gene probes in TCGA
- [`promoter_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_methylation.md)
  : Promoter methylation summary per gene
- [`find_methylation_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_methylation_markers.md)
  : Find candidate methylation biomarkers in a TCGA cohort
- [`blood_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/blood_methylation.md)
  : Methylation of gene probes in healthy blood
- [`pan_cancer_methylation()`](https://islam-ds.github.io/GeneCpGFinder/reference/pan_cancer_methylation.md)
  : Methylation of probes across all 33 TCGA cancer types
- [`tissue_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/tissue_specificity.md)
  : Is a marker specific to one cancer type?
- [`methylation_expression()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_expression.md)
  : Does promoter methylation silence the gene?
- [`plot_methylation_expression()`](https://islam-ds.github.io/GeneCpGFinder/reference/plot_methylation_expression.md)
  : Plot methylation against expression
- [`tcga_methylation_data()`](https://islam-ds.github.io/GeneCpGFinder/reference/tcga_methylation_data.md)
  : Per-sample TCGA methylation for a few probes

## Your own methylation data

- [`methylation_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_stats.md)
  : Case-versus-control methylation statistics for your own data
- [`evaluate_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/evaluate_markers.md)
  : Check markers in an independent data set
- [`select_marker_panel()`](https://islam-ds.github.io/GeneCpGFinder/reference/select_marker_panel.md)
  : Choose a small panel of complementary markers

## Primer design and checking

- [`marker_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_primers.md)
  : Primers for a cancer methylation marker
- [`design_msp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_msp_primers.md)
  : Design methylation-specific PCR (MSP) primers
- [`design_qmsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_qmsp_primers.md)
  : Design quantitative MSP (MethyLight) primers and probe
- [`design_bsp_primers()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_bsp_primers.md)
  : Design bisulfite sequencing (BSP) primers
- [`primer_tm()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_tm.md)
  : Melting temperature of PCR primers
- [`bisulfite_convert()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_convert.md)
  : In-silico bisulfite conversion
- [`bisulfite_pcr()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_pcr.md)
  : In-silico bisulfite PCR
- [`primer_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_specificity.md)
  : Genome-wide specificity of bisulfite primers
- [`primer_snps()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_snps.md)
  : Common SNPs under primers
- [`design_multiplex()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_multiplex.md)
  : Design a multiplex assay for a marker panel
- [`primer_order_sheet()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_order_sheet.md)
  : Primer order sheet
- [`marker_report()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_report.md)
  : One-page report for a methylation marker

## Genes, promoters and CpG content

- [`gene_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_info.md)
  : Look up genes by symbol or Ensembl ID
- [`genes_in_region()`](https://islam-ds.github.io/GeneCpGFinder/reference/genes_in_region.md)
  : List genes in a genomic region
- [`gene_promoters()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_promoters.md)
  : Promoter regions of genes
- [`promoter_sequences()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_sequences.md)
  : Promoter DNA sequences
- [`gene_cpg_profile()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_cpg_profile.md)
  : CpG profile of gene promoters
- [`cpg_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/cpg_stats.md)
  : CpG statistics of DNA sequences
- [`find_cpg_islands()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_cpg_islands.md)
  : Find CpG islands in a DNA sequence
- [`classify_promoter()`](https://islam-ds.github.io/GeneCpGFinder/reference/classify_promoter.md)
  : Classify promoters by CpG content
- [`gene_probes()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_probes.md)
  : Illumina methylation array probes for genes
- [`genes_hg38`](https://islam-ds.github.io/GeneCpGFinder/reference/genes_hg38.md)
  : Human genes on GRCh38 (Ensembl release 113)
- [`get_cancer_genes()`](https://islam-ds.github.io/GeneCpGFinder/reference/get_cancer_genes.md)
  : A small set of well-known cancer genes
- [`database_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/database_info.md)
  : Information about the bundled gene table

## Interoperability and app

- [`as_granges()`](https://islam-ds.github.io/GeneCpGFinder/reference/as_granges.md)
  : Convert results to GRanges
- [`run_app()`](https://islam-ds.github.io/GeneCpGFinder/reference/run_app.md)
  : Start the GeneCpGFinder web app

## Package

- [`GeneCpGFinder`](https://islam-ds.github.io/GeneCpGFinder/reference/GeneCpGFinder-package.md)
  [`GeneCpGFinder-package`](https://islam-ds.github.io/GeneCpGFinder/reference/GeneCpGFinder-package.md)
  : GeneCpGFinder: offline gene lookup and promoter CpG analysis
