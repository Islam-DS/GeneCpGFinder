# GeneCpGFinder: offline gene lookup and promoter CpG analysis

GeneCpGFinder answers two questions about human genes without an
internet connection: where is the gene (coordinates, strand, biotype on
GRCh38), and what does the CpG landscape of its promoter look like.

## Gene lookup (base R, offline)

- [`gene_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_info.md):
  look up genes by HGNC symbol or Ensembl ID.

- [`genes_in_region()`](https://islam-ds.github.io/GeneCpGFinder/reference/genes_in_region.md):
  list genes overlapping a genomic interval.

- [`gene_promoters()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_promoters.md):
  strand-aware promoter coordinates.

- [`database_info()`](https://islam-ds.github.io/GeneCpGFinder/reference/database_info.md):
  version and size of the bundled gene table.

## CpG analysis of any DNA sequence (base R)

- [`cpg_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/cpg_stats.md):
  CpG count, GC content, observed/expected CpG ratio.

- [`find_cpg_islands()`](https://islam-ds.github.io/GeneCpGFinder/reference/find_cpg_islands.md):
  CpG islands (Gardiner-Garden and Frommer criteria).

- [`classify_promoter()`](https://islam-ds.github.io/GeneCpGFinder/reference/classify_promoter.md):
  HCP / ICP / LCP promoter class (Weber et al. 2007).

## Functions that need Bioconductor packages

- [`promoter_sequences()`](https://islam-ds.github.io/GeneCpGFinder/reference/promoter_sequences.md)
  and
  [`gene_cpg_profile()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_cpg_profile.md)
  read the genome from `BSgenome.Hsapiens.UCSC.hg38`.

- [`gene_probes()`](https://islam-ds.github.io/GeneCpGFinder/reference/gene_probes.md)
  reads the Illumina 450K or EPIC annotation packages.

## See also

Useful links:

- <https://github.com/Islam-DS/GeneCpGFinder>

- <https://islam-ds.github.io/GeneCpGFinder/>

- Report bugs at <https://github.com/Islam-DS/GeneCpGFinder/issues>

## Author

**Maintainer**: Md. Mahbubul Islam <mahbubulislam331@gmail.com>

Authors:

- Md. Mahbubul Islam <mahbubulislam331@gmail.com>
