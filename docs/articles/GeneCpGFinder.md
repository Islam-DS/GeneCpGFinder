# From gene to methylation assay with GeneCpGFinder

GeneCpGFinder answers the questions a researcher asks on the way from a
candidate gene to a DNA methylation assay:

1.  Where is the gene and how CpG-rich is its promoter?
2.  Is the promoter methylated in a cancer, compared with normal tissue?
3.  Which genes are the best methylation markers for a cancer?
4.  Would the marker also work in blood (liquid biopsy), and is it
    specific to this cancer type?
5.  Does methylation silence the gene?
6.  Do the markers hold in my own samples, and which few markers make
    the best panel?
7.  Which primers measure it (MSP, qMSP/MethyLight, bisulfite
    sequencing), also for short plasma DNA fragments?
8.  Are the primers free of common SNPs and specific in the
    bisulfite-converted genome?

Chunks that need the optional Bioconductor packages or the TCGA data
files are shown but not run when those are missing.

## 1. Genes and promoter CpG content

The gene table (Ensembl 113, GRCh38) ships with the package, so lookups
work offline.

``` r
gene_info(c("GSTP1", "mlh1", "ENSG00000141510"))
#>             query ensembl_gene_id hgnc_symbol chromosome    start      end
#> 1           GSTP1 ENSG00000084207       GSTP1      chr11 67583742 67586656
#> 2            mlh1 ENSG00000076242        MLH1       chr3 36993226 37050896
#> 3 ENSG00000141510 ENSG00000141510        TP53      chr17  7661779  7687546
#>   strand   gene_biotype
#> 1      + protein_coding
#> 2      + protein_coding
#> 3      - protein_coding
gene_promoters("GSTP1", upstream = 1000, downstream = 200)
#>   query ensembl_gene_id hgnc_symbol chromosome    start      end strand
#> 1 GSTP1 ENSG00000084207       GSTP1      chr11 67583742 67586656      +
#>     gene_biotype      tss promoter_start promoter_end
#> 1 protein_coding 67583742       67582742     67583941
```

CpG statistics work on any sequence:

``` r
cpg_stats(c(island = "CGCGGCGCATCGCGCGTTCGCGA", poor = "ATTATAAGCTTAATTATAAGCTT"))
#>            id length n_cpg gc_content   cpg_oe
#> island island     23     8  0.7826087 2.271605
#> poor     poor     23     0  0.1739130 0.000000
```

With `BSgenome.Hsapiens.UCSC.hg38` installed, promoter sequences are
read from the genome and classified (Weber et al. 2007):

``` r
gene_cpg_profile(c("GSTP1", "MLH1", "INS"))
#>   query ensembl_gene_id hgnc_symbol chromosome    start      end strand
#> 1 GSTP1 ENSG00000084207       GSTP1      chr11 67583742 67586656      +
#> 2  MLH1 ENSG00000076242        MLH1       chr3 36993226 37050896      +
#> 3   INS ENSG00000254647         INS      chr11  2159779  2161221      -
#>     gene_biotype      tss promoter_start promoter_end n_cpg gc_content
#> 1 protein_coding 67583742       67582242     67584241   105     0.5470
#> 2 protein_coding 36993226       36991726     36993725   101     0.5180
#> 3 protein_coding  2161221        2160722      2162721    38     0.6715
#>      cpg_oe n_cpg_islands promoter_class
#> 1 0.7018717             2            HCP
#> 2 0.7534530             1            HCP
#> 3 0.1720267             0            LCP
```

## 2. Methylation in cancer (TCGA)

Tumour-versus-normal statistics for every 450K probe in 33 TCGA cohorts
are downloaded once per cohort (about 6 MB each) and cached.

``` r
head(tcga_cohorts())
#>   cohort                                                           cancer
#> 1    ACC                                         Adrenocortical carcinoma
#> 2   BLCA                                     Bladder urothelial carcinoma
#> 3   BRCA                                        Breast invasive carcinoma
#> 4   CESC Cervical squamous cell carcinoma and endocervical adenocarcinoma
#> 5   CHOL                                               Cholangiocarcinoma
#> 6   COAD                                             Colon adenocarcinoma
#>   n_tumour n_normal n_probes size_mb downloaded
#> 1       80        0   396065     1.5       TRUE
#> 2      412       21   396065     6.0       TRUE
#> 3      785       98   396065     6.3       TRUE
#> 4      307        3   396065     5.5       TRUE
#> 5       36        9   396041     5.1       TRUE
#> 6      297       38   396065     5.9       TRUE
```

``` r
promoter_methylation(c("GSTP1", "APC", "RARB", "GAPDH"), cancer = "PRAD")[
  , c("gene", "call", "n_hyper", "best_probe", "best_auc", "best_delta_beta")]
#> Reading the 450k annotation (once per session, a few seconds)...
#>    gene            call n_hyper best_probe best_auc best_delta_beta
#> 1 GSTP1 hypermethylated       3 cg26250609   0.9365          0.3024
#> 2   APC hypermethylated      15 cg22035501   0.9218          0.3981
#> 3  RARB hypermethylated      18 cg02499249   0.9403          0.4680
#> 4 GAPDH       unchanged       0 cg15350627   0.7572          0.0735
```

[`methylation_evidence()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_evidence.md)
returns the per-probe statistics behind each call. Some markers sit in
the gene body rather than the promoter (e.g. SHOX2 in lung cancer); use
`region = NULL` to include every probe of the gene.

## 3. Genome-wide marker discovery

``` r
mk <- find_methylation_markers("COAD", n = 10)
mk[, c("gene", "probe_id", "mean_tumour", "mean_normal", "normal_p90", "auc")]
#>         gene   probe_id mean_tumour mean_normal normal_p90    auc
#> 1     ADHFE1 cg08090772      0.6564      0.1547     0.1830 0.9985
#> 2    C1orf70 cg16306898      0.5503      0.0171     0.0177 0.9982
#> 3  LOC389333 cg08720517      0.5443      0.1260     0.1890 0.9980
#> 4    PCDHGC4 cg03640756      0.5006      0.0802     0.1264 0.9973
#> 5    PRKAR1B cg08558397      0.4977      0.0651     0.1293 0.9969
#> 6    COL25A1 cg19039028      0.5765      0.1345     0.1753 0.9951
#> 7      ITGA4 cg06952671      0.6147      0.0609     0.1074 0.9946
#> 8    C9orf50 cg14015706      0.5969      0.0409     0.0485 0.9922
#> 9       GPC6 cg19824907      0.6222      0.0801     0.1122 0.9907
#> 10      DOK6 cg23217126      0.4197      0.0631     0.1135 0.9907
```

## 4. Markers for blood tests

Plasma cell-free DNA comes mostly from blood cells, so a blood-test
marker must be unmethylated in all blood cell types. `max_blood` applies
that filter using a reference of whole blood and sorted leukocytes
(GSE35069).

``` r
find_methylation_markers("COAD", max_blood = 0.1, n = 10)[
  , c("gene", "probe_id", "auc", "blood_max_cell", "blood_max_cell_type")]
#>       gene   probe_id    auc blood_max_cell blood_max_cell_type
#> 1  C1orf70 cg16306898 0.9982         0.0139        CD8+ T cells
#> 2  PRKAR1B cg08558397 0.9969         0.0927        CD8+ T cells
#> 3    ITGA4 cg06952671 0.9946         0.0153     CD14+ Monocytes
#> 4   ADHFE1 cg20912169 0.9934         0.0993       CD19+ B cells
#> 5  C9orf50 cg14015706 0.9922         0.0812        CD8+ T cells
#> 6   LONRF2 cg14675211 0.9904         0.0315        CD8+ T cells
#> 7     MDFI cg27200446 0.9886         0.0232        CD8+ T cells
#> 8     FLI1 cg11017065 0.9882         0.0120        CD4+ T cells
#> 9     IRF4 cg05766140 0.9869         0.0661         Eosinophils
#> 10     MSC cg25832771 0.9862         0.0343        CD8+ T cells
blood_methylation("SEPT9")[1:5, c("probe_id", "gene_region", "blood_max_cell", "blood_ok")]
#>     probe_id gene_region blood_max_cell blood_ok
#> 1 cg01733438     TSS1500         0.7305    FALSE
#> 2 cg05729480     TSS1500         0.7471    FALSE
#> 3 cg02975107     TSS1500         0.3704    FALSE
#> 4 cg15803122     TSS1500         0.0146     TRUE
#> 5 cg01349858      TSS200         0.0072     TRUE
```

Many promoter markers are methylated in several cancer types. For a test
that should also tell where a tumour comes from, `max_other` keeps
markers that stay unmethylated in the other 32 cancer types and in every
normal tissue, and
[`tissue_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/tissue_specificity.md)
reports the most methylated other cancer for any probe:

``` r
spec <- find_methylation_markers("PRAD", max_other = 0.2, n = 5)
spec[, c("gene", "auc", "mean_tumour", "max_other_tumour", "max_other_cancer", "margin")]
#>      gene    auc mean_tumour max_other_tumour max_other_cancer margin
#> 1    FJX1 0.9477      0.4760            0.170              ACC  0.306
#> 2    CAV1 0.9455      0.3936            0.115             BRCA  0.279
#> 3 C2orf88 0.9333      0.5252            0.170             BRCA  0.355
#> 4     NNT 0.9277      0.4237            0.127             HNSC  0.297
#> 5 ATXN7L1 0.9126      0.4500            0.199             DLBC  0.251
```

## 5. Does methylation silence the gene?

[`methylation_expression()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_expression.md)
queries TCGA methylation and RNA-seq for the requested genes from the
UCSC Xena hub (a few kilobytes; needs internet).

``` r
me <- methylation_expression(c("GSTP1", "RARB"), "PRAD")
me$genes[, c("gene", "log2fc", "best_rho", "silencing")]
plot_methylation_expression(me, "GSTP1")
```

## 6. Your own data and marker panels

[`methylation_stats()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_stats.md)
computes the same statistics for any 450K or EPIC data set (a matrix of
beta values or a `SummarizedExperiment`), so markers can be searched in
your own samples, and
[`evaluate_markers()`](https://islam-ds.github.io/GeneCpGFinder/reference/evaluate_markers.md)
checks markers found elsewhere (e.g. in TCGA) in an independent cohort:

``` r
set.seed(1)
ids <- sprintf("cg%08d", 1:500)
beta <- matrix(runif(500 * 30, 0, 0.2), 500, dimnames = list(ids, NULL))
beta[1:10, 16:30] <- runif(150, 0.4, 0.9)          # 10 markers in cases
group <- rep(c("normal", "tumour"), each = 15)
st <- methylation_stats(beta, group)
head(st[order(-st$auc), c("probe_id", "mean_tumour", "mean_normal", "auc")], 3)
#>     probe_id mean_tumour mean_normal auc
#> 1 cg00000001      0.6126      0.1093   1
#> 2 cg00000002      0.6746      0.1113   1
#> 3 cg00000003      0.6546      0.1022   1
ev <- evaluate_markers(ids[1:10], beta, group)
attr(ev, "summary")
#>   n_markers n_case n_control median_auc n_auc_0.8 n_auc_0.9 median_auc_random
#> 1        10     15        15          1        10        10             0.498
#>    p_value
#> 1 6.09e-08
```

[`select_marker_panel()`](https://islam-ds.github.io/GeneCpGFinder/reference/select_marker_panel.md)
combines complementary markers by greedy forward selection and reports a
cross-validated AUC for each panel size; with a TCGA code it fetches the
per-patient data from UCSC Xena:

``` r
select_marker_panel(beta, group, candidates = ids[1:20], size = 3)
#>   step   probe_id gene auc_probe panel_auc cv_auc
#> 1    1 cg00000001 <NA>         1         1      1
#> 2    2 cg00000002 <NA>         1         1      1
#> 3    3 cg00000003 <NA>         1         1      1
```

``` r
select_marker_panel("COAD", size = 4, max_blood = 0.1)
```

## 7. Primers

From a gene and a cancer type straight to primers around the best probe
(located in hg38 by sequence, so no liftover is needed):

``` r
msp <- marker_primers("GSTP1", cancer = "PRAD", type = "MSP", n = 2)
msp[, c("strand", "amplicon_start", "product_size", "m_forward", "m_reverse",
        "u_forward", "u_reverse")]
#>   strand amplicon_start product_size                 m_forward
#> 1   plus       67583743          103      TCGTGATTTAGTATTGGGGC
#> 2   plus       67583776          188 ATTATTTTTATAAGGTTCGGAGGTC
#>                 m_reverse                  u_forward
#> 1 CTAATAACGAAAACTACGACGAC     TGTTGTGATTTAGTATTGGGGT
#> 2   GTCCCGAATCTCGAAATAAAC GATTATTTTTATAAGGTTTGGAGGTT
#>                     u_reverse
#> 1 CTCACTAATAACAAAAACTACAACAAC
#> 2     CCATCCCAAATCTCAAAATAAAC
```

`type = "qMSP"` adds a TaqMan probe (MethyLight) and `type = "BSP"`
designs methylation-independent primers for bisulfite sequencing. The
design functions also work on any sequence you paste:

``` r
set.seed(3)
flank <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
island <- paste(sample(c("CG", "A", "C", "G", "T", "CCG", "TCG"), 150, TRUE), collapse = "")
my_seq <- paste0(flank(100), island, flank(100))
design_msp_primers(my_seq, n = 1)
#>   rank start end product_size n_cpg_product            m_forward
#> 1    1    92 239          148            36 TTACGGTTGTAGTCGGATTC
#>              m_reverse                 u_forward                  u_reverse
#> 1 AACGACGATCGACGATATAC AATTTTTATGGTTGTAGTTGGATTT TTCACAAACAACAATCAACAATATAC
#>   m_tm_forward m_tm_reverse u_tm_forward u_tm_reverse u_product_size
#> 1         57.8         57.9         56.7           58            159
#>   cpg_forward cpg_reverse non_cpg_c_forward non_cpg_c_reverse dimer_dg
#> 1           3           5                 2                 3        0
#>   hairpin_dg penalty
#> 1          0   -3.67
```

For plasma cell-free DNA, `cfdna = TRUE` designs short amplicons (60-100
bp for MSP and qMSP), and `check_snps = TRUE` looks up common dbSNP
variants under the primers and ranks sets without a SNP near a 3’ end
first:

``` r
marker_primers("SEPT9", cancer = "COAD", type = "qMSP", cfdna = TRUE,
               check_snps = TRUE)
```

A panel becomes one multiplex reaction with
[`design_multiplex()`](https://islam-ds.github.io/GeneCpGFinder/reference/design_multiplex.md),
which chooses one assay per marker so that no two assays form
primer-dimers, all primers have similar Tm and each qMSP probe gets its
own dye;
[`primer_order_sheet()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_order_sheet.md)
turns any design into an order list, and
[`marker_report()`](https://islam-ds.github.io/GeneCpGFinder/reference/marker_report.md)
puts the whole story of one marker on one HTML page:

``` r
panel <- select_marker_panel("COAD", size = 3, max_blood = 0.1)
mx <- design_multiplex(panel, type = "qMSP", cfdna = TRUE)
attr(mx, "summary")
primer_order_sheet(mx, format = "IDT")
marker_report("GSTP1", "PRAD")
```

``` r
primer_order_sheet(design_qmsp_primers(my_seq, n = 1))
#>       name             sequence length scale purification   type modification_5
#> 1 assay1_F   CGATTTCGTTCGTCGTTC     18  25nm          STD primer               
#> 2 assay1_R AACGACGATCGACGATATAC     20  25nm          STD primer               
#> 3 assay1_P  CGCGCGCGTATCGTTCGTA     19  25nm         HPLC  probe            FAM
#>   modification_3
#> 1               
#> 2               
#> 3           BHQ1
```

Every design reports `dimer_dg` and `hairpin_dg`, the free energy of the
most stable 3’-end primer-dimer and hairpin (nearest-neighbour model).

Without `BSgenome.Hsapiens.UCSC.hg38`, sequences are read from the UCSC
Genome Browser API (`genome = "online"`), so primer design also works on
a light installation.

## 8. Checking primers

[`bisulfite_pcr()`](https://islam-ds.github.io/GeneCpGFinder/reference/bisulfite_pcr.md)
checks a primer pair against the four bisulfite templates of a region;
[`primer_specificity()`](https://islam-ds.github.io/GeneCpGFinder/reference/primer_specificity.md)
searches the whole converted genome (1-2 minutes, for any number of
pairs at once).

``` r
d <- design_msp_primers(my_seq, n = 1)
bisulfite_pcr(d$m_forward, d$m_reverse, my_seq)
#>   strand     template product_size start end mismatch_forward mismatch_reverse
#> 1   plus   methylated          148    92 239                0                0
#> 2   plus unmethylated           NA    NA  NA               NA               NA
#> 3  minus   methylated           NA    NA  NA               NA               NA
#> 4  minus unmethylated           NA    NA  NA               NA               NA
```

``` r
primer_specificity(msp$m_forward, msp$m_reverse)
```

Results convert to Bioconductor ranges for use with other packages:

``` r
as_granges(gene_promoters(c("GSTP1", "MLH1"), upstream = 1000, downstream = 200))
#> GRanges object with 2 ranges and 7 metadata columns:
#>       seqnames            ranges strand |       query ensembl_gene_id
#>          <Rle>         <IRanges>  <Rle> | <character>     <character>
#>   [1]    chr11 67582742-67583941      + |       GSTP1 ENSG00000084207
#>   [2]     chr3 36992226-36993425      + |        MLH1 ENSG00000076242
#>       hgnc_symbol     start       end   gene_biotype       tss
#>       <character> <integer> <integer>    <character> <integer>
#>   [1]       GSTP1  67583742  67586656 protein_coding  67583742
#>   [2]        MLH1  36993226  37050896 protein_coding  36993226
#>   -------
#>   seqinfo: 2 sequences from hg38 genome; no seqlengths
```

## Web app

Everything above is also available point-and-click:

``` r
run_app()
```

## Session information

``` r
sessionInfo()
#> R version 4.4.2 (2024-10-31 ucrt)
#> Platform: x86_64-w64-mingw32/x64
#> Running under: Windows 11 x64 (build 26300)
#> 
#> Matrix products: default
#> 
#> 
#> locale:
#> [1] LC_COLLATE=Russian_Kazakhstan.utf8  LC_CTYPE=Russian_Kazakhstan.utf8   
#> [3] LC_MONETARY=Russian_Kazakhstan.utf8 LC_NUMERIC=C                       
#> [5] LC_TIME=Russian_Kazakhstan.utf8    
#> 
#> time zone: Asia/Oral
#> tzcode source: internal
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] GeneCpGFinder_2.3.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] RColorBrewer_1.1-3                                
#>   [2] jsonlite_2.0.0                                    
#>   [3] magrittr_2.0.5                                    
#>   [4] GenomicFeatures_1.58.0                            
#>   [5] rmarkdown_2.31                                    
#>   [6] fs_2.1.0                                          
#>   [7] BiocIO_1.16.0                                     
#>   [8] zlibbioc_1.52.0                                   
#>   [9] ragg_1.5.2                                        
#>  [10] vctrs_0.7.3                                       
#>  [11] multtest_2.62.0                                   
#>  [12] memoise_2.0.1                                     
#>  [13] Rsamtools_2.22.0                                  
#>  [14] DelayedMatrixStats_1.28.1                         
#>  [15] RCurl_1.98-1.18                                   
#>  [16] askpass_1.2.1                                     
#>  [17] htmltools_0.5.9                                   
#>  [18] S4Arrays_1.6.0                                    
#>  [19] curl_7.0.0                                        
#>  [20] Rhdf5lib_1.28.0                                   
#>  [21] SparseArray_1.6.2                                 
#>  [22] rhdf5_2.50.2                                      
#>  [23] sass_0.4.10                                       
#>  [24] nor1mix_1.3-3                                     
#>  [25] bslib_0.11.0                                      
#>  [26] htmlwidgets_1.6.4                                 
#>  [27] desc_1.4.3                                        
#>  [28] plyr_1.8.9                                        
#>  [29] cachem_1.1.0                                      
#>  [30] IlluminaHumanMethylation450kanno.ilmn12.hg19_0.6.1
#>  [31] GenomicAlignments_1.42.0                          
#>  [32] lifecycle_1.0.5                                   
#>  [33] iterators_1.0.14                                  
#>  [34] pkgconfig_2.0.3                                   
#>  [35] Matrix_1.7-5                                      
#>  [36] R6_2.6.1                                          
#>  [37] fastmap_1.2.0                                     
#>  [38] GenomeInfoDbData_1.2.13                           
#>  [39] MatrixGenerics_1.18.1                             
#>  [40] digest_0.6.39                                     
#>  [41] siggenes_1.80.0                                   
#>  [42] reshape_0.8.10                                    
#>  [43] AnnotationDbi_1.68.0                              
#>  [44] S4Vectors_0.44.0                                  
#>  [45] textshaping_1.0.5                                 
#>  [46] GenomicRanges_1.58.0                              
#>  [47] RSQLite_3.52.0                                    
#>  [48] base64_2.0.2                                      
#>  [49] httr_1.4.8                                        
#>  [50] abind_1.4-8                                       
#>  [51] compiler_4.4.2                                    
#>  [52] beanplot_1.3.1                                    
#>  [53] rngtools_1.5.2                                    
#>  [54] bit64_4.8.0                                       
#>  [55] BiocParallel_1.40.2                               
#>  [56] DBI_1.3.0                                         
#>  [57] HDF5Array_1.34.0                                  
#>  [58] MASS_7.3-65                                       
#>  [59] openssl_2.4.0                                     
#>  [60] DelayedArray_0.32.0                               
#>  [61] rjson_0.2.23                                      
#>  [62] tools_4.4.2                                       
#>  [63] otel_0.2.0                                        
#>  [64] rentrez_1.2.4                                     
#>  [65] glue_1.8.1                                        
#>  [66] quadprog_1.5-8                                    
#>  [67] restfulr_0.0.16                                   
#>  [68] nlme_3.1-169                                      
#>  [69] rhdf5filters_1.18.1                               
#>  [70] grid_4.4.2                                        
#>  [71] generics_0.1.4                                    
#>  [72] BSgenome_1.74.0                                   
#>  [73] tzdb_0.5.0                                        
#>  [74] preprocessCore_1.68.0                             
#>  [75] tidyr_1.3.2                                       
#>  [76] data.table_1.18.4                                 
#>  [77] hms_1.1.4                                         
#>  [78] xml2_1.5.2                                        
#>  [79] XVector_0.46.0                                    
#>  [80] BiocGenerics_0.52.0                               
#>  [81] foreach_1.5.2                                     
#>  [82] pillar_1.11.1                                     
#>  [83] limma_3.62.2                                      
#>  [84] genefilter_1.88.0                                 
#>  [85] splines_4.4.2                                     
#>  [86] dplyr_1.2.1                                       
#>  [87] lattice_0.22-9                                    
#>  [88] survival_3.8-6                                    
#>  [89] rtracklayer_1.66.0                                
#>  [90] bit_4.6.0                                         
#>  [91] GEOquery_2.74.0                                   
#>  [92] annotate_1.84.0                                   
#>  [93] tidyselect_1.2.1                                  
#>  [94] BSgenome.Hsapiens.UCSC.hg38_1.4.5                 
#>  [95] locfit_1.5-9.12                                   
#>  [96] Biostrings_2.74.1                                 
#>  [97] knitr_1.51                                        
#>  [98] IRanges_2.40.1                                    
#>  [99] SummarizedExperiment_1.36.0                       
#> [100] stats4_4.4.2                                      
#> [101] xfun_0.57                                         
#> [102] Biobase_2.66.0                                    
#> [103] scrime_1.3.7                                      
#> [104] statmod_1.5.2                                     
#> [105] matrixStats_1.5.0                                 
#> [106] UCSC.utils_1.2.0                                  
#> [107] yaml_2.3.12                                       
#> [108] evaluate_1.0.5                                    
#> [109] codetools_0.2-20                                  
#> [110] tibble_3.3.1                                      
#> [111] minfi_1.52.1                                      
#> [112] cli_3.6.6                                         
#> [113] bumphunter_1.48.0                                 
#> [114] xtable_1.8-8                                      
#> [115] systemfonts_1.3.2                                 
#> [116] jquerylib_0.1.4                                   
#> [117] Rcpp_1.1.1-1.1                                    
#> [118] GenomeInfoDb_1.42.3                               
#> [119] png_0.1-9                                         
#> [120] XML_3.99-0.23                                     
#> [121] parallel_4.4.2                                    
#> [122] pkgdown_2.2.0                                     
#> [123] readr_2.2.0                                       
#> [124] blob_1.3.0                                        
#> [125] mclust_6.1.2                                      
#> [126] doRNG_1.8.6.3                                     
#> [127] sparseMatrixStats_1.18.0                          
#> [128] bitops_1.0-9                                      
#> [129] illuminaio_0.48.0                                 
#> [130] purrr_1.2.2                                       
#> [131] crayon_1.5.3                                      
#> [132] rlang_1.2.0                                       
#> [133] KEGGREST_1.46.0
```
