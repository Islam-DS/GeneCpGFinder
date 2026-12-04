#' Illumina methylation array probes for genes
#'
#' Lists the CpG probes of the Illumina HumanMethylation450 (450K) or
#' MethylationEPIC array that Illumina annotates to each gene, with the gene
#' region (TSS1500, TSS200, 5'UTR, 1stExon, Body, 3'UTR, ...) and the probe's
#' position relative to a CpG island (Island, N/S_Shore, N/S_Shelf, OpenSea).
#'
#' **Coordinates are hg19 (GRCh37)**, as in Illumina's annotation, unlike the
#' rest of this package (hg38). Gene names come from the UCSC RefGene field of
#' the annotation, which can lag behind current HGNC symbols.
#'
#' Reads `IlluminaHumanMethylation450kanno.ilmn12.hg19` (450K) or
#' `IlluminaHumanMethylationEPICanno.ilm10b4.hg19` (EPIC) from Bioconductor.
#' Without the 450K package, the same annotation is downloaded once (about
#' 10 MB) like the TCGA evidence. The annotation is parsed once per session
#' and then cached.
#'
#' @param genes Character vector of gene symbols.
#' @param array `"450k"` (default) or `"EPIC"`.
#' @param region Optional character vector of gene regions to keep, e.g.
#'   `c("TSS200", "TSS1500")` for promoter probes.
#' @param ignore_case Match gene symbols regardless of case. Default `TRUE`.
#'
#' @return A data frame with one row per probe-gene-region combination:
#'   `probe_id`, `gene`, `gene_region`, `chromosome`, `position`, `strand`,
#'   `relation_to_island`, `island` (island coordinates, or `NA`) and
#'   `genome_build` (`"hg19"`). Genes without probes are reported in a warning.
#' @export
#' @examplesIf requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE)
#' probes <- gene_probes("MLH1", region = c("TSS200", "TSS1500"))
#' head(probes)
#' table(probes$relation_to_island)
gene_probes <- function(genes, array = c("450k", "EPIC"), region = NULL,
                        ignore_case = TRUE) {
  queries <- check_genes(genes)
  array <- match.arg(array)
  check_flag(ignore_case, "ignore_case")

  ann <- probe_annotation(array)
  if (!is.null(region)) {
    valid <- sort(unique(ann$gene_region))
    bad <- setdiff(region, valid)
    if (length(bad) > 0L) {
      stop("Unknown `region` value(s): ", format_list(bad), ". Valid values are: ",
           paste(valid, collapse = ", "), ".", call. = FALSE)
    }
  }

  norm <- if (ignore_case) toupper else identity
  ann_key <- norm(ann$gene)
  query_key <- norm(queries)
  keep <- ann_key %in% query_key
  if (!is.null(region)) keep <- keep & ann$gene_region %in% region

  found <- query_key %in% ann_key[keep]
  if (!all(found)) {
    warning(sprintf("%d of %d genes have no %s probes%s: %s",
                    sum(!found), length(queries), array,
                    if (is.null(region)) "" else " in the requested regions",
                    format_list(queries[!found])), call. = FALSE)
  }

  out <- ann[keep, , drop = FALSE]
  out <- out[order(match(norm(out$gene), query_key), out$position), , drop = FALSE]
  out$genome_build <- rep("hg19", nrow(out))
  rownames(out) <- NULL
  out
}

probe_annotation <- function(array) {
  key <- paste0("probes_", array)
  if (!is.null(.gcf_cache[[key]])) return(.gcf_cache[[key]])

  pkg <- switch(array,
    "450k" = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
    "EPIC" = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"
  )
  # Without the annotation package, the 450K table is read from the hosted
  # probe file (the same annotation plus hg38 positions).
  if (array == "450k" && (lite_mode() || !requireNamespace(pkg, quietly = TRUE))) {
    ann <- probe_table_450k()
    ann <- ann[, setdiff(names(ann), c("chromosome_hg38", "position_hg38"))]
    .gcf_cache[[key]] <- ann
    return(ann)
  }
  # Loading S4Vectors first keeps data() from attaching it to the search path.
  require_suggested(c("S4Vectors", pkg), paste0("gene_probes(array = \"", array, "\")"))

  message("Reading the ", array, " annotation (once per session, a few seconds)...")
  env <- new.env()
  utils::data(list = c("Locations", "Other", "Islands.UCSC"), package = pkg, envir = env)
  probe_ids <- rownames(env$Locations)
  other_rows <- match(probe_ids, rownames(env$Other))
  island_rows <- match(probe_ids, rownames(env$Islands.UCSC))

  gene_lists <- strsplit(as.character(env$Other$UCSC_RefGene_Name)[other_rows], ";", fixed = TRUE)
  region_lists <- strsplit(as.character(env$Other$UCSC_RefGene_Group)[other_rows], ";", fixed = TRUE)
  n <- lengths(gene_lists)
  uneven <- which(lengths(region_lists) != n)
  for (i in uneven) length(region_lists[[i]]) <- n[i]

  island <- as.character(env$Islands.UCSC$Islands_Name)[island_rows]
  island[!nzchar(island)] <- NA_character_

  ann <- data.frame(
    probe_id           = rep(probe_ids, n),
    gene               = unlist(gene_lists, use.names = FALSE),
    gene_region        = unlist(region_lists, use.names = FALSE),
    chromosome         = rep(as.character(env$Locations$chr), n),
    position           = rep(as.integer(env$Locations$pos), n),
    strand             = rep(as.character(env$Locations$strand), n),
    relation_to_island = rep(as.character(env$Islands.UCSC$Relation_to_Island)[island_rows], n),
    island             = rep(island, n),
    stringsAsFactors   = FALSE
  )
  ann <- ann[!duplicated(ann[c("probe_id", "gene", "gene_region")]), , drop = FALSE]
  rownames(ann) <- NULL

  .gcf_cache[[key]] <- ann
  ann
}

# Hosted 450K probe table with hg38 positions (data-raw/build_probe_table.R).
probe_table_450k <- function() {
  if (is.null(.gcf_cache$probe_table)) {
    .gcf_cache$probe_table <- readRDS(data_file("probes_450k.rds", "450K probe annotation"))
  }
  .gcf_cache$probe_table
}

# hg38 chromosome and position of 450K probe CpGs, or NULL when the probe
# table is not available.
probe_hg38 <- function(probes) {
  tab <- tryCatch(probe_table_450k(), error = function(e) NULL)
  if (is.null(tab)) return(NULL)
  i <- match(probes, tab$probe_id)
  data.frame(probe_id = probes, chromosome = tab$chromosome_hg38[i],
             position = tab$position_hg38[i], stringsAsFactors = FALSE)
}
