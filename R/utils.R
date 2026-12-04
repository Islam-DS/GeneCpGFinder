# Internal helpers ----------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

gene_table <- function() {
  if (is.null(.gcf_cache$genes)) {
    env <- new.env()
    utils::data("genes_hg38", package = "GeneCpGFinder", envir = env)
    .gcf_cache$genes <- env$genes_hg38
  }
  .gcf_cache$genes
}

# Hashed lookup tables built once per session: name -> row indices.
gene_index <- function() {
  if (is.null(.gcf_cache$gene_index)) {
    db <- gene_table()
    has_symbol <- which(!is.na(db$hgnc_symbol))
    as_env <- function(rows, keys) list2env(split(rows, keys), hash = TRUE)
    .gcf_cache$gene_index <- list(
      symbol       = as_env(has_symbol, db$hgnc_symbol[has_symbol]),
      symbol_upper = as_env(has_symbol, toupper(db$hgnc_symbol[has_symbol])),
      id           = as_env(seq_len(nrow(db)), db$ensembl_gene_id)
    )
  }
  .gcf_cache$gene_index
}

is_ensembl_id <- function(x) grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", x, ignore.case = TRUE)

match_gene <- function(query, ignore_case) {
  idx <- gene_index()
  if (is_ensembl_id(query)) {
    key <- toupper(sub("\\.[0-9]+$", "", query))
    return(get0(key, envir = idx$id, inherits = FALSE) %||% integer())
  }
  if (ignore_case) {
    get0(toupper(query), envir = idx$symbol_upper, inherits = FALSE) %||% integer()
  } else {
    get0(query, envir = idx$symbol, inherits = FALSE) %||% integer()
  }
}

# Argument checks -------------------------------------------------------------

check_genes <- function(genes, arg = "genes") {
  if (!is.character(genes) || length(genes) == 0L) {
    stop("`", arg, "` must be a non-empty character vector of gene symbols ",
         "or Ensembl IDs.", call. = FALSE)
  }
  genes <- trimws(genes)
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0L) {
    stop("`", arg, "` contains only missing or empty values.", call. = FALSE)
  }
  unique(genes)
}

check_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop("`", arg, "` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(x)
}

check_count <- function(x, arg, min = 0) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min || x != round(x)) {
    stop("`", arg, "` must be a single whole number >= ", min, ".", call. = FALSE)
  }
  as.integer(x)
}

check_fraction <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0) {
    stop("`", arg, "` must be a single non-negative number.", call. = FALSE)
  }
  invisible(x)
}

format_list <- function(x, max = 10L) {
  if (length(x) > max) {
    paste0(paste(x[seq_len(max)], collapse = ", "), ", ... (", length(x) - max, " more)")
  } else {
    paste(x, collapse = ", ")
  }
}

normalize_chromosome <- function(x) {
  if (!is.character(x) && !is.numeric(x) || length(x) != 1L || is.na(x)) {
    stop("`chromosome` must be a single chromosome name, e.g. \"chr17\" or \"17\".",
         call. = FALSE)
  }
  x <- sub("^chr", "", as.character(x), ignore.case = TRUE)
  x <- toupper(x)
  if (x == "MT") x <- "M"
  out <- paste0("chr", x)
  valid <- paste0("chr", c(seq_len(22), "X", "Y", "M"))
  if (!out %in% valid) {
    stop("Unknown chromosome \"", x, "\". Use 1-22, X, Y or M (with or without ",
         "the \"chr\" prefix).", call. = FALSE)
  }
  out
}

require_suggested <- function(pkgs, purpose) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop(purpose, " needs the Bioconductor package(s) ",
         paste0("'", missing, "'", collapse = ", "), ". Install with:\n",
         "  BiocManager::install(c(",
         paste0("\"", missing, "\"", collapse = ", "), "))", call. = FALSE)
  }
  invisible(TRUE)
}
