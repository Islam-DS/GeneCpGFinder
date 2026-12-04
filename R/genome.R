# Access to the hg38 genome sequence.
#
# The default source is BSgenome.Hsapiens.UCSC.hg38. When it is not installed
# (or `genome = "online"`), short regions are read from the UCSC Genome
# Browser REST API instead (https://api.genome.ucsc.edu), so promoter
# sequences and marker primers also work on a lightweight installation such
# as the online app. Genome-wide searches (primer_specificity()) always need
# the BSgenome package.

hg38_lengths <- c(
  chr1 = 248956422L, chr2 = 242193529L, chr3 = 198295559L, chr4 = 190214555L,
  chr5 = 181538259L, chr6 = 170805979L, chr7 = 159345973L, chr8 = 145138636L,
  chr9 = 138394717L, chr10 = 133797422L, chr11 = 135086622L, chr12 = 133275309L,
  chr13 = 114364328L, chr14 = 107043718L, chr15 = 101991189L, chr16 = 90338345L,
  chr17 = 83257441L, chr18 = 80373285L, chr19 = 58617616L, chr20 = 64444167L,
  chr21 = 46709983L, chr22 = 50818468L, chrX = 156040895L, chrY = 57227415L,
  chrM = 16569L
)

ucsc_api <- function() getOption("GeneCpGFinder.ucsc_api", "https://api.genome.ucsc.edu")

# A genome source: a BSgenome object, or the string "online".
resolve_genome <- function(genome) {
  if (identical(genome, "online")) {
    require_suggested(c("curl", "jsonlite"), "Reading the genome online")
    return("online")
  }
  if (is.null(genome)) {
    if (!identical(getOption("GeneCpGFinder.genome"), "online") && !lite_mode() &&
        all(vapply(c("BSgenome", "GenomeInfoDb", "Biostrings",
                     "BSgenome.Hsapiens.UCSC.hg38"),
                   requireNamespace, logical(1), quietly = TRUE))) {
      return(getExportedValue("BSgenome.Hsapiens.UCSC.hg38",
                              "BSgenome.Hsapiens.UCSC.hg38"))
    }
    if (all(vapply(c("curl", "jsonlite"), requireNamespace, logical(1), quietly = TRUE))) {
      return("online")
    }
    require_suggested(c("BSgenome", "GenomeInfoDb", "Biostrings",
                        "BSgenome.Hsapiens.UCSC.hg38"), "Reading genome sequences")
  }
  require_suggested(c("BSgenome", "GenomeInfoDb", "Biostrings"), "Reading genome sequences")
  if (!methods::is(genome, "BSgenome")) {
    stop("`genome` must be a BSgenome object, \"online\" or NULL.", call. = FALSE)
  }
  genome
}

# A BSgenome is required (whole-genome searches).
resolve_bsgenome <- function(genome, purpose) {
  if (is.null(genome)) {
    require_suggested(c("BSgenome", "GenomeInfoDb", "Biostrings",
                        "BSgenome.Hsapiens.UCSC.hg38"), purpose)
    return(getExportedValue("BSgenome.Hsapiens.UCSC.hg38", "BSgenome.Hsapiens.UCSC.hg38"))
  }
  g <- resolve_genome(genome)
  if (identical(g, "online")) {
    stop(purpose, " searches the whole genome and needs BSgenome.Hsapiens.UCSC.hg38.",
         call. = FALSE)
  }
  g
}

genome_seqlengths <- function(genome, chromosomes) {
  if (identical(genome, "online")) return(hg38_lengths[chromosomes])
  GenomeInfoDb::seqlengths(genome)[chromosomes]
}

# Upper-case sequences of regions (vectorised), reverse-complemented for
# strand "-".
genome_sequence <- function(genome, chromosome, start, end, strand = "+") {
  n <- length(chromosome)
  strand <- rep_len(strand, n)
  if (!identical(genome, "online")) {
    s <- BSgenome::getSeq(genome, names = chromosome, start = start, end = end,
                          strand = strand)
    return(toupper(as.character(s)))
  }
  out <- vapply(seq_len(n), function(i) {
    ucsc_sequence(chromosome[i], start[i], end[i])
  }, character(1))
  minus <- strand == "-"
  out[minus] <- reverse_complement(out[minus])
  out
}

# One region from the UCSC REST API (1-based, inclusive), cached.
ucsc_sequence <- function(chromosome, start, end) {
  key <- paste(chromosome, start, end)
  cache <- .gcf_cache$ucsc_seq %||% list()
  if (!is.null(cache[[key]])) return(cache[[key]])
  url <- sprintf("%s/getData/sequence?genome=hg38;chrom=%s;start=%d;end=%d",
                 ucsc_api(), chromosome, as.integer(start) - 1L, as.integer(end))
  res <- ucsc_get(url)
  dna <- toupper(res$dna)
  if (is.null(dna) || nchar(dna) != end - start + 1L) {
    stop("The UCSC API returned an unexpected sequence for ", chromosome, ":",
         start, "-", end, ".", call. = FALSE)
  }
  if (length(cache) > 200L) cache <- list()
  cache[[key]] <- dna
  .gcf_cache$ucsc_seq <- cache
  dna
}

ucsc_get <- function(url) {
  h <- curl::new_handle()
  curl::handle_setopt(h, timeout = 120, connecttimeout = 30)
  res <- tryCatch(curl::curl_fetch_memory(url, handle = h), error = function(e) {
    stop("Could not reach the UCSC Genome Browser API (", conditionMessage(e),
         "). An internet connection is needed.", call. = FALSE)
  })
  if (res$status_code != 200L) {
    stop("The UCSC Genome Browser API returned HTTP ", res$status_code, ".", call. = FALSE)
  }
  jsonlite::fromJSON(rawToChar(res$content), simplifyVector = TRUE)
}

# Lite mode (options(GeneCpGFinder.lite = TRUE)): read genome sequences from
# the UCSC API and the 450K annotation from the hosted probe table even when
# the large Bioconductor packages are installed. Used for web servers with
# little memory.
lite_mode <- function() isTRUE(getOption("GeneCpGFinder.lite"))
