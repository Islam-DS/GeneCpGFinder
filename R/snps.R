#' Common SNPs under primers
#'
#' Looks up common single-nucleotide polymorphisms (dbSNP 155 "common"
#' variants, via the UCSC Genome Browser API) that fall under the primers
#' (and qMSP probe) of [marker_primers()]. A SNP under a primer can stop the
#' primer from binding in people who carry the other allele, and one within
#' the 5 bases at the primer's 3' end is the most harmful. SNPs that remove a
#' CpG also change the methylation readout.
#'
#' Needs an internet connection.
#'
#' @param x A primer table from [marker_primers()] (columns `chromosome`,
#'   `strand`, `amplicon_start`, `amplicon_end` and the primer sequences).
#' @param maf Minimum minor allele frequency, in any population reported by
#'   dbSNP, for a SNP to count. Default 0.01.
#' @param three_prime Number of 3'-terminal bases where a SNP makes the
#'   primer unsafe. Default 5.
#'
#' @return `x` with extra columns: one `snps_<primer>` column per primer
#'   (e.g. `snps_m_forward`) listing SNPs as `rsID(MAF, distance from the
#'   3' end)`, `n_snps` (SNPs under any primer or probe), `snp_3prime`
#'   (`TRUE` when a SNP lies within `three_prime` bases of a primer's 3' end)
#'   and `snp_ok` (`TRUE` when no SNP is under a primer's 3' end).
#' @references Sherry ST, Ward MH, Kholodov M, et al. (2001). dbSNP: the NCBI
#'   database of genetic variation. *Nucleic Acids Res* 29(1):308-311.
#'   \doi{10.1093/nar/29.1.308}
#' @seealso [marker_primers()] with `check_snps = TRUE`.
#' @export
#' @examples
#' if (interactive()) {
#' pr <- marker_primers("GSTP1", cancer = "PRAD")
#' primer_snps(pr)
#' }
primer_snps <- function(x, maf = 0.01, three_prime = 5) {
  require_suggested(c("curl", "jsonlite"), "primer_snps()")
  need <- c("chromosome", "strand", "amplicon_start", "amplicon_end")
  if (!is.data.frame(x) || !all(need %in% names(x))) {
    stop("`x` must be a primer table from marker_primers().", call. = FALSE)
  }
  check_fraction(maf, "maf")
  three_prime <- check_count(three_prime, "three_prime", min = 1)
  if (nrow(x) == 0L) return(x)
  pcols <- intersect(c("m_forward", "m_reverse", "u_forward", "u_reverse",
                       "forward", "reverse", "probe"), names(x))

  out_cols <- lapply(pcols, function(...) character(nrow(x)))
  names(out_cols) <- paste0("snps_", pcols)
  n_snps <- integer(nrow(x))
  at_3p <- logical(nrow(x))
  for (i in seq_len(nrow(x))) {
    r <- x[i, ]
    snps <- dbsnp_common(r$chromosome, r$amplicon_start - 10L, r$amplicon_end + 10L)
    snps <- snps[snps$maf >= maf, , drop = FALSE]
    seen <- character()
    for (p in pcols) {
      iv <- primer_interval(r, p)
      if (is.null(iv)) next
      hit <- snps[snps$position >= iv$start & snps$position <= iv$end, , drop = FALSE]
      if (nrow(hit) == 0L) next
      d3 <- if (iv$three_prime_at_end) iv$end - hit$position else hit$position - iv$start
      if (p != "probe" && any(d3 < three_prime)) at_3p[i] <- TRUE
      seen <- union(seen, hit$name)
      out_cols[[paste0("snps_", p)]][i] <- paste(
        sprintf("%s(%.2f,%s)", hit$name, hit$maf,
                if (p == "probe") "probe" else paste0("3'-", d3)),
        collapse = "; ")
    }
    n_snps[i] <- length(seen)
  }
  x <- cbind(x, as.data.frame(out_cols, stringsAsFactors = FALSE))
  x$n_snps <- n_snps
  x$snp_3prime <- at_3p
  x$snp_ok <- !at_3p
  x
}

# Internal ------------------------------------------------------------------

# Genomic interval (hg38, plus coordinates) of a primer of a marker_primers()
# row. Forward primers start at the amplicon start of the designed strand and
# reverse primers end at its end; unmethylated MSP primers share the 3' end
# of the methylated ones and may be longer at the 5' end.
primer_interval <- function(r, col) {
  seq <- r[[col]]
  if (is.null(seq) || is.na(seq) || !nzchar(seq)) return(NULL)
  len <- nchar(seq)
  fwd_m <- if (!is.null(r$m_forward)) r$m_forward else r$forward
  rev_m <- if (!is.null(r$m_reverse)) r$m_reverse else r$reverse
  plus <- r$strand == "plus"
  if (col == "probe") {
    if (is.null(r$probe_offset) || is.na(r$probe_offset)) return(NULL)
    s_rel <- r$probe_offset + 1L
    e_rel <- s_rel + len - 1L
    if (plus) {
      return(list(start = r$amplicon_start + s_rel - 1L,
                  end = r$amplicon_start + e_rel - 1L, three_prime_at_end = TRUE))
    }
    return(list(start = r$amplicon_end - e_rel + 1L, end = r$amplicon_end - s_rel + 1L,
                three_prime_at_end = FALSE))
  }
  is_fwd <- grepl("forward", col)
  # 3' end position on the designed strand, measured from the amplicon start
  # of that strand.
  if (is_fwd) {
    end3 <- nchar(fwd_m)                 # last base of forward primer
    s_rel <- end3 - len + 1L
    e_rel <- end3
  } else {
    size <- r$amplicon_end - r$amplicon_start + 1L
    start3 <- size - nchar(rev_m) + 1L   # first base of reverse primer site
    s_rel <- start3
    e_rel <- start3 + len - 1L
  }
  if (plus) {
    list(start = r$amplicon_start + s_rel - 1L, end = r$amplicon_start + e_rel - 1L,
         three_prime_at_end = is_fwd)
  } else {
    list(start = r$amplicon_end - e_rel + 1L, end = r$amplicon_end - s_rel + 1L,
         three_prime_at_end = !is_fwd)
  }
}

# Common dbSNP 155 variants in a region (1-based positions), cached.
dbsnp_common <- function(chromosome, start, end) {
  key <- paste(chromosome, start, end)
  cache <- .gcf_cache$dbsnp %||% list()
  if (!is.null(cache[[key]])) return(cache[[key]])
  url <- sprintf("%s/getData/track?genome=hg38;track=dbSnp155Common;chrom=%s;start=%d;end=%d",
                 ucsc_api(), chromosome, as.integer(start) - 1L, as.integer(end))
  res <- ucsc_get(url)
  v <- res$dbSnp155Common
  out <- if (is.null(v) || length(v) == 0L || NROW(v) == 0L) {
    data.frame(name = character(), position = integer(), maf = numeric())
  } else {
    maf <- vapply(strsplit(as.character(v$minorAlleleFreq), ",", fixed = TRUE),
                  function(f) {
                    f <- suppressWarnings(as.numeric(f))
                    f <- f[is.finite(f)]
                    if (length(f)) max(f) else NA_real_
                  }, numeric(1))
    # Single-base variants: chromStart is 0-based. Indels cover a range;
    # use their first base.
    data.frame(name = v$name, position = as.integer(v$chromStart) + 1L,
               maf = maf, stringsAsFactors = FALSE)
  }
  out$maf[is.na(out$maf)] <- 0
  cache[[key]] <- out
  .gcf_cache$dbsnp <- cache
  out
}
