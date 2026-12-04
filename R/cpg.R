#' CpG statistics of DNA sequences
#'
#' Counts CpG dinucleotides and computes GC content and the observed/expected
#' CpG ratio for each sequence:
#'
#' \deqn{CpG_{o/e} = \frac{n_{CpG} \times N}{n_C \times n_G}}{CpG o/e = n_CpG * N / (n_C * n_G)}
#'
#' where `N` is the number of A, C, G and T bases (ambiguous `N` bases are left
#' out of `N` and of the GC content). Case is ignored, so soft-masked sequence
#' works.
#'
#' @param sequences Character vector of DNA sequences, or a Biostrings
#'   `DNAString`/`DNAStringSet`. Only A, C, G, T and N are allowed.
#'
#' @return A data frame with one row per sequence: `id` (the names of
#'   `sequences`, or their position), `length`, `n_cpg`, `gc_content`
#'   (0-1) and `cpg_oe` (`NA` when the sequence has no C or no G).
#' @references Gardiner-Garden M, Frommer M (1987). CpG islands in vertebrate
#'   genomes. *J Mol Biol* 196(2):261-282. \doi{10.1016/0022-2836(87)90689-9}
#' @export
#' @examples
#' cpg_stats(c(island = "CGCGGCGCATCGCGCG", poor = "ATTATAAGCTTAAT"))
cpg_stats <- function(sequences) {
  seqs <- as_dna(sequences)
  count <- function(pattern) {
    (nchar(seqs) - nchar(gsub(pattern, "", seqs, fixed = TRUE))) / nchar(pattern)
  }
  n_c <- count("C")
  n_g <- count("G")
  n_valid <- nchar(seqs) - count("N")
  n_cpg <- count("CG")

  data.frame(
    id         = names(seqs) %||% as.character(seq_along(seqs)),
    length     = nchar(seqs),
    n_cpg      = as.integer(n_cpg),
    gc_content = ifelse(n_valid > 0, (n_c + n_g) / n_valid, NA_real_),
    cpg_oe     = ifelse(n_c > 0 & n_g > 0, n_cpg * n_valid / (n_c * n_g), NA_real_),
    stringsAsFactors = FALSE
  )
}

#' Find CpG islands in a DNA sequence
#'
#' Scans a sequence with a sliding window and reports CpG islands using the
#' Gardiner-Garden and Frommer (1987) criteria: length at least 200 bp, GC
#' content at least 50% and observed/expected CpG ratio at least 0.6.
#'
#' Algorithm: every window that meets the GC and o/e thresholds is marked;
#' overlapping or touching windows are merged into one region; each region is
#' trimmed so it starts at its first CpG and ends at its last CpG (a window
#' that only partly covers a CpG-rich stretch would otherwise drag the edges
#' into the flanking sequence); finally each region is re-checked against all
#' three thresholds as a whole.
#'
#' @param sequence A single DNA sequence (character string or `DNAString`).
#' @param min_length Minimum island length in bases. Default 200.
#' @param min_gc Minimum GC content (0-1). Default 0.5.
#' @param min_oe Minimum observed/expected CpG ratio. Default 0.6.
#' @param window Width of the sliding window in bases. Default 200.
#'
#' @return A data frame with one row per island: `start`, `end` (1-based
#'   positions in `sequence`), `length`, `n_cpg`, `gc_content` and `cpg_oe`.
#'   Zero rows when there is no island.
#' @references Gardiner-Garden M, Frommer M (1987). CpG islands in vertebrate
#'   genomes. *J Mol Biol* 196(2):261-282. \doi{10.1016/0022-2836(87)90689-9}
#' @export
#' @examples
#' set.seed(1)
#' at_rich <- paste(sample(c("A", "T"), 300, replace = TRUE), collapse = "")
#' cg_rich <- paste(rep("CGGCGCAT", 40), collapse = "")
#' find_cpg_islands(paste0(at_rich, cg_rich, at_rich))
find_cpg_islands <- function(sequence, min_length = 200, min_gc = 0.5,
                             min_oe = 0.6, window = 200) {
  seq <- as_dna(sequence)
  if (length(seq) != 1L) {
    stop("`sequence` must be a single DNA sequence.", call. = FALSE)
  }
  min_length <- check_count(min_length, "min_length", min = 1)
  window <- check_count(window, "window", min = 2)
  check_fraction(min_gc, "min_gc")
  check_fraction(min_oe, "min_oe")

  empty <- data.frame(start = integer(), end = integer(), length = integer(),
                      n_cpg = integer(), gc_content = numeric(), cpg_oe = numeric())
  ws <- window_stats(seq, window)
  if (is.null(ws)) return(empty)

  pass <- which(!is.na(ws$gc) & !is.na(ws$oe) & ws$gc >= min_gc & ws$oe >= min_oe)
  if (length(pass) == 0L) return(empty)

  starts <- ws$start[pass]
  ends <- ws$end[pass]
  new_region <- c(TRUE, starts[-1L] > ends[-length(ends)] + 1L)
  region <- cumsum(new_region)
  reg_start <- as.integer(tapply(starts, region, min))
  reg_end <- as.integer(tapply(ends, region, max))

  # Trim each region to the span from its first to its last CpG.
  cpg_pos <- gregexpr("CG", substring(seq, reg_start, reg_end), fixed = TRUE)
  first_cpg <- vapply(cpg_pos, function(p) p[1L], integer(1))
  last_cpg <- vapply(cpg_pos, function(p) p[length(p)], integer(1))
  has_cpg <- first_cpg > 0L
  reg_end <- ifelse(has_cpg, reg_start + last_cpg, reg_end)  # include the G
  reg_start <- ifelse(has_cpg, reg_start + first_cpg - 1L, reg_start)

  stats <- cpg_stats(substring(seq, reg_start, reg_end))
  out <- data.frame(start = reg_start, end = reg_end, length = stats$length,
                    n_cpg = stats$n_cpg, gc_content = stats$gc_content,
                    cpg_oe = stats$cpg_oe)
  keep <- out$length >= min_length & !is.na(out$cpg_oe) &
    out$gc_content >= min_gc & out$cpg_oe >= min_oe
  out <- out[keep, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Classify promoters by CpG content
#'
#' Assigns each sequence to one of the three promoter classes of Weber et al.
#' (2007), based on sliding windows of 500 bp:
#' * `"HCP"` (high-CpG): some window has GC content >= 0.55 **and**
#'   CpG o/e >= 0.75.
#' * `"LCP"` (low-CpG): no window has CpG o/e >= 0.48.
#' * `"ICP"` (intermediate): everything else.
#'
#' A sequence shorter than `window` is scored as a single window.
#'
#' @param sequences Character vector of DNA sequences (or a `DNAStringSet`),
#'   typically from [promoter_sequences()].
#' @param window Window width in bases. Default 500.
#' @param hcp_gc,hcp_oe GC and o/e thresholds for HCP.
#' @param lcp_oe o/e threshold below which (in every window) a promoter is LCP.
#'
#' @return A character vector of `"HCP"`, `"ICP"` or `"LCP"`, named like
#'   `sequences`. `NA` for an empty sequence.
#' @references Weber M, Hellmann I, Stadler MB, et al. (2007). Distribution,
#'   silencing potential and evolutionary impact of promoter DNA methylation in
#'   the human genome. *Nat Genet* 39(4):457-466. \doi{10.1038/ng1990}
#' @export
#' @examples
#' classify_promoter(c(
#'   cpg_rich = paste(rep("CGGCGCAT", 70), collapse = ""),
#'   cpg_poor = paste(rep("ATGCATTA", 70), collapse = "")
#' ))
classify_promoter <- function(sequences, window = 500, hcp_gc = 0.55,
                              hcp_oe = 0.75, lcp_oe = 0.48) {
  seqs <- as_dna(sequences)
  window <- check_count(window, "window", min = 2)
  check_fraction(hcp_gc, "hcp_gc")
  check_fraction(hcp_oe, "hcp_oe")
  check_fraction(lcp_oe, "lcp_oe")

  one <- function(s) {
    if (!nzchar(s)) return(NA_character_)
    ws <- window_stats(s, min(window, nchar(s)))
    gc <- ws$gc
    oe <- ws$oe
    ok <- !is.na(gc) & !is.na(oe)
    if (any(ok & gc >= hcp_gc & oe >= hcp_oe)) return("HCP")
    if (!any(ok & oe >= lcp_oe)) return("LCP")
    "ICP"
  }
  vapply(seqs, one, character(1), USE.NAMES = !is.null(names(seqs)))
}

# Internal ------------------------------------------------------------------

as_dna <- function(x) {
  if (methods::is(x, "XString") || methods::is(x, "XStringSet")) {
    x <- as.character(x)
  }
  if (!is.character(x)) {
    stop("DNA input must be a character vector or a Biostrings DNAString(Set).",
         call. = FALSE)
  }
  if (anyNA(x)) stop("DNA input contains NA.", call. = FALSE)
  out <- toupper(x)
  bad <- grepl("[^ACGTN]", out)
  if (any(bad)) {
    stop("DNA input may only contain A, C, G, T or N; problem in sequence(s) ",
         format_list(which(bad)), ".", call. = FALSE)
  }
  names(out) <- names(x)
  out
}

# GC content and CpG o/e for every window of width `window` (step 1), in
# linear time from cumulative counts. `seq` is a single upper-case string.
window_stats <- function(seq, window) {
  b <- strsplit(seq, "", fixed = TRUE)[[1L]]
  n <- length(b)
  if (n < window) return(NULL)

  is_c <- b == "C"
  is_g <- b == "G"
  is_valid <- b != "N"
  is_cg <- c(is_c[-n] & is_g[-1L], FALSE)  # CpG starting at position i

  starts <- seq_len(n - window + 1L)
  ends <- starts + window - 1L
  csum <- function(v) c(0L, cumsum(v))
  in_window <- function(v) { cs <- csum(v); cs[ends + 1L] - cs[starts] }

  n_c <- in_window(is_c)
  n_g <- in_window(is_g)
  n_valid <- in_window(is_valid)
  cs_cg <- csum(is_cg)
  n_cg <- cs_cg[ends] - cs_cg[starts]  # CpGs fully inside the window

  list(
    start = starts,
    end = ends,
    gc = ifelse(n_valid > 0, (n_c + n_g) / n_valid, NA_real_),
    oe = ifelse(n_c > 0 & n_g > 0, n_cg * n_valid / (n_c * n_g), 0)
  )
}
