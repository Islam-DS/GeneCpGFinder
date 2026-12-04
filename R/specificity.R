#' Genome-wide specificity of bisulfite primers
#'
#' Searches the whole bisulfite-converted human genome (hg38, both strands)
#' for every site where a primer pair could amplify, like an in-silico PCR.
#' A pair is specific when it gives exactly one strong product (at most 3
#' mismatches over both primers): the intended one. Weaker products are still
#' listed.
#'
#' Method (similar in spirit to BiSearch, Tusnady et al. 2005):
#' * both genomic strands are converted in silico assuming no methylation
#'   (all C to T). Cytosines in the primers are also read as T, so CpG
#'   positions match whether or not the off-target site is methylated;
#' * candidate binding sites are found by exact matching of the 3'-terminal
#'   `anchor` bases of each primer (a 3' mismatch blocks extension), for all
#'   primers at once with an Aho-Corasick dictionary;
#' * a site is kept if the whole primer has at most `max_mismatch`
#'   mismatches;
#' * a product is any forward site followed, on the same converted strand and
#'   within `max_product` bases, by a reverse site.
#'
#' Products primed by the same primer at both ends are not considered.
#' Reading and converting the genome takes about one to two minutes, the
#' same for one pair or a thousand, so check many pairs in one call.
#'
#' @param forward,reverse Character vectors of primer pairs, 5' to 3'. The
#'   degenerate codes `Y` (forward) and `R` (reverse) are accepted.
#' @param genome A `BSgenome` for hg38, or `NULL` for
#'   `BSgenome.Hsapiens.UCSC.hg38`.
#' @param anchor Number of 3'-terminal bases that must match exactly.
#'   Default 15.
#' @param max_mismatch Maximum mismatches over the whole primer. Default 3.
#' @param max_product Longest product considered, bp. Default 2000.
#' @param chromosomes Chromosomes to search. Default: chr1-22, X and Y.
#'
#' @return A data frame with one row per pair: `pair`, `forward`, `reverse`,
#'   `n_products` (`NA` for repetitive primers whose 3' end has more than
#'   100,000 candidate sites), `n_strong_products` (at most 3 mismatches),
#'   `specific` (`TRUE` when exactly one strong product),
#'   `n_forward_sites`, `n_reverse_sites` and `products` (a short text
#'   summary, best matches first). Full product coordinates (hg38) are in the
#'   `products` attribute.
#' @references Tusnady GE, Simon I, Varadi A, Aranyi T (2005). BiSearch:
#'   primer-design and search tool for PCR on bisulfite-treated genomes.
#'   *Nucleic Acids Res* 33(1):e9. \doi{10.1093/nar/gni012}
#' @seealso [bisulfite_pcr()] for a single region, [marker_primers()].
#' @export
#' @examples
#' if (interactive()) {
#' primer_specificity("TTCGGGGTGTAGCGGTCGTC", "GCCCCAATACTAAATCACGACG")
#' }
primer_specificity <- function(forward, reverse, genome = NULL, anchor = 15,
                               max_mismatch = 3, max_product = 2000,
                               chromosomes = NULL) {
  require_suggested("Biostrings", "primer_specificity()")
  if (!is.character(forward) || !is.character(reverse) ||
      length(forward) != length(reverse) || length(forward) == 0L ||
      anyNA(forward) || anyNA(reverse)) {
    stop("`forward` and `reverse` must be character vectors of the same length.",
         call. = FALSE)
  }
  anchor <- check_count(anchor, "anchor", min = 8)
  max_mismatch <- check_count(max_mismatch, "max_mismatch")
  max_product <- check_count(max_product, "max_product", min = 2)
  genome <- resolve_bsgenome(genome, "primer_specificity()")
  if (is.null(chromosomes)) {
    chromosomes <- paste0("chr", c(seq_len(22), "X", "Y"))
  }
  chromosomes <- intersect(chromosomes, GenomeInfoDb::seqnames(genome))
  if (length(chromosomes) == 0L) stop("No valid `chromosomes`.", call. = FALSE)

  check_primers <- function(x, name, allowed) {
    x <- toupper(x)
    if (any(grepl(sprintf("[^ACGT%s]", allowed), x))) {
      stop("`", name, "` may only contain A, C, G, T or ", allowed, ".", call. = FALSE)
    }
    if (any(nchar(x) < anchor)) {
      stop("Every primer must be at least `anchor` (", anchor, ") bases long.",
           call. = FALSE)
    }
    x
  }
  fwd <- check_primers(forward, "forward", "Y")
  rev <- check_primers(reverse, "reverse", "R")
  # Template-sense patterns on the converted template (R in a reverse primer
  # becomes Y), with C and Y read as T.
  conv <- function(x) chartr("CY", "TT", x)
  f_sense <- conv(fwd)
  r_sense <- conv(reverse_complement(rev))
  # A sequence on the converted minus strand appears on plus coordinates as
  # its reverse complement in the G-to-A converted plus strand.
  f_anti <- reverse_complement(f_sense)
  r_anti <- reverse_complement(r_sense)

  np <- length(fwd)
  k <- anchor
  last_k <- function(x) substring(x, nchar(x) - k + 1L, nchar(x))
  first_k <- function(x) substring(x, 1L, k)
  # Patterns: 1..np forward, np+1..2np reverse. Anchor = primer 3' end.
  plus_full <- c(f_sense, r_sense)
  plus_anchor <- c(last_k(f_sense), first_k(r_sense))
  plus_anchor_at_end <- rep(c(TRUE, FALSE), each = np)
  minus_full <- c(f_anti, r_anti)
  minus_anchor <- c(first_k(f_anti), last_k(r_anti))
  minus_anchor_at_end <- rep(c(FALSE, TRUE), each = np)

  dict_plus <- Biostrings::PDict(Biostrings::DNAStringSet(plus_anchor))
  dict_minus <- Biostrings::PDict(Biostrings::DNAStringSet(minus_anchor))

  max_sites <- 1e5
  anchor_hits <- numeric(np)
  sites <- list()
  for (chr in chromosomes) {
    dna <- genome[[chr]]
    for (strand in c("plus", "minus")) {
      if (strand == "plus") {
        tmpl <- Biostrings::chartr("C", "T", dna)
        hits <- Biostrings::matchPDict(dict_plus, tmpl)
        full <- plus_full
        at_end <- plus_anchor_at_end
      } else {
        tmpl <- Biostrings::chartr("G", "A", dna)
        hits <- Biostrings::matchPDict(dict_minus, tmpl)
        full <- minus_full
        at_end <- minus_anchor_at_end
      }
      starts <- Biostrings::startIndex(hits)
      n_hits <- lengths(starts)
      # Anchors with very many hits (low-complexity primers) are only
      # counted; checking each site would cost too much and the primer is
      # unusable anyway.
      anchor_hits <- anchor_hits + n_hits[seq_len(np)] + n_hits[np + seq_len(np)]
      too_many <- rep(anchor_hits > max_sites, 2L)
      n_hits[too_many] <- 0L
      starts[too_many] <- list(NULL)
      if (sum(n_hits) == 0L) next
      pat <- rep(seq_along(full), n_hits)
      a_start <- unlist(starts, use.names = FALSE)
      len <- nchar(full[pat])
      s <- ifelse(at_end[pat], a_start + k - len, a_start)
      e <- s + len - 1L
      ok <- s >= 1L & e <= length(tmpl)
      if (!any(ok)) next
      pat <- pat[ok]
      s <- s[ok]
      e <- e[ok]
      seqs <- as.character(Biostrings::Views(tmpl, start = s, end = e))
      mm <- mismatches_equal_length(seqs, full[pat])
      keep <- mm <= max_mismatch
      if (!any(keep)) next
      sites[[length(sites) + 1L]] <- data.frame(
        chromosome = chr, strand = strand, pattern = pat[keep],
        start = s[keep], end = e[keep], mismatches = mm[keep])
    }
    rm(dna, tmpl)
  }
  sites <- if (length(sites)) do.call(rbind, sites) else
    data.frame(chromosome = character(), strand = character(), pattern = integer(),
               start = integer(), end = integer(), mismatches = integer())
  sites$pair <- ifelse(sites$pattern > np, sites$pattern - np, sites$pattern)
  sites$primer <- ifelse(sites$pattern > np, "reverse", "forward")

  summary <- lapply(seq_len(np), function(i) {
    x <- sites[sites$pair == i, , drop = FALSE]
    prods <- list()
    for (key in unique(paste(x$chromosome, x$strand))) {
      y <- x[paste(x$chromosome, x$strand) == key, , drop = FALSE]
      f <- y[y$primer == "forward", , drop = FALSE]
      r <- y[y$primer == "reverse", , drop = FALSE]
      if (nrow(f) == 0L || nrow(r) == 0L) next
      # The upstream primer is forward on the plus template and reverse on
      # the minus template (plus coordinates). Pair each upstream site with
      # downstream sites that start after it and end within max_product.
      if (y$strand[1] == "plus") {
        up <- f
        down <- r
      } else {
        up <- r
        down <- f
      }
      down <- down[order(down$start), , drop = FALSE]
      lo <- findInterval(up$start, down$start) + 1L
      hi <- findInterval(up$start + max_product - 1L, down$end)
      cnt <- pmax(hi - lo + 1L, 0L)
      if (sum(cnt) == 0L) next
      ui <- rep(seq_len(nrow(up)), cnt)
      di <- sequence(cnt[cnt > 0], from = lo[cnt > 0])
      fw <- if (y$strand[1] == "plus") up[ui, ] else down[di, ]
      rv <- if (y$strand[1] == "plus") down[di, ] else up[ui, ]
      prods[[length(prods) + 1L]] <- data.frame(
        pair = i, chromosome = y$chromosome[1], strand = y$strand[1],
        start = up$start[ui], end = down$end[di],
        size = down$end[di] - up$start[ui] + 1L,
        mismatches_forward = fw$mismatches, mismatches_reverse = rv$mismatches)
    }
    p <- if (length(prods)) do.call(rbind, prods) else NULL
    if (!is.null(p)) {
      p <- p[order(p$mismatches_forward + p$mismatches_reverse, p$size), , drop = FALSE]
    }
    n_prod <- if (is.null(p)) 0L else nrow(p)
    n_strong <- if (is.null(p)) 0L else
      sum(p$mismatches_forward + p$mismatches_reverse <= 3L)
    text <- if (is.null(p)) "" else paste(utils::head(sprintf(
      "%s:%d-%d(%s,%dbp,%dmm)", p$chromosome, p$start, p$end,
      ifelse(p$strand == "plus", "+", "-"), p$size,
      p$mismatches_forward + p$mismatches_reverse), 5), collapse = "; ")
    if (anchor_hits[i] > max_sites) {
      n_prod <- NA_integer_
      n_strong <- NA_integer_
      text <- sprintf("repetitive: >%d binding sites for the 3' end", as.integer(max_sites))
    }
    row <- data.frame(pair = i, forward = forward[i], reverse = reverse[i],
                      n_products = n_prod, n_strong_products = n_strong,
                      specific = isTRUE(n_strong == 1L),
                      n_forward_sites = sum(x$primer == "forward"),
                      n_reverse_sites = sum(x$primer == "reverse"),
                      products = text, stringsAsFactors = FALSE)
    list(row = row, products = p)
  })
  out <- do.call(rbind, lapply(summary, `[[`, "row"))
  products <- lapply(summary, `[[`, "products")
  products <- products[!vapply(products, is.null, logical(1))]
  attr(out, "products") <- if (length(products)) do.call(rbind, products) else NULL
  out
}

# Mismatch counts between plain sequences of equal length (vectorised).
mismatches_equal_length <- function(a, b) {
  vapply(seq_along(a), function(i) {
    sum(utf8ToInt(a[i]) != utf8ToInt(b[i]))
  }, integer(1))
}
