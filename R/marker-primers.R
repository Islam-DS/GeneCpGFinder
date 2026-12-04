#' Primers for a cancer methylation marker
#'
#' Goes from a gene and a cancer type to ready-to-order primers in one step:
#'
#' 1. picks the 450K probe that best separates tumour from normal tissue in
#'    the TCGA cohort (`best_probe` of [promoter_methylation()]), unless
#'    `probe` is given;
#' 2. finds that CpG in the hg38 genome by matching the probe's genomic
#'    context sequence from the Illumina annotation, so no hg19-to-hg38
#'    liftover is needed;
#' 3. designs MSP ([design_msp_primers()]), BSP ([design_bsp_primers()]) or
#'    qMSP ([design_qmsp_primers()])
#'    primers on both bisulfite-converted strands of the surrounding region,
#'    keeping only amplicons that contain the probe CpG.
#'
#' Primers are designed for the region around the probe only; check their
#' specificity genome-wide with [primer_specificity()] and for common SNPs
#' with [primer_snps()] before ordering.
#'
#' @param gene A single gene symbol.
#' @param cancer A single TCGA cohort code (e.g. `"PRAD"`), used to choose
#'   the probe. Not needed when `probe` is given.
#' @param type `"MSP"` (default), `"BSP"` or `"qMSP"` (MethyLight primers
#'   and probe, see [design_qmsp_primers()]).
#' @param probe Optional 450K probe ID (e.g. `"cg02879662"`) to design around.
#' @param region Gene regions searched for the best probe, as in
#'   [promoter_methylation()]. Use `NULL` for markers in the gene body.
#' @param flank Bases on each side of the probe CpG to design in. Default 400.
#' @param n Number of primer sets to return.
#' @param cfdna Design for plasma cell-free DNA: short amplicons (60-100 bp
#'   for MSP and qMSP, 80-150 bp for BSP), since cfDNA fragments are about
#'   167 bp long. Ignored when `product_size` is given. Default `FALSE`.
#' @param check_snps Check the primers for common SNPs with [primer_snps()]
#'   (internet needed) and rank sets without a SNP near a primer 3' end
#'   first. Default `FALSE`.
#' @param genome A `BSgenome` for hg38, `"online"` for the UCSC Genome
#'   Browser API, or `NULL` to use `BSgenome.Hsapiens.UCSC.hg38` when
#'   installed and the UCSC API otherwise.
#' @param ... Further design settings passed to [design_msp_primers()],
#'   [design_bsp_primers()] or [design_qmsp_primers()], e.g. `product_size`
#'   or `tm`.
#'
#' @return A data frame of primer sets, best first: `gene`, `probe_id` (the
#'   450K probe), `strand` (genomic strand whose converted form the primers
#'   amplify), `chromosome`, `amplicon_start`, `amplicon_end` (hg38),
#'   `probe_position` (hg38 position of the probe CpG), followed by the
#'   columns of the design function (without `rank`, `start`, `end` and
#'   `probe_start`; qMSP gets `probe_offset`, the probe start relative to the
#'   amplicon on the designed strand). The TCGA statistics of the probe are in the `evidence`
#'   attribute when `cancer` was used.
#' @seealso [bisulfite_pcr()] to check primers in silico.
#' @export
#' @examples
#' if (interactive()) {
#' marker_primers("GSTP1", cancer = "PRAD")
#' marker_primers("SEPT9", cancer = "COAD", type = "BSP")
#'
#' # short amplicons for plasma cfDNA, checked for common SNPs
#' marker_primers("SEPT9", cancer = "COAD", type = "qMSP", cfdna = TRUE,
#'                check_snps = TRUE)
#' }
marker_primers <- function(gene, cancer = NULL, type = c("MSP", "BSP", "qMSP"), probe = NULL,
                           region = promoter_regions, flank = 400, n = 3,
                           cfdna = FALSE, check_snps = FALSE, genome = NULL, ...) {
  type <- match.arg(type)
  if (!is.character(gene) || length(gene) != 1L || is.na(gene) || !nzchar(gene)) {
    stop("`gene` must be a single gene symbol.", call. = FALSE)
  }
  flank <- check_count(flank, "flank", min = 50)
  n <- check_count(n, "n", min = 1)
  check_flag(cfdna, "cfdna")
  check_flag(check_snps, "check_snps")

  evidence <- NULL
  if (is.null(probe)) {
    if (is.null(cancer) || length(cancer) != 1L) {
      stop("Give a single `cancer` code (to choose the probe) or a `probe`.", call. = FALSE)
    }
    evidence <- promoter_methylation(gene, cancer, region = region)
    if (nrow(evidence) == 0L || is.na(evidence$best_probe[1])) {
      stop("No 450K probe with TCGA data found for ", gene, " in ", cancer, ".",
           call. = FALSE)
    }
    if (evidence$call[1] != "hypermethylated") {
      warning(gene, " is not called hypermethylated in ", evidence$cancer[1],
              " (call: ", evidence$call[1], "); designing primers anyway.", call. = FALSE)
    }
    probe <- evidence$best_probe[1]
  } else if (!is.character(probe) || length(probe) != 1L || is.na(probe)) {
    stop("`probe` must be a single 450K probe ID.", call. = FALSE)
  }

  genome <- resolve_genome(genome)
  loc <- locate_probe(probe, gene, genome)
  chr_len <- genome_seqlengths(genome, loc$chromosome)[[1]]
  r0 <- max(1L, loc$position - flank)
  r1 <- min(chr_len, loc$position + 1L + flank)
  plus <- genome_sequence(genome, loc$chromosome, r0, r1)
  minus <- reverse_complement(plus)
  len <- r1 - r0 + 1L
  t_plus <- loc$position - r0 + 1L
  t_minus <- len - t_plus   # the G of the CpG on plus is the C on minus

  n_design <- if (check_snps) n + 3L else n
  dots <- list(...)
  if (cfdna && is.null(dots$product_size)) {
    dots$product_size <- switch(type, MSP = c(60, 100), qMSP = c(60, 100),
                                BSP = c(80, 150))
  }
  design <- switch(type, MSP = design_msp_primers, BSP = design_bsp_primers,
                   qMSP = design_qmsp_primers)
  res <- list(
    plus = do.call(design, c(list(plus, target = t_plus, n = n_design), dots)),
    minus = do.call(design, c(list(minus, target = t_minus, n = n_design), dots))
  )
  out <- do.call(rbind, lapply(names(res), function(s) {
    d <- res[[s]]
    if (nrow(d) == 0L) return(NULL)
    g_start <- if (s == "plus") r0 + d$start - 1L else r1 - d$end + 1L
    g_end <- if (s == "plus") r0 + d$end - 1L else r1 - d$start + 1L
    res <- cbind(data.frame(gene = gene, probe_id = probe, strand = s,
                            chromosome = loc$chromosome,
                            amplicon_start = as.integer(g_start),
                            amplicon_end = as.integer(g_end), probe_position = loc$position,
                            stringsAsFactors = FALSE),
                 d[setdiff(names(d), c("rank", "start", "end", "probe_start", "penalty"))])
    if ("probe_start" %in% names(d)) res$probe_offset <- d$probe_start - d$start
    res$penalty <- d$penalty
    res
  }))
  if (is.null(out)) {
    message("No primer set meets the design rules around ", probe,
            "; try a larger `flank` or relaxed settings (see ?design_",
            tolower(type), "_primers).")
    out <- data.frame()
  } else {
    out <- out[order(out$penalty), , drop = FALSE]
    if (check_snps) {
      # Check a few extra candidates and rank sets without a 3'-end SNP first.
      out <- primer_snps(utils::head(out, n_design))
      out <- out[order(!out$snp_ok, out$penalty), , drop = FALSE]
    }
    out <- utils::head(out, n)
    rownames(out) <- NULL
  }
  attr(out, "evidence") <- evidence
  out
}

#' In-silico bisulfite PCR
#'
#' Checks where a primer pair binds on the four bisulfite-converted templates
#' of a sequence (both strands, fully methylated and fully unmethylated) and
#' which product it would amplify. Use it to check published primers, or
#' primers from other tools, against a region.
#'
#' A product is reported when the forward primer matches a template and the
#' reverse complement of the reverse primer matches the same template
#' downstream, each with at most `max_mismatch` mismatches. IUPAC codes in
#' primers (e.g. `Y` for C/T) are allowed. When several products are
#' possible, the one with fewest mismatches (then the shortest) is shown.
#'
#' @param forward,reverse Primer sequences, 5' to 3'.
#' @param sequence The genomic (unconverted) sequence of the region.
#' @param max_mismatch Maximum mismatches per primer. Default 2.
#' @param max_product Longest product considered. Default 2000.
#'
#' @return A data frame with one row per template: `strand`, `template`
#'   (`"methylated"` or `"unmethylated"`), `product_size` (`NA` when nothing
#'   amplifies), `start` and `end` (product on the plus strand of
#'   `sequence`), `mismatch_forward`, `mismatch_reverse`.
#' @export
#' @examplesIf requireNamespace("Biostrings", quietly = TRUE)
#' region <- "TTGACGCGTTAGCGATCGATTTCAGCCGCGTACGATCGTTAGGACGTCGTCAATCGCGTTCAGT"
#' f <- "TTGACGCGTTAGCGATCGAT"                       # methylated, plus strand
#' r <- "ACTAAACGCGATTAACGACGACG"                    # reverse
#' bisulfite_pcr(f, r, region)
bisulfite_pcr <- function(forward, reverse, sequence, max_mismatch = 2,
                          max_product = 2000) {
  require_suggested("Biostrings", "bisulfite_pcr()")
  one_primer <- function(x, name) {
    if (!is.character(x) || length(x) != 1L || is.na(x) ||
        grepl("[^ACGTRYKMSWBDHVN]", toupper(x))) {
      stop("`", name, "` must be a single primer sequence (IUPAC codes allowed).",
           call. = FALSE)
    }
    toupper(x)
  }
  forward <- one_primer(forward, "forward")
  reverse <- one_primer(reverse, "reverse")
  seq <- as_dna(sequence)
  if (length(seq) != 1L) stop("`sequence` must be a single DNA sequence.", call. = FALSE)
  max_mismatch <- check_count(max_mismatch, "max_mismatch")
  max_product <- check_count(max_product, "max_product", min = 2)
  len <- nchar(seq)
  rev_rc <- reverse_complement(reverse)

  hits <- function(pattern, subject) {
    p <- Biostrings::DNAString(pattern)
    s <- Biostrings::DNAString(subject)
    m <- Biostrings::matchPattern(p, s, max.mismatch = max_mismatch,
                                  fixed = c(pattern = FALSE, subject = TRUE))
    st <- Biostrings::start(m)
    en <- Biostrings::end(m)
    ok <- st >= 1L & en <= nchar(subject)   # hits overhanging the ends are dropped
    st <- st[ok]
    en <- en[ok]
    if (length(st) == 0L) return(data.frame(start = integer(), end = integer(), mm = integer()))
    data.frame(start = st, end = en,
               mm = vapply(substring(subject, st, en), count_mismatch, integer(1),
                           pattern = pattern, USE.NAMES = FALSE))
  }

  grid <- expand.grid(template = c("methylated", "unmethylated"),
                      strand = c("plus", "minus"), stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    tmpl <- bisulfite_convert(seq, methylated = grid$template[i] == "methylated",
                              strand = grid$strand[i])
    f <- hits(forward, tmpl)
    r <- hits(rev_rc, tmpl)
    best <- NULL
    if (nrow(f) > 0L && nrow(r) > 0L) {
      pr <- merge(f, r, by = NULL, suffixes = c("_f", "_r"))
      pr$size <- pr$end_r - pr$start_f + 1L
      pr <- pr[pr$start_r > pr$start_f & pr$size <= max_product, , drop = FALSE]
      if (nrow(pr) > 0L) {
        pr <- pr[order(pr$mm_f + pr$mm_r, pr$size), ]
        best <- pr[1L, ]
      }
    }
    if (is.null(best)) {
      return(data.frame(strand = grid$strand[i], template = grid$template[i],
                        product_size = NA_integer_, start = NA_integer_, end = NA_integer_,
                        mismatch_forward = NA_integer_, mismatch_reverse = NA_integer_))
    }
    s <- best$start_f
    e <- best$end_r
    if (grid$strand[i] == "minus") {
      s <- len - best$end_r + 1L
      e <- len - best$start_f + 1L
    }
    data.frame(strand = grid$strand[i], template = grid$template[i],
               product_size = as.integer(best$size), start = as.integer(s),
               end = as.integer(e), mismatch_forward = as.integer(best$mm_f),
               mismatch_reverse = as.integer(best$mm_r))
  })
  do.call(rbind, rows)
}

# Internal ------------------------------------------------------------------

iupac <- c(A = "A", C = "C", G = "G", T = "T", R = "AG", Y = "CT", K = "GT",
           M = "AC", S = "CG", W = "AT", B = "CGT", D = "AGT", H = "ACT",
           V = "ACG", N = "ACGT")

# Mismatches between an IUPAC pattern and a same-length plain sequence.
count_mismatch <- function(hit, pattern) {
  p <- strsplit(pattern, "", fixed = TRUE)[[1L]]
  s <- strsplit(hit, "", fixed = TRUE)[[1L]]
  as.integer(sum(!mapply(grepl, s, iupac[p], fixed = TRUE)))
}

# Genomic context sequences ("...[CG]...") of the 450K probes, cached.
probe_context_sequences <- function() {
  if (is.null(.gcf_cache$probe_context)) {
    pkg <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
    require_suggested(c("S4Vectors", pkg), "Locating 450K probes")
    env <- new.env()
    utils::data(list = "Other", package = pkg, envir = env)
    .gcf_cache$probe_context <- stats::setNames(
      as.character(env$Other$Forward_Sequence), rownames(env$Other))
  }
  .gcf_cache$probe_context
}

# hg38 position (plus strand, the C of the CpG) of a 450K probe: from the
# precomputed probe table when available, otherwise by matching the probe's
# genomic context near the gene and, failing that, on the whole chromosome.
locate_probe <- function(probe, gene, genome) {
  pos <- probe_hg38(probe)
  if (!is.null(pos) && !is.na(pos$position)) {
    return(list(chromosome = pos$chromosome, position = pos$position))
  }
  ctx <- probe_context_sequences()[probe]
  if (is.na(ctx)) stop("Unknown 450K probe: ", probe, ".", call. = FALSE)
  left <- toupper(sub("\\[.*$", "", ctx))
  right <- toupper(sub("^.*\\]", "", ctx))

  # Old array symbols (e.g. SEPT9) may not match current HGNC names; the
  # whole-chromosome search below covers that case.
  g <- suppressWarnings(suppressMessages(gene_info(gene)))
  ann <- probe_annotation("450k")
  probe_chr <- ann$chromosome[match(probe, ann$probe_id)]
  chr <- if (nrow(g) > 0L) g$chromosome[1] else probe_chr
  chr_len <- genome_seqlengths(genome, chr)[[1]]
  windows <- list()
  if (nrow(g) > 0L) {
    windows[[1]] <- c(max(1L, g$start[1] - 100000L), min(chr_len, g$end[1] + 100000L))
  }
  if (!identical(genome, "online")) windows[[length(windows) + 1L]] <- c(1L, chr_len)

  for (w in windows) {
    dna <- genome_sequence(genome, chr, w[1], w[2])
    for (k in c(40L, 25L)) {
      if (nchar(left) < k || nchar(right) < k) next
      pat <- paste0(substring(left, nchar(left) - k + 1L), "CG", substring(right, 1L, k))
      for (p in c(pat, reverse_complement(pat))) {
        hit <- regexpr(p, dna, fixed = TRUE)
        if (hit > 0L) {
          return(list(chromosome = chr, position = as.integer(w[1] + hit - 1L + k)))
        }
      }
    }
  }
  stop("Could not locate probe ", probe, " in the hg38 genome near ", gene, ".",
       call. = FALSE)
}
