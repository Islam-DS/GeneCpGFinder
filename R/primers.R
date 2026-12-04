#' Design methylation-specific PCR (MSP) primers
#'
#' Designs primer sets for methylation-specific PCR (Herman et al. 1996) on
#' the bisulfite-converted `sequence`. Each set has a pair for methylated DNA
#' (`m_forward`, `m_reverse`) and a pair for unmethylated DNA (`u_forward`,
#' `u_reverse`) that cover the same CpG sites.
#'
#' Design rules, following common MSP practice (Herman et al. 1996; Li and
#' Dahiya 2002):
#' * the 3' end of each methylated primer sits on a CpG, which gives the
#'   strongest discrimination between methylated and unmethylated templates;
#' * each primer covers at least `min_cpg` CpG sites;
#' * each primer contains at least `min_non_cpg_c` non-CpG cytosines, so it
#'   only amplifies bisulfite-converted DNA;
#' * Tm (see [primer_tm()]) within `tm`, forward and reverse within
#'   `max_tm_diff` of each other;
#' * no homopolymer longer than `max_run`;
#' * no stable primer-dimer: the most stable duplex that the 3' end of
#'   either primer can form with either primer (nearest-neighbour free
#'   energy at 37 C, SantaLucia 1998) is above `max_dimer_dg`, and no 3'-end
#'   hairpin is more stable than `max_hairpin_dg`.
#'
#' The unmethylated primers share the 3' end of their methylated partners
#' and are extended at the 5' end (up to 6 bases) to bring their Tm close to
#' that of the methylated primer, since converting cytosines to thymines lowers
#' Tm.
#'
#' Candidates are ranked by a penalty (lower is better) that adds the
#' distance of each Tm from `tm_opt` and the Tm difference within the pair,
#' and rewards CpG sites in the primers. Near-duplicate sets (both 3' ends
#' within 10 bases of a better set) are dropped.
#'
#' @param sequence A single genomic DNA sequence (not converted), 5' to 3'.
#'   Primers are designed on the bisulfite-converted form of this strand; to
#'   design on the other strand, pass the reverse complement.
#' @param target Optional position (1-based) in `sequence` that the amplicon
#'   must contain, e.g. the CpG measured by an array probe.
#' @param product_size Allowed amplicon length, `c(min, max)`.
#' @param primer_length Allowed primer length, `c(min, max)`.
#' @param tm Allowed primer Tm, `c(min, max)`, degrees C.
#' @param tm_opt Optimal Tm. Default: middle of `tm`.
#' @param max_tm_diff Maximum Tm difference between forward and reverse primer.
#' @param min_cpg Minimum CpG sites per primer.
#' @param min_non_cpg_c Minimum non-CpG cytosines per primer.
#' @param max_run Maximum homopolymer length in a primer.
#' @param n Number of primer sets to return.
#' @param max_dimer_dg Most negative free energy (kcal/mol, 37 C) allowed for
#'   a duplex that includes the 3' end of a primer (self- and cross-dimers).
#'   Default -6.
#' @param max_hairpin_dg Most negative free energy (kcal/mol) allowed for a
#'   hairpin at the 3' end of a primer. Default -3.
#' @inheritParams primer_tm
#'
#' @return A data frame with one row per primer set, best first: `rank`,
#'   `start`, `end` (amplicon of the methylated pair, positions in
#'   `sequence`), `product_size`, `n_cpg_product`, the four primers, their
#'   Tm values (`m_tm_forward`, ...), `u_product_size`, `cpg_forward`,
#'   `cpg_reverse`, `non_cpg_c_forward`, `non_cpg_c_reverse`, `dimer_dg`
#'   and `hairpin_dg` (most stable 3'-end dimer and hairpin of the methylated
#'   pair, kcal/mol; 0 = none) and `penalty`.
#'   Zero rows when no primer set meets the rules; relaxing `tm`,
#'   `product_size` or `min_cpg` usually helps.
#' @references Herman JG, Graff JR, Myohanen S, Nelkin BD, Baylin SB (1996).
#'   Methylation-specific PCR: a novel PCR assay for methylation status of
#'   CpG islands. *PNAS* 93(18):9821-9826. \doi{10.1073/pnas.93.18.9821}
#'
#'   Li LC, Dahiya R (2002). MethPrimer: designing primers for methylation
#'   PCRs. *Bioinformatics* 18(11):1427-1431.
#'   \doi{10.1093/bioinformatics/18.11.1427}
#' @seealso [design_bsp_primers()], [marker_primers()] to go from a gene and
#'   cancer type to primers, [bisulfite_pcr()] to check primers.
#' @export
#' @examples
#' set.seed(42)
#' flank <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
#' island <- paste(sample(c("CG", "A", "C", "G", "T", "CCG", "TCG"), 150, TRUE),
#'                 collapse = "")
#' design_msp_primers(paste0(flank(100), island, flank(100)), n = 2)
design_msp_primers <- function(sequence, target = NULL, product_size = c(80, 200),
                               primer_length = c(20, 30), tm = c(52, 64),
                               tm_opt = mean(tm), max_tm_diff = 5, min_cpg = 2,
                               min_non_cpg_c = 2, max_run = 5, n = 5,
                               max_dimer_dg = -6, max_hairpin_dg = -3,
                               na = 50, mg = 1.5, dntp = 0.2, primer_conc = 250) {
  ctx <- primer_context(sequence, target, product_size, primer_length, tm,
                        tm_opt, max_tm_diff, max_run, n,
                        tm_conditions(na, mg, dntp, primer_conc),
                        max_dimer_dg, max_hairpin_dg)
  min_cpg <- check_count(min_cpg, "min_cpg")
  min_non_cpg_c <- check_count(min_non_cpg_c, "min_non_cpg_c")

  fwd <- best_primers(ctx, "forward", ctx$m, ends3 = which(ctx$cpg_c),
                      min_cpg = min_cpg, max_cpg = Inf, min_non_cpg_c = min_non_cpg_c)
  rev <- best_primers(ctx, "reverse", ctx$m, ends3 = which(ctx$cpg_g),
                      min_cpg = min_cpg, max_cpg = Inf, min_non_cpg_c = min_non_cpg_c)
  pairs <- pair_primers(ctx, fwd, rev)
  if (nrow(pairs) == 0L) return(empty_msp())

  pairs$penalty <- pairs$base_penalty - 0.5 * (pairs$cpg_f + pairs$cpg_r)
  pairs <- pick_pairs(ctx, pairs, ctx$m)
  if (nrow(pairs) == 0L) return(empty_msp())

  uf <- matched_u_primer(ctx, pairs$a, pairs$e, pairs$tm_f, "forward")
  ur <- matched_u_primer(ctx, pairs$j, pairs$k, pairs$tm_r, "reverse")
  out <- data.frame(
    rank = seq_len(nrow(pairs)),
    start = pairs$a, end = pairs$k,
    product_size = pairs$k - pairs$a + 1L,
    n_cpg_product = count_cpg(ctx, pairs$a, pairs$k),
    m_forward = substring(ctx$m_str, pairs$a, pairs$e),
    m_reverse = reverse_complement(substring(ctx$m_str, pairs$j, pairs$k)),
    u_forward = substring(ctx$u_str, uf$start, uf$end),
    u_reverse = reverse_complement(substring(ctx$u_str, ur$start, ur$end)),
    m_tm_forward = round(pairs$tm_f, 1), m_tm_reverse = round(pairs$tm_r, 1),
    u_tm_forward = round(uf$tm, 1), u_tm_reverse = round(ur$tm, 1),
    u_product_size = ur$end - uf$start + 1L,
    cpg_forward = pairs$cpg_f, cpg_reverse = pairs$cpg_r,
    non_cpg_c_forward = pairs$nc_f, non_cpg_c_reverse = pairs$nc_r,
    dimer_dg = pairs$dimer_dg, hairpin_dg = pairs$hairpin_dg,
    penalty = round(pairs$penalty, 2),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

#' Design quantitative MSP (MethyLight) primers and probe
#'
#' Designs methylation-specific primers plus a TaqMan hydrolysis probe for
#' real-time quantitative MSP (qMSP / MethyLight; Eads et al. 2000). Primers
#' and probe all target the methylated, bisulfite-converted sequence and
#' cover CpG sites, so only methylated DNA is detected.
#'
#' Rules in addition to those of [design_msp_primers()] (applied to the
#' methylated primers):
#' * the probe lies between the primers, on the same strand as the forward
#'   primer, and does not start with G at its 5' end (G quenches the
#'   reporter dye);
#' * the probe covers at least `probe_min_cpg` complete CpG sites;
#' * probe Tm is `probe_tm_offset` degrees above the mean primer Tm.
#'
#' Normalise qMSP results to a reference assay that does not contain CpGs
#' (e.g. ACTB or ALU in bisulfite-converted DNA).
#'
#' @inheritParams design_msp_primers
#' @param product_size Allowed amplicon length. Short amplicons (70-150 bp)
#'   suit real-time PCR and degraded DNA such as plasma cfDNA.
#' @param min_cpg Minimum CpG sites per primer. Default 2, so that a single
#'   mismatch cannot let a primer anneal to unmethylated DNA.
#' @param probe_length Allowed probe length, `c(min, max)`.
#' @param probe_tm_offset Probe Tm minus mean primer Tm, `c(min, max)`.
#' @param probe_min_cpg Minimum CpG sites in the probe.
#'
#' @return A data frame with one row per assay, best first: `rank`, `start`,
#'   `end`, `product_size`, `n_cpg_product`, `forward`, `reverse`, `probe`
#'   (5' to 3', same strand as `forward`), `tm_forward`, `tm_reverse`,
#'   `tm_probe`, `cpg_forward`, `cpg_reverse`, `cpg_probe`, `probe_start`,
#'   `dimer_dg`, `hairpin_dg` (see [design_msp_primers()]) and `penalty`.
#' @references Eads CA, Danenberg KD, Kawakami K, et al. (2000). MethyLight: a
#'   high-throughput assay to measure DNA methylation. *Nucleic Acids Res*
#'   28(8):E32. \doi{10.1093/nar/28.8.e32}
#' @seealso [design_msp_primers()], [marker_primers()] with `type = "qMSP"`.
#' @export
#' @examples
#' set.seed(42)
#' flank <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
#' island <- paste(sample(c("CG", "A", "C", "G", "T", "CCG", "TCG"), 150, TRUE),
#'                 collapse = "")
#' design_qmsp_primers(paste0(flank(100), island, flank(100)), n = 2)
design_qmsp_primers <- function(sequence, target = NULL, product_size = c(70, 150),
                                primer_length = c(18, 30), tm = c(55, 65),
                                tm_opt = mean(tm), max_tm_diff = 4, min_cpg = 2,
                                min_non_cpg_c = 2, probe_length = c(18, 32),
                                probe_tm_offset = c(6, 12), probe_min_cpg = 2,
                                max_run = 5, n = 5,
                                max_dimer_dg = -6, max_hairpin_dg = -3,
                                na = 50, mg = 3, dntp = 0.8, primer_conc = 600) {
  ctx <- primer_context(sequence, target, product_size, primer_length, tm,
                        tm_opt, max_tm_diff, max_run, n,
                        tm_conditions(na, mg, dntp, primer_conc),
                        max_dimer_dg, max_hairpin_dg)
  min_cpg <- check_count(min_cpg, "min_cpg")
  min_non_cpg_c <- check_count(min_non_cpg_c, "min_non_cpg_c")
  probe_min_cpg <- check_count(probe_min_cpg, "probe_min_cpg", min = 1)
  if (!is.numeric(probe_length) || length(probe_length) != 2L ||
      probe_length[1] < 10 || probe_length[1] > probe_length[2]) {
    stop("`probe_length` must be c(min, max) with 10 <= min <= max.", call. = FALSE)
  }
  if (!is.numeric(probe_tm_offset) || length(probe_tm_offset) != 2L ||
      probe_tm_offset[1] > probe_tm_offset[2]) {
    stop("`probe_tm_offset` must be c(min, max) with min <= max.", call. = FALSE)
  }

  fwd <- best_primers(ctx, "forward", ctx$m, ends3 = which(ctx$cpg_c),
                      min_cpg = min_cpg, max_cpg = Inf, min_non_cpg_c = min_non_cpg_c)
  rev <- best_primers(ctx, "reverse", ctx$m, ends3 = which(ctx$cpg_g),
                      min_cpg = min_cpg, max_cpg = Inf, min_non_cpg_c = min_non_cpg_c)
  pairs <- pair_primers(ctx, fwd, rev)
  if (nrow(pairs) == 0L) return(empty_qmsp())

  # Probe candidates anywhere in the sequence; matched to pairs below.
  grid <- expand.grid(a = seq_len(ctx$n),
                      len = seq.int(probe_length[1], probe_length[2]))
  grid$e <- grid$a + grid$len - 1L
  grid <- grid[grid$e <= ctx$n, ]
  grid$tm <- region_tm(ctx$nn$m, ctx$m, grid$a, grid$e, ctx$cond)
  grid$cpg <- count_cpg(ctx, grid$a, grid$e)
  ok <- !is.na(grid$tm) & grid$cpg >= probe_min_cpg & ctx$m[grid$a] != "G" &
    ctx$cs_n[grid$e + 1L] - ctx$cs_n[grid$a] == 0
  ok[ok] <- !has_long_run(ctx$m, grid$a[ok], grid$e[ok], ctx$max_run)
  probes <- grid[ok, ]
  if (nrow(probes) == 0L) return(empty_qmsp())

  pairs$base <- pairs$base_penalty - 0.5 * (pairs$cpg_f + pairs$cpg_r)
  pairs <- pairs[order(pairs$base), , drop = FALSE]
  pairs <- utils::head(pairs, 2000L)
  best_probe <- lapply(seq_len(nrow(pairs)), function(i) {
    p <- pairs[i, ]
    target_tm <- (p$tm_f + p$tm_r) / 2
    cand <- probes[probes$a > p$e & probes$e < p$j &
                     probes$tm >= target_tm + probe_tm_offset[1] &
                     probes$tm <= target_tm + probe_tm_offset[2], , drop = FALSE]
    if (nrow(cand) == 0L) return(NULL)
    mid <- target_tm + mean(probe_tm_offset)
    score <- abs(cand$tm - mid) - 0.5 * cand$cpg
    cand[which.min(score), c("a", "e", "tm", "cpg")]
  })
  has_probe <- !vapply(best_probe, is.null, logical(1))
  if (!any(has_probe)) return(empty_qmsp())
  pairs <- pairs[has_probe, , drop = FALSE]
  pr <- do.call(rbind, best_probe[has_probe])
  pairs$p_a <- pr$a
  pairs$p_e <- pr$e
  pairs$p_tm <- pr$tm
  pairs$p_cpg <- pr$cpg
  pairs$penalty <- pairs$base +
    0.5 * abs(pairs$p_tm - (pairs$tm_f + pairs$tm_r) / 2 - mean(probe_tm_offset)) -
    0.5 * pairs$p_cpg
  pairs <- pick_pairs(ctx, pairs, ctx$m)
  if (nrow(pairs) == 0L) return(empty_qmsp())

  out <- data.frame(
    rank = seq_len(nrow(pairs)),
    start = pairs$a, end = pairs$k,
    product_size = pairs$k - pairs$a + 1L,
    n_cpg_product = count_cpg(ctx, pairs$a, pairs$k),
    forward = substring(ctx$m_str, pairs$a, pairs$e),
    reverse = reverse_complement(substring(ctx$m_str, pairs$j, pairs$k)),
    probe = substring(ctx$m_str, pairs$p_a, pairs$p_e),
    tm_forward = round(pairs$tm_f, 1), tm_reverse = round(pairs$tm_r, 1),
    tm_probe = round(pairs$p_tm, 1),
    cpg_forward = pairs$cpg_f, cpg_reverse = pairs$cpg_r, cpg_probe = pairs$p_cpg,
    probe_start = pairs$p_a,
    dimer_dg = pairs$dimer_dg, hairpin_dg = pairs$hairpin_dg,
    penalty = round(pairs$penalty, 2),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

empty_qmsp <- function() {
  data.frame(rank = integer(), start = integer(), end = integer(),
             product_size = integer(), n_cpg_product = integer(),
             forward = character(), reverse = character(), probe = character(),
             tm_forward = numeric(), tm_reverse = numeric(), tm_probe = numeric(),
             cpg_forward = integer(), cpg_reverse = integer(), cpg_probe = integer(),
             probe_start = integer(), dimer_dg = numeric(), hairpin_dg = numeric(),
             penalty = numeric(), stringsAsFactors = FALSE)
}

#' Design bisulfite sequencing (BSP) primers
#'
#' Designs primers that amplify a bisulfite-converted region regardless of
#' its methylation, for bisulfite sequencing or pyrosequencing. The primers
#' contain no CpG site (so methylated and unmethylated copies amplify
#' equally) and enough non-CpG cytosines to select converted DNA; the
#' amplicon should contain many CpG sites to measure.
#'
#' Ranking penalty (lower is better): distance of each Tm from `tm_opt`, Tm
#' difference within the pair, minus 0.2 per CpG in the amplicon, 0.25 per
#' non-CpG cytosine in the primers and 0.5 for each primer whose 3' base is a
#' converted cytosine. Other rules as in [design_msp_primers()].
#'
#' @inheritParams design_msp_primers
#' @param min_cpg_product Minimum CpG sites in the amplicon.
#' @param min_non_cpg_c Minimum non-CpG cytosines per primer.
#'
#' @return A data frame with one row per primer pair, best first: `rank`,
#'   `start`, `end`, `product_size`, `n_cpg_product`, `forward`, `reverse`,
#'   `tm_forward`, `tm_reverse`, `non_cpg_c_forward`, `non_cpg_c_reverse`,
#'   `dimer_dg`, `hairpin_dg` (see [design_msp_primers()]) and `penalty`.
#' @references Li LC, Dahiya R (2002). MethPrimer: designing primers for
#'   methylation PCRs. *Bioinformatics* 18(11):1427-1431.
#'   \doi{10.1093/bioinformatics/18.11.1427}
#' @seealso [design_msp_primers()], [marker_primers()], [bisulfite_pcr()].
#' @export
#' @examples
#' set.seed(7)
#' flank <- function(n) paste(sample(c("A", "C", "T", "G"), n, TRUE, c(.3, .2, .3, .2)),
#'                            collapse = "")
#' island <- paste(sample(c("CG", "A", "C", "G", "T"), 120, TRUE), collapse = "")
#' design_bsp_primers(paste0(flank(150), island, flank(150)), n = 2)
design_bsp_primers <- function(sequence, target = NULL, product_size = c(150, 400),
                               primer_length = c(20, 30), tm = c(52, 64),
                               tm_opt = mean(tm), max_tm_diff = 5,
                               min_cpg_product = 5, min_non_cpg_c = 3,
                               max_run = 5, n = 5,
                               max_dimer_dg = -6, max_hairpin_dg = -3,
                               na = 50, mg = 1.5, dntp = 0.2, primer_conc = 250) {
  ctx <- primer_context(sequence, target, product_size, primer_length, tm,
                        tm_opt, max_tm_diff, max_run, n,
                        tm_conditions(na, mg, dntp, primer_conc),
                        max_dimer_dg, max_hairpin_dg)
  min_cpg_product <- check_count(min_cpg_product, "min_cpg_product")
  min_non_cpg_c <- check_count(min_non_cpg_c, "min_non_cpg_c")

  all_pos <- seq_len(ctx$n)
  fwd <- best_primers(ctx, "forward", ctx$u, ends3 = all_pos, min_cpg = 0,
                      max_cpg = 0, min_non_cpg_c = min_non_cpg_c)
  rev <- best_primers(ctx, "reverse", ctx$u, ends3 = all_pos, min_cpg = 0,
                      max_cpg = 0, min_non_cpg_c = min_non_cpg_c)
  pairs <- pair_primers(ctx, fwd, rev)
  if (nrow(pairs) == 0L) return(empty_bsp())

  pairs$n_cpg <- count_cpg(ctx, pairs$a, pairs$k)
  pairs <- pairs[pairs$n_cpg >= min_cpg_product, , drop = FALSE]
  if (nrow(pairs) == 0L) return(empty_bsp())
  clamp <- ctx$non_cpg_c[pairs$e] + ctx$non_cpg_c[pairs$j]
  pairs$penalty <- pairs$base_penalty - 0.2 * pairs$n_cpg -
    0.25 * (pairs$nc_f + pairs$nc_r) - 0.5 * clamp
  pairs <- pick_pairs(ctx, pairs, ctx$u)
  if (nrow(pairs) == 0L) return(empty_bsp())

  out <- data.frame(
    rank = seq_len(nrow(pairs)),
    start = pairs$a, end = pairs$k,
    product_size = pairs$k - pairs$a + 1L,
    n_cpg_product = pairs$n_cpg,
    forward = substring(ctx$u_str, pairs$a, pairs$e),
    reverse = reverse_complement(substring(ctx$u_str, pairs$j, pairs$k)),
    tm_forward = round(pairs$tm_f, 1), tm_reverse = round(pairs$tm_r, 1),
    non_cpg_c_forward = pairs$nc_f, non_cpg_c_reverse = pairs$nc_r,
    dimer_dg = pairs$dimer_dg, hairpin_dg = pairs$hairpin_dg,
    penalty = round(pairs$penalty, 2),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

# Internal ------------------------------------------------------------------

primer_context <- function(sequence, target, product_size, primer_length, tm,
                           tm_opt, max_tm_diff, max_run, n, cond,
                           max_dimer_dg = -6, max_hairpin_dg = -3) {
  for (v in list(list(max_dimer_dg, "max_dimer_dg"), list(max_hairpin_dg, "max_hairpin_dg"))) {
    if (!is.numeric(v[[1]]) || length(v[[1]]) != 1L || is.na(v[[1]])) {
      stop("`", v[[2]], "` must be a single number (kcal/mol).", call. = FALSE)
    }
  }
  seq <- as_dna(sequence)
  if (length(seq) != 1L) stop("`sequence` must be a single DNA sequence.", call. = FALSE)
  check_range <- function(x, name, min = 1) {
    if (!is.numeric(x) || length(x) != 2L || anyNA(x) || x[1] < min || x[1] > x[2]) {
      stop("`", name, "` must be c(min, max) with min <= max.", call. = FALSE)
    }
    x
  }
  product_size <- check_range(product_size, "product_size", 2)
  primer_length <- check_range(primer_length, "primer_length", 8)
  tm <- check_range(tm, "tm", -Inf)
  if (!is.numeric(tm_opt) || length(tm_opt) != 1L || is.na(tm_opt)) {
    stop("`tm_opt` must be a single number.", call. = FALSE)
  }
  if (!is.numeric(max_tm_diff) || length(max_tm_diff) != 1L || is.na(max_tm_diff) ||
      max_tm_diff < 0) {
    stop("`max_tm_diff` must be a single non-negative number.", call. = FALSE)
  }
  max_run <- check_count(max_run, "max_run", min = 1)
  n <- check_count(n, "n", min = 1)

  b <- strsplit(seq, "", fixed = TRUE)[[1L]]
  len <- length(b)
  if (!is.null(target)) {
    target <- check_count(target, "target", min = 1)
    if (target > len) stop("`target` is beyond the end of `sequence`.", call. = FALSE)
  }
  is_c <- b == "C"
  is_g <- b == "G"
  cpg_c <- is_c & c(b[-1L] == "G", FALSE)
  cpg_g <- is_g & c(FALSE, b[-len] == "C")
  non_cpg_c <- is_c & !cpg_c
  m <- b
  m[non_cpg_c] <- "T"
  u <- b
  u[is_c] <- "T"
  csum <- function(v) c(0L, cumsum(v))
  list(
    n = len, b = b, m = m, u = u,
    m_str = paste(m, collapse = ""), u_str = paste(u, collapse = ""),
    cpg_c = cpg_c, cpg_g = cpg_g, non_cpg_c = non_cpg_c,
    cs_cpg = csum(cpg_c), cs_nc = csum(non_cpg_c), cs_n = csum(b == "N"),
    nn = list(m = nn_cumsums(m), u = nn_cumsums(u)),
    target = target, product_size = product_size,
    lengths = seq.int(primer_length[1], primer_length[2]),
    tm = tm, tm_opt = tm_opt, max_tm_diff = max_tm_diff, max_run = max_run,
    n_out = n, cond = cond,
    max_dimer_dg = max_dimer_dg, max_hairpin_dg = max_hairpin_dg
  )
}

# Number of CpG sites with at least one base in [a, e].
cpg_touched <- function(ctx, a, e) ctx$cs_cpg[e + 1L] - ctx$cs_cpg[pmax(a - 1L, 1L)]
# Number of CpG sites entirely in [a, e].
count_cpg <- function(ctx, a, e) as.integer(ctx$cs_cpg[e] - ctx$cs_cpg[a])

has_long_run <- function(bases, a, e, max_run) {
  r <- rle(bases)
  run_end <- sequence(r$lengths)   # run length ending at each position
  cs <- c(0L, cumsum(run_end > max_run))
  lo <- a + max_run
  out <- logical(length(a))
  ok <- lo <= e
  out[ok] <- cs[e[ok] + 1L] - cs[lo[ok]] > 0
  out
}

# For each possible 3' end, the primer length whose Tm is closest to tm_opt
# among those that pass the rules. Forward primers span [a, e] with the
# 3' end at e; reverse primers span [j, k] with the 3' end at j.
best_primers <- function(ctx, direction, bases, ends3, min_cpg, max_cpg, min_non_cpg_c) {
  grid <- expand.grid(end3 = ends3, len = ctx$lengths)
  if (direction == "forward") {
    a <- grid$end3 - grid$len + 1L
    e <- grid$end3
  } else {
    a <- grid$end3
    e <- grid$end3 + grid$len - 1L
  }
  ok <- a >= 1L & e <= ctx$n
  a <- a[ok]
  e <- e[ok]
  end3 <- grid$end3[ok]
  if (length(a) == 0L) return(empty_candidates())

  nn <- if (identical(bases, ctx$m)) ctx$nn$m else ctx$nn$u
  tm <- region_tm(nn, bases, a, e, ctx$cond)
  cpg <- cpg_touched(ctx, a, e)
  nc <- ctx$cs_nc[e + 1L] - ctx$cs_nc[a]
  keep <- !is.na(tm) & tm >= ctx$tm[1] & tm <= ctx$tm[2] &
    cpg >= min_cpg & cpg <= max_cpg & nc >= min_non_cpg_c &
    ctx$cs_n[e + 1L] - ctx$cs_n[a] == 0
  keep[keep] <- !has_long_run(bases, a[keep], e[keep], ctx$max_run)
  cand <- data.frame(end3 = end3, a = a, e = e, tm = tm, cpg = cpg, nc = nc)[keep, ]
  cand <- cand[order(cand$end3, abs(cand$tm - ctx$tm_opt)), ]
  cand[!duplicated(cand$end3), ]
}

empty_candidates <- function() {
  data.frame(end3 = integer(), a = integer(), e = integer(), tm = numeric(),
             cpg = integer(), nc = integer())
}

# All forward/reverse combinations with a valid product size, non-overlapping
# primers, matching Tm and (if set) an amplicon covering the target.
pair_primers <- function(ctx, fwd, rev) {
  if (nrow(fwd) == 0L || nrow(rev) == 0L) {
    return(data.frame(a = integer(), e = integer(), j = integer(), k = integer()))
  }
  rev <- rev[order(rev$e), ]
  lo <- findInterval(fwd$a + ctx$product_size[1] - 2L, rev$e) + 1L
  hi <- findInterval(fwd$a + ctx$product_size[2] - 1L, rev$e)
  cnt <- pmax(hi - lo + 1L, 0L)
  if (sum(cnt) == 0L) {
    return(data.frame(a = integer(), e = integer(), j = integer(), k = integer()))
  }
  fi <- rep(seq_len(nrow(fwd)), cnt)
  ri <- sequence(cnt[cnt > 0], from = lo[cnt > 0])
  p <- data.frame(a = fwd$a[fi], e = fwd$e[fi], j = rev$a[ri], k = rev$e[ri],
                  tm_f = fwd$tm[fi], tm_r = rev$tm[ri],
                  cpg_f = fwd$cpg[fi], cpg_r = rev$cpg[ri],
                  nc_f = fwd$nc[fi], nc_r = rev$nc[ri])
  keep <- p$j > p$e & abs(p$tm_f - p$tm_r) <= ctx$max_tm_diff
  if (!is.null(ctx$target)) keep <- keep & p$a <= ctx$target & p$k >= ctx$target
  p <- p[keep, , drop = FALSE]
  p$base_penalty <- abs(p$tm_f - ctx$tm_opt) + abs(p$tm_r - ctx$tm_opt) +
    abs(p$tm_f - p$tm_r)
  p
}

# Best-first selection that skips primer-dimer risks and near duplicates.
pick_pairs <- function(ctx, pairs, bases) {
  pairs <- pairs[order(pairs$penalty), , drop = FALSE]
  str <- paste(bases, collapse = "")
  chosen <- integer()
  dimer <- hairpin <- numeric()
  for (i in seq_len(nrow(pairs))) {
    p <- pairs[i, ]
    near <- any(abs(pairs$e[chosen] - p$e) < 10L & abs(pairs$j[chosen] - p$j) < 10L)
    if (near) next
    f <- substring(str, p$a, p$e)
    r <- reverse_complement(substring(str, p$j, p$k))
    d <- min(dimer_dg(f, f), dimer_dg(f, r), dimer_dg(r, f), dimer_dg(r, r))
    h <- min(hairpin_dg(f), hairpin_dg(r))
    if (d < ctx$max_dimer_dg || h < ctx$max_hairpin_dg) next
    chosen <- c(chosen, i)
    dimer <- c(dimer, d)
    hairpin <- c(hairpin, h)
    if (length(chosen) == ctx$n_out) break
  }
  out <- pairs[chosen, , drop = FALSE]
  out$dimer_dg <- round(dimer, 1)
  out$hairpin_dg <- round(hairpin, 1)
  out
}

# Free energy (kcal/mol, 37 C) of the most stable duplex that the 3' end of
# primer `a` can form with primer `b` (antiparallel, ungapped). Only
# duplexes in which the 3'-terminal base of `a` is paired count, since only
# those can be extended by the polymerase. Returns 0 when no duplex of at
# least 2 base pairs exists.
dimer_dg <- function(a, b) {
  x <- strsplit(a, "", fixed = TRUE)[[1L]]
  y <- strsplit(b, "", fixed = TRUE)[[1L]]
  comp <- c(A = "T", C = "G", G = "C", T = "A")
  la <- length(x)
  best <- 0
  for (j in seq_along(y)) {
    # x[la - t] pairs with y[j + t]
    t <- 0L
    while (la - t >= 1L && j + t <= length(y) && identical(unname(comp[x[la - t]]), y[j + t])) {
      t <- t + 1L
    }
    if (t >= 2L) {
      seg <- x[(la - t + 1L):la]
      best <- min(best, duplex_dg(seg))
    }
  }
  best
}

# Free energy of a 3'-end hairpin: the last bases of `a` folding back onto an
# upstream part of the same primer, loop of at least 3 bases.
hairpin_dg <- function(a) {
  x <- strsplit(a, "", fixed = TRUE)[[1L]]
  comp <- c(A = "T", C = "G", G = "C", T = "A")
  la <- length(x)
  loop_dg <- c(3.5, 3.5, 3.3, 4.0, 4.2, 4.3, 4.5, 4.6)  # loops of 3-10 bases
  best <- 0
  for (p in seq_len(la - 5L)) {
    # x[la - t] pairs with x[p + t]
    t <- 0L
    while (p + t < la - t - 3L && identical(unname(comp[x[la - t]]), x[p + t])) t <- t + 1L
    if (t >= 2L) {
      loop <- (la - t + 1L) - (p + t - 1L) - 1L
      ldg <- if (loop <= 10L) loop_dg[loop - 2L] else 4.6 + 1.08 * log(loop / 10)
      best <- min(best, duplex_dg(x[(la - t + 1L):la]) - 1.96 + ldg)
    }
  }
  best
}

# Nearest-neighbour free energy at 37 C of a perfectly paired segment
# (SantaLucia 1998), with initiation and terminal AT penalties.
duplex_dg <- function(seg) {
  n <- length(seg)
  key <- paste0(seg[-n], seg[-1L])
  dg <- sum(nn_dh[key] - 310.15 * nn_ds[key] / 1000)
  at <- sum(seg[c(1L, n)] %in% c("A", "T"))
  dg + 1.96 + 0.05 * at
}

# Unmethylated primer with the same 3' end, extended at the 5' end by up to
# 6 bases to match the Tm of the methylated primer.
matched_u_primer <- function(ctx, a, e, tm_target, direction) {
  ext <- 0:6
  res <- lapply(seq_along(a), function(i) {
    if (direction == "forward") {
      s <- a[i] - ext
      en <- rep(e[i], length(ext))
    } else {
      s <- rep(a[i], length(ext))
      en <- e[i] + ext
    }
    ok <- s >= 1L & en <= ctx$n
    s <- s[ok]
    en <- en[ok]
    tm <- region_tm(ctx$nn$u, ctx$u, s, en, ctx$cond)
    best <- which.min(abs(tm - tm_target[i]))
    c(s[best], en[best], tm[best])
  })
  res <- do.call(rbind, res)
  list(start = as.integer(res[, 1]), end = as.integer(res[, 2]), tm = res[, 3])
}

empty_msp <- function() {
  data.frame(rank = integer(), start = integer(), end = integer(),
             product_size = integer(), n_cpg_product = integer(),
             m_forward = character(), m_reverse = character(),
             u_forward = character(), u_reverse = character(),
             m_tm_forward = numeric(), m_tm_reverse = numeric(),
             u_tm_forward = numeric(), u_tm_reverse = numeric(),
             u_product_size = integer(), cpg_forward = integer(),
             cpg_reverse = integer(), non_cpg_c_forward = integer(),
             non_cpg_c_reverse = integer(), dimer_dg = numeric(),
             hairpin_dg = numeric(), penalty = numeric(),
             stringsAsFactors = FALSE)
}

empty_bsp <- function() {
  data.frame(rank = integer(), start = integer(), end = integer(),
             product_size = integer(), n_cpg_product = integer(),
             forward = character(), reverse = character(),
             tm_forward = numeric(), tm_reverse = numeric(),
             non_cpg_c_forward = integer(), non_cpg_c_reverse = integer(),
             dimer_dg = numeric(), hairpin_dg = numeric(),
             penalty = numeric(), stringsAsFactors = FALSE)
}
