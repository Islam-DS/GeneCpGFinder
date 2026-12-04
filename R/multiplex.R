#' Design a multiplex assay for a marker panel
#'
#' Turns a marker panel (for example from [select_marker_panel()]) into one
#' multiplex reaction: it designs several candidate assays per marker with
#' [marker_primers()] and chooses one per marker so that all assays work
#' together in the same tube:
#' * no stable primer-dimer between any two oligos of different assays
#'   (3'-end duplex free energy above `max_dimer_dg`, nearest-neighbour
#'   model), since cross-dimers are the main cause of failure in multiplex
#'   PCR;
#' * primer melting temperatures as close as possible across the panel, so
#'   one annealing temperature suits every assay;
#' * for MSP, product sizes at least `min_size_gap` bases apart, so the bands
#'   can be told apart on a gel or capillary;
#' * for qMSP, a different reporter dye for each probe.
#'
#' All combinations are tried when there are at most 100,000; otherwise a
#' greedy search with local improvement is used. Optionally, every
#' forward/reverse combination across the panel is searched in the
#' bisulfite-converted genome to rule out unexpected products between
#' assays.
#'
#' @param markers A data frame with columns `gene` and `probe_id` (the
#'   result of [select_marker_panel()] or [find_methylation_markers()]), or
#'   a character vector of genes (then `cancer` chooses each gene's best
#'   probe).
#' @param cancer TCGA cohort code, needed when `markers` is a vector of genes.
#' @param type `"qMSP"` (default; MethyLight primers and probes) or `"MSP"`
#'   (methylated primer pairs, read on a gel).
#' @param n_candidates Candidate assays designed per marker. Default 6.
#' @param max_dimer_dg Most negative cross-dimer free energy allowed
#'   (kcal/mol). Default -6.
#' @param min_size_gap For MSP, minimum difference between product sizes.
#'   Default 15.
#' @param dyes Reporter dyes assigned to qMSP probes, in order.
#' @param check_genome Search all forward/reverse combinations of the panel
#'   in the bisulfite-converted genome ([primer_specificity()]; needs
#'   `BSgenome.Hsapiens.UCSC.hg38`, 1-2 minutes). Default `FALSE`.
#' @inheritParams marker_primers
#' @param ... Further design settings passed to [marker_primers()].
#'
#' @return A data frame with one row per marker: the columns of
#'   [marker_primers()] for the chosen assay, plus `dye` (qMSP) and
#'   `worst_cross_dimer_dg` (the most stable dimer this assay forms with any
#'   other assay of the panel). The `summary` attribute is a one-row data
#'   frame: `n_markers`, `tm_min`, `tm_max`, `tm_range` (primer Tm across
#'   the panel), `worst_cross_dimer_dg`, `min_size_gap` (MSP),
#'   `n_combinations` searched, `compatible` (`TRUE` when every rule is met)
#'   and, with `check_genome = TRUE`, `cross_products` (products from
#'   primers of different assays). Markers without any assay are dropped
#'   with a warning.
#' @seealso [select_marker_panel()], [primer_order_sheet()].
#' @export
#' @examples
#' if (interactive()) {
#' panel <- select_marker_panel("COAD", size = 3, max_blood = 0.1)
#' mx <- design_multiplex(panel, type = "qMSP", cfdna = TRUE)
#' attr(mx, "summary")
#' primer_order_sheet(mx)
#' }
design_multiplex <- function(markers, cancer = NULL, type = c("qMSP", "MSP"),
                             n_candidates = 6, max_dimer_dg = -6, min_size_gap = 15,
                             dyes = c("FAM", "HEX", "Cy5", "ROX", "Cy5.5"),
                             cfdna = FALSE, check_snps = FALSE, check_genome = FALSE,
                             genome = NULL, ...) {
  type <- match.arg(type)
  n_candidates <- check_count(n_candidates, "n_candidates", min = 1)
  min_size_gap <- check_count(min_size_gap, "min_size_gap")
  check_flag(check_genome, "check_genome")
  if (!is.numeric(max_dimer_dg) || length(max_dimer_dg) != 1L || is.na(max_dimer_dg)) {
    stop("`max_dimer_dg` must be a single number.", call. = FALSE)
  }
  if (is.character(markers)) {
    if (is.null(cancer)) stop("Give `cancer` when `markers` are gene names.", call. = FALSE)
    genes <- check_genes(markers, "markers")
    probes <- rep(NA_character_, length(genes))
  } else if (is.data.frame(markers) && all(c("gene", "probe_id") %in% names(markers))) {
    genes <- markers$gene
    probes <- markers$probe_id
  } else {
    stop("`markers` must be gene names or a data frame with `gene` and `probe_id`.",
         call. = FALSE)
  }
  if (length(genes) < 2L) stop("A multiplex needs at least 2 markers.", call. = FALSE)
  if (type == "qMSP" && length(genes) > length(dyes)) {
    stop("More markers than `dyes`; give more dyes or fewer markers.", call. = FALSE)
  }

  cands <- lapply(seq_along(genes), function(i) {
    d <- tryCatch(suppressMessages(suppressWarnings(marker_primers(
      genes[i], cancer = if (is.na(probes[i])) cancer else NULL,
      probe = if (is.na(probes[i])) NULL else probes[i], type = type,
      n = n_candidates, cfdna = cfdna, check_snps = check_snps, genome = genome, ...))),
      error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0L) return(NULL)
    if (check_snps && any(d$snp_ok)) d <- d[d$snp_ok, , drop = FALSE]
    d
  })
  missing <- vapply(cands, is.null, logical(1))
  if (any(missing)) {
    warning("No assay could be designed for: ", format_list(genes[missing]),
            "; they were left out of the multiplex.", call. = FALSE)
  }
  cands <- cands[!missing]
  if (length(cands) < 2L) stop("Fewer than 2 markers have an assay.", call. = FALSE)
  m <- length(cands)

  primer_cols <- if (type == "qMSP") c("forward", "reverse") else c("m_forward", "m_reverse")
  tm_cols <- if (type == "qMSP") c("tm_forward", "tm_reverse") else c("m_tm_forward", "m_tm_reverse")
  oligo_cols <- if (type == "qMSP") c(primer_cols, "probe") else primer_cols

  # Cross-dimer energy between candidate a of marker i and b of marker j:
  # the most stable duplex involving the 3' end of a primer (probes are
  # blocked at the 3' end but can still bind a primer's 3' end).
  pair_dg <- function(x, y) {
    px <- unlist(x[primer_cols])
    py <- unlist(y[primer_cols])
    ox <- unlist(x[oligo_cols])
    oy <- unlist(y[oligo_cols])
    v <- c(outer_dg(px, oy), outer_dg(py, ox))
    min(v)
  }
  cross <- list()
  for (i in seq_len(m - 1L)) for (j in (i + 1L):m) {
    mat <- matrix(0, nrow(cands[[i]]), nrow(cands[[j]]))
    for (a in seq_len(nrow(cands[[i]]))) for (b in seq_len(nrow(cands[[j]]))) {
      mat[a, b] <- pair_dg(cands[[i]][a, ], cands[[j]][b, ])
    }
    cross[[paste(i, j)]] <- mat
  }

  tms <- lapply(cands, function(d) as.matrix(d[tm_cols]))
  score <- function(choice) {
    tm <- unlist(lapply(seq_len(m), function(i) tms[[i]][choice[i], ]))
    worst <- 0
    for (i in seq_len(m - 1L)) for (j in (i + 1L):m) {
      worst <- min(worst, cross[[paste(i, j)]][choice[i], choice[j]])
    }
    gap <- Inf
    if (type == "MSP") {
      sz <- vapply(seq_len(m), function(i) cands[[i]]$product_size[choice[i]], numeric(1))
      gap <- min(diff(sort(sz)))
    }
    ok <- worst >= max_dimer_dg && (type != "MSP" || gap >= min_size_gap)
    pen <- sum(vapply(seq_len(m), function(i) cands[[i]]$penalty[choice[i]], numeric(1)))
    list(ok = ok, tm_range = diff(range(tm)), worst = worst, gap = gap,
         value = (!ok) * 1000 + diff(range(tm)) + 0.05 * pen +
           pmax(0, max_dimer_dg - worst) * 10)
  }
  sizes <- vapply(cands, nrow, integer(1))
  n_comb <- prod(as.numeric(sizes))
  if (n_comb <= 1e5) {
    grid <- as.matrix(expand.grid(lapply(sizes, seq_len)))
    vals <- apply(grid, 1, function(ch) score(ch)$value)
    best <- grid[which.min(vals), ]
    searched <- n_comb
  } else {
    best <- rep(1L, m)
    repeat {
      improved <- FALSE
      for (i in seq_len(m)) {
        cur <- score(best)$value
        for (a in seq_len(sizes[i])) {
          ch <- best
          ch[i] <- a
          if (score(ch)$value < cur - 1e-9) {
            best <- ch
            cur <- score(ch)$value
            improved <- TRUE
          }
        }
      }
      if (!improved) break
    }
    searched <- NA_real_
  }
  sc <- score(best)

  out <- do.call(rbind, lapply(seq_len(m), function(i) cands[[i]][best[i], , drop = FALSE]))
  if (type == "qMSP") out$dye <- dyes[seq_len(m)]
  out$worst_cross_dimer_dg <- vapply(seq_len(m), function(i) {
    v <- 0
    for (j in setdiff(seq_len(m), i)) {
      a <- min(i, j)
      b <- max(i, j)
      v <- min(v, cross[[paste(a, b)]][best[a], best[b]])
    }
    round(v, 1)
  }, numeric(1))
  rownames(out) <- NULL

  tm_all <- unlist(out[tm_cols])
  summary <- data.frame(
    n_markers = m, tm_min = min(tm_all), tm_max = max(tm_all),
    tm_range = round(sc$tm_range, 1), worst_cross_dimer_dg = round(sc$worst, 1),
    min_size_gap = if (type == "MSP") sc$gap else NA,
    n_combinations = searched, compatible = sc$ok)
  if (check_genome) {
    f <- out[[primer_cols[1]]]
    r <- out[[primer_cols[2]]]
    combos <- expand.grid(i = seq_len(m), j = seq_len(m))
    combos <- combos[combos$i != combos$j, ]
    sp <- primer_specificity(f[combos$i], r[combos$j], genome = genome)
    summary$cross_products <- sum(sp$n_strong_products, na.rm = TRUE)
    summary$compatible <- summary$compatible && summary$cross_products == 0L
  }
  attr(out, "summary") <- summary
  out
}

# Matrix-free minimum of dimer_dg(x, y) over all x in `primers`, y in `oligos`.
outer_dg <- function(primers, oligos) {
  v <- 0
  for (p in primers) for (o in oligos) v <- min(v, dimer_dg(p, o))
  v
}

#' Primer order sheet
#'
#' Turns designed primers and probes into an order list for an
#' oligonucleotide supplier: one row per oligo with a systematic name, the
#' sequence (5' to 3'), synthesis scale and purification. qMSP probes get
#' their reporter dye and quencher, written in IDT notation with
#' `format = "IDT"` (e.g. `/56-FAM/...sequence.../3IABkFQ/`).
#'
#' @param x Primers from [marker_primers()], [design_multiplex()],
#'   [design_msp_primers()], [design_qmsp_primers()] or
#'   [design_bsp_primers()].
#' @param file Optional path of a CSV file to write.
#' @param format `"generic"` (default; dye and quencher in separate columns)
#'   or `"IDT"` (modifications inside the sequence, IDT bulk-order columns
#'   Name, Sequence, Scale, Purification).
#' @param prefix Prefix for oligo names. Default: the gene, if present,
#'   otherwise `"assay"`.
#' @param scale Synthesis scale. Default `"25nm"`.
#' @param purification Purification for primers. Default `"STD"`
#'   (desalted); probes always get `"HPLC"`.
#' @param dye Reporter dye for probes when `x` has no `dye` column.
#'   Default `"FAM"`.
#' @param unmethylated For MSP, also order the unmethylated pair. Default
#'   `TRUE`.
#'
#' @return A data frame (written to `file` when given): `name`, `sequence`,
#'   `length`, `scale`, `purification`, `type`, and for the generic format
#'   `modification_5`, `modification_3`.
#' @export
#' @examples
#' set.seed(42)
#' flank <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
#' island <- paste(sample(c("CG", "A", "C", "G", "T", "CCG", "TCG"), 150, TRUE),
#'                 collapse = "")
#' q <- design_qmsp_primers(paste0(flank(100), island, flank(100)), n = 1)
#' primer_order_sheet(q)
#' primer_order_sheet(q, format = "IDT")
primer_order_sheet <- function(x, file = NULL, format = c("generic", "IDT"), prefix = NULL,
                               scale = "25nm", purification = "STD", dye = "FAM",
                               unmethylated = TRUE) {
  format <- match.arg(format)
  check_flag(unmethylated, "unmethylated")
  if (!is.data.frame(x) || nrow(x) == 0L) stop("`x` must be a non-empty primer table.", call. = FALSE)
  has <- function(cols) all(cols %in% names(x))
  quencher <- c(FAM = "BHQ1", HEX = "BHQ1", VIC = "BHQ1", TET = "BHQ1", Cy5 = "BHQ2",
                ROX = "BHQ2", Cy5.5 = "BHQ2", TexasRed = "BHQ2")
  idt5 <- c(FAM = "/56-FAM/", HEX = "/5HEX/", VIC = "/5HEX/", TET = "/5TET/", Cy5 = "/5Cy5/",
            ROX = "/56-ROXN/", Cy5.5 = "/5Cy55/", TexasRed = "/5TexRd-XN/")
  idt3 <- c(BHQ1 = "/3IABkFQ/", BHQ2 = "/3IAbRQSp/")
  rows <- list()
  for (i in seq_len(nrow(x))) {
    r <- x[i, , drop = FALSE]
    base <- if (!is.null(prefix)) paste0(prefix, i) else if (!is.null(r$gene)) {
      paste0(r$gene, if (nrow(x) > 1L && sum(x$gene == r$gene) > 1L) paste0("_", i) else "")
    } else paste0("assay", i)
    add <- function(name, seq, kind, d = NA_character_) {
      rows[[length(rows) + 1L]] <<- data.frame(
        name = paste(base, name, sep = "_"), sequence = seq, length = nchar(seq),
        scale = scale, purification = if (kind == "probe") "HPLC" else purification,
        type = kind, dye = d, stringsAsFactors = FALSE)
    }
    if (has(c("m_forward", "m_reverse"))) {
      add("M_F", r$m_forward, "primer")
      add("M_R", r$m_reverse, "primer")
      if (unmethylated && has(c("u_forward", "u_reverse"))) {
        add("U_F", r$u_forward, "primer")
        add("U_R", r$u_reverse, "primer")
      }
    } else if (has(c("forward", "reverse"))) {
      add("F", r$forward, "primer")
      add("R", r$reverse, "primer")
      if (has("probe") && !is.na(r$probe)) {
        add("P", r$probe, "probe", if (!is.null(r$dye)) r$dye else dye)
      }
    } else {
      stop("`x` has no primer columns.", call. = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  probe <- out$type == "probe"
  if (any(probe & !out$dye %in% names(quencher))) {
    stop("Unknown dye(s): ", format_list(unique(out$dye[probe & !out$dye %in% names(quencher)])),
         ". Use one of: ", paste(names(quencher), collapse = ", "), ".", call. = FALSE)
  }
  if (format == "IDT") {
    out$sequence[probe] <- paste0(idt5[out$dye[probe]], out$sequence[probe],
                                  idt3[quencher[out$dye[probe]]])
    out <- out[c("name", "sequence", "scale", "purification")]
    names(out) <- c("Name", "Sequence", "Scale", "Purification")
  } else {
    out$modification_5 <- ifelse(probe, out$dye, "")
    out$modification_3 <- ifelse(probe, quencher[out$dye], "")
    out$dye <- NULL
  }
  rownames(out) <- NULL
  if (!is.null(file)) utils::write.csv(out, file, row.names = FALSE)
  out
}
