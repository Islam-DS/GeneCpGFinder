#' In-silico bisulfite conversion
#'
#' Converts DNA the way sodium bisulfite treatment followed by PCR does:
#' unmethylated cytosines become thymines, methylated cytosines stay
#' cytosines. With `methylated = TRUE` every CpG cytosine is assumed
#' methylated (and kept) and every other cytosine is converted; with
#' `methylated = FALSE` every cytosine is converted.
#'
#' The two strands of DNA are no longer complementary after conversion, so
#' each strand gives its own template. `strand = "minus"` converts the reverse
#' complement of `sequences`, i.e. the other genomic strand, read 5' to 3'.
#'
#' A C at the very end of a sequence has no known next base and is treated as
#' a non-CpG cytosine.
#'
#' @param sequences Character vector of DNA sequences (A, C, G, T, N), or a
#'   Biostrings `DNAString`/`DNAStringSet`.
#' @param methylated `TRUE` (default) to keep CpG cytosines, `FALSE` to
#'   convert all cytosines.
#' @param strand `"plus"` (default) to convert `sequences` as given, `"minus"`
#'   to convert their reverse complement.
#'
#' @return A character vector of converted sequences, named like `sequences`.
#' @references Frommer M, McDonald LE, Millar DS, et al. (1992). A genomic
#'   sequencing protocol that yields a positive display of 5-methylcytosine
#'   residues in individual DNA strands. *PNAS* 89(5):1827-1831.
#'   \doi{10.1073/pnas.89.5.1827}
#' @export
#' @examples
#' bisulfite_convert("ACGTCCGA")                      # "ACGTTCGA"
#' bisulfite_convert("ACGTCCGA", methylated = FALSE)  # "ATGTTTGA"
#' bisulfite_convert("ACGTCCGA", strand = "minus")    # other strand
bisulfite_convert <- function(sequences, methylated = TRUE,
                              strand = c("plus", "minus")) {
  check_flag(methylated, "methylated")
  strand <- match.arg(strand)
  seqs <- as_dna(sequences)
  if (strand == "minus") seqs <- reverse_complement(seqs)
  out <- if (methylated) {
    gsub("C(?!G)", "T", seqs, perl = TRUE)
  } else {
    gsub("C", "T", seqs, fixed = TRUE)
  }
  names(out) <- names(seqs)
  out
}

#' Melting temperature of PCR primers
#'
#' Computes the melting temperature (Tm) of each primer bound to its exact
#' complement with the nearest-neighbour model of SantaLucia (1998). Salt is
#' corrected with the entropy term of SantaLucia (1998), using the sodium
#' equivalent of von Ahsen et al. (2001) for magnesium:
#' \eqn{[Na^+]_{eq} = [Na^+] + 120 \sqrt{[Mg^{2+}] - [dNTP]}}{[Na+]eq = [Na+] + 120 sqrt([Mg2+] - [dNTP])}
#' (mM). The defaults are typical PCR conditions.
#'
#' @param primers Character vector of primer sequences (A, C, G, T).
#'   Primers with other characters get `NA`.
#' @param na Monovalent cation (Na+/K+) concentration, mM. Default 50.
#' @param mg Mg2+ concentration, mM. Default 1.5.
#' @param dntp Total dNTP concentration, mM. Default 0.2.
#' @param primer_conc Primer concentration, nM. Default 250.
#'
#' @return A numeric vector of Tm values in degrees Celsius.
#' @references SantaLucia J Jr (1998). A unified view of polymer, dumbbell,
#'   and oligonucleotide DNA nearest-neighbor thermodynamics. *PNAS*
#'   95(4):1460-1465. \doi{10.1073/pnas.95.4.1460}
#'
#'   von Ahsen N, Wittwer CT, Schutz E (2001). Oligonucleotide melting
#'   temperatures under PCR conditions. *Clin Chem* 47(11):1956-1961.
#' @export
#' @examples
#' primer_tm(c("TTACGGTCGCGGTTCGGGGTC", "TTATTAGAGGGTGGGGTGGATTGT"))
primer_tm <- function(primers, na = 50, mg = 1.5, dntp = 0.2, primer_conc = 250) {
  if (!is.character(primers)) stop("`primers` must be a character vector.", call. = FALSE)
  cond <- tm_conditions(na, mg, dntp, primer_conc)
  p <- toupper(primers)
  vapply(p, function(x) {
    if (is.na(x) || nchar(x) < 2L || grepl("[^ACGT]", x)) return(NA_real_)
    b <- strsplit(x, "", fixed = TRUE)[[1L]]
    nn <- nn_cumsums(b)
    region_tm(nn, b, 1L, length(b), cond)
  }, numeric(1), USE.NAMES = FALSE)
}

# Internal ------------------------------------------------------------------

# SantaLucia (1998) unified nearest-neighbour parameters, indexed by the
# 5'->3' dinucleotide of one strand (dH kcal/mol, dS cal/K/mol).
nn_dh <- c(AA = -7.9, TT = -7.9, AT = -7.2, TA = -7.2, CA = -8.5, TG = -8.5,
           GT = -8.4, AC = -8.4, CT = -7.8, AG = -7.8, GA = -8.2, TC = -8.2,
           CG = -10.6, GC = -9.8, GG = -8.0, CC = -8.0)
nn_ds <- c(AA = -22.2, TT = -22.2, AT = -20.4, TA = -21.3, CA = -22.7, TG = -22.7,
           GT = -22.4, AC = -22.4, CT = -21.0, AG = -21.0, GA = -22.2, TC = -22.2,
           CG = -27.2, GC = -24.4, GG = -19.9, CC = -19.9)

tm_conditions <- function(na, mg, dntp, primer_conc) {
  for (arg in list(list(na, "na"), list(mg, "mg"), list(dntp, "dntp"),
                   list(primer_conc, "primer_conc"))) {
    v <- arg[[1L]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0) {
      stop("`", arg[[2L]], "` must be a single non-negative number.", call. = FALSE)
    }
  }
  na_eq <- na + 120 * sqrt(max(mg - dntp, 0))
  if (na_eq <= 0) stop("Cation concentration must be positive.", call. = FALSE)
  if (primer_conc <= 0) stop("`primer_conc` must be positive.", call. = FALSE)
  list(log_na = log(na_eq / 1000), rt_ct = 1.987 * log(primer_conc * 1e-9 / 4))
}

# Cumulative nearest-neighbour sums along a base vector, so that the Tm of
# any sub-region can be computed in constant time. Steps containing N are NA.
nn_cumsums <- function(b) {
  n <- length(b)
  if (n < 2L) return(list(dh = 0, ds = 0, bad = 0))
  key <- paste0(b[-n], b[-1L])
  dh <- unname(nn_dh[key])
  ds <- unname(nn_ds[key])
  bad <- is.na(dh)
  dh[bad] <- 0
  ds[bad] <- 0
  list(dh = c(0, cumsum(dh)), ds = c(0, cumsum(ds)), bad = c(0, cumsum(bad)))
}

# Tm of regions [a, e] (vectors) of the base vector `b`.
region_tm <- function(nn, b, a, e, cond) {
  dh <- nn$dh[e] - nn$dh[a]   # steps a .. e-1
  ds <- nn$ds[e] - nn$ds[a]
  bad <- nn$bad[e] - nn$bad[a]
  at_end <- function(x) x %in% c("A", "T")
  for (end_base in list(b[a], b[e])) {
    at <- at_end(end_base)
    dh <- dh + ifelse(at, 2.3, 0.1)
    ds <- ds + ifelse(at, 4.1, -2.8)
  }
  n <- e - a + 1L
  ds <- ds + 0.368 * (n - 1) * cond$log_na
  tm <- dh * 1000 / (ds + cond$rt_ct) - 273.15
  tm[bad > 0] <- NA_real_
  tm
}

reverse_complement <- function(x) {
  out <- vapply(x, function(s) {
    paste(rev(strsplit(chartr("ACGTNRYKMBDHVSW", "TGCANYRMKVHDBSW", s), "",
                       fixed = TRUE)[[1L]]), collapse = "")
  }, character(1), USE.NAMES = FALSE)
  names(out) <- names(x)
  out
}
