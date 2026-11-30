# The TM-score superposition of two structures whose residues are in correspondence: the search of the TM-score
# program, as US-align does it with `-TMscore 1` (source file TMscore.h, function TMscore8_search, with
# simplify_step = 1 and score_sum_method = 0; d0 and d0_search as in parameter_set4final).
#
# Zhang Y, Skolnick J (2004). Scoring function for automated assessment of protein structure template quality.
#   Proteins 57: 702-710.
# Zhang C, Shine M, Pyle AM, Zhang Y (2022). US-align: universal structure alignments of proteins, nucleic acids,
#   and macromolecular complexes. Nature Methods 19: 1109-1115.

# d0 of the TM-score for `n` residues, in Angstrom.
tm_d0 <- function(n) {
  d0 <- if (n <= 21) 0.5 else 1.24 * (n - 15)^(1 / 3) - 1.8
  max(d0, 0.5)
}

# The lengths of the fragments that start the search: n, n/2, n/4, ... (integer part), at most six of them, the
# last one 4 (n, if n is below 4).
fragment_lengths <- function(n) {
  shortest <- min(4, n)
  lengths <- integer()
  for (i in 0:4) {
    len <- as.integer(n / 2^i)
    if (len <= shortest) return(c(lengths, shortest))
    lengths <- c(lengths, len)
  }
  c(lengths, shortest)
}

# The superposition of `mobile` onto `fixed` (3 x n each, column i of one corresponding to column i of the other)
# with the largest TM-score: the sum over the n residues of 1 / (1 + (d / d0)^2), divided by n.
# Every fragment of every length in fragment_lengths(n) starts a fit. After each fit, the residues closer than a
# distance d are selected, and the next fit is made on them, up to 20 times or until the selection stops changing:
# d is d0_search - 1 after the fragment's fit, d0_search + 1 after the others, and grows by 0.5 while fewer than 3
# residues are selected. The fit with the largest TM-score among all of these is kept.
# Returns the fit (as from kabsch()) and its TM-score.
tm_superpose <- function(fixed, mobile) {
  n <- ncol(fixed)
  d0 <- tm_d0(n)
  d0_search <- min(max(d0, 4.5), 8)

  # the TM-score of a fit, and the residues closer than d after it
  score <- function(fit, d) {
    d2 <- colSums((fixed - apply_fit(fit, mobile))^2)
    increase <- 0
    repeat {
      close <- which(d2 < (d + 0.5 * increase)^2)
      if (length(close) >= 3 || n <= 3) break
      increase <- increase + 1
    }
    list(tm = sum(1 / (1 + d2 / d0^2)) / n, close = close)
  }

  best <- NULL
  best_tm <- -1
  for (len in fragment_lengths(n)) {
    for (start in seq_len(n - len + 1)) {
      fragment <- start:(start + len - 1)
      fit <- kabsch(fixed[, fragment, drop = FALSE], mobile[, fragment, drop = FALSE])
      s <- score(fit, d0_search - 1)
      if (s$tm > best_tm) {
        best <- fit
        best_tm <- s$tm
      }
      selected <- s$close
      for (iteration in 1:20) {
        fit <- kabsch(fixed[, selected, drop = FALSE], mobile[, selected, drop = FALSE])
        s <- score(fit, d0_search + 1)
        if (s$tm > best_tm) {
          best <- fit
          best_tm <- s$tm
        }
        if (identical(s$close, selected)) break
        selected <- s$close
      }
    }
  }
  list(fit = best, tm = best_tm)
}
