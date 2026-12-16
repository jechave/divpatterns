#' Superpose each homolog on a reference
#'
#' Fits each structure of a family onto the reference by the TM-score
#' superposition, and gives the distance from each homolog's Calpha to the
#' reference's Calpha in the same alignment column.
#'
#' The fit of a homolog uses the residues it shares with the reference, those
#' in the same alignment columns. Of the superpositions tried, it keeps the one
#' with the largest TM-score (Zhang and Skolnick 2004): the sum over the `L`
#' shared residues of `1 / (1 + (d / d0)^2)`, divided by `L`, where `d` is the
#' distance between a residue's Calpha and its counterpart's, and
#' `d0 = 1.24 (L - 15)^(1/3) - 1.8` Angstrom (0.5 when `L` is 21 or less, or
#' when the formula gives less). A residue far from its counterpart adds little
#' to the score, so the fit is not pulled by divergent segments.
#'
#' The superpositions tried are those of the TM-score program, as US-align
#' (Zhang et al. 2022) searches them when the residue correspondence is given
#' (option `-TMscore 1`): a least-squares fit on every fragment of `L`, `L/2`,
#' `L/4`, ... down to 4 consecutive shared residues, each followed by up to 20
#' least-squares refits on the residues that lie close after the previous fit.
#' The fit and the TM-score are those US-align gives, with the TM-score
#' normalised by the number of shared residues.
#'
#' Distances are given at every residue both structures have.
#'
#' A homolog that shares fewer than `min_shared` residues with the reference
#' is left out: it gets no fit, and its coordinates, distances and TM-score
#' are `NA`. It keeps its row in the alignment, so [site_profile()] treats it
#' as a structure without coordinates. A message names the homologs left out,
#' and the result lists them. It is an error only when every homolog is left
#' out.
#'
#' @references
#' Zhang Y, Skolnick J (2004). Scoring function for automated assessment of
#' protein structure template quality. *Proteins* 57: 702-710.
#'
#' Zhang C, Shine M, Pyle AM, Zhang Y (2022). US-align: universal structure
#' alignments of proteins, nucleic acids, and macromolecular complexes.
#' *Nature Methods* 19: 1109-1115.
#'
#' @param family A family from [read_family()].
#' @param reference The reference structure, by its position in the alignment
#'   or by its identifier.
#' @param min_shared The least number of residues a homolog must share with
#'   the reference; a homolog sharing fewer is left out. The default, 22, is
#'   the shortest length at which the TM-score's formula for `d0` applies;
#'   below it, `d0` is set to 0.5 Angstrom.
#'
#' @return A list of class `divpatterns_fit`. Entries with one value per
#'   structure are in the order of the alignment, and are `NA` for the
#'   reference.
#'   - `family`: the family, with the coordinates of each homolog moved by its
#'     fit. The reference does not move.
#'   - `reference`: the position of the reference in the alignment.
#'   - `d2`: squared distance from each structure's Calpha to the reference's,
#'     in square Angstrom: one row per structure, one column per alignment
#'     column, `NA` where either has a gap, and in the reference's row.
#'   - `tm`: for each structure, the TM-score of its fit.
#'   - `left_out`: a data frame of the homologs left out, with their
#'     identifier (`id`) and the number of residues they share with the
#'     reference (`shared`). It has no rows when none is left out.
#'
#' @seealso [read_family()], [site_profile()], [view_family()]
#' @export
#' @examples
#' \dontrun{
#' fit <- fit_to_reference(family, reference = "1abc_A")
#' }
fit_to_reference <- function(family, reference = 1, min_shared = 22) {
  if (!inherits(family, "divpatterns_family")) {
    stop("`family` must come from `read_family()`.", call. = FALSE)
  }
  n_structures <- length(family$id)
  if (n_structures < 2) {
    stop("The family must hold at least two structures.", call. = FALSE)
  }
  if (is.character(reference)) reference <- match(reference, family$id)
  if (length(reference) != 1 || is.na(reference) || !(reference %in% seq_len(n_structures))) {
    stop("`reference` must be one structure of the family, by position or identifier.", call. = FALSE)
  }
  if (!is.numeric(min_shared) || length(min_shared) != 1 || is.na(min_shared) || min_shared != round(min_shared) || min_shared < 4) {
    stop("`min_shared` must be a whole number, at least 4.", call. = FALSE)
  }

  n_columns <- ncol(family$alignment)
  fixed <- family$ca[reference, , ] # 3 x columns
  d2 <- matrix(NA_real_, n_structures, n_columns)
  tm <- rep(NA_real_, n_structures)
  fitted <- family
  left_out <- data.frame(id = character(0), shared = integer(0))

  for (k in seq_len(n_structures)) {
    if (k == reference) next
    mobile <- family$ca[k, , ]
    shared <- which(!is.na(fixed[1, ]) & !is.na(mobile[1, ]))
    if (length(shared) < min_shared) {
      left_out <- rbind(left_out, data.frame(id = family$id[k], shared = length(shared)))
      for (atom in c("ca", "n", "c", "o")) fitted[[atom]][k, , ] <- NA_real_
      next
    }

    best <- tm_superpose(fixed[, shared], mobile[, shared])
    tm[k] <- best$tm

    # move every atom of the homolog by that fit
    for (atom in c("ca", "n", "c", "o")) {
      xyz <- family[[atom]][k, , ]
      present <- which(!is.na(xyz[1, ]))
      xyz[, present] <- apply_fit(best$fit, xyz[, present, drop = FALSE])
      fitted[[atom]][k, , ] <- xyz
    }

    moved <- fitted$ca[k, , ]
    d2[k, shared] <- colSums((fixed[, shared] - moved[, shared])^2)
  }

  if (nrow(left_out) == n_structures - 1) {
    stop(sprintf("Every homolog shares fewer than %d residues with the reference.", min_shared), call. = FALSE)
  }
  if (nrow(left_out) > 0) {
    message(sprintf(
      "Left out %d of %d homologs, sharing fewer than %d residues with the reference: %s.",
      nrow(left_out), n_structures - 1, min_shared,
      paste(sprintf("%s (%d)", left_out$id, left_out$shared), collapse = ", ")
    ))
  }

  structure(
    list(family = fitted, reference = reference, d2 = d2, tm = tm, left_out = left_out),
    class = "divpatterns_fit"
  )
}

#' @export
print.divpatterns_fit <- function(x, ...) {
  homologs <- setdiff(seq_along(x$family$id), c(x$reference, match(x$left_out$id, x$family$id)))
  cat(sprintf(
    "<divpatterns_fit> %d homologs fitted onto %s by TM-score superposition\n",
    length(homologs), x$family$id[x$reference]
  ))
  cat(sprintf("  TM-scores: %s\n", paste(sprintf("%.2f", range(x$tm[homologs])), collapse = " to ")))
  if (nrow(x$left_out) > 0) {
    cat(sprintf("  %d homologs left out, sharing too few residues with the reference\n", nrow(x$left_out)))
  }
  invisible(x)
}

# Least-squares rotation of `mobile` onto `fixed` (3 x n each), with the centres to apply it.
kabsch <- function(fixed, mobile) {
  fixed_centre <- rowMeans(fixed)
  mobile_centre <- rowMeans(mobile)
  s <- svd((mobile - mobile_centre) %*% t(fixed - fixed_centre))
  d <- sign(det(s$v %*% t(s$u)))
  rotation <- s$v %*% diag(c(1, 1, d)) %*% t(s$u)
  list(rotation = rotation, fixed_centre = fixed_centre, mobile_centre = mobile_centre)
}

# Move coordinates `x` (3 x n) by a fit from kabsch().
apply_fit <- function(fit, x) {
  fit$rotation %*% (x - fit$mobile_centre) + fit$fixed_centre
}
