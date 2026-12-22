#' Superpose each homolog on a reference
#'
#' Moves each structure onto the reference by the TM-score superposition.
#'
#' The superposition of a homolog uses the residues it shares with the
#' reference, those in the same alignment columns. Of the superpositions tried,
#' it keeps the one with the largest TM-score (Zhang and Skolnick 2004): the
#' sum over the `L` shared residues of `1 / (1 + (d / d0)^2)`, divided by `L`,
#' where `d` is the distance between a residue's Calpha and its counterpart's,
#' and `d0 = 1.24 (L - 15)^(1/3) - 1.8` Angstrom (0.5 when `L` is 21 or less,
#' or when the formula gives less). A residue far from its counterpart adds
#' little to the score, so the superposition is not pulled by divergent
#' segments.
#'
#' The superpositions tried are those of the TM-score program, as US-align
#' (Zhang et al. 2022) searches them when the residue correspondence is given
#' (option `-TMscore 1`): a least-squares superposition of every fragment of
#' `L`, `L/2`, `L/4`, ... down to 4 consecutive shared residues, each followed
#' by up to 20 least-squares superpositions of the residues that lie close
#' after the previous one. The result and the TM-score are those US-align
#' gives, with the TM-score normalised by the number of shared residues.
#'
#' A homolog that shares fewer than `min_shared` residues with the reference
#' is left out: its coordinates and TM-score are `NA`, so it has no contrasts in
#' [site_contrasts()]. A message names the homologs left out, and
#' the result lists them. It is an error only when every homolog is left out.
#'
#' This is the slowest step for families of up to several thousand proteins:
#' 0.2 to 0.5 seconds per homolog, for proteins of 150 to 400 residues. Each
#' homolog is superposed independently of the others, so `cores` shortens it.
#'
#' @references
#' Zhang Y, Skolnick J (2004). Scoring function for automated assessment of
#' protein structure template quality. *Proteins* 57: 702-710.
#'
#' Zhang C, Shine M, Pyle AM, Zhang Y (2022). US-align: universal structure
#' alignments of proteins, nucleic acids, and macromolecular complexes.
#' *Nature Methods* 19: 1109-1115.
#'
#' @param structures Structures from [read_structures()], or from
#'   [mask_plddt()].
#' @param reference The reference structure, by its position in the alignment
#'   or by its identifier.
#' @param min_shared The least number of residues a homolog must share with
#'   the reference; a homolog sharing fewer is left out. The default, 22, is
#'   the shortest length at which the TM-score's formula for `d0` applies;
#'   below it, `d0` is set to 0.5 Angstrom.
#' @param cores The number of homologs to superpose at the same time, each in
#'   its own process ([parallel::mclapply()]). The result does not depend on
#'   it. More than 1 is not possible on Windows.
#'
#' @return A list of class `divpatterns_superposition`. Values given per
#'   structure are named by its identifier, and are `NA` for the reference.
#'   - `structures`: the structures, with the coordinates of each homolog moved
#'     onto the reference, and `NA` for the homologs left out. The reference
#'     does not move.
#'   - `reference`: the identifier of the reference.
#'   - `tm`: for each structure, its TM-score.
#'   - `left_out`: a data frame of the homologs left out, with their
#'     identifier (`id`) and the number of residues they share with the
#'     reference (`shared`). It has no rows when none is left out.
#'
#' @seealso [read_structures()], [mask_plddt()], [site_contrasts()]
#' @export
#' @examples
#' \dontrun{
#' superposition <- superpose(structures, reference = "1abc_A")
#' superposition$tm["2def_B"]
#' }
superpose <- function(structures, reference, min_shared = 22, cores = 1) {
  if (!inherits(structures, "divpatterns_structures")) {
    stop("`structures` must come from `read_structures()`.", call. = FALSE)
  }
  ids <- structures$id
  if (length(ids) < 2) {
    stop("There must be at least two structures.", call. = FALSE)
  }
  reference <- reference_id(reference, ids)
  if (!is.numeric(min_shared) || length(min_shared) != 1 || is.na(min_shared) || min_shared != round(min_shared) || min_shared < 4) {
    stop("`min_shared` must be a whole number, at least 4.", call. = FALSE)
  }
  if (!is.numeric(cores) || length(cores) != 1 || is.na(cores) || cores < 1 || cores != round(cores)) {
    stop("`cores` must be a whole number, at least 1.", call. = FALSE)
  }

  homologs <- setdiff(ids, reference)
  if (cores > 1) {
    moved <- parallel::mclapply(homologs, superpose_one, structures, reference, min_shared, mc.cores = cores)
    failed <- vapply(moved, inherits, TRUE, what = "try-error")
    if (any(failed)) stop(attr(moved[failed][[1]], "condition"))
    if (any(lengths(moved) == 0)) stop("A process ended without a result; it may have run out of memory.", call. = FALSE)
  } else {
    moved <- lapply(homologs, superpose_one, structures, reference, min_shared)
  }
  names(moved) <- homologs

  n_shared <- vapply(moved, function(m) m$n_shared, 0L)
  too_few <- homologs[n_shared < min_shared]
  if (length(too_few) == length(homologs)) {
    stop(sprintf("Every homolog shares fewer than %d residues with the reference.", min_shared), call. = FALSE)
  }
  if (length(too_few) > 0) {
    message(sprintf(
      "Left out %d of %d homologs, sharing fewer than %d residues with the reference: %s.",
      length(too_few), length(homologs), min_shared,
      paste(sprintf("%s (%d)", too_few, n_shared[too_few]), collapse = ", ")
    ))
  }

  tm <- stats::setNames(rep(NA_real_, length(ids)), ids)
  for (id in homologs) {
    tm[id] <- moved[[id]]$tm
    for (atom in c("ca", "n", "c", "o")) {
      structures[[atom]][id, , ] <- if (id %in% too_few) NA else moved[[id]][[atom]]
    }
  }

  structure(
    list(
      structures = structures, reference = reference, tm = tm,
      left_out = data.frame(id = too_few, shared = unname(n_shared[too_few]))
    ),
    class = "divpatterns_superposition"
  )
}

# One homolog: the number of residues it shares with the reference, its TM-score, and the coordinates of its residues
# moved onto the reference. If it shares fewer than `min_shared` residues, there is only the number.
superpose_one <- function(id, structures, reference, min_shared) {
  fixed <- structures$ca[reference, , ] # 3 x columns
  mobile <- structures$ca[id, , ]
  shared <- which(!is.na(fixed["x", ]) & !is.na(mobile["x", ]))
  result <- list(n_shared = length(shared), tm = NA_real_)
  if (length(shared) < min_shared) {
    return(result)
  }
  best <- tm_superpose(fixed[, shared], mobile[, shared])
  result$tm <- best$tm
  for (atom in c("ca", "n", "c", "o")) {
    xyz <- structures[[atom]][id, , ]
    present <- which(!is.na(xyz["x", ]))
    xyz[, present] <- apply_fit(best$fit, xyz[, present, drop = FALSE])
    result[[atom]] <- xyz
  }
  result
}

#' @export
print.divpatterns_superposition <- function(x, ...) {
  tm <- x$tm[!is.na(x$tm)]
  cat(sprintf("<divpatterns_superposition> %d homologs superposed on %s\n", length(tm), x$reference))
  cat(sprintf("  TM-scores: %s\n", paste(sprintf("%.2f", range(tm)), collapse = " to ")))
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
