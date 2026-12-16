#' Profile of structural divergence along the reference's residues
#'
#' For each residue of the reference, measures how much the homologs' Calpha
#' positions diverge along a tree of the family, as the mean over the tree's
#' nodes of the log length of Felsenstein's contrasts.
#'
#' @section Method:
#' The structures are those of `fit`, superposed onto the reference by
#' [fit_to_reference()]. At each residue of the reference (each alignment
#' column where the reference has a residue):
#'
#' 1. **Structures present.** Those with a residue in that column and in the
#'    tree.
#' 2. **Contrasts.** On the tree pruned to the structures present (and made
#'    binary, any multifurcation resolved by zero-length branches), the
#'    standardized contrasts of each Calpha coordinate (Felsenstein 1985,
#'    [ape::pic()]). The contrast length at a tree node is the length of the
#'    vector of its three contrasts. A tree of `n` structures has `n - 1`
#'    such nodes.
#' 3. **Profile.** `mean_log_contrast` is the mean over the tree nodes of the
#'    log contrast length, and `var_log_contrast` its variance.
#'
#' A residue with fewer than 3 structures present has no value, and its
#' `reason` says so.
#'
#' Every structure present at a residue contributes to it, however far it is
#' from the others: the function does not detect wrong coordinates (a
#' low-confidence segment of a model, a disordered region, a misaligned
#' segment). Coordinates that should not count must be set to `NA` in the
#' family's Calpha coordinates before [fit_to_reference()] ([mask_plddt()] does
#' it for residues of low pLDDT); the structure is then treated as having no
#' residue there. The log contrast length at every
#' tree node is returned in `tree_nodes`, for other summaries than the mean
#' (the median, quantiles).
#'
#' Under Brownian motion of each coordinate with rate `sigma^2` along a tree
#' with the given branch lengths, the squared contrast length is
#' `sigma^2` times a chi-squared variable with 3 degrees of freedom, so
#' `mean_log_contrast` estimates `log(sigma) + (digamma(3/2) + log(2)) / 2`
#' and `var_log_contrast` estimates `trigamma(3/2) / 4`, about 0.234.
#'
#' @section Tree:
#' Without `tree`, the tree is built by neighbour joining ([ape::nj()]) on
#' `-log(identity)`, the identity of each pair of sequences being the share of
#' identical residues among the columns where both have one. Two adjustments
#' are made, and reported in `left_out`:
#'
#' - Of each set of structures whose sequences are identical over the columns
#'   they share, only one is kept: the reference if it is in the set, otherwise
#'   the one with the most residues. Their distance is 0, and a contrast
#'   between them would divide by 0.
#' - A branch of negative length is set to 0 and its length is added to its
#'   sister branch, so that the distance between the two sides is unchanged
#'   (Kuhner and Felsenstein 1994). Where the negative branch leads to a single
#'   structure and is longer than its sister, that structure is left out and
#'   the tree rebuilt, unless that structure is the reference, which is an
#'   error. Any other negative branch is an error.
#'
#' A `tree` given by the user is used as it is. Its tip labels must be
#' identifiers of the family, the reference among them; structures not in the
#' tree are left out (so a subtree gives the profile of a clade). Its branch
#' lengths must be finite and not negative.
#'
#' @section Uncertainty:
#' `se` is `sqrt(var_log_contrast / n_tree_nodes)`, and `lower` and `upper`
#' are `mean_log_contrast - qnorm(0.975) * se` and
#' `mean_log_contrast + qnorm(0.975) * se`. This treats the tree nodes as
#' independent, which holds for contrasts under Brownian motion on the true
#' tree. The tree is estimated, and in the AlphaFold families this was
#' developed on, `var_log_contrast` was above the Brownian-motion value at
#' every residue studied; whether the interval holds 95% of the time has not
#' been checked.
#'
#' @section Units:
#' The contrast length is in the units of the coordinates divided by the
#' square root of the tree's branch-length units, so the profile's level
#' depends on the tree. Differences between residues do not, as long as the
#' same structures are present at both.
#'
#' @references
#' Felsenstein J (1985). Phylogenies and the comparative method. *The American
#' Naturalist* 125: 1-15.
#'
#' Kuhner MK, Felsenstein J (1994). A simulation comparison of phylogeny
#' algorithms under equal and unequal evolutionary rates. *Molecular Biology
#' and Evolution* 11: 459-468.
#'
#' @param fit A fit from [fit_to_reference()].
#' @param tree Optional. A tree of class `phylo` whose tip labels are
#'   identifiers of the family. By default, a neighbour-joining tree of the
#'   sequences (see the section Tree).
#' @param cores The number of processes to compute residues in parallel, with
#'   [parallel::mclapply()]. More than 1 is not possible on Windows.
#'
#' @return A list of class `divpatterns_profile`:
#'   - `profile`: a data frame with one row per residue of the reference:
#'     `column` (alignment column), `resno` and `insert` (the reference's
#'     residue number and insertion code), `n_structures` (structures present),
#'     `n_tree_nodes`, `mean_log_contrast`, `var_log_contrast`,
#'     `se`, `lower`, `upper`, and `reason`, which is `NA` for a residue with a
#'     value and says why for a residue without one (whose values are then
#'     `NA`).
#'   - `tree_nodes`: a list with one numeric vector per row of `profile`: the
#'     log contrast length at each tree node (empty for a residue without a
#'     value).
#'   - `left_out`: a data frame of the structures left out of the tree, with
#'     columns `id` and `reason`.
#'   - `tree`: the tree used, after the adjustments.
#'   - `fit`: the fit, with the superposed coordinates.
#'
#' @seealso [fit_to_reference()], [mask_plddt()]
#' @export
#' @examples
#' \dontrun{
#' fit <- fit_to_reference(family, reference = "1abc_A")
#' profile <- site_profile(fit)
#' plot(profile$profile$resno, profile$profile$mean_log_contrast, type = "l")
#' }
site_profile <- function(fit, tree = NULL, cores = 1) {
  if (!inherits(fit, "divpatterns_fit")) {
    stop("`fit` must come from `fit_to_reference()`.", call. = FALSE)
  }
  if (!is.numeric(cores) || length(cores) != 1 || is.na(cores) || cores < 1 || cores != round(cores)) {
    stop("`cores` must be a whole number, at least 1.", call. = FALSE)
  }
  family <- fit$family
  ids <- family$id
  reference <- fit$reference

  if (is.null(tree)) {
    built <- sequence_tree(family$alignment, ids, reference)
    tree <- built$tree
    left_out <- built$left_out
  } else {
    check_tree(tree, ids, reference)
    out <- setdiff(ids, tree$tip.label)
    left_out <- data.frame(id = out, reason = rep("not in the tree", length(out)))
  }
  in_tree <- ids %in% tree$tip.label

  columns <- which(!is.na(family$ca[reference, 1, ]))
  one_residue <- function(column) {
    residue_profile(family$ca[, , column], ids, in_tree, tree, column)
  }
  if (cores > 1) {
    residues <- parallel::mclapply(columns, one_residue, mc.cores = cores)
    failed <- vapply(residues, inherits, TRUE, what = "try-error")
    if (any(failed)) stop(attr(residues[failed][[1]], "condition"))
  } else {
    residues <- lapply(columns, one_residue)
  }

  values <- lapply(residues, function(r) r$values)
  n_nodes <- lengths(values)
  has_value <- n_nodes > 0
  mean_log <- rep(NA_real_, length(columns))
  var_log <- rep(NA_real_, length(columns))
  mean_log[has_value] <- vapply(values[has_value], mean, 0)
  var_log[has_value] <- vapply(values[has_value], stats::var, 0)
  se <- sqrt(var_log / n_nodes)

  profile <- data.frame(
    column = columns,
    resno = family$resno[reference, columns],
    insert = family$insert[reference, columns],
    n_structures = vapply(residues, function(r) r$n_structures, 0L),
    n_tree_nodes = n_nodes,
    mean_log_contrast = mean_log,
    var_log_contrast = var_log,
    se = se,
    lower = mean_log - stats::qnorm(0.975) * se,
    upper = mean_log + stats::qnorm(0.975) * se,
    reason = vapply(residues, function(r) r$reason, ""),
    row.names = NULL
  )

  structure(
    list(profile = profile, tree_nodes = values, left_out = left_out, tree = tree, fit = fit),
    class = "divpatterns_profile"
  )
}

#' @export
print.divpatterns_profile <- function(x, ...) {
  p <- x$profile
  with_value <- !is.na(p$mean_log_contrast)
  cat(sprintf(
    "<divpatterns_profile> %d residues of %s, %d with a value\n",
    nrow(p), x$fit$family$id[x$fit$reference], sum(with_value)
  ))
  cat(sprintf(
    "  %d structures in the tree, %d left out\n",
    length(x$tree$tip.label), nrow(x$left_out)
  ))
  if (any(with_value)) {
    cat(sprintf(
      "  mean_log_contrast: %s\n",
      paste(sprintf("%.2f", range(p$mean_log_contrast[with_value])), collapse = " to ")
    ))
  }
  invisible(x)
}

# One residue: `xyz` holds the superposed Calpha of every structure in one alignment column (structures x 3, NA
# where a structure has no residue there). Returns the number of structures present, the log contrast lengths at the
# tree nodes, and why there are none.
residue_profile <- function(xyz, ids, in_tree, tree, column) {
  present <- which(in_tree & !is.na(xyz[, 1]))
  if (length(present) < 3) {
    return(list(n_structures = length(present), values = numeric(0), reason = "fewer than 3 structures"))
  }
  pruned <- ape::drop.tip(tree, setdiff(tree$tip.label, ids[present]))
  pruned <- ape::multi2di(pruned, random = FALSE)
  squared <- 0
  for (j in 1:3) {
    squared <- squared + ape::pic(stats::setNames(xyz[present, j], ids[present]), pruned)^2
  }
  if (any(!is.finite(squared)) || any(squared <= 0)) {
    stop(sprintf(
      "At alignment column %d, a contrast length is 0 or not finite (structures at the same place, or zero-length branches).",
      column
    ), call. = FALSE)
  }
  list(n_structures = length(present), values = unname(log(sqrt(squared))), reason = NA_character_)
}

# A user's tree: class phylo, tips that are identifiers of the family, the reference among them, branch lengths finite
# and not negative.
check_tree <- function(tree, ids, reference) {
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be of class `phylo`.", call. = FALSE)
  }
  unknown <- setdiff(tree$tip.label, ids)
  if (length(unknown) > 0) {
    stop(sprintf("Tips of `tree` that are not in the family: %s.", paste(utils::head(unknown, 5), collapse = ", ")), call. = FALSE)
  }
  if (anyDuplicated(tree$tip.label)) {
    stop("`tree` has repeated tip labels.", call. = FALSE)
  }
  if (!(ids[reference] %in% tree$tip.label)) {
    stop("The reference must be in `tree`.", call. = FALSE)
  }
  if (length(tree$tip.label) < 3) {
    stop("`tree` must have at least 3 tips.", call. = FALSE)
  }
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("The branch lengths of `tree` must be given, finite and not negative.", call. = FALSE)
  }
  invisible(TRUE)
}

# Neighbour-joining tree of the aligned sequences on -log(identity), with identical sequences and negative branches
# handled as described in site_profile()'s documentation. Returns the tree (tips labelled by identifier) and the
# structures left out, with the reason.
sequence_tree <- function(alignment, ids, reference) {
  n <- length(ids)
  present <- alignment != "-"
  shared <- tcrossprod(present * 1)
  same <- 0
  for (aa in setdiff(unique(as.vector(alignment)), "-")) {
    same <- same + tcrossprod((alignment == aa) * 1)
  }
  if (any(shared == 0)) stop("Two sequences share no alignment column; their identity is undefined.", call. = FALSE)
  if (any(same == 0)) stop("Two sequences have no identical residue; -log(identity) is infinite.", call. = FALSE)
  distance <- -log(same / shared)
  dimnames(distance) <- list(ids, ids)

  # identical sequences, pair by pair in the order of the alignment
  n_residues <- rowSums(present)
  out <- integer(0)
  pairs <- which(distance == 0 & upper.tri(distance), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  for (p in seq_len(nrow(pairs))) {
    i <- pairs[p, 1]
    j <- pairs[p, 2]
    if (i %in% out || j %in% out) next
    drop <- if (i == reference) j else if (j == reference) i else if (n_residues[i] >= n_residues[j]) j else i
    out <- c(out, drop)
  }
  nj_tree(distance, out, rep("identical sequence", length(out)), reference)
}

# Neighbour-joining tree on `distance` (identifiers as dimnames) without the structures `out`, negative branches handled
# as described in site_profile()'s documentation; structures left out on the way are added to `out`, with their reasons.
nj_tree <- function(distance, out, reasons, reference) {
  ids <- rownames(distance)
  repeat {
    use <- setdiff(seq_along(ids), out)
    if (length(use) < 3) stop("Fewer than 3 structures are left for the tree.", call. = FALSE)
    tree <- ape::nj(distance[use, use])
    too_long <- NULL
    for (e in which(tree$edge.length < 0)) {
      if (tree$edge[e, 1] == ape::Ntip(tree) + 1) {
        stop("A negative branch at the base of the neighbour-joining tree, which has no single sister.", call. = FALSE)
      }
      sister <- setdiff(which(tree$edge[, 1] == tree$edge[e, 1]), e)
      if (length(sister) != 1) {
        stop(sprintf("A negative branch with %d sister branches.", length(sister)), call. = FALSE)
      }
      if (tree$edge.length[sister] + tree$edge.length[e] < 0) {
        too_long <- e
        break
      }
      tree$edge.length[sister] <- tree$edge.length[sister] + tree$edge.length[e]
      tree$edge.length[e] <- 0
    }
    if (is.null(too_long)) break
    if (tree$edge[too_long, 2] > ape::Ntip(tree)) {
      stop("A negative internal branch longer than its sister.", call. = FALSE)
    }
    k <- match(tree$tip.label[tree$edge[too_long, 2]], ids)
    if (k == reference) {
      stop("The reference is at the end of a negative branch longer than its sister.", call. = FALSE)
    }
    out <- c(out, k)
    reasons <- c(reasons, "negative branch longer than its sister")
  }
  list(tree = tree, left_out = data.frame(id = ids[out], reason = reasons))
}
