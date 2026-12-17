#' Tree of the aligned sequences
#'
#' Builds a neighbour-joining tree of the sequences of an alignment. It is the
#' tree that [site_contrasts()] needs. A tree made by another program can be
#' used instead (see [site_contrasts()]).
#'
#' The distance between two sequences is `-log(identity)`, where `identity` is
#' the share of identical residues among the columns where both have one. The
#' tree is built by neighbour joining ([ape::nj()]). Some sequences cannot be
#' in the tree, and are left out; a message names them:
#'
#' 1. **No identical residue.** Two sequences without any identical residue in
#'    the columns they share, or that share no column, have no finite distance.
#'    The sequence with most such pairs is left out (among equals, the one with
#'    the fewest residues), until none is left.
#' 2. **Identical sequences.** Of each set of sequences identical over the
#'    columns they share, only one is kept: the reference if it is in the set,
#'    otherwise the one with the most residues. Their distance is 0, and a
#'    contrast between them would divide by 0. Only the sequences count here:
#'    a structure whose coordinates are missing or masked is not told apart.
#' 3. **Negative branches.** Neighbour joining can give a branch a negative
#'    length. It is set to 0 and its length is added to its sister branch, so
#'    that the distance between the two sides is unchanged (Kuhner and
#'    Felsenstein 1994). Where the negative branch leads to a single sequence
#'    and is longer than its sister, that sequence is left out and the tree is
#'    built again. Any other negative branch is an error.
#'
#' The reference is never left out: it is an error if it would have to be.
#'
#' Neighbour joining gives a tree without a root. The tree returned has one,
#' because contrasts need it, placed where neighbour joining ended. It is not
#' an estimate of the family's ancestor.
#'
#' The time to build the tree grows with the cube of the number of sequences:
#' about 1 second for 1,000 sequences and 8 minutes for 7,000.
#'
#' @references
#' Kuhner MK, Felsenstein J (1994). A simulation comparison of phylogeny
#' algorithms under equal and unequal evolutionary rates. *Molecular Biology
#' and Evolution* 11: 459-468.
#'
#' @param alignment An alignment from [read_alignment()].
#' @param reference The protein that must stay in the tree, by its position in
#'   the alignment or by its identifier: the reference of [superpose()].
#'
#' @return A rooted, binary tree of class `phylo` (see [ape::read.tree()]),
#'   with the identifiers of the sequences as tip labels.
#'
#' @seealso [read_alignment()], [site_contrasts()]
#' @export
#' @examples
#' file <- tempfile(fileext = ".fasta")
#' writeLines(c(
#'   ">1abc_A", "MKTAYIAKQRQISFVKSHFSRQLEERLGLI",
#'   ">2def_B", "MKTAYIAKQRQISFVKTHFSRQLDERLGLV",
#'   ">3ghi_A", "MRSAFLAKNRNISFVRSHYSKNLEERVGMI",
#'   ">4jkl_A", "MRSAFLAKNRQITFVRSHYSKQLEDRVGMI"
#' ), file)
#' alignment <- read_alignment(file)
#' tree <- sequence_tree(alignment)
#' plot(tree)
sequence_tree <- function(alignment, reference = 1) {
  check_alignment(alignment)
  ids <- rownames(alignment)
  reference <- reference_id(reference, ids)

  distance <- sequence_distances(alignment)
  n_residues <- rowSums(alignment != "-")

  unrelated <- without_distance(distance, n_residues, reference)
  kept <- setdiff(ids, unrelated)

  identical <- repeated_sequences(distance[kept, kept, drop = FALSE], n_residues, reference)
  kept <- setdiff(kept, identical)

  built <- nj_tree(distance[kept, kept, drop = FALSE], reference)

  report_left_out(unrelated, "no identical residue with another sequence")
  report_left_out(identical, "identical to another sequence")
  report_left_out(built$left_out, "a negative branch longer than its sister")
  ape::multi2di(built$tree, random = FALSE)
}

report_left_out <- function(ids, reason) {
  if (length(ids) > 0) {
    message(sprintf("Left out of the tree, %s: %s.", reason, paste(ids, collapse = ", ")))
  }
}

# -log(identity) of every pair of sequences: a matrix named by their identifiers. It is not finite for a pair without
# identical residues.
sequence_distances <- function(alignment) {
  n_shared <- tcrossprod((alignment != "-") * 1)
  n_identical <- 0
  for (letter in setdiff(unique(as.vector(alignment)), "-")) {
    n_identical <- n_identical + tcrossprod((alignment == letter) * 1)
  }
  distance <- -log(n_identical / n_shared)
  # a sequence's distance to itself is 0 (-log(1) is -0)
  diag(distance) <- 0
  distance
}

# The sequences to leave out so that every pair of the others has a finite distance: one at a time, the one with most
# pairs without it and, among equals, the one with the fewest residues. `n_residues` is the length of each sequence.
without_distance <- function(distance, n_residues, reference) {
  undefined <- !is.finite(distance)
  left_out <- character(0)
  repeat {
    n_undefined <- rowSums(undefined)
    if (all(n_undefined == 0)) return(left_out)
    n_undefined[reference] <- 0 # never left out
    worst <- names(which(n_undefined == max(n_undefined)))
    worst <- worst[which.min(n_residues[worst])]
    left_out <- c(left_out, worst)
    undefined[worst, ] <- FALSE
    undefined[, worst] <- FALSE
  }
}

# The sequences to leave out so that no two of the others are identical, going through the identical pairs in the order
# of the alignment. `n_residues` is the length of each sequence.
repeated_sequences <- function(distance, n_residues, reference) {
  ids <- rownames(distance)
  pairs <- which(distance == 0 & upper.tri(distance), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  left_out <- character(0)
  for (p in seq_len(nrow(pairs))) {
    a <- ids[pairs[p, 1]]
    b <- ids[pairs[p, 2]]
    if (a %in% left_out || b %in% left_out) next
    if (a == reference) {
      worse <- b
    } else if (b == reference) {
      worse <- a
    } else if (n_residues[[a]] >= n_residues[[b]]) {
      worse <- b
    } else {
      worse <- a
    }
    left_out <- c(left_out, worse)
  }
  left_out
}

# The neighbour-joining tree of a matrix of distances, without negative branches, and the sequences left out to get it.
nj_tree <- function(distance, reference) {
  left_out <- character(0)
  repeat {
    kept <- setdiff(rownames(distance), left_out)
    if (length(kept) < 3) {
      stop("Fewer than 3 sequences are left for the tree.", call. = FALSE)
    }
    repaired <- repair_negative_branches(ape::nj(distance[kept, kept]))
    if (is.null(repaired$bad_tip)) break
    if (repaired$bad_tip == reference) {
      stop("The reference is at the end of a negative branch longer than its sister.", call. = FALSE)
    }
    left_out <- c(left_out, repaired$bad_tip)
  }
  list(tree = repaired$tree, left_out = left_out)
}

# Sets each negative branch to 0 and adds its length to its sister branch. Where that would make the sister negative,
# it stops there and returns the tip at the end of the negative branch as `bad_tip`.
repair_negative_branches <- function(tree) {
  n_tips <- ape::Ntip(tree)
  root <- n_tips + 1
  for (branch in which(tree$edge.length < 0)) {
    parent <- tree$edge[branch, 1]
    child <- tree$edge[branch, 2]
    if (parent == root) {
      stop("A negative branch at the base of the neighbour-joining tree, which has no single sister.", call. = FALSE)
    }
    sister <- setdiff(which(tree$edge[, 1] == parent), branch)
    if (length(sister) != 1) {
      stop(sprintf("A negative branch with %d sister branches.", length(sister)), call. = FALSE)
    }
    joined <- tree$edge.length[sister] + tree$edge.length[branch]
    if (joined < 0) {
      if (child > n_tips) {
        stop("A negative internal branch longer than its sister.", call. = FALSE)
      }
      return(list(tree = tree, bad_tip = tree$tip.label[child]))
    }
    tree$edge.length[sister] <- joined
    tree$edge.length[branch] <- 0
  }
  list(tree = tree, bad_tip = NULL)
}
