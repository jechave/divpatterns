#' Contrasts of the structures along the tree, at each residue
#'
#' At each residue of the reference, compares the positions of the superposed
#' structures on the two sides of every node of the tree: Felsenstein's
#' contrasts of the Calpha coordinates. [site_profile()] averages them into
#' the profile of structural divergence.
#'
#' @section Method:
#' At each residue of the reference:
#'
#' 1. The tree is pruned to the structures that have coordinates there. The
#'    reference counts as any other structure: where its residue was masked by
#'    [mask_plddt()], the others give the contrasts.
#' 2. At each node of the pruned tree, `dr2` is the squared distance between
#'    the positions on its two sides. The position of a side is that of its
#'    structure or, if it has several, the one estimated for their ancestor.
#' 3. The **squared contrast** is `sc = dr2 / v`, where `v` is the branch length
#'    between the two sides, plus a term for the uncertainty of the estimated
#'    ancestors (Felsenstein 1985). It is the sum of the squares of the three
#'    contrasts, of x, y and z, that [ape::pic()] gives.
#'
#' A tree of `n` structures has `n - 1` nodes, so `n - 1` contrasts.
#'
#' Every structure with coordinates at a residue counts there, however far it
#' is from the others: wrong coordinates (a low-confidence segment of a model,
#' a disordered region, a misaligned segment) are not detected. Coordinates
#' that should not count must be removed before [superpose()]; [mask_plddt()]
#' does it for residues of low pLDDT.
#'
#' Under Brownian motion of each coordinate with rate `sigma^2` along the tree,
#' `sc` is `sigma^2` times a chi-squared variable with 3 degrees of freedom.
#'
#' @section Names:
#' The names of the quantities spell the operations, one letter each: `l` log,
#' `r` root, `m` mean, `s` squared, `c` contrast. So `lrsc` is
#' `log(sqrt(sc))`, and `mlrsc`, the profile of [site_profile()], is the mean
#' of `lrsc`.
#'
#' @section The tree:
#' The tree must be built from the reference's columns of the alignment, from
#' [reference_columns()], so that it describes the same sites as the contrasts.
#' A tree from [sequence_tree()] records its reference, and it is an error if it
#' is not the superposition's.
#'
#' A tree from another program can be used, for example one written by IQ-TREE
#' or FastTree from the alignment of [reference_columns()], and read with
#' [ape::read.tree()]. Nothing can check which columns it was built from. Its
#' tip labels must be identifiers of the structures, the reference among them.
#' Structures that are not in the tree have no contrasts, so a subtree gives the
#' contrasts of a clade.
#'
#' - **Units.** `sc` is in square Angstrom per unit of branch length. If all
#'   branch lengths are multiplied by the same factor, `lrsc` changes by the
#'   same amount at every node and residue. So profiles from trees with
#'   different units can be compared in shape, not in level.
#' - **Very short branches.** Where `v` is close to 0, `sc` is huge whatever the
#'   structures. Programs may give almost no length to the branches between
#'   identical sequences (IQ-TREE, 0.000001). It is an error if `v` is below
#'   0.00001 at any node; the message names two proteins to choose from. For
#'   comparison, one substitution in 1,000 residues is 0.001.
#' - **Root.** Contrasts need a rooted, binary tree, and `lrsc` depends a little
#'   on where the root is. Trees from other programs are often unrooted, with
#'   three branches at the base: it is an error.
#'   `ape::multi2di(tree, random = FALSE)` makes such a tree rooted and binary,
#'   with branches of length 0. The node numbers of the contrasts are those of
#'   the tree given, so it can be drawn with [ape::nodelabels()].
#'
#' @references
#' Felsenstein J (1985). Phylogenies and the comparative method. *The American
#' Naturalist* 125: 1-15.
#'
#' @param superposition A superposition from [superpose()].
#' @param tree A rooted, binary tree of class `phylo`, from [sequence_tree()]
#'   or from another program. Its branch lengths must be finite and not
#'   negative.
#'
#' @return A data frame with one row per residue of the reference and node of
#'   the tree:
#'   - `column`: the alignment column.
#'   - `resno`, `insert`: the reference's residue number and insertion code.
#'   - `node`: the number of the node in `tree`, as [ape::nodelabels()] shows
#'     it.
#'   - `sc`: the squared contrast.
#'   - `lrsc`: `log(sqrt(sc))`.
#'
#'   A residue has no contrasts if fewer than 3 structures have coordinates
#'   there. It has a single row, with `NA` in `node`, `sc` and `lrsc`.
#'
#' @seealso [superpose()], [reference_columns()], [sequence_tree()], [site_profile()],
#'   [plot_contrasts()], [plot_distributions()]
#' @export
#' @examples
#' \dontrun{
#' contrasts <- site_contrasts(superposition, tree)
#' hist(contrasts$lrsc[contrasts$resno == 100])
#'
#' # with a tree from another program
#' contrasts <- site_contrasts(superposition, ape::read.tree("family.nwk"))
#' }
site_contrasts <- function(superposition, tree) {
  if (!inherits(superposition, "divpatterns_superposition")) {
    stop("`superposition` must come from `superpose()`.", call. = FALSE)
  }
  structures <- superposition$structures
  reference <- superposition$reference
  check_tree(tree, structures$id, reference)
  check_short_branches(tree)

  not_in_tree <- setdiff(structures$id, tree$tip.label)
  if (length(not_in_tree) > 0) {
    message(sprintf(
      "%d of %d structures are not in the tree and have no contrasts: %s%s.", length(not_in_tree), length(structures$id),
      paste(utils::head(not_in_tree, 5), collapse = ", "), if (length(not_in_tree) > 5) ", ..." else ""
    ))
  }

  # each node keeps its number as its label when the tree is pruned
  tree$node.label <- as.character(ape::Ntip(tree) + seq_len(ape::Nnode(tree)))

  columns <- which(!is.na(structures$resno[reference, ]))
  residues <- lapply(columns, function(column) {
    contrasts <- residue_contrasts(structures$ca[tree$tip.label, , column], tree)
    if (any(!is.finite(contrasts$sc) & !is.na(contrasts$node)) || any(contrasts$sc <= 0, na.rm = TRUE)) {
      stop(sprintf("At alignment column %d, a contrast is 0 or not finite (two structures at the same place?).", column), call. = FALSE)
    }
    data.frame(
      column = column,
      resno = structures$resno[[reference, column]],
      insert = structures$insert[[reference, column]],
      contrasts
    )
  })
  contrasts <- do.call(rbind, residues)
  contrasts$lrsc <- log(sqrt(contrasts$sc))
  contrasts
}

# One residue: `xyz` holds the Calpha of every structure in the tree (structures x 3, named by structure, NA where a
# structure has no coordinates). Returns the nodes and their squared contrasts, or one row of NA if fewer than 3
# structures have coordinates.
residue_contrasts <- function(xyz, tree) {
  present <- rownames(xyz)[!is.na(xyz[, "x"])]
  if (length(present) < 3) {
    return(data.frame(node = NA_integer_, sc = NA_real_))
  }
  pruned <- ape::keep.tip(tree, present)
  xyz <- xyz[pruned$tip.label, ]
  sc <- ape::pic(xyz[, "x"], pruned)^2 + ape::pic(xyz[, "y"], pruned)^2 + ape::pic(xyz[, "z"], pruned)^2
  data.frame(node = as.integer(pruned$node.label), sc = unname(sc))
}

# A tree for site_contrasts(): class phylo, rooted and binary, tips that are identifiers of the structures, the reference
# among them, branch lengths finite and not negative, and, if it records a reference (sequence_tree() does), the same.
check_tree <- function(tree, ids, reference) {
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be of class `phylo`, from `sequence_tree()` or `ape::read.tree()`.", call. = FALSE)
  }
  tree_reference <- attr(tree, "reference")
  if (!is.null(tree_reference) && !identical(tree_reference, reference)) {
    stop(sprintf("`tree` was built for the reference %s, and the superposition's is %s.", tree_reference, reference), call. = FALSE)
  }
  if (!ape::is.rooted(tree) || !ape::is.binary(tree)) {
    stop("`tree` must be rooted and binary: `ape::multi2di(tree, random = FALSE)` makes it so.", call. = FALSE)
  }
  unknown <- setdiff(tree$tip.label, ids)
  if (length(unknown) > 0) {
    stop(sprintf("Tips of `tree` that are not in the structures: %s.", paste(utils::head(unknown, 5), collapse = ", ")), call. = FALSE)
  }
  if (anyDuplicated(tree$tip.label)) {
    stop("`tree` has repeated tip labels.", call. = FALSE)
  }
  if (!(reference %in% tree$tip.label)) {
    stop(sprintf("The reference, %s, must be in `tree`.", reference), call. = FALSE)
  }
  if (length(tree$tip.label) < 3) {
    stop("`tree` must have at least 3 tips.", call. = FALSE)
  }
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("The branch lengths of `tree` must be given, finite and not negative.", call. = FALSE)
  }
}

# Stops if the contrasts of some node would be divided by almost 0, and names the two proteins closest to that node.
check_short_branches <- function(tree, shortest = 1e-5) {
  # v depends only on the tree; the values given to pic() do not matter
  v <- ape::pic(rep(0, ape::Ntip(tree)), tree, var.contrasts = TRUE)[, 2]
  if (all(v >= shortest)) {
    return(invisible())
  }
  node <- ape::Ntip(tree) + which.min(v)
  clade <- ape::extract.clade(tree, node)
  to_node <- ape::node.depth.edgelength(clade)[seq_along(clade$tip.label)]
  closest <- clade$tip.label[order(to_node)[1:2]]
  stop(sprintf(
    "The branches of `tree` between %s and %s are too short (%.1g) to divide by: leave one of them out of the tree, for example with `ape::drop.tip()`. Nodes with this problem: %d.",
    closest[1], closest[2], min(v), sum(v < shortest)
  ), call. = FALSE)
}

# Stops if `contrasts` is not a table of contrasts.
check_contrasts <- function(contrasts) {
  if (!is.data.frame(contrasts) || !all(c("column", "resno", "insert", "node", "lrsc") %in% names(contrasts))) {
    stop("`contrasts` must come from `site_contrasts()`.", call. = FALSE)
  }
}
