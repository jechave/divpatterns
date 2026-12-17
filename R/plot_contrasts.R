#' Plot the contrasts of every node at every residue
#'
#' Draws the table of contrasts: one row per node of the tree, one column per
#' residue of the reference, coloured by `lrsc`. It shows which nodes have the
#' high values of a residue, and whether they are the same nodes at other
#' residues.
#'
#' The rows are ordered by clade: each node is followed by its descendants, so
#' the nodes of a clade are together. Cells without a contrast are white: there
#' the node does not exist, because one of its sides has no structure with
#' coordinates.
#'
#' @section Combining plots:
#' [plot_contrasts()], [plot_distributions()] and [plot_profile()] have the same
#' residue axis, and return `ggplot2` plots. They can be changed as any other,
#' for example with [ggplot2::ggtitle()], and stacked with the patchwork
#' package.
#'
#' @param contrasts Contrasts from [site_contrasts()].
#' @param tree The tree given to [site_contrasts()].
#' @param mark Residues to mark with a dashed line, such as the active site: the
#'   reference's residue numbers, with the insertion code if they have one, as
#'   in `c(57, 102, "186A")`.
#' @param limits The values of `lrsc` at the two ends of the colour scale. To
#'   compare two plots, give both the same. By default, the 1% and 99% quantiles
#'   of `lrsc`. Values beyond the limits take the colour of the end.
#'
#' @return A `ggplot2` plot.
#'
#' @seealso [plot_distributions()], [plot_profile()]
#' @export
#' @examples
#' \dontrun{
#' plot_contrasts(contrasts, tree, mark = c(57, 102, 195))
#'
#' library(patchwork)
#' plot_contrasts(contrasts, tree) / plot_distributions(contrasts) / plot_profile(profile)
#' }
plot_contrasts <- function(contrasts, tree, mark = NULL, limits = NULL) {
  check_contrasts(contrasts)
  check_limits(limits)
  if (all(is.na(contrasts$node))) {
    stop("No residue of `contrasts` has contrasts.", call. = FALSE)
  }
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be the tree given to `site_contrasts()`.", call. = FALSE)
  }
  residues <- plot_residues(contrasts)
  cells <- contrasts[!is.na(contrasts$node), ]
  cells$position <- match(cells$column, residues$column)

  order <- clade_order(tree)
  if (!all(cells$node %in% order)) {
    stop("`contrasts` has nodes that are not in `tree`: it must be the tree given to `site_contrasts()`.", call. = FALSE)
  }
  cells$row <- match(cells$node, order[order %in% cells$node])

  if (is.null(limits)) limits <- stats::quantile(cells$lrsc, c(0.01, 0.99), names = FALSE)
  # the cells' borders have their colour too: without borders, pale lines show between them
  ggplot2::ggplot(cells, ggplot2::aes(.data$position, .data$row, fill = .data$lrsc, colour = .data$lrsc)) +
    ggplot2::geom_tile(width = 1, height = 1, linewidth = 0.1) +
    mark_residues(residues, mark, colour = "#ff3b30", linewidth = 0.45) +
    residue_axis(residues) +
    ggplot2::scale_y_reverse(breaks = NULL, expand = c(0, 0)) +
    ggplot2::scale_fill_viridis_c(limits = limits, oob = scales::squish) +
    ggplot2::scale_colour_viridis_c(limits = limits, oob = scales::squish, guide = "none") +
    ggplot2::labs(x = "reference residue", y = "tree nodes, by clade") +
    plot_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

# The numbers of the tree's nodes, each node followed by its descendants. The tree is made binary as in
# site_contrasts(), so that the numbers are the same.
clade_order <- function(tree) {
  tree <- ape::ladderize(ape::multi2di(tree, random = FALSE))
  unique(stats::reorder(tree, "cladewise")$edge[, 1])
}
