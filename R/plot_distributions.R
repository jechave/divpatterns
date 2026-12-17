#' Plot the distribution of the contrasts at every residue
#'
#' Draws how `lrsc` is distributed over the nodes of the tree at each residue of
#' the reference. [plot_profile()] shows the mean of these values.
#'
#' The values of each residue are counted in bins, and each bin is coloured by
#' the percentage of the residue's nodes in it. The darkest colour is for the
#' 99% quantile of those percentages and above. If no residue has 10 nodes or
#' more, there is no distribution to show, and each node is drawn as a point.
#'
#' @inheritSection plot_contrasts Combining plots
#'
#' @inheritParams plot_contrasts
#' @param bin_width The width of the bins of `lrsc`.
#' @param limits The two ends of the vertical axis, which must contain all the
#'   values. To compare two plots, give both the same. By default, the range of
#'   the values.
#'
#' @inherit plot_contrasts return
#'
#' @seealso [plot_contrasts()], [plot_profile()]
#' @export
#' @examples
#' \dontrun{
#' plot_distributions(contrasts, mark = c(57, 102, 195))
#' }
plot_distributions <- function(contrasts, mark = NULL, limits = NULL, bin_width = 0.25) {
  check_contrasts(contrasts)
  check_limits(limits)
  if (all(is.na(contrasts$node))) {
    stop("No residue of `contrasts` has contrasts.", call. = FALSE)
  }
  if (!is.numeric(bin_width) || length(bin_width) != 1 || !is.finite(bin_width) || bin_width <= 0) {
    stop("`bin_width` must be a positive number.", call. = FALSE)
  }
  residues <- plot_residues(contrasts)
  values <- contrasts[!is.na(contrasts$node), ]
  values$position <- match(values$column, residues$column)
  n_nodes <- tabulate(values$position, nbins = nrow(residues))

  if (max(n_nodes) < 10) {
    shown <- range(values$lrsc)
    plot <- ggplot2::ggplot(values, ggplot2::aes(.data$position, .data$lrsc)) +
      mark_residues(residues, mark) +
      ggplot2::geom_point(size = 0.8, colour = "#08306b", alpha = 0.6)
  } else {
    values$bin <- (floor(values$lrsc / bin_width) + 0.5) * bin_width
    bins <- stats::aggregate(list(nodes = values$node), list(position = values$position, bin = values$bin), length)
    bins$percent <- 100 * bins$nodes / n_nodes[bins$position]
    shown <- range(bins$bin) + c(-0.5, 0.5) * bin_width
    darkest <- stats::quantile(bins$percent, 0.99, names = FALSE)
    plot <- ggplot2::ggplot(bins, ggplot2::aes(.data$position, .data$bin)) +
      ggplot2::geom_tile(ggplot2::aes(fill = .data$percent), width = 1, height = bin_width) +
      mark_residues(residues, mark) +
      ggplot2::scale_fill_gradient(low = "#e3ecf5", high = "#08306b", limits = c(0, darkest), oob = scales::squish, name = "% of nodes")
  }
  if (is.null(limits)) limits <- shown
  check_inside(range(values$lrsc), limits)
  plot +
    residue_axis(residues) +
    ggplot2::coord_cartesian(ylim = limits) +
    ggplot2::labs(x = "reference residue", y = "lrsc") +
    plot_theme()
}
