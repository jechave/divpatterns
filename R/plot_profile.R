#' Plot the profile of structural divergence
#'
#' Draws `mlrsc` along the residues of the reference, with a band of plus and
#' minus `1.96 * se` (see *Uncertainty* in [site_profile()]). The grey bars below
#' show the number of nodes of the tree behind each value: where it is low, few
#' structures have coordinates.
#'
#' The line and the band are interrupted at residues without a value. A residue
#' with a value between two without is drawn as a point with a bar.
#'
#' @inheritSection plot_contrasts Combining plots
#'
#' @param profile A profile from [site_profile()].
#' @inheritParams plot_contrasts
#' @param limits The two ends of the axis of `mlrsc`, which must contain the
#'   profile and its band. To compare two plots, give both the same. By default,
#'   the range of the band.
#'
#' @inherit plot_contrasts return
#'
#' @seealso [site_profile()], [plot_contrasts()], [plot_distributions()]
#' @export
#' @examples
#' \dontrun{
#' plot_profile(profile, mark = c(57, 102, 195))
#' }
plot_profile <- function(profile, mark = NULL, limits = NULL) {
  if (!is.data.frame(profile) || !all(c("column", "resno", "insert", "n_nodes", "mlrsc", "se") %in% names(profile))) {
    stop("`profile` must come from `site_profile()`.", call. = FALSE)
  }
  check_limits(limits)
  residues <- plot_residues(profile)
  profile$position <- seq_len(nrow(profile))
  profile$stretch <- cumsum(is.na(profile$mlrsc)) # residues without a missing value between them
  profile <- profile[!is.na(profile$mlrsc), ]
  if (nrow(profile) == 0) {
    stop("No residue of `profile` has a value.", call. = FALSE)
  }
  profile$low <- profile$mlrsc - 1.96 * profile$se
  profile$high <- profile$mlrsc + 1.96 * profile$se
  band <- range(profile$low, profile$high)
  if (is.null(limits)) limits <- band
  check_inside(band, limits)

  # the bars of the number of nodes go below the axis of mlrsc
  height <- 0.14 * diff(limits)
  base <- limits[1] - 0.22 * diff(limits)
  ticks <- scales::breaks_extended(5)(limits)
  ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  most <- max(profile$n_nodes)
  profile$bar <- base + height * profile$n_nodes / most
  band_name <- "\u00b1 1.96 se"
  nodes_name <- sprintf("number of nodes\n(full height: %d)", most)

  in_stretch <- table(profile$stretch)
  alone <- profile[in_stretch[as.character(profile$stretch)] == 1, ]
  joined <- profile[in_stretch[as.character(profile$stretch)] > 1, ]

  ggplot2::ggplot(joined, ggplot2::aes(.data$position)) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$position - 0.5, xmax = .data$position + 0.5, ymin = base, ymax = .data$bar, fill = nodes_name),
      data = profile
    ) +
    mark_residues(residues, mark) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$low, ymax = .data$high, group = .data$stretch, fill = band_name)) +
    ggplot2::geom_line(ggplot2::aes(y = .data$mlrsc, group = .data$stretch), linewidth = 0.5, colour = "#08306b") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$low, ymax = .data$high), data = alone, colour = "#9dbfe0", linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(y = .data$mlrsc), data = alone, size = 0.8, colour = "#08306b") +
    ggplot2::scale_fill_manual(
      values = stats::setNames(c("#9dbfe0", "grey70"), c(band_name, nodes_name)),
      breaks = c(band_name, nodes_name), name = NULL
    ) +
    residue_axis(residues) +
    ggplot2::scale_y_continuous(breaks = ticks) +
    ggplot2::coord_cartesian(ylim = c(base, limits[2])) +
    ggplot2::labs(x = "reference residue", y = "mlrsc") +
    plot_theme()
}
