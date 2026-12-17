#' Profile of structural divergence along the reference's residues
#'
#' Averages the contrasts of each residue into one value that measures how much
#' the structures diverge there: `mlrsc`, the mean over the tree's nodes of
#' `lrsc = log(sqrt(sc))`, where `sc` is the squared contrast.
#'
#' Under Brownian motion of each coordinate with rate `sigma^2` along the tree,
#' `mlrsc` estimates `log(sigma) + (digamma(3/2) + log(2)) / 2`, and `var_lrsc`
#' estimates `trigamma(3/2) / 4`, about 0.234.
#'
#' The level of the profile depends on the units of the tree's branch lengths.
#' Differences between residues do not, as long as the same structures have
#' coordinates at both.
#'
#' @section Uncertainty:
#' `se` is `sqrt(var_lrsc / n_nodes)`, and `mlrsc` plus and minus `1.96 * se` is
#' an approximate 95% interval. It treats the nodes as independent, which holds
#' for contrasts under Brownian motion on the true tree. The tree is estimated,
#' and in the AlphaFold families this was developed on, `var_lrsc` was above the
#' Brownian-motion value at every residue studied; whether the interval holds
#' 95% of the time has not been checked.
#'
#' @param contrasts Contrasts from [site_contrasts()].
#'
#' @return A data frame with one row per residue of the reference:
#'   - `column`: the alignment column.
#'   - `resno`, `insert`: the reference's residue number and insertion code.
#'   - `n_nodes`: the number of tree nodes with a contrast, one less than the
#'     number of structures with coordinates.
#'   - `mlrsc`: the mean of `lrsc` over those nodes.
#'   - `var_lrsc`: the variance of `lrsc` over those nodes.
#'   - `se`: the standard error of `mlrsc`.
#'
#'   A residue without contrasts (see [site_contrasts()]) has 0 in `n_nodes` and
#'   `NA` in the values.
#'
#' @seealso [site_contrasts()], [plot_profile()]
#' @export
#' @examples
#' \dontrun{
#' profile <- site_profile(contrasts)
#' plot_profile(profile)
#' }
site_profile <- function(contrasts) {
  check_contrasts(contrasts)
  profile <- unique(contrasts[, c("column", "resno", "insert")])
  rownames(profile) <- NULL

  lrsc <- split(contrasts$lrsc, factor(contrasts$column, levels = profile$column))
  nodes <- split(contrasts$node, factor(contrasts$column, levels = profile$column))
  profile$n_nodes <- vapply(nodes, function(node) sum(!is.na(node)), 0L, USE.NAMES = FALSE)
  # a residue without contrasts has one row, with NA, so its mean and variance are NA
  profile$mlrsc <- vapply(lrsc, mean, 0, USE.NAMES = FALSE)
  profile$var_lrsc <- vapply(lrsc, stats::var, 0, USE.NAMES = FALSE)
  profile$se <- sqrt(profile$var_lrsc / profile$n_nodes)
  profile
}
