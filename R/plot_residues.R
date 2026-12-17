# What plot_contrasts(), plot_distributions() and plot_profile() share.

#' @importFrom ggplot2 .data
NULL

# The residues of the horizontal axis, in order: one row per residue of the reference, with its name ("57", or "57A" with
# an insertion code). `table` is a table of contrasts or a profile. The position of a residue in the axis is its row.
plot_residues <- function(table) {
  residues <- unique(table[, c("column", "resno", "insert")])
  residues$name <- paste0(residues$resno, ifelse(is.na(residues$insert), "", residues$insert))
  residues
}

# The horizontal axis: residues one after the other, labelled at round residue numbers.
residue_axis <- function(residues) {
  labelled <- which(residues$name %in% as.character(pretty(residues$resno, 6)))
  ggplot2::scale_x_continuous(
    breaks = labelled, labels = residues$name[labelled],
    limits = c(0.5, nrow(residues) + 0.5), expand = c(0, 0)
  )
}

# Dashed lines at the residues in `mark`.
mark_residues <- function(residues, mark, colour = "grey45", linewidth = 0.3) {
  unknown <- setdiff(as.character(mark), residues$name)
  if (length(unknown) > 0) {
    stop(sprintf("Residues in `mark` that the reference does not have: %s.", paste(unknown, collapse = ", ")), call. = FALSE)
  }
  ggplot2::geom_vline(
    xintercept = which(residues$name %in% as.character(mark)),
    linetype = "dashed", colour = colour, linewidth = linewidth
  )
}

plot_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.justification = "top")
}

# `limits` is NULL or two increasing numbers.
check_limits <- function(limits) {
  if (!is.null(limits) && (!is.numeric(limits) || length(limits) != 2 || any(!is.finite(limits)) || limits[1] >= limits[2])) {
    stop("`limits` must be two numbers, the lower one first.", call. = FALSE)
  }
}

# Stops if some value is outside the limits of the vertical axis, where it would not be seen.
check_inside <- function(values, limits) {
  if (values[1] < limits[1] || values[2] > limits[2]) {
    stop(sprintf("`limits` must contain all the values, which go from %.2f to %.2f.", values[1], values[2]), call. = FALSE)
  }
}
