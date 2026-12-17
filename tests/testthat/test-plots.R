# The contrasts of 12 structures at 8 residues, after Brownian motion on a random tree. The reference has no coordinates
# at residue 3; only two structures have them at residue 6; residue 2 has the insertion code A.
plotted <- function(n = 12) {
  set.seed(31)
  tree <- ape::rcoal(n)
  coords <- brownian(tree, rep(1, 8))
  for (k in 3:n) coords[[k]][, 6] <- NA
  structures <- as_structures(coords, ids = tree$tip.label)
  structures$ca[1, , 3] <- NA
  structures$resno[, ] <- rep(c(10L, 10L, 11:16), each = n)
  structures$insert[, 2] <- "A"
  contrasts <- site_contrasts(as_superposition(structures), tree)
  list(tree = tree, contrasts = contrasts, profile = site_profile(contrasts))
}

# The data drawn by the layers of a plot with a geom, and the lines at the marked residues.
drawn <- function(plot, geom) {
  ours <- vapply(plot$layers, \(layer) inherits(layer$geom, geom), TRUE)
  lapply(which(ours), \(i) ggplot2::layer_data(plot, i))
}

test_that("plot_contrasts() draws every contrast at its residue, coloured by lrsc", {
  x <- plotted()
  plot <- plot_contrasts(x$contrasts, x$tree, limits = c(-10, 10))
  cells <- drawn(plot, "GeomTile")[[1]]
  values <- x$contrasts[!is.na(x$contrasts$node), ]
  expect_equal(nrow(cells), 6 * 11) # 6 residues with contrasts, 11 nodes
  expect_equal(sort(unique(as.vector(cells$x))), c(1, 2, 4, 5, 7, 8))
  colour <- scales::pal_gradient_n(scales::pal_viridis()(6))(scales::rescale(values$lrsc, from = c(-10, 10)))
  expect_equal(cells$fill, colour)
  # one row per node, the same at every residue
  rows <- tapply(-cells$y, values$node, \(y) length(unique(y)))
  expect_equal(as.vector(rows), rep(1, 11))
})

test_that("the rows of plot_contrasts() keep every clade together, each node before its descendants", {
  set.seed(5)
  tree <- ape::rtree(40)
  order <- clade_order(tree)
  expect_setequal(order, 41:79)
  for (node in order) {
    inside <- tree$edge[, 1] == node
    repeat { # the node and all the nodes below it
      wider <- inside | tree$edge[, 1] %in% tree$edge[inside, 2]
      if (identical(wider, inside)) break
      inside <- wider
    }
    rows <- match(unique(tree$edge[inside, 1]), order)
    expect_equal(min(rows), match(node, order))
    expect_equal(diff(range(rows)) + 1, length(rows))
  }
})

test_that("plot_contrasts() accepts the tree as site_contrasts() does, and no other tree", {
  set.seed(8)
  tree <- ape::unroot(ape::rcoal(6)) # three branches at the root
  contrasts <- site_contrasts(as_superposition(as_structures(brownian(tree, rep(1, 4)), ids = tree$tip.label)), tree)
  expect_equal(nrow(drawn(plot_contrasts(contrasts, tree), "GeomTile")[[1]]), 4 * 5)
  expect_error(plot_contrasts(contrasts, ape::rcoal(4)), "nodes that are not in `tree`")
  expect_error(plot_contrasts(contrasts, "tree"), "must be the tree")
})

test_that("plot_distributions() counts the nodes of each residue in bins of lrsc", {
  x <- plotted()
  x$contrasts <- x$contrasts[-which(x$contrasts$column == 4)[1], ] # 10 nodes there, 11 at the others
  plot <- plot_distributions(x$contrasts, bin_width = 0.5)
  bins <- plot$data
  expect_equal(as.vector(tapply(bins$percent, bins$position, sum)), rep(100, 6))
  at <- x$contrasts$lrsc[x$contrasts$column == 4] # the fourth residue
  expect_equal(bins$nodes[bins$position == 4], as.vector(table(floor(at / 0.5))))
  expect_equal(bins$bin[bins$position == 4], sort(unique(floor(at / 0.5))) * 0.5 + 0.25)
})

test_that("plot_distributions() draws one point per node when there are fewer than 10", {
  expect_length(drawn(plot_distributions(plotted(11)$contrasts), "GeomPoint"), 0) # 10 nodes
  x <- plotted(10) # 9 nodes
  points <- drawn(plot_distributions(x$contrasts), "GeomPoint")[[1]]
  expect_equal(points$y, x$contrasts$lrsc[!is.na(x$contrasts$lrsc)])
})

test_that("plot_profile() draws mlrsc, its band and the number of nodes, and breaks at residues without a value", {
  x <- plotted()
  plot <- plot_profile(x$profile)
  line <- drawn(plot, "GeomLine")[[1]]
  band <- drawn(plot, "GeomRibbon")[[1]]
  p <- x$profile[!is.na(x$profile$mlrsc), ]
  expect_equal(line$y, p$mlrsc)
  expect_equal(as.vector(line$x), c(1, 2, 4, 5, 7, 8))
  expect_equal(as.vector(table(line$group)), c(2, 2, 2))
  expect_equal(band$ymin, p$mlrsc - 1.96 * p$se)
  expect_equal(band$ymax, p$mlrsc + 1.96 * p$se)

  x$profile$n_nodes[c(4, 5)] <- c(11L, 4L)
  bars <- drawn(plot_profile(x$profile), "GeomRect")[[1]]
  expect_equal((bars$ymax - bars$ymin)[4] / (bars$ymax - bars$ymin)[3], 4 / 11)
  expect_true(all(bars$ymax < min(band$ymin)))
})

test_that("plot_profile() draws a residue alone between two without value", {
  x <- plotted()
  x$profile[5, c("mlrsc", "se")] <- NA # leaves residue 4 alone, between 3 and 5
  plot <- plot_profile(x$profile)
  expect_equal(as.vector(drawn(plot, "GeomPoint")[[1]]$x), 4)
  expect_equal(drawn(plot, "GeomPoint")[[1]]$y, x$profile$mlrsc[4])
  expect_false(4 %in% drawn(plot, "GeomLine")[[1]]$x)
})

test_that("the three plots have the same residue axis, with the marked residues", {
  x <- plotted()
  mark <- c("10A", 13)
  plots <- list(
    plot_contrasts(x$contrasts, x$tree, mark), plot_distributions(x$contrasts, mark), plot_profile(x$profile, mark)
  )
  for (plot in plots) {
    axis <- ggplot2::ggplot_build(plot)$layout$panel_params[[1]]$x
    expect_equal(axis$limits, c(0.5, 8.5))
    # residue 10A comes after 10, so residue 12 is the fourth
    expect_equal(axis$get_labels()[axis$get_breaks() == 4], "12")
    expect_equal(drawn(plot, "GeomVline")[[1]]$xintercept, c(2, 5))
  }
  expect_error(plot_profile(x$profile, mark = c(13, 99)), "does not have: 99")
  expect_error(plot_contrasts(x$contrasts, x$tree, mark = "13A"), "does not have: 13A")
})

test_that("limits are applied, and may not hide values", {
  x <- plotted()
  plot <- plot_distributions(x$contrasts, limits = c(-20, 20))
  expect_equal(plot$coordinates$limits$y, c(-20, 20))
  expect_equal(plot_profile(x$profile, limits = c(-20, 20))$coordinates$limits$y[2], 20)
  expect_error(plot_distributions(x$contrasts, limits = c(0, 0.1)), "must contain all the values")
  expect_error(plot_profile(x$profile, limits = c(0, 0.1)), "must contain all the values")
  for (wrong in list(1, c(2, 1), c(NA, 1), "a")) {
    expect_error(plot_contrasts(x$contrasts, x$tree, limits = wrong), "two numbers")
  }
})

test_that("the input is checked", {
  x <- plotted()
  expect_error(plot_contrasts(x$profile, x$tree), "site_contrasts")
  expect_error(plot_distributions(x$profile), "site_contrasts")
  expect_error(plot_profile(x$contrasts), "site_profile")
  expect_error(plot_distributions(x$contrasts, bin_width = 0), "positive number")
  none <- x$contrasts[is.na(x$contrasts$node), ]
  expect_error(plot_contrasts(none, x$tree), "No residue")
  expect_error(plot_distributions(none), "No residue")
  expect_error(plot_profile(site_profile(none)), "No residue")
})
