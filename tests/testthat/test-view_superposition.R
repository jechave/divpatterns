test_that("the page holds the structures, their distances and the row order", {
  dir <- withr::local_tempdir()
  toy <- toy_family(dir)
  x <- superpose(read_structures(toy$files, toy$alignment))
  file <- view_superposition(x, file = file.path(dir, "page.html"), open = FALSE)
  expect_equal(file, file.path(dir, "page.html"))
  d <- read_page_data(file)
  expect_equal(d$n_columns, 32)
  expect_equal(d$reference, 0)
  expect_equal(unlist(d$colours)[c(1, 128, 256)], c("#440154", "#21908D", "#FDE725"))
  expect_setequal(unlist(d$order), 1:2)
  expect_equal(vapply(d$structures, \(s) s$id, ""), c("ref", "h1", "h2"))

  ref <- d$structures[[1]]
  expect_null(ref$tm)
  expect_equal(unlist(ref$letter), toy$alignment["ref", ])
  expect_equal(num(ref$resno), x$structures$resno[1, ])

  h2 <- d$structures[[3]]
  expect_equal(num(h2$distance), round(sqrt(x$d2[3, ]), 3))
  expect_equal(num(h2$distance)[28:32], rep(4, 5), tolerance = 1e-3)
  expect_null(h2$distance[[21]])
  expect_equal(h2$tm, round(x$tm[["h2"]], 3))
  expect_equal(h2$shared, 30)
  expect_equal(h2$aligned, 30)
  expect_length(h2$ca, 32) # one entry per residue
  expect_null(h2$n[[1]][[1]]) # no backbone atoms
  expect_equal(num(h2$ca[[32]]), unname(round(x$structures$ca[3, , 32], 3)))

  h1 <- d$structures[[2]]
  expect_length(h1$ca, 27)
  expect_equal(num(h1$n[[11]]), unname(round(x$structures$n[2, , 14], 3))) # its 11th residue, in column 14
  expect_false(h1$left_out)
})

test_that("the page holds the values that lrsd per substitution and nlrsd need", {
  set.seed(3)
  structures <- as_structures(lapply(1:4, \(k) helix(40) + rnorm(120, sd = 0.5)))
  structures$resname[2, 1:10] <- "GLY" # 30 of 40 identical
  structures$resname[3, ] <- "GLY" # none identical; structure 4 is identical
  x <- superpose(structures)
  s <- page_data(x)$structures
  expect_equal(as.numeric(s[[2]]$identity), 0.75)
  expect_equal(as.numeric(s[[2]]$substitutions), -log(0.75), tolerance = 1e-4)
  expect_true(is.na(s[[3]]$substitutions))
  expect_true(is.na(s[[4]]$substitutions))
  expect_lt(abs(as.numeric(s[[2]]$mean_lrsd) - mean(log(sqrt(x$d2[2, ])))), 1e-4) # written with 4 decimals
})

test_that("masked residues and homologs left out are in the page, marked, with their coordinates", {
  set.seed(4)
  ref <- helix(60)
  coords <- list(ref, ref + rnorm(180, sd = 0.5), rotation(1, 2, 3) %*% ref + 30, ref + rnorm(180, sd = 0.5))
  plddt <- matrix(90, 4, 60)
  plddt[2, 5:9] <- 30
  plddt[3, 1:45] <- 30 # keeps 15 residues: left out
  structures <- as_structures(coords)
  structures$properties <- list(plddt = plddt)
  x <- suppressMessages(superpose(mask_plddt(structures)))
  d <- page_data(x)
  s <- d$structures

  expect_equal(d$order[3], 2) # the one left out is the last row
  expect_equal(as.numeric(d$min_shared), 22)
  expect_equal(s[[2]]$masked, 4:8) # positions from 0
  expect_equal(as.numeric(s[[2]]$shared), 55)
  expect_false(anyNA(s[[2]]$ca))
  expect_false(anyNA(s[[2]]$distance)) # the masked residues have one, although they do not count
  expect_lt(abs(as.numeric(s[[2]]$mean_lrsd) - mean(log(sqrt(x$d2[2, -(5:9)])))), 1e-4)

  expect_true(s[[3]]$left_out)
  expect_equal(as.numeric(s[[3]]$shared), 15)
  expect_true(all(is.na(s[[3]]$distance)))
  expect_equal(s[[3]]$ca, unname(round(t(ref), 3)), tolerance = 1e-6) # superposed on all its residues, to be shown
})

test_that("the page holds the residue properties", {
  dir <- withr::local_tempdir()
  toy <- toy_family(dir)
  properties <- data.frame(id = c("ref", "h2", "h2"), resno = c(1, 1, 32), insert = NA, plddt = c(95, 30, 60), other = c(-1, 2, 5))
  x <- superpose(read_structures(toy$files, toy$alignment, properties))
  d <- read_page_data(view_superposition(x, file = file.path(dir, "page.html"), open = FALSE))
  expect_equal(unlist(d$properties), c("plddt", "other"))
  expect_equal(num(d$structures[[3]]$properties$plddt)[c(1, 2, 32)], c(30, NA, 60))
  expect_equal(num(d$structures[[1]]$properties$other)[1], -1)
  expect_null(d$structures[[2]]$properties$plddt[[1]])

  x <- superpose(read_structures(toy$files, toy$alignment))
  d <- read_page_data(view_superposition(x, file = file.path(dir, "page.html"), open = FALSE))
  expect_length(d$properties, 0)
})

test_that("rows are ordered by clustering, the lower mean lrsd first", {
  # rows 1 and 2 merge first (closest), rows 3 and 4 next; the pair with the lower mean goes first
  lrsd <- rbind(rep(1, 20), rep(1.05, 20), rep(-1, 20), rep(-0.5, 20))
  expect_equal(cluster_order(lrsd, log(4)), c(3, 4, 1, 2))
})

test_that("the clustering compares rows over the sites both have, and tolerates rows without common sites", {
  # rows 1 and 2 are equal where both have values, so they merge first; row 3 has the higher mean
  lrsd <- rbind(c(rep(0, 12), rep(NA, 8)), c(rep(0, 10), NA, NA, rep(1, 8)), rep(0.25, 20))
  expect_equal(cluster_order(lrsd, log(4)), c(1, 2, 3))
  apart <- rbind(c(rep(0, 12), rep(NA, 12)), c(rep(NA, 12), rep(0.5, 12)), rep(0.1, 24))
  expect_setequal(cluster_order(apart, log(4)), 1:3)
  expect_equal(which(cluster_order(apart, log(4)) == 2), 3) # rows 1 and 3 merge first
})

test_that("the clustering is the one of the differences calculated pair by pair", {
  set.seed(9)
  lrsd <- matrix(rnorm(15 * 60), 15)
  lrsd[cbind(sample(15, 300, TRUE), sample(60, 300, TRUE))] <- NA
  x <- pmax(pmin(lrsd, 1), -1)
  distance <- matrix(0, 15, 15)
  for (i in 1:15) for (j in 1:15) distance[i, j] <- sqrt(mean((x[i, ] - x[j, ])^2, na.rm = TRUE))
  tree <- stats::as.dendrogram(stats::hclust(stats::as.dist(distance), "average"))
  expected <- stats::order.dendrogram(stats::reorder(tree, rowMeans(lrsd, na.rm = TRUE), agglo.FUN = mean))
  expect_equal(cluster_order(lrsd, 1), expected)
})

test_that("the page needs nothing from outside", {
  dir <- withr::local_tempdir()
  toy <- toy_family(dir)
  x <- superpose(read_structures(toy$files, toy$alignment))
  page <- readLines(view_superposition(x, file = file.path(dir, "p.html"), title = "A <b> & c", open = FALSE), encoding = "UTF-8")
  lib <- readLines(system.file("viewer", "3Dmol-min.js", package = "divpatterns"), encoding = "UTF-8", warn = FALSE)
  expect_equal(setdiff(lib, page), character())
  expect_equal(grep("<script src|<link", page, value = TRUE), character())
  expect_equal(grep("__DATA__|__3DMOL__|__TITLE__", page, value = TRUE), character())
  expect_length(grep("<h1>A &lt;b&gt; &amp; c</h1>", page, fixed = TRUE), 1)
})

test_that("bad arguments are errors", {
  dir <- withr::local_tempdir()
  toy <- toy_family(dir)
  x <- superpose(read_structures(toy$files, toy$alignment))
  expect_snapshot(view_superposition(list(), open = FALSE), error = TRUE)
  expect_snapshot(view_superposition(x, title = c("a", "b"), open = FALSE), error = TRUE)
})
