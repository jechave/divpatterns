# A fit made directly from a family, the coordinates taken as already superposed.
as_fit <- function(family, reference = 1L) {
  structure(list(family = family, reference = reference, d2 = NULL, tm = NULL), class = "divpatterns_fit")
}

# Calpha coordinates of the tips of `tree` after independent Brownian motion of each coordinate, with standard
# deviation sigma[i] per unit square root of branch length at column i: one 3 x columns matrix per tip, in the order
# of the tree's tip labels.
brownian <- function(tree, sigma) {
  n <- length(tree$tip.label)
  xyz <- array(NA_real_, c(n, 3, length(sigma)))
  for (i in seq_along(sigma)) {
    for (j in 1:3) xyz[, j, i] <- ape::rTraitCont(tree, model = "BM", sigma = sigma[i])[tree$tip.label]
  }
  lapply(seq_len(n), function(k) xyz[k, , ])
}

# Three structures on the rooted tree ((a:1, b:1):1, c:1). Column 1: a, b, c present. Column 2: the reference (a)
# has a gap. Column 3: only a and b.
three <- function() {
  a <- cbind(c(0, 0, 0), c(9, 9, 9), c(1, 1, 1))
  b <- cbind(c(2, 0, 0), c(9, 8, 9), c(1, 2, 1))
  c <- cbind(c(3, 4, 0), c(7, 9, 9), c(NA, NA, NA))
  a[, 2] <- NA
  list(coords = list(a, b, c), tree = ape::read.tree(text = "((a:1,b:1):1,c:1);"))
}

test_that("the contrasts of three structures are those worked by hand", {
  x <- three()
  p <- site_profile(as_fit(as_family(x$coords, ids = c("a", "b", "c"))), tree = x$tree)
  # node (a, b): (a - b) / sqrt(1 + 1), length sqrt(2). Its value (1, 0, 0) on a branch lengthened to 1 + 1/2.
  # root: ((1, 0, 0) - c) / sqrt(1.5 + 1), length sqrt(20 / 2.5) = sqrt(8).
  expected <- log(c(sqrt(2), sqrt(8)))
  expect_equal(sort(p$tree_nodes[[1]]), expected)
  expect_equal(p$profile$mean_log_contrast[1], log(2))
  expect_equal(p$profile$var_log_contrast[1], var(expected))
  expect_equal(p$profile$se[1], sqrt(var(expected) / 2))
  expect_equal(p$profile$upper[1] - p$profile$lower[1], 2 * qnorm(0.975) * sqrt(var(expected) / 2))
  expect_equal(p$profile$n_tree_nodes[1], 2L)
  expect_equal(p$profile$n_structures[1], 3L)
})

test_that("the profile covers the reference's residues; fewer than 3 structures give no value and say so", {
  x <- three()
  p <- site_profile(as_fit(as_family(x$coords, ids = c("a", "b", "c"))), tree = x$tree)
  expect_equal(p$profile$column, c(1L, 3L))
  expect_equal(p$profile$resno, c(1L, 3L))
  expect_true(is.na(p$profile$reason[1]))
  expect_equal(p$profile$reason[2], "fewer than 3 structures")
  expect_equal(p$profile$n_structures[2], 2L)
  expect_true(is.na(p$profile$mean_log_contrast[2]))
  expect_length(p$tree_nodes[[2]], 0)
})

test_that("the profile does not change when the structures are moved rigidly together", {
  x <- three()
  moved <- lapply(x$coords, function(m) rotation(0.7, -1.1, 2.3) %*% m + c(5, -3, 8))
  p1 <- site_profile(as_fit(as_family(x$coords, ids = c("a", "b", "c"))), tree = x$tree)
  p2 <- site_profile(as_fit(as_family(moved, ids = c("a", "b", "c"))), tree = x$tree)
  expect_equal(p2$tree_nodes, p1$tree_nodes)
})

test_that("under Brownian motion, the profile follows log(sigma) with the chi-squared constants", {
  set.seed(11)
  tree <- ape::rcoal(150)
  sigma <- exp(seq(-1.5, 1.5, length.out = 12))
  p <- site_profile(as_fit(as_family(brownian(tree, sigma), ids = tree$tip.label)), tree = tree)
  # log contrast length = log(sigma) + log(sqrt(chi-squared, 3 df)): mean (digamma(3/2) + log(2)) / 2, variance
  # trigamma(3/2) / 4
  offset <- p$profile$mean_log_contrast - log(sigma)
  expect_lt(abs(mean(offset) - (digamma(1.5) + log(2)) / 2), 0.04)
  expect_lt(abs(unname(coef(lm(p$profile$mean_log_contrast ~ log(sigma)))[2]) - 1), 0.05)
  expect_lt(abs(mean(p$profile$var_log_contrast) - trigamma(1.5) / 4), 0.03)
})

test_that("a structure far from the others at one residue is kept, and raises that residue only", {
  set.seed(12)
  tree <- ape::rcoal(60)
  coords <- brownian(tree, rep(1, 6))
  moved <- coords
  moved[[5]][1, 3] <- moved[[5]][1, 3] + 50
  p0 <- site_profile(as_fit(as_family(coords, ids = tree$tip.label)), tree = tree)
  p <- site_profile(as_fit(as_family(moved, ids = tree$tip.label)), tree = tree)
  expect_equal(p$profile$n_structures[3], 60L)
  expect_equal(p$profile$n_tree_nodes[3], 59L)
  expect_gt(p$profile$mean_log_contrast[3], p0$profile$mean_log_contrast[3] + 0.05)
  expect_equal(p$tree_nodes[-3], p0$tree_nodes[-3])
  # the nodes on the path from the moved tip to the root change; the others do not
  path <- length(ape::nodepath(ape::multi2di(tree, random = FALSE), 5, 61))
  expect_equal(sum(p$tree_nodes[[3]] != p0$tree_nodes[[3]]), path - 1L)
})

test_that("structures not in a given tree are left out, and the tree's tips must be in the family", {
  set.seed(13)
  tree <- ape::rcoal(10)
  family <- as_family(brownian(tree, rep(1, 4)), ids = tree$tip.label)
  ref <- tree$tip.label[1]
  sub <- ape::keep.tip(tree, tree$tip.label[1:6])
  p <- site_profile(as_fit(family), tree = sub)
  expect_equal(p$left_out$id, tree$tip.label[7:10])
  expect_equal(unique(p$left_out$reason), "not in the tree")
  expect_equal(p$profile$n_structures, rep(6L, 4))
  expect_equal(p$profile$n_tree_nodes, rep(5L, 4))

  other <- tree
  other$tip.label[2] <- "nobody"
  expect_error(site_profile(as_fit(family), tree = other), "not in the family: nobody")
  expect_error(site_profile(as_fit(family), tree = ape::drop.tip(tree, ref)), "reference must be in")
  negative <- tree
  negative$edge.length[1] <- -0.1
  expect_error(site_profile(as_fit(family), tree = negative), "not negative")
})

test_that("the default tree keeps one of each set of identical sequences: the reference, or the longest", {
  set.seed(14)
  tree <- ape::rcoal(8)
  coords <- brownian(tree, rep(1, 30))
  ancestor <- sample(c("A", "C", "D", "E", "F", "G", "H", "I"), 30, replace = TRUE)
  letters_of <- function() {
    s <- ancestor
    k <- sample(30, 8)
    s[k] <- sample(c("K", "L", "M", "N", "P", "Q", "R", "S"), 8, replace = TRUE)
    s
  }
  sequences <- lapply(1:8, function(k) letters_of())
  sequences[[4]] <- sequences[[1]]   # identical to the reference, and longer (the reference loses column 30)
  sequences[[3]] <- sequences[[2]]   # identical, with fewer residues (3 loses columns 1-2)
  coords[[1]][, 30] <- NA
  coords[[3]][, 1:2] <- NA
  family <- as_family(coords, ids = paste0("s", 1:8))
  family$alignment <- t(sapply(sequences, identity))
  family$alignment[is.na(family$ca[, 1, ])] <- "-"
  p <- site_profile(as_fit(family))
  expect_equal(p$left_out$id, c("s4", "s3"))
  expect_equal(p$left_out$reason, rep("identical sequence", 2))
  expect_setequal(p$tree$tip.label, paste0("s", c(1, 2, 5:8)))
  expect_equal(nrow(p$profile), 29)
})

test_that("a negative branch goes to 0 and its length to its sister, keeping their distance", {
  d <- matrix(c(
    0.00, 0.80, 1.5, 0.65, 0.50,
    0.80, 0.00, 0.3, 0.95, 0.95,
    1.50, 0.30, 0.0, 1.90, 1.20,
    0.65, 0.95, 1.9, 0.00, 0.90,
    0.50, 0.95, 1.2, 0.90, 0.00
  ), 5, dimnames = list(letters[1:5], letters[1:5]))
  expect_lt(min(ape::nj(d)$edge.length), 0)   # b: -1/6 before the adjustment
  r <- nj_tree(d, integer(0), character(0), reference = 1)
  expect_equal(nrow(r$left_out), 0)
  expect_true(all(r$tree$edge.length >= 0))
  lengths <- setNames(r$tree$edge.length[match(1:5, r$tree$edge[, 2])], r$tree$tip.label)
  expect_equal(unname(lengths[c("b", "c")]), c(0, 0.3))
  expect_equal(ape::cophenetic.phylo(r$tree)["b", "c"], 0.3)
})

test_that("a tip on a negative branch longer than its sister is left out and the tree rebuilt", {
  d <- matrix(c(
    0.00, 0.40, 1.15, 1.30, 1.65,
    0.40, 0.00, 0.65, 0.40, 0.55,
    1.15, 0.65, 0.00, 1.95, 1.45,
    1.30, 0.40, 1.95, 0.00, 1.00,
    1.65, 0.55, 1.45, 1.00, 0.00
  ), 5, dimnames = list(letters[1:5], letters[1:5]))
  r <- nj_tree(d, integer(0), character(0), reference = 1)
  expect_equal(r$left_out, data.frame(id = "b", reason = "negative branch longer than its sister"))
  expect_setequal(r$tree$tip.label, c("a", "c", "d", "e"))
  expect_equal(ape::write.tree(r$tree), ape::write.tree(ape::nj(d[-2, -2])))
  expect_error(nj_tree(d, integer(0), character(0), reference = 2), "reference is at the end of a negative branch")
})

test_that("a contrast of length 0 is an error, not a dropped value", {
  # a and b, sisters, at the same place
  # at column 1 (column 2, of other values, keeps the helper's matrices two-dimensional)
  coords <- list(c(0, 0, 0), c(0, 0, 0), c(3, 0, 0), c(0, 4, 0), c(1, 1, 6))
  family <- as_family(lapply(seq_along(coords), function(k) cbind(coords[[k]], c(k, k^2, 7 - k))), ids = c("a", "b", "c", "d", "e"))
  tree <- ape::read.tree(text = "(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
  expect_error(site_profile(as_fit(family), tree = tree), "column 1, a contrast length is 0")
})

test_that("the inputs are checked", {
  x <- three()
  family <- as_family(x$coords, ids = c("a", "b", "c"))
  expect_error(site_profile(family), "fit_to_reference")
  expect_error(site_profile(as_fit(family), tree = "((a,b),c);"), "phylo")
  expect_error(site_profile(as_fit(family), tree = x$tree, cores = 0), "cores")
})

test_that("parallel and serial runs give the same profile", {
  skip_on_os("windows")
  set.seed(15)
  tree <- ape::rcoal(30)
  fit <- as_fit(as_family(brownian(tree, exp(seq(-1, 1, length.out = 8))), ids = tree$tip.label))
  expect_identical(site_profile(fit, tree = tree, cores = 2), site_profile(fit, tree = tree, cores = 1))
})

test_that("with fit_to_reference(), rotating a homolog's input does not change the profile", {
  set.seed(16)
  tree <- ape::rcoal(8)
  base <- helix(30)
  coords <- lapply(brownian(tree, rep(0.5, 30)), function(m) m + base)
  rotated <- coords
  rotated[[3]] <- rotation(0.9, 0.4, -1.7) %*% coords[[3]] + c(20, 0, -5)
  p1 <- site_profile(fit_to_reference(as_family(coords, ids = tree$tip.label)), tree = tree)
  p2 <- site_profile(fit_to_reference(as_family(rotated, ids = tree$tip.label)), tree = tree)
  expect_equal(p2$profile, p1$profile, tolerance = 1e-8)
  expect_s3_class(p1, "divpatterns_profile")
})
