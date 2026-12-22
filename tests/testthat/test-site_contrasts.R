test_that("the contrasts of three structures are those worked by hand", {
  x <- three()
  contrasts <- site_contrasts(as_superposition(as_structures(x$coords, ids = c("a", "b", "c"))), x$tree)
  first <- contrasts[contrasts$column == 1, ]
  # node 5, (a, b): a - b = (-2, 0, 0), v = 1 + 1, sc = 4 / 2. The position of their ancestor is (1, 0, 0), on a branch
  # lengthened to 1 + 1/2.
  # node 4, the root: (1, 0, 0) - c = (-2, -4, 0), v = 1.5 + 1, sc = 20 / 2.5.
  expect_equal(first$node, c(4L, 5L))
  expect_equal(first$sc, c(8, 2))
  expect_equal(first$lrsc, log(sqrt(c(8, 2))))
})

test_that("there is one row per residue of the reference and node, and one with NA where fewer than 3 structures are", {
  x <- three()   # the reference has a gap at column 2; only a and b are at column 3
  contrasts <- site_contrasts(as_superposition(as_structures(x$coords, ids = c("a", "b", "c"))), x$tree)
  expect_named(contrasts, c("column", "resno", "insert", "node", "sc", "lrsc"))
  expect_equal(contrasts$column, c(1, 1, 3))
  expect_equal(contrasts$resno, c(1, 1, 3))
  expect_equal(is.na(contrasts$node), c(FALSE, FALSE, TRUE))
  expect_equal(is.na(contrasts$lrsc), c(FALSE, FALSE, TRUE))
})

test_that("a node keeps its number where structures are missing", {
  tree <- ape::read.tree(text = "(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
  # nodes: 6 the root, 7 (a, b, c), 8 (a, b), 9 (d, e)
  set.seed(8)
  coords <- lapply(1:5, function(k) matrix(rnorm(12), 3))
  coords[[2]][, 2] <- NA            # without b, node 8 is not there
  coords[[4]][, 3] <- NA            # without d, node 9 is not there
  coords[[4]][, 4] <- NA            # without d and e, neither the root nor node 9
  coords[[5]][, 4] <- NA
  contrasts <- site_contrasts(as_superposition(as_structures(coords, ids = letters[1:5])), tree)
  expect_equal(split(contrasts$node, contrasts$column), list(`1` = 6:9, `2` = c(6L, 7L, 9L), `3` = 6:8, `4` = 7:8))
  # column 2, node 7 compares a, on a branch of 1 + 1, with c, on a branch of 1
  expect_equal(contrasts$sc[contrasts$column == 2 & contrasts$node == 7], sum((coords[[1]][, 2] - coords[[3]][, 2])^2) / 3)
})

test_that("the contrasts do not change when the structures are moved rigidly together", {
  x <- three()
  moved <- lapply(x$coords, function(m) rotation(0.7, -1.1, 2.3) %*% m + c(5, -3, 8))
  c1 <- site_contrasts(as_superposition(as_structures(x$coords, ids = c("a", "b", "c"))), x$tree)
  c2 <- site_contrasts(as_superposition(as_structures(moved, ids = c("a", "b", "c"))), x$tree)
  expect_equal(c2, c1)
})

test_that("branch lengths in other units change every lrsc by the same amount", {
  set.seed(9)
  tree <- ape::rtree(12)
  x <- as_superposition(as_structures(brownian(tree, c(1, 2, 3)), ids = tree$tip.label))
  longer <- tree
  longer$edge.length <- 10 * tree$edge.length
  expect_equal(site_contrasts(x, longer)$lrsc, site_contrasts(x, tree)$lrsc - log(10) / 2)
})

test_that("a structure far from the others at one residue changes the nodes from it to the root, at that residue only", {
  set.seed(12)
  tree <- ape::rcoal(60)
  coords <- brownian(tree, rep(1, 6))
  moved <- coords
  moved[[5]][1, 3] <- moved[[5]][1, 3] + 50
  c0 <- site_contrasts(as_superposition(as_structures(coords, ids = tree$tip.label)), tree)
  c1 <- site_contrasts(as_superposition(as_structures(moved, ids = tree$tip.label)), tree)
  changed <- c1[c1$sc != c0$sc, ]
  expect_equal(unique(changed$column), 3)
  expect_setequal(changed$node, setdiff(ape::nodepath(tree, 5, 61), 5))
})

test_that("structures not in the tree have no contrasts, and the tree's tips must be in the structures", {
  set.seed(13)
  tree <- ape::rcoal(10)
  x <- as_superposition(as_structures(brownian(tree, rep(1, 4)), ids = tree$tip.label))
  sub <- ape::keep.tip(tree, tree$tip.label[1:6])
  expect_message(contrasts <- site_contrasts(x, sub), "4 of 10 structures are not in the tree")
  expect_equal(as.vector(table(contrasts$column)), rep(5L, 4))

  other <- tree
  other$tip.label[2] <- "nobody"
  expect_error(site_contrasts(x, other), "not in the structures: nobody")
  expect_error(site_contrasts(x, ape::drop.tip(tree, tree$tip.label[1])), "The reference, t[0-9]+, must be in")
  negative <- tree
  negative$edge.length[1] <- -0.1
  expect_error(site_contrasts(x, negative), "not negative")
})

test_that("a tree with more than two branches at the root, or at any node, is an error that says what to do", {
  set.seed(17)
  file <- withr::local_tempfile(lines = "(a:0.1,b:0.2,(c:0.1,d:0.3):0.2);")
  tree <- ape::read.tree(file)
  x <- as_superposition(as_structures(lapply(1:4, function(k) matrix(rnorm(6), 3)), ids = letters[1:4]))
  expect_error(site_contrasts(x, tree), "rooted and binary: `ape::multi2di(tree, random = FALSE)`", fixed = TRUE)
  expect_error(site_contrasts(x, ape::read.tree(text = "((a:1,b:1,c:1):1,d:1);")), "rooted and binary")
  binary <- ape::multi2di(tree, random = FALSE)
  contrasts <- site_contrasts(x, binary)
  expect_equal(as.vector(table(contrasts$column)), c(3L, 3L))
  expect_setequal(contrasts$node, ape::Ntip(binary) + 1:3) # the node numbers of the tree given
})

test_that("a tree from sequence_tree() must have the superposition's reference", {
  set.seed(22)
  tree <- ape::rcoal(5, tip.label = letters[1:5])
  x <- as_superposition(as_structures(lapply(1:5, function(k) matrix(rnorm(9), 3)), ids = letters[1:5]))
  attr(tree, "reference") <- "a"
  expect_no_error(site_contrasts(x, tree))
  attr(tree, "reference") <- "b"
  expect_error(site_contrasts(x, tree), "`tree` was built for the reference b, and the superposition's is a.", fixed = TRUE)
})

test_that("almost identical proteins in the tree are an error that names them", {
  set.seed(18)
  x <- as_superposition(as_structures(lapply(1:5, function(k) matrix(rnorm(6), 3)), ids = letters[1:5]))
  binary <- function(text) ape::multi2di(ape::read.tree(text = text), random = FALSE)
  iqtree <- binary("(a:0.1,((b:0.000001,d:0.000001):0.2,c:0.1):0.1,e:0.3);")
  expect_error(site_contrasts(x, iqtree), "between b and d are too short")
  zero <- binary("(a:0.1,((b:0,d:0):0.2,c:0.1):0.1,e:0.3);")
  expect_error(site_contrasts(x, zero), "between b and d are too short")
  expect_no_error(suppressMessages(site_contrasts(x, ape::drop.tip(iqtree, "d"))))
  # one branch of length 0 is not a problem when its sister has a length
  one <- binary("(a:0.1,((b:0,d:0.1):0.2,c:0.1):0.1,e:0.3);")
  expect_no_error(site_contrasts(x, one))
})

test_that("a contrast of 0 is an error, not a dropped value", {
  # a and b, sisters, at the same place at column 1 (column 2, of other values, keeps the matrices two-dimensional)
  coords <- list(c(0, 0, 0), c(0, 0, 0), c(3, 0, 0), c(0, 4, 0), c(1, 1, 6))
  structures <- as_structures(lapply(seq_along(coords), function(k) cbind(coords[[k]], c(k, k^2, 7 - k))), ids = letters[1:5])
  tree <- ape::read.tree(text = "(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
  expect_error(site_contrasts(as_superposition(structures), tree), "column 1, a contrast is 0")
})

test_that("the inputs are checked", {
  x <- three()
  structures <- as_structures(x$coords, ids = c("a", "b", "c"))
  expect_error(site_contrasts(structures, x$tree), "superpose")
  expect_error(site_contrasts(as_superposition(structures), "((a,b),c);"), "phylo")
})
