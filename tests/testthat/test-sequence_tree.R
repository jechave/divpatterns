# Sequences of 30 residues that differ from a common ancestor at 8 random positions each, named s1, s2, ...
random_alignment <- function(n) {
  ancestor <- sample(c("A", "C", "D", "E", "F", "G", "H", "I"), 30, replace = TRUE)
  alignment <- t(sapply(seq_len(n), function(k) {
    s <- ancestor
    changed <- sample(30, 8)
    s[changed] <- sample(c("K", "L", "M", "N", "P", "Q", "R", "S"), 8, replace = TRUE)
    s
  }))
  rownames(alignment) <- paste0("s", seq_len(n))
  alignment
}

test_that("the distance is -log(identity) over the columns both sequences have", {
  alignment <- rbind(a = c("M", "K", "T", "A", "-"), b = c("M", "K", "S", "-", "C"), c = c("-", "-", "-", "A", "C"))
  d <- sequence_distances(alignment)
  expect_equal(d["a", "b"], -log(2 / 3))
  expect_equal(d["a", "c"], 0)
  expect_equal(d["b", "c"], 0)
  expect_equal(diag(d), c(a = 0, b = 0, c = 0))
  # from one sequence, the same row
  expect_equal(sequence_distances(alignment, from = "b"), d["b", , drop = FALSE])
})

test_that("the tree is the neighbour-joining tree, rooted and binary", {
  set.seed(3)
  alignment <- random_alignment(9)
  tree <- sequence_tree(alignment, "s1")
  expect_setequal(tree$tip.label, rownames(alignment))
  expect_true(ape::is.rooted(tree) && ape::is.binary(tree))
  expect_equal(attr(tree, "reference"), "s1")
  nj <- ape::nj(sequence_distances(alignment))
  expect_gt(min(nj$edge.length), 0)   # no negative branch to repair in this example
  ids <- rownames(alignment)
  expect_equal(ape::cophenetic.phylo(tree)[ids, ids], ape::cophenetic.phylo(nj)[ids, ids])
})

test_that("one of each set of identical sequences is kept: the reference, or the longest", {
  set.seed(14)
  alignment <- random_alignment(8)
  alignment["s4", ] <- alignment["s1", ]   # identical to the reference
  alignment["s3", ] <- alignment["s2", ]   # identical, with fewer residues (3 loses columns 1-2)
  alignment["s3", 1:2] <- "-"
  expect_message(tree <- sequence_tree(alignment, "s1"), "identical to another sequence: s4, s3.", fixed = TRUE)
  expect_setequal(tree$tip.label, paste0("s", c(1, 2, 5:8)))
  # with the other as reference, it is the one kept
  expect_message(tree <- sequence_tree(alignment, reference = "s4"), "identical to another sequence: s1, s3.", fixed = TRUE)
  expect_true("s4" %in% tree$tip.label)
})

test_that("the reference must have no gaps: the alignment of its columns, which other columns do not change", {
  set.seed(19)
  alignment <- random_alignment(8)
  # insertions of s2 and s5, where the reference has gaps
  inserted <- cbind(alignment[, 1:10], c("-", "W", "-", "-", "W", "-", "-", "-"), alignment[, 11:30])
  expect_error(sequence_tree(inserted, "s1"), 'has gaps in `alignment`: give the alignment of its columns, `reference_columns(alignment, "s1")`', fixed = TRUE)
  trimmed <- reference_columns(inserted, "s1")
  expect_identical(trimmed, alignment)
  expect_equal(sequence_tree(trimmed, "s1"), sequence_tree(alignment, "s1"))
})

test_that("reference_columns() keeps the columns where the reference has a residue, and every sequence", {
  alignment <- rbind(a = c("M", "-", "K", "T", "-"), b = c("M", "G", "-", "S", "C"), c = c("-", "G", "-", "-", "C"))
  expect_equal(reference_columns(alignment, "a"), alignment[, c(1, 3, 4)])
  expect_equal(reference_columns(alignment, 2), alignment[, c(1, 2, 4, 5)])
  expect_equal(reference_columns(alignment, "c")["a", ], c("-", "-"))
  expect_error(reference_columns(alignment, "d"), "`reference` must be one protein")
  expect_error(reference_columns(alignment), "reference")
})

test_that("a sequence without a distance to another is left out, not the whole tree", {
  set.seed(5)
  alignment <- random_alignment(7)
  # s6 has columns 1-5 only, which s2 and s3 lack; s7 shares columns with all, but no identical residue with any
  alignment["s6", 6:30] <- "-"
  alignment[c("s2", "s3"), 1:5] <- "-"
  alignment["s7", ] <- ifelse(alignment["s4", ] == "A", "C", "A")
  distance <- sequence_distances(alignment)
  expect_false(is.finite(distance["s2", "s6"]))
  expect_equal(distance["s4", "s7"], Inf)
  expect_message(tree <- sequence_tree(alignment, "s1"), "no identical residue with another sequence: s7, s6.", fixed = TRUE)
  expect_setequal(tree$tip.label, paste0("s", 1:5))
  # the reference stays, and the others go
  expect_equal(without_distance(distance, rowSums(alignment != "-"), "s6"), c("s7", "s2", "s3"))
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
  r <- nj_tree(d, "a")
  expect_length(r$left_out, 0)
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
  r <- nj_tree(d, "a")
  expect_equal(r$left_out, "b")
  expect_setequal(r$tree$tip.label, c("a", "c", "d", "e"))
  expect_equal(ape::write.tree(r$tree), ape::write.tree(ape::nj(d[-2, -2])))
  expect_error(nj_tree(d, "b"), "reference is at the end of a negative branch")
})

test_that("too few sequences, and a reference that is not there, are errors", {
  set.seed(6)
  alignment <- random_alignment(4)
  expect_error(sequence_tree(alignment[1:2, ], "s1"), "Fewer than 3 sequences")
  expect_error(sequence_tree(alignment, reference = "nobody"), "`reference` must be one protein")
  expect_error(sequence_tree(alignment), "reference")
})

test_that("a negative branch at the base of the tree is an error", {
  tree <- ape::read.tree(text = "(a:-0.03,b:0.3,(c:0.1,d:0.2):0.01);")
  expect_error(repair_negative_branches(tree), "A negative branch at the base")
})
