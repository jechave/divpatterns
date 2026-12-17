test_that("an alignment is a matrix of letters named by sequence", {
  file <- withr::local_tempfile(lines = c(">a", "MKt-", ">b", "M-TA"))
  alignment <- read_alignment(file)
  expect_equal(alignment, rbind(a = c("M", "K", "T", "-"), b = c("M", "-", "T", "A")))
})

test_that("two sequences with the same identifier are an error", {
  file <- withr::local_tempfile(lines = c(">a", "MKT", ">b", "MKT", ">a", "MRT"))
  expect_error(read_alignment(file), "more than one sequence named: a")
})

test_that("functions that take an alignment check it", {
  expect_error(sequence_tree("family.fasta"), "read_alignment")
  expect_error(sequence_tree(matrix("A", 3, 3)), "read_alignment")
  expect_error(read_structures(data.frame(id = "a", file = "a.pdb"), "family.fasta"), "read_alignment")
})
