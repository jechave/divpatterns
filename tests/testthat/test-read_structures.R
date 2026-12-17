test_that("residues are placed in their alignment columns", {
  toy <- toy_family(withr::local_tempdir())
  structures <- read_structures(toy$files, toy$alignment)
  expect_equal(structures$id, c("ref", "h1", "h2"))
  expect_equal(structures$file, toy$files$file)
  expect_equal(which(is.na(structures$resno[1, ])), 21:22)
  expect_equal(which(is.na(structures$resno[2, ])), c(11:13, 21:22))
  expect_equal(structures$resno[3, ], 1:32)
  expect_equal(structures$resno[[2, 14]], 11L)
  expect_equal(structures$resname[[2, 14]], "PHE")
  expect_equal(unname(structures$ca["ref", , c(1:20, 23:32)]), helix(30), tolerance = 1e-3)
  expect_equal(is.na(structures$ca[2, 1, ]), is.na(structures$resno[2, ]))
})

test_that("the rows of `files` can be in any order", {
  toy <- toy_family(withr::local_tempdir())
  expect_identical(read_structures(toy$files[c(3, 1, 2), ], toy$alignment), read_structures(toy$files, toy$alignment))
})

test_that("backbone atoms are read where files have them", {
  toy <- toy_family(withr::local_tempdir())
  structures <- read_structures(toy$files, toy$alignment)
  columns <- which(!is.na(structures$resno[1, ]))
  n_to_ca <- sqrt(colSums((structures$n[1, , columns] - structures$ca[1, , columns])^2))
  c_to_ca <- sqrt(colSums((structures$c[1, , columns] - structures$ca[1, , columns])^2))
  expect_equal(n_to_ca, rep(1.46, 30), tolerance = 1e-3)
  expect_equal(c_to_ca, rep(1.52, 30), tolerance = 1e-3)
  expect_equal(sum(!is.na(structures$o[3, , ])), 0)
})

test_that("residues with insertion codes are told apart", {
  dir <- withr::local_tempdir()
  seq <- "MKTAYIAKQLLLSFVKSHFS" # residues 10, 10A and 10B: all LEU
  files <- file.path(dir, c("a.pdb", "b.pdb"))
  write_pdb(files[1], helix(20), seq, resno = c(1:10, 10, 10, 11:18), insert = c(rep(" ", 10), "A", "B", rep(" ", 8)))
  write_pdb(files[2], helix(20) + 1, seq)
  aln <- file.path(dir, "a.fasta")
  writeLines(c(">a", seq, ">b", seq), aln)
  structures <- read_structures(data.frame(id = c("a", "b"), file = files), read_alignment(aln))
  expect_equal(structures$resno[1, 10:12], c(10L, 10L, 10L))
  expect_equal(structures$insert[1, 10:12], c(NA, "A", "B"))
  expect_equal(unname(structures$ca[1, , ]), helix(20), tolerance = 1e-3)
  n_to_ca <- sqrt(colSums((structures$n[1, , ] - structures$ca[1, , ])^2))
  expect_equal(n_to_ca, rep(1.46, 20), tolerance = 1e-3)
})

test_that("structures read from files superpose as expected", {
  toy <- toy_family(withr::local_tempdir())
  x <- superpose(read_structures(toy$files, toy$alignment))
  # h1 is a rigid copy, up to the 3 decimals of PDB coordinates
  expect_equal(sum(!is.na(x$d2[2, ])), 27)
  expect_lt(max(x$d2[2, ], na.rm = TRUE), 1e-5)
  # h2: residues 26-30 (columns 28-32) moved 4 A; the others lie on the reference. Within 0.01 A, not exactly: the
  # moved residues still add to the TM-score, and with coordinates rounded to 3 decimals the best fit found is
  # tilted towards them by a few thousandths of an Angstrom
  d <- sqrt(x$d2[3, ])
  expect_lt(max(d[setdiff(which(!is.na(d)), 28:32)]), 0.01)
  expect_lt(max(abs(d[28:32] - 4)), 0.01)
})

test_that("files that do not match the alignment are errors", {
  dir <- withr::local_tempdir()
  toy <- toy_family(dir)
  files <- toy$files
  expect_snapshot(read_structures(files$file, toy$alignment), error = TRUE)
  expect_snapshot(read_structures(files[1:2, ], toy$alignment), error = TRUE)
  expect_snapshot(read_structures(rbind(files, files[2, ]), toy$alignment), error = TRUE)
  expect_snapshot(read_structures(rbind(files, data.frame(id = "x", file = files$file[1])), toy$alignment), error = TRUE)
  missing <- files
  missing$file[3] <- "no/such/file.pdb"
  expect_snapshot(read_structures(missing, toy$alignment), error = TRUE)
  swapped <- files
  swapped$file <- files$file[c(1, 3, 2)]
  expect_snapshot(read_structures(swapped, toy$alignment), error = TRUE, transform = \(x) gsub(dir, "DIR", x, fixed = TRUE))
})

test_that("a file with two chains is an error", {
  dir <- withr::local_tempdir()
  seq <- "MKTAYIAKQRQISFVKSHFS"
  file <- file.path(dir, "two.pdb")
  write_pdb(file, helix(20), seq, chain = rep(c("A", "B"), each = 10))
  aln <- file.path(dir, "a.fasta")
  writeLines(c(">a", seq), aln)
  expect_snapshot(read_structures(data.frame(id = "a", file = file), read_alignment(aln)), error = TRUE, transform = \(x) gsub(dir, "DIR", x, fixed = TRUE))
})

test_that("properties are placed in the columns of their residues", {
  toy <- toy_family(withr::local_tempdir())
  properties <- data.frame(
    id = c("h2", "ref", "ref", "h2"),
    resno = c(32, 1, 30, 21),
    insert = c("", NA, NA, ""),
    plddt = c(41.5, 90, NA, 77),
    other = c(1, 2, 3, 4)
  )
  structures <- read_structures(toy$files, toy$alignment, properties)
  expect_equal(names(structures$properties), c("plddt", "other"))
  plddt <- structures$properties$plddt
  expect_equal(dim(plddt), c(3, 32))
  expect_equal(plddt[[1, 1]], 90)
  expect_equal(plddt[[3, 32]], 41.5)
  expect_equal(plddt[[3, 21]], 77) # h2's residue 21 is in column 21, a gap of the reference
  expect_equal(sum(!is.na(plddt)), 3)
  expect_equal(structures$properties$other[[1, 32]], 3) # the reference's residue 30 is in column 32
  expect_equal(read_structures(toy$files, toy$alignment)$properties, list())
})

test_that("properties match residues by insertion code", {
  dir <- withr::local_tempdir()
  seq <- "MKTAYIAKQLLLSFVKSHFS"
  file <- file.path(dir, "a.pdb")
  write_pdb(file, helix(20), seq, resno = c(1:10, 10, 10, 11:18), insert = c(rep(" ", 10), "A", "B", rep(" ", 8)))
  aln <- file.path(dir, "a.fasta")
  writeLines(c(">a", seq), aln)
  properties <- data.frame(id = "a", resno = 10, insert = c("B", "", "A"), x = c(3, 1, 2))
  structures <- read_structures(data.frame(id = "a", file = file), read_alignment(aln), properties)
  expect_equal(structures$properties$x[1, 10:12], c(1, 2, 3))
})

test_that("property tables that do not match the family are errors", {
  toy <- toy_family(withr::local_tempdir())
  good <- data.frame(id = "ref", resno = 1:3, insert = NA, plddt = c(90, 80, 70))
  expect_snapshot(read_structures(toy$files, toy$alignment, good[, c("id", "resno", "plddt")]), error = TRUE)
  expect_snapshot(read_structures(toy$files, toy$alignment, good[, c("id", "resno", "insert")]), error = TRUE)
  expect_snapshot(read_structures(toy$files, toy$alignment, transform(good, plddt = as.character(plddt))), error = TRUE)
  expect_snapshot(read_structures(toy$files, toy$alignment, transform(good, plddt = NA_real_)), error = TRUE)
  expect_snapshot(read_structures(toy$files, toy$alignment, transform(good, resno = c(1, 2.5, 3))), error = TRUE)
  expect_snapshot(read_structures(toy$files, toy$alignment, rbind(good, good[2, ])), error = TRUE)
  expect_snapshot(read_structures(toy$files, toy$alignment, rbind(good, data.frame(id = c("h1", "x"), resno = c(28, 1), insert = NA, plddt = 1))), error = TRUE)
})

test_that("structures are named by their identifiers", {
  toy <- toy_family(withr::local_tempdir())
  structures <- read_structures(toy$files, toy$alignment)
  expect_equal(rownames(structures$resno), c("ref", "h1", "h2"))
  expect_equal(dimnames(structures$ca), list(c("ref", "h1", "h2"), c("x", "y", "z"), NULL))
  expect_output(print(structures), "3 structures, 32 alignment columns")
})
