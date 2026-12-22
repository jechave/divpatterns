test_that("a rigid copy superposes exactly, on every residue", {
  ref <- helix(40)
  copy <- rotation(0.4, -1.2, 2) %*% ref + c(10, -4, 7)
  x <- superpose(as_structures(list(ref, copy)), reference = 1)
  expect_lt(max(squared_distances(x)[2, ]), 1e-20)
  expect_equal(x$tm[["s2"]], 1)
  expect_equal(unname(x$structures$ca[2, , ]), ref, tolerance = 1e-10)
  expect_identical(unname(x$structures$ca[1, , ]), ref)
})

test_that("the reference does not move and has no TM-score", {
  ref <- helix(40)
  structures <- as_structures(list(ref, ref + 1, ref - 1))
  x <- superpose(structures, reference = 2)
  expect_identical(x$structures$ca[2, , ], structures$ca[2, , ])
  expect_equal(x$tm, c(s1 = 1, s2 = NA, s3 = 1))
})

test_that("a displaced segment keeps its displacement, and the TM-score is the formula's", {
  ref <- helix(40)
  moved <- ref
  moved[1, 36:40] <- moved[1, 36:40] + 5
  homolog <- rotation(1, 0.3, -0.5) %*% moved + c(-2, 3, 1)
  x <- superpose(as_structures(list(ref, homolog)), reference = 1)
  expect_equal(squared_distances(x)[2, 1:35], rep(0, 35), tolerance = 1e-10)
  expect_equal(squared_distances(x)[2, 36:40], rep(25, 5), tolerance = 1e-10)
  d0 <- 1.24 * (40 - 15)^(1 / 3) - 1.8
  expect_equal(x$tm[["s2"]], (35 + 5 / (1 + 25 / d0^2)) / 40)
})

test_that("d0 follows the TM-score formula, with 0.5 at 21 residues or fewer", {
  expect_equal(tm_d0(21), 0.5)
  expect_equal(tm_d0(22), 1.24 * 7^(1 / 3) - 1.8)
  expect_equal(tm_d0(300), 1.24 * 285^(1 / 3) - 1.8)
})

test_that("the search starts from fragments of n, n/2, n/4, ... residues, ending at 4", {
  expect_equal(fragment_lengths(1000), c(1000, 500, 250, 125, 62, 4))
  expect_equal(fragment_lengths(100), c(100, 50, 25, 12, 6, 4))
  expect_equal(fragment_lengths(40), c(40, 20, 10, 5, 4))
  expect_equal(fragment_lengths(9), c(9, 4))
  expect_equal(fragment_lengths(4), 4)
})

# Pairs of AlphaFold DB models (CC-BY 4.0) from Mathilde's families, made by dev/usalign_fixture.R. In the first
# two, the greedy core search that fit_to_reference(), now superpose(), used before 0.2.0 ended on a core of 17 and 18 residues.
test_that("the fit and the TM-score are those of US-align", {
  for (p in readRDS(test_path("fixtures", "usalign_pairs.rds"))) {
    x <- superpose(as_structures(list(p$fixed, p$mobile)), reference = 1)
    moved_by_usalign <- p$rotation %*% p$mobile + p$translation
    expect_lt(max(abs(x$structures$ca[2, , ] - moved_by_usalign)), 1e-6)
    expect_equal(round(x$tm[["s2"]], 4), p$tm)
  }
})

test_that("residues without coordinates stay without them, and the others are moved", {
  ref <- helix(40)
  homolog <- rotation(0.2, 0.2, 0.2) %*% ref
  homolog[, 5:7] <- NA
  ref[, 39:40] <- NA
  structures <- as_structures(list(ref, homolog))
  x <- superpose(structures, reference = 1)
  expect_identical(is.na(x$structures$ca), is.na(structures$ca))
  expect_equal(unname(x$structures$ca[2, , -(5:7)]), helix(40)[, -(5:7)], tolerance = 1e-10) # also 39-40
})

test_that("the reference can be given by identifier or by any position", {
  ref <- helix(40)
  moved <- ref
  moved[2, 1:8] <- moved[2, 1:8] - 3
  homolog <- rotation(0.5, 0.1, 1.3) %*% moved
  a <- superpose(as_structures(list(ref, homolog), c("ref", "hom")), reference = 1)
  b <- superpose(as_structures(list(homolog, ref), c("hom", "ref")), reference = "ref")
  expect_equal(b$reference, "ref")
  expect_equal(b$structures$ca["hom", , ], a$structures$ca["hom", , ])
  expect_equal(b$tm[["hom"]], a$tm[["hom"]])
})

test_that("backbone atoms move with their Calpha", {
  ref <- helix(30)
  r <- rotation(0.9, -0.4, 0.6)
  homolog <- r %*% ref + c(3, 3, 3)
  structures <- as_structures(list(ref, homolog))
  n_ref <- ref + c(0, 0, -1.46)
  structures$n[1, , ] <- n_ref
  structures$n[2, , ] <- r %*% n_ref + c(3, 3, 3)
  x <- superpose(structures, reference = 1)
  expect_equal(unname(x$structures$n[2, , ]), n_ref, tolerance = 1e-10)
  expect_equal(is.na(x$structures$c), is.na(structures$c))
})

test_that("a homolog sharing too few residues is left out, and the others are fitted as without it", {
  ref <- helix(40)
  moved <- ref
  moved[1, 36:40] <- moved[1, 36:40] + 5
  homolog <- rotation(1, 0.3, -0.5) %*% moved + c(-2, 3, 1)
  short <- rotation(0.2, 0.1, 0.4) %*% ref + 3
  short[, 22:40] <- NA
  structures <- as_structures(list(ref, homolog, short), c("ref", "homolog", "short"))
  expect_snapshot(x <- superpose(structures, reference = 1))
  expect_equal(x$left_out, data.frame(id = "short", shared = 21L))
  expect_true(all(is.na(x$structures$ca[3, , ])))
  expect_true(is.na(x$tm[3]))

  without <- superpose(as_structures(list(ref, homolog), c("ref", "homolog")), reference = 1)
  expect_identical(x$tm[1:2], without$tm)
  expect_identical(x$structures$ca[1:2, , ], without$structures$ca)
  expect_equal(nrow(without$left_out), 0)
  expect_output(print(x), "1 homologs left out")

  # with a lower minimum it is fitted
  expect_no_message(lower <- superpose(structures, reference = 1, min_shared = 21))
  expect_equal(nrow(lower$left_out), 0)
  expect_equal(sum(!is.na(squared_distances(lower)[3, ])), 21)
  expect_lt(max(squared_distances(lower)[3, ], na.rm = TRUE), 1e-20)
})

test_that("a homolog left out has no contrasts", {
  set.seed(4)
  ref <- helix(40)
  coords <- lapply(1:6, \(i) ref + rnorm(120, sd = 0.5))
  coords[[6]][, 15:40] <- NA
  x <- suppressMessages(superpose(as_structures(coords), reference = 1))
  expect_equal(x$left_out$id, "s6")
  contrasts <- site_contrasts(x, ape::rcoal(6, tip.label = paste0("s", 1:6)))
  expect_equal(site_profile(contrasts)$n_nodes, rep(4L, 40))
})

test_that("homologs superposed in parallel and one by one give the same result", {
  skip_on_os("windows")
  set.seed(15)
  coords <- lapply(1:5, \(i) helix(30) + rnorm(90, sd = 0.5))
  coords[[4]][, 10:30] <- NA
  structures <- as_structures(coords)
  one <- suppressMessages(superpose(structures, reference = 1))
  expect_identical(suppressMessages(superpose(structures, reference = 1, cores = 2)), one)
  expect_equal(one$left_out$id, "s4")
  expect_error(superpose(structures, reference = 1, cores = 0), "cores")
  # an error in one of the processes is not lost
  structures$n <- NULL
  message_of <- function(cores) conditionMessage(expect_error(suppressWarnings(superpose(structures, reference = 1, cores = cores))))
  expect_equal(message_of(2), message_of(1))
})

test_that("values are named by structure", {
  ref <- helix(30)
  x <- superpose(as_structures(list(ref, ref + 1), c("ref", "hom")), reference = 1)
  expect_named(x$tm, c("ref", "hom"))
  expect_equal(dimnames(x$structures$ca), list(c("ref", "hom"), c("x", "y", "z"), NULL))
})

test_that("it is an error when every homolog shares too few residues", {
  ref <- helix(40)
  short <- ref
  short[, 22:40] <- NA
  structures <- as_structures(list(ref, short, short), c("ref", "short1", "short2"))
  expect_snapshot(superpose(structures, reference = 1), error = TRUE)
})

test_that("bad arguments are errors", {
  structures <- as_structures(list(helix(20), helix(20)))
  expect_snapshot(superpose(list(ca = 1)), error = TRUE)
  expect_snapshot(superpose(structures, reference = "nope"), error = TRUE)
  expect_snapshot(superpose(structures, reference = 3), error = TRUE)
  expect_snapshot(superpose(structures, reference = 1, min_shared = 3), error = TRUE)
  expect_snapshot(superpose(structures, reference = 1, min_shared = 22.5), error = TRUE)
  expect_error(superpose(structures), "reference")
})

test_that("the result has only the moved structures, the reference, the TM-scores and the homologs left out", {
  x <- superpose(as_structures(list(helix(30), helix(30) + 1)), reference = 1)
  expect_named(x, c("structures", "reference", "tm", "left_out"))
})
