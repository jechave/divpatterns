test_that("a rigid copy superposes exactly, on every residue", {
  ref <- helix(40)
  copy <- rotation(0.4, -1.2, 2) %*% ref + c(10, -4, 7)
  fit <- fit_to_reference(as_family(list(ref, copy)))
  expect_lt(max(fit$d2[2, ]), 1e-20)
  expect_equal(fit$tm[2], 1)
  expect_equal(fit$family$ca[2, , ], ref, tolerance = 1e-10)
  expect_identical(fit$family$ca[1, , ], ref)
})

test_that("the reference has no distances and no TM-score", {
  ref <- helix(40)
  fit <- fit_to_reference(as_family(list(ref, ref + 1, ref - 1)), reference = 2)
  expect_equal(is.na(fit$d2[2, ]), rep(TRUE, 40))
  expect_equal(fit$tm, c(1, NA, 1))
})

test_that("a displaced segment keeps its displacement, and the TM-score is the formula's", {
  ref <- helix(40)
  moved <- ref
  moved[1, 36:40] <- moved[1, 36:40] + 5
  homolog <- rotation(1, 0.3, -0.5) %*% moved + c(-2, 3, 1)
  fit <- fit_to_reference(as_family(list(ref, homolog)))
  expect_equal(fit$d2[2, 1:35], rep(0, 35), tolerance = 1e-10)
  expect_equal(fit$d2[2, 36:40], rep(25, 5), tolerance = 1e-10)
  d0 <- 1.24 * (40 - 15)^(1 / 3) - 1.8
  expect_equal(fit$tm[2], (35 + 5 / (1 + 25 / d0^2)) / 40)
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
# two, the greedy core search that fit_to_reference() used before 0.2.0 ended on a core of 17 and 18 residues.
test_that("the fit and the TM-score are those of US-align", {
  for (p in readRDS(test_path("fixtures", "usalign_pairs.rds"))) {
    fit <- fit_to_reference(as_family(list(p$fixed, p$mobile)))
    moved_by_usalign <- p$rotation %*% p$mobile + p$translation
    expect_lt(max(abs(fit$family$ca[2, , ] - moved_by_usalign)), 1e-6)
    expect_equal(round(fit$tm[2], 4), p$tm)
  }
})

test_that("distances are NA exactly where either structure has a gap", {
  ref <- helix(40)
  homolog <- rotation(0.2, 0.2, 0.2) %*% ref
  homolog[, 5:7] <- NA
  ref[, 39:40] <- NA
  fit <- fit_to_reference(as_family(list(ref, homolog)))
  expect_equal(which(is.na(fit$d2[2, ])), c(5:7, 39:40))
})

test_that("the reference can be given by identifier or by any position", {
  ref <- helix(40)
  moved <- ref
  moved[2, 1:8] <- moved[2, 1:8] - 3
  homolog <- rotation(0.5, 0.1, 1.3) %*% moved
  a <- fit_to_reference(as_family(list(ref, homolog), c("ref", "hom")))
  b <- fit_to_reference(as_family(list(homolog, ref), c("hom", "ref")), reference = "ref")
  expect_equal(b$reference, 2)
  expect_equal(b$d2[1, ], a$d2[2, ])
  expect_equal(b$tm[1], a$tm[2])
})

test_that("backbone atoms move with their Calpha", {
  ref <- helix(30)
  r <- rotation(0.9, -0.4, 0.6)
  homolog <- r %*% ref + c(3, 3, 3)
  family <- as_family(list(ref, homolog))
  n_ref <- ref + c(0, 0, -1.46)
  family$n[1, , ] <- n_ref
  family$n[2, , ] <- r %*% n_ref + c(3, 3, 3)
  fit <- fit_to_reference(family)
  expect_equal(fit$family$n[2, , ], n_ref, tolerance = 1e-10)
  expect_equal(is.na(fit$family$c), is.na(family$c))
})

test_that("a homolog sharing too few residues is left out, and the others are fitted as without it", {
  ref <- helix(40)
  moved <- ref
  moved[1, 36:40] <- moved[1, 36:40] + 5
  homolog <- rotation(1, 0.3, -0.5) %*% moved + c(-2, 3, 1)
  short <- rotation(0.2, 0.1, 0.4) %*% ref + 3
  short[, 22:40] <- NA
  family <- as_family(list(ref, homolog, short), c("ref", "homolog", "short"))
  expect_snapshot(fit <- fit_to_reference(family))
  expect_equal(fit$left_out, data.frame(id = "short", shared = 21L))
  expect_true(all(is.na(fit$family$ca[3, , ])))
  expect_true(all(is.na(fit$d2[3, ])))
  expect_true(is.na(fit$tm[3]))

  without <- fit_to_reference(as_family(list(ref, homolog), c("ref", "homolog")))
  expect_identical(fit$d2[1:2, ], without$d2)
  expect_identical(fit$tm[1:2], without$tm)
  expect_identical(fit$family$ca[1:2, , ], without$family$ca)
  expect_equal(nrow(without$left_out), 0)
  expect_output(print(fit), "1 homologs left out")

  # with a lower minimum it is fitted
  expect_no_message(lower <- fit_to_reference(family, min_shared = 21))
  expect_equal(nrow(lower$left_out), 0)
  expect_equal(sum(!is.na(lower$d2[3, ])), 21)
  expect_lt(max(lower$d2[3, ], na.rm = TRUE), 1e-20)
})

test_that("a homolog left out has no profile values", {
  set.seed(4)
  ref <- helix(40)
  coords <- lapply(1:6, \(i) ref + rnorm(120, sd = 0.5))
  coords[[6]][, 15:40] <- NA
  family <- as_family(coords)
  fit <- suppressMessages(fit_to_reference(family))
  expect_equal(fit$left_out$id, "s6")
  p <- site_profile(fit, tree = ape::rcoal(6, tip.label = family$id))
  expect_equal(p$profile$n_structures, rep(5L, 40))
})

test_that("it is an error when every homolog shares too few residues", {
  ref <- helix(40)
  short <- ref
  short[, 22:40] <- NA
  family <- as_family(list(ref, short, short), c("ref", "short1", "short2"))
  expect_snapshot(fit_to_reference(family), error = TRUE)
})

test_that("bad arguments are errors", {
  family <- as_family(list(helix(20), helix(20)))
  expect_snapshot(fit_to_reference(list(ca = 1)), error = TRUE)
  expect_snapshot(fit_to_reference(family, reference = "nope"), error = TRUE)
  expect_snapshot(fit_to_reference(family, reference = 3), error = TRUE)
  expect_snapshot(fit_to_reference(family, min_shared = 3), error = TRUE)
  expect_snapshot(fit_to_reference(family, min_shared = 22.5), error = TRUE)
})
