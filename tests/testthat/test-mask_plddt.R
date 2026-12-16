# A family of Calpha traces with a pLDDT matrix (structures x columns), NA at gaps.
with_plddt <- function(coords, plddt, ids = paste0("s", seq_along(coords))) {
  family <- as_family(coords, ids = ids)
  family$n <- family$ca + 1
  family$c <- family$ca + 2
  family$o <- family$ca + 3
  family$properties <- list(plddt = plddt)
  family
}

test_that("residues below the cutoff lose all their coordinates; the others, and the residue at the cutoff, keep them", {
  ref <- helix(6)
  plddt <- rbind(c(90, 50, 70, 69.9, 95, 80), c(30, 99, 100, 71, 70, 10))
  family <- with_plddt(list(ref, ref + 1), plddt)
  masked <- mask_plddt(family, cutoff = 70)
  expect_equal(masked$masked, plddt < 70)
  for (atom in c("ca", "n", "c", "o")) {
    for (k in 1:2) {
      expect_true(all(is.na(masked[[atom]][k, , plddt[k, ] < 70])))
      expect_identical(masked[[atom]][k, , plddt[k, ] >= 70], family[[atom]][k, , plddt[k, ] >= 70])
    }
  }
  # identity, sequence and pLDDT are kept
  expect_identical(masked$resno, family$resno)
  expect_identical(masked$alignment, family$alignment)
  expect_identical(masked$properties, family$properties)
  expect_s3_class(masked, "divpatterns_family")
})

test_that("the cutoff defaults to 70 and can be set", {
  ref <- helix(4)
  plddt <- rbind(c(60, 69, 75, 85), c(90, 90, 90, 90))
  family <- with_plddt(list(ref, ref), plddt)
  expect_equal(mask_plddt(family)$masked[1, ], c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(mask_plddt(family, cutoff = 80)$masked[1, ], c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(mask_plddt(family, cutoff = 0)$masked, matrix(FALSE, 2, 4))
})

test_that("gaps stay gaps and are not counted as masked", {
  ref <- helix(5)
  gapped <- ref
  gapped[, 2] <- NA
  plddt <- rbind(c(90, 90, 90, 90, 90), c(10, NA, 10, 90, 90))
  masked <- mask_plddt(with_plddt(list(ref, gapped), plddt))
  expect_equal(masked$masked[2, ], c(TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_true(all(is.na(masked$ca[2, , 1:3])))
})

test_that("a structure without pLDDT is not masked; one with pLDDT at some residues only is an error", {
  ref <- helix(4)
  family <- with_plddt(list(ref, ref, ref), rbind(c(10, 10, 90, 90), rep(NA, 4), c(10, 90, 90, 90)))
  masked <- mask_plddt(family)
  expect_false(any(masked$masked[2, ]))
  expect_identical(masked$ca[2, , ], family$ca[2, , ])
  partial <- with_plddt(list(ref, ref), rbind(c(10, 10, 90, 90), c(90, NA, 90, 90)))
  expect_error(mask_plddt(partial), "pLDDT at some residues and not at others: s2")
})

test_that("the inputs are checked", {
  ref <- helix(4)
  family <- with_plddt(list(ref, ref), matrix(90, 2, 4))
  expect_error(mask_plddt(list()), "read_family")
  expect_error(mask_plddt(as_family(list(ref, ref))), "no property named `plddt`")
  expect_error(mask_plddt(family, cutoff = 101), "from 0 to 100")
  expect_error(mask_plddt(family, cutoff = c(70, 80)), "one number")
  expect_error(mask_plddt(family, cutoff = NA_real_), "one number")
})

test_that("masked coordinates do not touch the superposition", {
  # two versions of a homolog, rigid copies of the reference except residues 1-10, displaced in opposite directions;
  # with those residues masked, the fits are the same and exact on the others; without the mask, they differ
  ref <- helix(40)
  homolog <- function(shift) {
    h <- ref
    h[1, 1:10] <- h[1, 1:10] + shift
    rotation(0.3, 1.1, -0.7) %*% h + c(4, -2, 9)
  }
  plddt <- rbind(rep(90, 40), c(rep(40, 10), rep(90, 30)))
  a <- with_plddt(list(ref, homolog(1.5)), plddt)
  b <- with_plddt(list(ref, homolog(-1.5)), plddt)
  fit_a <- fit_to_reference(mask_plddt(a))
  fit_b <- fit_to_reference(mask_plddt(b))
  expect_equal(fit_a$family$ca[2, , 11:40], fit_b$family$ca[2, , 11:40], tolerance = 1e-10)
  expect_equal(fit_a$family$ca[2, , 11:40], ref[, 11:40], tolerance = 1e-10)
  unmasked_a <- fit_to_reference(a)
  unmasked_b <- fit_to_reference(b)
  expect_gt(max(abs(unmasked_a$family$ca[2, , 11:40] - unmasked_b$family$ca[2, , 11:40])), 1e-3)
})

test_that("in the profile, a masked reference residue has no value and a masked homolog residue is not present", {
  set.seed(21)
  tree <- ape::rcoal(8)
  base <- helix(30)
  coords <- lapply(seq_len(8), function(k) base + matrix(rnorm(90, sd = 0.3), 3))
  plddt <- matrix(90, 8, 30)
  plddt[1, 5] <- 50 # the reference (structure 1) at column 5
  plddt[3, 12] <- 50 # a homolog at column 12
  family <- with_plddt(coords, plddt, ids = tree$tip.label)
  p <- site_profile(fit_to_reference(mask_plddt(family)), tree = tree)
  expect_false(5 %in% p$profile$column)
  expect_equal(p$profile$n_structures[p$profile$column == 12], 7L)
  expect_equal(p$profile$n_structures[p$profile$column != 12], rep(8L, 28))
})
