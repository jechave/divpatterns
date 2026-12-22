# Structures with Calpha traces with a pLDDT matrix (structures x columns), NA at gaps.
with_plddt <- function(coords, plddt, ids = paste0("s", seq_along(coords))) {
  structures <- as_structures(coords, ids = ids)
  structures$n <- structures$ca + 1
  structures$c <- structures$ca + 2
  structures$o <- structures$ca + 3
  structures$properties <- list(plddt = plddt)
  structures
}

test_that("residues below the cutoff lose all their coordinates; the others, and the residue at the cutoff, keep them", {
  ref <- helix(6)
  plddt <- rbind(c(90, 50, 70, 69.9, 95, 80), c(30, 99, 100, 71, 70, 10))
  structures <- with_plddt(list(ref, ref + 1), plddt)
  masked <- mask_plddt(structures, cutoff = 70)
  expect_equal(unname(masked$masked), plddt < 70)
  for (atom in c("ca", "n", "c", "o")) {
    for (k in 1:2) {
      expect_true(all(is.na(masked[[atom]][k, , plddt[k, ] < 70])))
      expect_identical(masked[[atom]][k, , plddt[k, ] >= 70], structures[[atom]][k, , plddt[k, ] >= 70])
    }
  }
  # identity, sequence and pLDDT are kept
  expect_identical(masked$resno, structures$resno)
  expect_identical(masked$resname, structures$resname)
  expect_identical(masked$properties, structures$properties)
  expect_s3_class(masked, "divpatterns_structures")
})

test_that("the cutoff defaults to 70 and can be set", {
  ref <- helix(4)
  plddt <- rbind(c(60, 69, 75, 85), c(90, 90, 90, 90))
  structures <- with_plddt(list(ref, ref), plddt)
  expect_equal(mask_plddt(structures)$masked[1, ], c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(mask_plddt(structures, cutoff = 80)$masked[1, ], c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(unname(mask_plddt(structures, cutoff = 0)$masked), matrix(FALSE, 2, 4))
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
  structures <- with_plddt(list(ref, ref, ref), rbind(c(10, 10, 90, 90), rep(NA, 4), c(10, 90, 90, 90)))
  masked <- mask_plddt(structures)
  expect_false(any(masked$masked[2, ]))
  expect_identical(masked$ca[2, , ], structures$ca[2, , ])
  partial <- with_plddt(list(ref, ref), rbind(c(10, 10, 90, 90), c(90, NA, 90, 90)))
  expect_error(mask_plddt(partial), "pLDDT at some residues and not at others: s2")
})

test_that("the inputs are checked", {
  ref <- helix(4)
  structures <- with_plddt(list(ref, ref), matrix(90, 2, 4))
  expect_error(mask_plddt(list()), "read_structures")
  expect_error(mask_plddt(as_structures(list(ref, ref))), "no property named `plddt`")
  expect_error(mask_plddt(structures, cutoff = 101), "from 0 to 100")
  expect_error(mask_plddt(structures, cutoff = c(70, 80)), "one number")
  expect_error(mask_plddt(structures, cutoff = NA_real_), "one number")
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
  a_masked <- superpose(mask_plddt(a), reference = 1)
  b_masked <- superpose(mask_plddt(b), reference = 1)
  expect_equal(a_masked$structures$ca[2, , 11:40], b_masked$structures$ca[2, , 11:40], tolerance = 1e-10)
  expect_equal(unname(a_masked$structures$ca[2, , 11:40]), ref[, 11:40], tolerance = 1e-10)
  unmasked_a <- superpose(a, reference = 1)
  unmasked_b <- superpose(b, reference = 1)
  expect_gt(max(abs(unmasked_a$structures$ca[2, , 11:40] - unmasked_b$structures$ca[2, , 11:40])), 1e-3)
})

test_that("in the profile, a masked residue is not present, of the reference as of a homolog", {
  set.seed(21)
  tree <- ape::rcoal(8)
  base <- helix(30)
  coords <- lapply(seq_len(8), function(k) base + matrix(rnorm(90, sd = 0.3), 3))
  plddt <- matrix(90, 8, 30)
  plddt[1, 5] <- 50 # the reference (structure 1) at column 5
  plddt[3, 12] <- 50 # a homolog at column 12
  structures <- with_plddt(coords, plddt, ids = tree$tip.label)
  superposition <- superpose(mask_plddt(structures), reference = 1)
  masked <- site_contrasts(superposition, tree)
  p <- site_profile(masked)
  expect_equal(p$column, 1:30)
  expect_equal(p$n_nodes[p$column == 5], 6L)
  expect_equal(p$n_nodes[p$column == 12], 6L)
  expect_equal(p$n_nodes[!(p$column %in% c(5, 12))], rep(7L, 28))
  # at column 5, the contrasts are those of the other seven structures, on the tree without the reference
  moved <- lapply(2:8, function(k) superposition$structures$ca[k, , ])
  others <- as_superposition(as_structures(moved, ids = tree$tip.label[-1]))
  expected <- site_contrasts(others, ape::drop.tip(tree, tree$tip.label[1]))
  expect_equal(sort(masked$sc[masked$column == 5]), sort(expected$sc[expected$column == 5]))
})

test_that("a single structure can be masked", {
  one <- mask_plddt(with_plddt(list(helix(3)), matrix(c(90, 20, 90), 1)))
  expect_equal(unname(one$masked), matrix(c(FALSE, TRUE, FALSE), 1))
})

test_that("masking again keeps what was masked before", {
  structures <- with_plddt(list(helix(4), helix(4)), rbind(c(40, 60, 90, 90), c(90, 90, 90, 90)))
  twice <- mask_plddt(mask_plddt(structures, 50), 70)
  once <- mask_plddt(structures, 70)
  expect_identical(twice, once)
})
