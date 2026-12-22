test_that("the profile is the mean of lrsc at each residue, with its variance and standard error", {
  contrasts <- data.frame(
    column = c(3, 3, 3, 7, 7, 9), resno = c(1, 1, 1, 2, 2, 2), insert = c(NA, NA, NA, NA, NA, "A"),
    node = c(4, 5, 6, 4, 5, NA), lrsc = c(1, 2, 6, -1, 1, NA)
  )
  contrasts$sc <- exp(2 * contrasts$lrsc)
  profile <- site_profile(contrasts)
  expect_equal(profile, data.frame(
    column = c(3, 7, 9), resno = c(1, 2, 2), insert = c(NA, NA, "A"), n_nodes = c(3L, 2L, 0L),
    mlrsc = c(3, 0, NA), var_lrsc = c(7, 2, NA), se = c(sqrt(7 / 3), 1, NA)
  ))
})

test_that("under Brownian motion, the profile follows log(sigma) with the chi-squared constants", {
  set.seed(11)
  tree <- ape::rcoal(150)
  sigma <- exp(seq(-1.5, 1.5, length.out = 12))
  profile <- site_profile(site_contrasts(as_superposition(as_structures(brownian(tree, sigma), ids = tree$tip.label)), tree))
  # lrsc = log(sigma) + log(sqrt(chi-squared, 3 df)): mean (digamma(3/2) + log(2)) / 2, variance trigamma(3/2) / 4
  offset <- profile$mlrsc - log(sigma)
  expect_lt(abs(mean(offset) - (digamma(1.5) + log(2)) / 2), 0.04)
  expect_lt(abs(unname(coef(lm(profile$mlrsc ~ log(sigma)))[2]) - 1), 0.05)
  expect_lt(abs(mean(profile$var_lrsc) - trigamma(1.5) / 4), 0.03)
})

test_that("rotating a homolog's input does not change the profile", {
  set.seed(16)
  tree <- ape::rcoal(8)
  coords <- lapply(brownian(tree, rep(0.5, 30)), function(m) m + helix(30))
  rotated <- coords
  rotated[[3]] <- rotation(0.9, 0.4, -1.7) %*% coords[[3]] + c(20, 0, -5)
  profile_of <- function(coords) site_profile(site_contrasts(superpose(as_structures(coords, ids = tree$tip.label), reference = 1), tree))
  expect_equal(profile_of(rotated), profile_of(coords), tolerance = 1e-8)
})

test_that("the whole pipeline runs from files to the profile", {
  dir <- withr::local_tempdir()
  set.seed(20)
  sequences <- c(
    a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLI", b = "MKTAYIAKQRQISFVKTHFSRQLDERLGLV",
    c = "MRSAFLAKNRNISFVRSHYSKNLEERVGMI", d = "MRSAFLAKNRQITFVRSHYSKQLEDRVGMI"
  )
  files <- data.frame(id = names(sequences), file = file.path(dir, paste0(names(sequences), ".pdb")))
  for (k in 1:4) write_pdb(files$file[k], helix(30) + rnorm(90, sd = 0.3), sequences[[k]])
  fasta <- file.path(dir, "family.fasta")
  writeLines(paste0(">", names(sequences), "\n", sequences), fasta)

  alignment <- read_alignment(fasta)
  tree <- sequence_tree(reference_columns(alignment, "a"), "a")
  structures <- read_structures(files, alignment)
  superposition <- superpose(structures, reference = "a")
  contrasts <- site_contrasts(superposition, tree)
  profile <- site_profile(contrasts)
  expect_equal(nrow(contrasts), 30 * 3)
  expect_equal(profile$resno, 1:30)
  expect_true(all(is.finite(profile$mlrsc)))
})

test_that("the input is checked", {
  expect_error(site_profile(data.frame(column = 1)), "site_contrasts")
  expect_error(site_profile(list()), "site_contrasts")
})
