#' Mask residues of low pLDDT
#'
#' Removes the coordinates of residues whose pLDDT is below a cutoff, so that
#' they count neither in the superposition nor in the profile. It is meant to
#' be used before [fit_to_reference()]:
#' `read_family()` -> `mask_plddt()` -> `fit_to_reference()` ->
#' [site_profile()].
#'
#' A masked residue keeps its place in the alignment, its residue number and
#' its name; its Calpha, N, C and O coordinates become `NA`, so every function
#' treats it like a residue without coordinates. The sequences are not
#' changed, so the default tree of [site_profile()] is the same with or without
#' the mask.
#'
#' The reference is masked like any other structure: a residue of the
#' reference below the cutoff has no value in the profile.
#'
#' A structure without any pLDDT value (an experimental structure in a mixed
#' family) is not masked. A structure with pLDDT values at some residues and
#' not at others is an error, as is a family without a `plddt` property.
#'
#' Masking before the superposition, not after, keeps coordinates judged
#' unreliable from setting the rotation.
#'
#' @param family A family from [read_family()], read with a property named
#'   `plddt`.
#' @param cutoff Residues with a pLDDT below `cutoff` are masked; a residue at
#'   the cutoff is kept. A number from 0 to 100.
#'
#' @return The family, of class `divpatterns_family`, with the coordinates of
#'   the masked residues set to `NA`, and one more element, `masked`: a logical
#'   matrix with one row per structure and one column per alignment column,
#'   `TRUE` where a residue was masked.
#'
#' @seealso [read_family()], [fit_to_reference()], [site_profile()]
#' @export
#' @examples
#' \dontrun{
#' family <- read_family("family.fasta", files, properties = plddt_table)
#' fit <- fit_to_reference(mask_plddt(family, cutoff = 70), reference = "1abc_A")
#' profile <- site_profile(fit)
#' }
mask_plddt <- function(family, cutoff = 70) {
  if (!inherits(family, "divpatterns_family")) {
    stop("`family` must come from `read_family()`.", call. = FALSE)
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || is.na(cutoff) || cutoff < 0 || cutoff > 100) {
    stop("`cutoff` must be one number from 0 to 100.", call. = FALSE)
  }
  plddt <- family$properties$plddt
  if (is.null(plddt)) {
    stop("The family has no property named `plddt`; give one to `read_family()`.", call. = FALSE)
  }

  present <- !is.na(family$ca[, 1, , drop = FALSE])[, 1, ]
  present <- matrix(present, nrow = length(family$id))
  with_plddt <- rowSums(!is.na(plddt) & present) > 0
  partial <- with_plddt & rowSums(is.na(plddt) & present) > 0
  if (any(partial)) {
    stop(
      "These structures have a pLDDT at some residues and not at others: ",
      paste(utils::head(family$id[partial], 5), collapse = ", "), ".",
      call. = FALSE
    )
  }

  masked <- present & !is.na(plddt) & plddt < cutoff
  for (atom in c("ca", "n", "c", "o")) {
    for (j in 1:3) {
      xyz <- family[[atom]][, j, ]
      xyz[masked] <- NA
      family[[atom]][, j, ] <- xyz
    }
  }
  family$masked <- masked
  family
}
