#' Mask residues of low pLDDT
#'
#' Removes the coordinates of residues whose pLDDT is below a cutoff, so that
#' they count neither in the superposition nor in the contrasts and the
#' profile. It must be used before [superpose()]:
#' [read_structures()] -> `mask_plddt()` -> [superpose()]. The buttons
#' *Highlight pLDDT below* of [view_structures()] show which residues a cutoff
#' would remove.
#'
#' A masked residue keeps its place in the alignment, its residue number and
#' its name; its Calpha, N, C and O coordinates become `NA`, so every function
#' treats it like a residue without coordinates. The alignment is not
#' changed, so the tree of [sequence_tree()] is the same with or without the
#' mask.
#'
#' The reference is masked like any other structure. A residue of the
#' reference below the cutoff does not count in the superposition, but its site
#' keeps its contrasts, from the other structures, as any site does where some
#' structure is masked.
#'
#' A structure without any pLDDT value (an experimental structure among
#' models) is not masked. A structure with pLDDT values at some residues and
#' not at others is an error, as is the lack of a `plddt` property.
#'
#' Masking before the superposition, not after, keeps coordinates judged
#' unreliable from setting the rotation.
#'
#' @param structures Structures from [read_structures()], read with a property
#'   named `plddt`.
#' @param cutoff Residues with a pLDDT below `cutoff` are masked; a residue at
#'   the cutoff is kept. A number from 0 to 100.
#'
#' @return The structures, with the coordinates of the masked residues set to
#'   `NA`, and one more element, `masked`: a logical matrix with one row per
#'   structure and one column per alignment column, `TRUE` where a residue was
#'   masked.
#'
#' @seealso [read_structures()], [superpose()], [view_structures()]
#' @export
#' @examples
#' \dontrun{
#' structures <- read_structures(files, alignment, properties = plddt_table)
#' structures <- mask_plddt(structures, cutoff = 70)
#' superposition <- superpose(structures, reference = "1abc_A")
#' }
mask_plddt <- function(structures, cutoff = 70) {
  if (!inherits(structures, "divpatterns_structures")) {
    stop("`structures` must come from `read_structures()`.", call. = FALSE)
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || is.na(cutoff) || cutoff < 0 || cutoff > 100) {
    stop("`cutoff` must be one number from 0 to 100.", call. = FALSE)
  }
  plddt <- structures$properties$plddt
  if (is.null(plddt)) {
    stop("The structures have no property named `plddt`; give one to `read_structures()`.", call. = FALSE)
  }

  present <- matrix(!is.na(structures$ca[, "x", ]), nrow = length(structures$id))
  with_plddt <- rowSums(!is.na(plddt) & present) > 0
  partial <- with_plddt & rowSums(is.na(plddt) & present) > 0
  if (any(partial)) {
    stop(
      "These structures have a pLDDT at some residues and not at others: ",
      paste(utils::head(structures$id[partial], 5), collapse = ", "), ".",
      call. = FALSE
    )
  }

  masked <- present & !is.na(plddt) & plddt < cutoff
  for (atom in c("ca", "n", "c", "o")) {
    for (j in 1:3) {
      xyz <- structures[[atom]][, j, ]
      xyz[masked] <- NA
      structures[[atom]][, j, ] <- xyz
    }
  }
  # if the structures were masked before, with another cutoff, those residues are still masked
  structures$masked <- if (is.null(structures$masked)) masked else masked | structures$masked
  structures
}
