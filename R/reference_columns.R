#' Keep only the reference's columns of an alignment
#'
#' Keeps the columns of the alignment where the reference has a residue, and
#' drops the others. The tree must be built from this alignment, with
#' [sequence_tree()] or with another program, so that it describes the same
#' sites as the contrasts and the profile: the reference's residues.
#'
#' The columns dropped are insertions of some homologs relative to the
#' reference. The superposition, the contrasts and the profile are all made at
#' the reference's residues, so those columns have no part in them, and they
#' have none in the tree either.
#'
#' [read_structures()] needs the whole alignment, with every residue of every
#' file in its column: give it the alignment from [read_alignment()], not this
#' one.
#'
#' @param alignment An alignment from [read_alignment()].
#' @param reference The reference, by its position in the alignment or by its
#'   identifier: the reference given to [superpose()].
#'
#' @return The alignment with only the columns where the reference has a
#'   residue, a matrix of letters like the one of [read_alignment()]. Every
#'   sequence is kept; one that has no residue in those columns is all gaps.
#'
#' @seealso [sequence_tree()], [site_contrasts()]
#' @export
#' @examples
#' file <- tempfile(fileext = ".fasta")
#' writeLines(c(">ref", "MKT--AYIAK", ">hom", "MKSGGAY-AK"), file)
#' alignment <- read_alignment(file)
#' reference_columns(alignment, reference = "ref")
#'
#' # to build the tree with another program, write it as FASTA
#' trimmed <- reference_columns(alignment, reference = "ref")
#' bio3d::write.fasta(ids = rownames(trimmed), seqs = trimmed, file = tempfile(fileext = ".fasta"))
reference_columns <- function(alignment, reference) {
  check_alignment(alignment)
  reference <- reference_id(reference, rownames(alignment))
  alignment[, alignment[reference, ] != "-", drop = FALSE]
}
