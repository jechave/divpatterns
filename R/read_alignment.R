#' Read a sequence alignment
#'
#' Reads the aligned sequences of a family of homologous proteins from a FASTA
#' file.
#'
#' @param file Path to a FASTA alignment. No two sequences can have the same
#'   identifier.
#'
#' @return A matrix of letters, with one row per sequence, named by its
#'   identifier, and one column per alignment column. Residues are upper-case
#'   letters and gaps are `"-"`.
#'
#' @seealso [read_structures()], [sequence_tree()]
#' @export
#' @examples
#' file <- tempfile(fileext = ".fasta")
#' writeLines(c(">1abc_A", "MKTAYIAK", ">2def_B", "MKS--IAK"), file)
#' alignment <- read_alignment(file)
#' dim(alignment)
#' alignment["2def_B", ]
read_alignment <- function(file) {
  fasta <- bio3d::read.fasta(file, rm.dup = FALSE) # bio3d would drop a repeated name; it is an error below
  repeated <- unique(fasta$id[duplicated(fasta$id)])
  if (length(repeated) > 0) {
    stop("The alignment has more than one sequence named: ", paste(repeated, collapse = ", "), call. = FALSE)
  }
  alignment <- toupper(unname(fasta$ali))
  rownames(alignment) <- fasta$id
  alignment
}

# An alignment as read_alignment() gives it: a matrix of letters whose rows are named, each by a different identifier.
check_alignment <- function(alignment) {
  ids <- rownames(alignment)
  if (!is.matrix(alignment) || !is.character(alignment) || is.null(ids) || anyDuplicated(ids)) {
    stop("`alignment` must come from `read_alignment()`.", call. = FALSE)
  }
}

# The identifier of the reference, given by its identifier or by its position among `ids`.
reference_id <- function(reference, ids) {
  if (is.character(reference)) reference <- match(reference, ids)
  if (length(reference) != 1 || is.na(reference) || !(reference %in% seq_along(ids))) {
    stop("`reference` must be one protein of the alignment, by position or identifier.", call. = FALSE)
  }
  ids[reference]
}
