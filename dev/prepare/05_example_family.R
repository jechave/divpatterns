# Write the example family of the vignette, inst/extdata/fkbp: human FKBP12 (UniProt P62942, M-CSA entry 362) and 20
# homologs, AlphaFold DB models, from dev/data/uniprot_models/362 (built by 02_prepare.R).
#
#   alignment.fasta   the alignment, as it is
#   <id>.pdb          each model, with the backbone atoms only (N, CA, C and O), to keep the package small. Their lines
#                     are not changed, so the B-factor column still has the pLDDT.
#
# inst/extdata/fkbp/README.md, written by hand, says where the data come from.
#
#   Rscript dev/prepare/05_example_family.R        (from the package folder)

from <- "dev/data/uniprot_models/362"
to <- "inst/extdata/fkbp"
dir.create(to, recursive = TRUE, showWarnings = FALSE)

if (!file.copy(file.path(from, "alignment.fasta"), file.path(to, "alignment.fasta"), overwrite = TRUE)) stop("alignment not copied")
for (file in list.files(from, "[.]pdb$")) {
  lines <- readLines(file.path(from, file))
  atom <- startsWith(lines, "ATOM")
  backbone <- trimws(substr(lines, 13, 16)) %in% c("N", "CA", "C", "O")
  title <- grepl("^(HEADER|TITLE|DBREF)", lines)
  writeLines(c(lines[title], lines[atom & backbone], "TER", "END"), file.path(to, file))
}

# the package must read from here the same as from the original files
devtools::load_all(quiet = TRUE)
read_from <- function(folder) {
  alignment <- read_alignment(file.path(folder, "alignment.fasta"))
  structures <- read_structures(data.frame(id = rownames(alignment), file = file.path(folder, paste0(rownames(alignment), ".pdb"))), alignment)
  structures$file <- NULL
  structures
}
stopifnot(identical(read_from(to), read_from(from)))
cat(length(list.files(to, "pdb$")), "models,", round(sum(file.size(list.files(to, full.names = TRUE))) / 1e6, 2), "MB\n")
