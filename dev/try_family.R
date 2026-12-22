# Try the divpatterns package on one family: one page for each of the three sets in dev/data (built by
# dev/prepare/02_prepare.R). In each folder, alignment.fasta has the reference as its first sequence, and each
# sequence's structure is in <id>.pdb; the table `files` says so to read_structures(). The two sets of AlphaFold
# models also have their pLDDT in properties.csv (written by dev/prepare/03_plddt.R).
#
# Install the package first (R CMD INSTALL . in the package folder), then run this from the package folder,
# line by line or with source(). The pages are written to temporary files and opened in the browser.

library(divpatterns)

family <- "362"

## Crystals ------------------------------------------------------------------------------------------------

folder <- file.path("dev/data/crystals", family)
alignment <- read_alignment(file.path(folder, "alignment.fasta"))
ids <- rownames(alignment)
files <- data.frame(id = ids, file = file.path(folder, paste0(ids, ".pdb")))
crystals <- read_structures(files, alignment)
view_structures(crystals, reference = 1, title = paste("Family", family, "- crystals"))

## Models of the crystals ------------------------------------------------------------------------------------

folder <- file.path("dev/data/crystal_models", family)
alignment <- read_alignment(file.path(folder, "alignment.fasta"))
ids <- rownames(alignment)
files <- data.frame(id = ids, file = file.path(folder, paste0(ids, ".pdb")))
plddt <- read.csv(file.path(folder, "properties.csv"), colClasses = c(insert = "character"))
crystal_models <- read_structures(files, alignment, plddt)
view_structures(crystal_models, reference = 1, title = paste("Family", family, "- models of the crystals"))

## UniProt models --------------------------------------------------------------------------------------------

folder <- file.path("dev/data/uniprot_models", family)
alignment <- read_alignment(file.path(folder, "alignment.fasta"))
ids <- rownames(alignment)
files <- data.frame(id = ids, file = file.path(folder, paste0(ids, ".pdb")))
plddt <- read.csv(file.path(folder, "properties.csv"), colClasses = c(insert = "character"))
uniprot_models <- read_structures(files, alignment, plddt)
view_structures(uniprot_models, reference = 1, title = paste("Family", family, "- UniProt models"))
