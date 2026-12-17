# Build dev/data/uniprot_big from Mathilde's package of AlphaFold models (data-raw/Families_Uniprot_AFDB_Mathilde,
# prepared 2026-11-26; see its LISEZMOI.txt). These are the same M-CSA families and references as uniprot_models,
# but with many more proteins: the representatives of her Foldseek TM-score >= 0.99 clustering. Only the six
# families of up to 1,100 proteins are built: 164, 908, 258, 693, 2 and 257. Families 362, 252 and 394 (6,900 to
# 19,800 proteins) are left out.
#
# For each family, dev/data/uniprot_big/<family>/ holds:
#
#   alignment.fasta     her alignment (<family>.fasta.ali, MUSCLE). Her reference (is_reference = yes in
#                       <family>.tsv) is moved to the first row, and the ids lose the -model_v6 suffix
#                       (e.g. AF-P61823-F1).
#   <id>.pdb            her AlphaFold DB v6 model (cif/<id>-model_v6.cif.gz) in PDB format: one chain with all its
#                       atoms, and the pLDDT in the B-factor column
#   properties.csv      the pLDDT of each residue (the B-factor of its Calpha), with columns id, resno, insert and
#                       plddt, as 03_plddt.R writes it for the other sets of models
#   mathilde_hits.tsv   her <family>.tsv, unchanged: all mmseqs hits, with one column per filter. keep = True marks
#                       the proteins of the family.
#
# Checks, for every family:
#   - the proteins with keep = True in her table are exactly those of her alignment, her fasta and her CIF files,
#     and the table names exactly one reference among them
#   - the aligned sequences, without gaps, are her fasta sequences
#   - read_structures() reads the new folder, which checks that each aligned sequence is the sequence of the residues
#     in its file
#   - every model that 01_download.R also downloaded from the AlphaFold DB (data-raw/downloads/afdb) has the same
#     atoms as that file: the same order, names, residues, coordinates, occupancies and B-factors
# A family that fails a check is reported and left out.
#
#   Rscript dev/prepare/04_prepare_uniprot_big.R        (from the package folder)

devtools::load_all(quiet = TRUE)
library(parallel)

source_dir <- "data-raw/Families_Uniprot_AFDB_Mathilde"
afdb_dir <- "data-raw/downloads/afdb"
out_dir <- "dev/data/uniprot_big"
families <- c("164", "908", "258", "693", "2", "257")

# the atoms of one AlphaFold model, read from her gzipped mmCIF file. bio3d's mmCIF reader warns that it is a beta
# version; the comparison with the downloaded PDB files is what tells whether the models were read right.
read_model <- function(file) {
  tmp <- tempfile(fileext = ".cif")
  con <- gzfile(file)
  writeLines(readLines(con), tmp)
  close(con)
  utils::capture.output(model <- suppressWarnings(bio3d::read.cif(tmp, verbose = FALSE)))
  unlink(tmp)
  model
}

read_pdb <- function(file) {
  utils::capture.output(structure <- bio3d::read.pdb(file, verbose = FALSE))
  structure
}

one_family <- function(family) {
  folder <- file.path(out_dir, family)
  unlink(folder, recursive = TRUE)
  dir.create(folder, recursive = TRUE)
  from <- file.path(source_dir, family)

  # her table, alignment, fasta and models must name the same proteins, with one reference among them
  hits <- read.delim(file.path(from, paste0(family, ".tsv")), colClasses = "character")
  kept <- hits$target[hits$keep == "True"]
  reference <- hits$target[hits$is_reference == "yes"]
  if (length(reference) != 1 || !(reference %in% kept)) stop("family ", family, ": not exactly one reference among the kept proteins")
  alignment <- bio3d::read.fasta(file.path(from, paste0(family, ".fasta.ali")), rm.dup = FALSE)
  fasta <- bio3d::read.fasta(file.path(from, paste0(family, ".fasta")), rm.dup = FALSE)
  model_files <- list.files(file.path(from, "cif"), "[.]cif[.]gz$")
  ids <- sub("-model_v6$", "", alignment$id)
  fasta_ids <- sub("-model_v6$", "", fasta$id)
  model_ids <- sub("-model_v6[.]cif[.]gz$", "", model_files)
  if (anyDuplicated(ids) || length(ids) != length(kept) || !setequal(ids, kept)) stop("family ", family, ": the alignment is not the kept proteins")
  if (!setequal(fasta_ids, kept) || length(fasta_ids) != length(kept)) stop("family ", family, ": the fasta is not the kept proteins")
  if (!setequal(model_ids, kept) || length(model_ids) != length(kept)) stop("family ", family, ": the CIF files are not the kept proteins")
  ungapped <- function(ali) apply(ali, 1, function(s) paste(s[s != "-"], collapse = ""))
  if (!identical(unname(ungapped(alignment$ali)), unname(ungapped(fasta$ali)[match(ids, fasta_ids)]))) {
    stop("family ", family, ": the aligned sequences are not the fasta sequences")
  }

  # the alignment, reference first
  rows <- c(which(ids == reference), which(ids != reference))
  ids <- ids[rows]
  bio3d::write.fasta(ids = ids, seqs = alignment$ali[rows, , drop = FALSE], file = file.path(folder, "alignment.fasta"))

  # the models in PDB format, and their pLDDT as read back from the written files
  files <- file.path(folder, paste0(ids, ".pdb"))
  plddt <- list()
  for (i in seq_along(ids)) {
    model <- read_model(file.path(from, "cif", paste0(ids[i], "-model_v6.cif.gz")))
    bio3d::write.pdb(model, file = files[i])
    ca <- read_pdb(files[i])$atom
    ca <- ca[ca$elety == "CA" & ca$type == "ATOM", ]
    if (anyNA(ca$b) || any(ca$b < 0 | ca$b > 100)) stop(ids[i], ": B-factor column is not a pLDDT (values outside 0-100)")
    plddt[[i]] <- data.frame(id = ids[i], resno = ca$resno, insert = ifelse(is.na(ca$insert), "", ca$insert), plddt = ca$b)
  }
  properties <- do.call(rbind, plddt)
  utils::write.csv(properties, file.path(folder, "properties.csv"), row.names = FALSE)
  if (!file.copy(file.path(from, paste0(family, ".tsv")), file.path(folder, "mathilde_hits.tsv"))) stop("family ", family, ": could not copy its table")

  # read back as the explorations read it
  properties <- utils::read.csv(file.path(folder, "properties.csv"), colClasses = c(insert = "character"))
  fam <- read_structures(data.frame(id = ids, file = files), read_alignment(file.path(folder, "alignment.fasta")), properties)
  if (anyNA(fam$properties$plddt[!is.na(fam$ca[, 1, ])])) stop("family ", family, ": a residue without pLDDT")

  # against the PDB files downloaded from the AlphaFold DB, where there is one
  downloaded <- list.files(afdb_dir, "^AF-.*-model_v6[.]pdb$")
  downloaded_ids <- sub("-model_v6[.]pdb$", "", downloaded)
  both <- intersect(ids, downloaded_ids)
  parts <- c("type", "eleno", "elety", "alt", "resid", "chain", "resno", "insert", "x", "y", "z", "o", "b")
  for (id in both) {
    new <- read_pdb(file.path(folder, paste0(id, ".pdb")))$atom
    old <- read_pdb(file.path(afdb_dir, downloaded[downloaded_ids == id]))$atom
    if (nrow(new) != nrow(old)) stop(id, ": not the same number of atoms as the downloaded model")
    for (part in parts) {
      if (!identical(new[[part]], old[[part]])) stop(id, ": ", part, " differs from the downloaded model")
    }
  }
  data.frame(family = family, structures = length(ids), columns = ncol(fam$resno), reference = ids[1],
             reference_residues = sum(!is.na(fam$ca[1, 1, ])), compared_with_download = length(both),
             megabytes = round(sum(file.size(list.files(folder, full.names = TRUE))) / 1e6, 1))
}

start <- Sys.time()
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
results <- mclapply(families, function(f) tryCatch(one_family(f), error = function(e) e), mc.cores = min(detectCores(), length(families)),
                    mc.preschedule = FALSE)
failed <- vapply(results, inherits, TRUE, what = "error")
for (i in which(failed)) unlink(file.path(out_dir, families[i]), recursive = TRUE)
if (any(!failed)) print(do.call(rbind, results[!failed]), row.names = FALSE)
cat("wall", format(Sys.time() - start), "\n")
if (any(failed)) {
  cat("\nleft out:\n")
  for (i in which(failed)) cat(families[i], ":", conditionMessage(results[[i]]), "\n")
  quit(status = 1)
}
