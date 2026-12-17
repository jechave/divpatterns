# The US-align fixture of tests/testthat/test-superpose.R: four pairs of Calpha traces from
# dev/data/uniprot_big (AlphaFold DB models, CC-BY 4.0), each structure against structure 1 of its family (the
# M-CSA reference), and the fit and TM-score US-align gives them. Only the shared residues are kept, in alignment
# order, so that column i of one corresponds to column i of the other.
#
#   164 AF-M1LEF4-F1      the greedy core search ended at 17 residues; the TM fit puts 112 within 1.2 A
#   693 AF-G3SZ39-F1      the greedy core search ended at 18 residues; the TM fit puts 113 within 1.2 A
#   257 AF-A0A3A8SQG9-F1  an ordinary pair
#   164 AF-L8YAL9-F1      a pair whose fit changes (by up to 0.7 A) if the refits select residues within d0_search + 0.5
#                         instead of d0_search + 1; the other three do not tell these apart
#
# US-align (version 20261019, commit 23f14ffc of github.com/pylelab/USalign) is run as
#   USalign mobile.pdb fixed.pdb -TMscore 1 -m matrix.txt -outfmt 2
# on Calpha-only PDB files numbered 1..L, so residues with the same number correspond. The matrix moves mobile
# onto fixed: x' = t + U x. TM-score: normalised by the length of fixed, the number of shared residues.
# Writes tests/testthat/fixtures/usalign_pairs.rds: a list of pairs, each list(family, id, fixed, mobile, rotation,
# translation, tm).
#
#   Rscript dev/usalign_fixture.R

suppressMessages(devtools::load_all(quiet = TRUE))

pairs <- data.frame(family = c("164", "693", "257", "164"), id = c("AF-M1LEF4-F1", "AF-G3SZ39-F1", "AF-A0A3A8SQG9-F1", "AF-L8YAL9-F1"))

write_ca <- function(xyz, path) {
  lines <- sprintf("ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00  0.00           C", seq_len(ncol(xyz)),
                   seq_len(ncol(xyz)), xyz[1, ], xyz[2, ], xyz[3, ])
  writeLines(c(lines, "END"), path)
}

dir <- tempfile("usalign")
dir.create(dir)
out <- list()
for (j in seq_len(nrow(pairs))) {
  folder <- file.path("dev/data/uniprot_big", pairs$family[j])
  aln <- bio3d::read.fasta(file.path(folder, "alignment.fasta"))
  ids <- c(aln$id[1], pairs$id[j])
  # the two rows of the alignment, without the columns where both have a gap
  ali <- aln$ali[match(ids, aln$id), ]
  ali <- ali[, colSums(ali != "-") > 0]
  alignment_file <- file.path(dir, "pair.fasta")
  bio3d::write.fasta(ids = ids, seqs = ali, file = alignment_file)
  fam <- read_structures(data.frame(id = ids, file = file.path(folder, paste0(ids, ".pdb"))), read_alignment(alignment_file))
  shared <- which(!is.na(fam$ca[1, 1, ]) & !is.na(fam$ca[2, 1, ]))
  fixed <- unname(fam$ca[1, , shared])
  mobile <- unname(fam$ca[2, , shared])

  write_ca(fixed, file.path(dir, "fixed.pdb"))
  write_ca(mobile, file.path(dir, "mobile.pdb"))
  # the PDB files must hold exactly these coordinates
  stopifnot(max(abs(fixed - round(fixed, 3))) < 1e-9, max(abs(mobile - round(mobile, 3))) < 1e-9)
  matrix_file <- file.path(dir, "matrix.txt")
  result <- system2("USalign", c(file.path(dir, "mobile.pdb"), file.path(dir, "fixed.pdb"), "-TMscore", "1", "-m",
                                 matrix_file, "-outfmt", "2"), stdout = TRUE)
  table <- read.delim(text = result, check.names = FALSE)
  if (nrow(table) != 1 || table$Lali != length(shared) || table$L1 != length(shared) || table$L2 != length(shared)) {
    stop(pairs$id[j], ": US-align did not align the ", length(shared), " shared residues one to one")
  }
  rows <- grep("^ *[012] +-?[0-9]", readLines(matrix_file), value = TRUE)
  if (length(rows) != 3) stop(pairs$id[j], ": the matrix file has ", length(rows), " rows, not 3")
  m <- do.call(rbind, lapply(strsplit(trimws(rows), " +"), as.numeric))
  out[[j]] <- list(family = pairs$family[j], id = pairs$id[j], fixed = fixed, mobile = mobile,
                   rotation = m[, 3:5], translation = m[, 2], tm = table$TM2)
  cat(sprintf("%s %s: %d shared residues, TM-score %s\n", pairs$family[j], pairs$id[j], length(shared), table$TM2))
}
saveRDS(out, "tests/testthat/fixtures/usalign_pairs.rds")
