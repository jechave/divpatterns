# files that do not match the alignment are errors

    Code
      read_structures(files$file, toy$alignment)
    Condition
      Error:
      ! `files` must be a data frame with columns `id` and `file`.

---

    Code
      read_structures(files[1:2, ], toy$alignment)
    Condition
      Error:
      ! `files` has no row for these sequences of the alignment: h2

---

    Code
      read_structures(rbind(files, files[2, ]), toy$alignment)
    Condition
      Error:
      ! `files` has more than one row for: h1

---

    Code
      read_structures(rbind(files, data.frame(id = "x", file = files$file[1])), toy$
        alignment)
    Condition
      Error:
      ! `files` has rows for ids that are not in the alignment: x

---

    Code
      read_structures(missing, toy$alignment)
    Condition
      Error:
      ! Files not found: no/such/file.pdb

---

    Code
      read_structures(swapped, toy$alignment)
    Condition
      Error:
      ! DIR/h2.pdb: its residues do not match sequence h1 of the alignment. File: MKTAYIAKQRQISFVKSHFSGGRQLEERLGLI. Alignment: MKTAYIAKQRFVKSHFSRQLEERLGLI.

# a file with two chains is an error

    Code
      read_structures(data.frame(id = "a", file = file), read_alignment(aln))
    Condition
      Error:
      ! DIR/two.pdb: the file must hold one chain.

# property tables that do not match the family are errors

    Code
      read_structures(toy$files, toy$alignment, good[, c("id", "resno", "plddt")])
    Condition
      Error:
      ! `properties` must be a data frame with columns `id`, `resno` and `insert`, and one column per property.

---

    Code
      read_structures(toy$files, toy$alignment, good[, c("id", "resno", "insert")])
    Condition
      Error:
      ! `properties` has no property columns.

---

    Code
      read_structures(toy$files, toy$alignment, transform(good, plddt = as.character(
        plddt)))
    Condition
      Error:
      ! Property `plddt` must be numeric.

---

    Code
      read_structures(toy$files, toy$alignment, transform(good, plddt = NA_real_))
    Condition
      Error:
      ! Property `plddt` has no values.

---

    Code
      read_structures(toy$files, toy$alignment, transform(good, resno = c(1, 2.5, 3)))
    Condition
      Error:
      ! `resno` in `properties` must be whole numbers.

---

    Code
      read_structures(toy$files, toy$alignment, rbind(good, good[2, ]))
    Condition
      Error:
      ! `properties` has more than one row for: ref 2

---

    Code
      read_structures(toy$files, toy$alignment, rbind(good, data.frame(id = c("h1",
        "x"), resno = c(28, 1), insert = NA, plddt = 1)))
    Condition
      Error:
      ! `properties` has rows for residues that are not in the structures: h1 28, x 1

