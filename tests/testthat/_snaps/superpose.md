# a homolog sharing too few residues is left out, and the others are fitted as without it

    Code
      x <- superpose(structures, reference = 1)
    Message
      Left out 1 of 2 homologs, sharing fewer than 22 residues with the reference: short (21).

# it is an error when every homolog shares too few residues

    Code
      superpose(structures, reference = 1)
    Condition
      Error:
      ! Every homolog shares fewer than 22 residues with the reference.

# bad arguments are errors

    Code
      superpose(list(ca = 1))
    Condition
      Error:
      ! `structures` must come from `read_structures()`.

---

    Code
      superpose(structures, reference = "nope")
    Condition
      Error:
      ! `reference` must be one protein of the alignment, by position or identifier.

---

    Code
      superpose(structures, reference = 3)
    Condition
      Error:
      ! `reference` must be one protein of the alignment, by position or identifier.

---

    Code
      superpose(structures, reference = 1, min_shared = 3)
    Condition
      Error:
      ! `min_shared` must be a whole number, at least 4.

---

    Code
      superpose(structures, reference = 1, min_shared = 22.5)
    Condition
      Error:
      ! `min_shared` must be a whole number, at least 4.

