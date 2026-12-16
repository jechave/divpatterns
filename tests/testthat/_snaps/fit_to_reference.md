# a homolog sharing too few residues is left out, and the others are fitted as without it

    Code
      fit <- fit_to_reference(family)
    Message
      Left out 1 of 2 homologs, sharing fewer than 22 residues with the reference: short (21).

# it is an error when every homolog shares too few residues

    Code
      fit_to_reference(family)
    Condition
      Error:
      ! Every homolog shares fewer than 22 residues with the reference.

# bad arguments are errors

    Code
      fit_to_reference(list(ca = 1))
    Condition
      Error:
      ! `family` must come from `read_family()`.

---

    Code
      fit_to_reference(family, reference = "nope")
    Condition
      Error:
      ! `reference` must be one structure of the family, by position or identifier.

---

    Code
      fit_to_reference(family, reference = 3)
    Condition
      Error:
      ! `reference` must be one structure of the family, by position or identifier.

---

    Code
      fit_to_reference(family, min_shared = 3)
    Condition
      Error:
      ! `min_shared` must be a whole number, at least 4.

---

    Code
      fit_to_reference(family, min_shared = 22.5)
    Condition
      Error:
      ! `min_shared` must be a whole number, at least 4.

