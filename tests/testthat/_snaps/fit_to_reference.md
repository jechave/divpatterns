# homologs sharing too few residues with the reference are an error

    Code
      fit_to_reference(family)
    Condition
      Error:
      ! short shares 21 residues with the reference; at least 22 are needed.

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

