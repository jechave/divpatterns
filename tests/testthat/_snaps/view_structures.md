# bad arguments are errors

    Code
      view_structures(list(), "ref", open = FALSE)
    Condition
      Error:
      ! `structures` must come from `read_structures()`.

---

    Code
      view_structures(structures, "ref", title = c("a", "b"), open = FALSE)
    Condition
      Error:
      ! `title` must be one string.

---

    Code
      view_structures(structures, "nobody", open = FALSE)
    Condition
      Error:
      ! `reference` must be one protein of the alignment, by position or identifier.

