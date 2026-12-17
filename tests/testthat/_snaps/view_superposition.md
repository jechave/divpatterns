# bad arguments are errors

    Code
      view_superposition(list(), open = FALSE)
    Condition
      Error:
      ! `superposition` must come from `superpose()`.

---

    Code
      view_superposition(x, title = c("a", "b"), open = FALSE)
    Condition
      Error:
      ! `title` must be one string.

