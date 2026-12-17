#' View a superposition in the browser
#'
#' Writes an interactive page to look at superposed structures and find odd
#' ones. A matrix of the distance from each homolog to the reference (homologs
#' by alignment columns) is linked to the 3D superposition and to the alignment
#' of the chains shown: pointing at a cell marks that residue in 3D, and
#' clicking a row shows or hides that homolog. Under the matrix, a plot shows
#' the values of each homolog shown as a line.
#'
#' The page is one file with its data and the 3Dmol.js library inside, so it
#' works offline and can be sent as it is.
#'
#' @section What is coloured:
#' The matrix, the 3D view and the plot show one of these, where `d` is the
#' distance from a homolog's Calpha to the reference's:
#' - **lrsd**: `log(d)`. A homolog that is far everywhere is badly superposed,
#'   has another conformation, or has diverged much.
#' - **lrsd per substitution**: `log(d / sqrt(n))`, where `n` is the number of
#'   substitutions per site between the two sequences, estimated as
#'   `-log(identity)`. It shows the homologs that are far for how much their
#'   sequence has diverged. A homolog whose sequence is identical to the
#'   reference, or has no identical residue, has no value. When `n` is very
#'   small, small differences between coordinates give large values.
#' - **nlrsd**: `lrsd` minus the homolog's mean `lrsd`. It shows the segments
#'   that are odd for that homolog.
#' - **pLDDT**, if the structures have a property named `plddt`, in the colours
#'   of the AlphaFold database.
#'
#' For one homolog, the first three differ only by a constant. Their colours are
#' the viridis scale, from a quarter (dark purple) to 4 times (yellow) 1
#' Angstrom, 1 Angstrom per square root of `n`, or the homolog's own mean. These
#' values compare a homolog with the reference. They are not the contrasts of
#' [site_contrasts()], which compare the two sides of a node of the tree.
#'
#' @section Residues and homologs that do not count:
#' They are shown, to see why they do not count:
#' - The residues masked by [mask_plddt()] are orange. So is a homolog's residue
#'   where the reference's is masked.
#' - The homologs left out by [superpose()] are the last rows, in light orange.
#'   Their place in 3D is only for display (see `all_coordinates` in
#'   [superpose()]).
#'
#' If the structures have a property named `plddt`, the buttons *Highlight pLDDT
#' below* show in orange, as well, the residues that [mask_plddt()] would remove
#' with that cutoff. They do not change the superposition.
#'
#' Orange residues have no value in the plot. When colouring by pLDDT, no
#' residue is orange.
#'
#' @section Rows and columns:
#' The columns of the matrix are the whole alignment, or the reference sites:
#' the columns where the reference has a residue, numbered as the reference's
#' residues. The rows are ordered by average-linkage clustering on the
#' root-mean-square difference of their `lrsd`, saturated as the colours are
#' (distances below 0.001 Angstrom count as 0.001). Two homologs that share
#' fewer than 10 sites are treated as if they were as different as possible.
#'
#' The values of every property given to [read_structures()] are shown when
#' pointing at a residue. Cartoons need N, C and O atoms; chains without them are
#' drawn as Calpha traces.
#'
#' @param superposition A superposition from [superpose()].
#' @param file Path of the HTML file to write. By default, a temporary file.
#' @param title Title of the page.
#' @param open Whether to open the page in the browser.
#'
#' @return The path of the file, invisibly.
#' @seealso [superpose()], [mask_plddt()]
#' @export
#' @examples
#' \dontrun{
#' superposition <- superpose(structures, reference = "1abc_A")
#' view_superposition(superposition, title = "My family")
#' }
view_superposition <- function(superposition, file = NULL, title = "Superposition", open = interactive()) {
  if (!inherits(superposition, "divpatterns_superposition")) {
    stop("`superposition` must come from `superpose()`.", call. = FALSE)
  }
  if (!is.character(title) || length(title) != 1) {
    stop("`title` must be one string.", call. = FALSE)
  }
  if (is.null(file)) file <- tempfile("superposition-", fileext = ".html")

  json <- jsonlite::toJSON(page_data(superposition), na = "null", null = "null", digits = NA)
  # "</" in the data would end the script element that holds it; "<\/" is the same text in JSON
  json <- gsub("</", "<\\/", json, fixed = TRUE)

  viewer_dir <- system.file("viewer", package = "divpatterns", mustWork = TRUE)
  page <- readLines(file.path(viewer_dir, "template.html"), encoding = "UTF-8", warn = FALSE)
  library_code <- readLines(file.path(viewer_dir, "3Dmol-min.js"), encoding = "UTF-8", warn = FALSE)

  # the template has a line "__DATA__" for the data, a line "__3DMOL__" for the library, and "__TITLE__"
  if (sum(page == "__DATA__") != 1 || sum(page == "__3DMOL__") != 1) {
    stop("The page template is broken.", call. = FALSE)
  }
  if (any(grepl("</script", library_code, ignore.case = TRUE))) {
    stop("3Dmol-min.js cannot be placed inside the page.", call. = FALSE)
  }
  page[page == "__DATA__"] <- json
  page[page == "__3DMOL__"] <- paste(library_code, collapse = "\n")
  page <- gsub("__TITLE__", html_escape(title), page, fixed = TRUE)

  con <- file(file, open = "w", encoding = "UTF-8")
  writeLines(page, con, useBytes = TRUE)
  close(con)
  if (open) utils::browseURL(normalizePath(file))
  invisible(file)
}

# Everything the page shows, as a list to be written in JSON. Positions in the page's arrays start at 0.
page_data <- function(superposition) {
  structures <- superposition$structures
  atoms <- superposition$all_coordinates # with the masked residues and the homologs left out
  ids <- structures$id
  ref <- match(superposition$reference, ids)
  n_structures <- length(ids)
  n_columns <- ncol(structures$resno)
  left_out <- superposition$left_out
  cap <- log(4) # colours saturate at 4 times and a quarter of 1 Angstrom

  # the sequences, as in the alignment: one letter per residue, "-" at gaps
  letters <- matrix("-", n_structures, n_columns)
  residues <- !is.na(structures$resname)
  letters[residues] <- bio3d::aa321(structures$resname[residues])

  # lrsd where it counts, at the reference sites: one row per homolog superposed. Distances below 0.001 Angstrom, the
  # precision of coordinates in PDB files, count as 0.001, so that the log is finite.
  superposed <- setdiff(ids, c(superposition$reference, left_out$id))
  site_columns <- which(!is.na(structures$resno[ref, ]))
  lrsd <- 0.5 * log(pmax(superposition$d2[superposed, site_columns, drop = FALSE], 1e-6))
  order <- c(superposed[cluster_order(lrsd, cap)], left_out$id)

  page_structures <- list()
  for (k in seq_len(n_structures)) {
    id <- ids[k]
    residue_columns <- which(!is.na(structures$resno[k, ]))
    s <- list(
      id = jsonlite::unbox(id),
      letter = letters[k, ],
      resno = structures$resno[k, ],
      insert = structures$insert[k, ],
      resname = structures$resname[k, ],
      ca = coordinates_by_residue(atoms$ca[k, , ], residue_columns),
      n = coordinates_by_residue(atoms$n[k, , ], residue_columns),
      c = coordinates_by_residue(atoms$c[k, , ], residue_columns),
      o = coordinates_by_residue(atoms$o[k, , ], residue_columns),
      masked = if (is.null(structures$masked)) integer() else which(structures$masked[k, ]) - 1, # the columns masked
      properties = lapply(structures$properties, function(values) values[k, ])
    )
    if (k != ref) {
      both <- letters[ref, ] != "-" & letters[k, ] != "-"
      identity <- mean(letters[ref, both] == letters[k, both]) # NaN if the two share no column
      s$aligned <- jsonlite::unbox(sum(both))
      s$identity <- jsonlite::unbox(if (is.nan(identity)) NA else round(identity, 3))
      s$left_out <- jsonlite::unbox(id %in% left_out$id)
      if (id %in% left_out$id) {
        s$shared <- jsonlite::unbox(left_out$shared[left_out$id == id])
        s$distance <- rep(NA_real_, n_columns)
      } else {
        s$shared <- jsonlite::unbox(sum(!is.na(superposition$d2[k, ])))
        s$tm <- jsonlite::unbox(round(superposition$tm[[k]], 3))
        s$mean_lrsd <- jsonlite::unbox(round(mean(lrsd[id, ], na.rm = TRUE), 4))
        # substitutions per site; none (null) if the sequences are identical or have nothing in common
        s$substitutions <- jsonlite::unbox(if (identity %in% c(0, 1)) NA else round(-log(identity), 5))
        # also at the masked residues, which do not count
        s$distance <- round(sqrt(colSums((atoms$ca[k, , ] - atoms$ca[ref, , ])^2)), 3)
      }
    }
    page_structures[[k]] <- s
  }

  list(
    cap = jsonlite::unbox(cap),
    colours = substr(viridisLite::viridis(256), 1, 7), # the colour scale from -cap to cap, as #rrggbb
    n_columns = jsonlite::unbox(n_columns),
    reference = jsonlite::unbox(ref - 1),
    order = match(order, ids) - 1, # the homologs left out are the last
    min_shared = jsonlite::unbox(superposition$min_shared),
    properties = as.character(names(structures$properties)), # the names of the residue properties
    structures = page_structures
  )
}

# The coordinates of the residues of one structure, from a 3 x columns matrix: one row (x, y, z) per residue, in the order of
# their columns, NA where a residue lacks the atom. `residues` are the columns where the structure has a residue.
coordinates_by_residue <- function(xyz, residues) {
  unname(round(t(xyz[, residues, drop = FALSE]), 3))
}

# Order of the rows of `lrsd` (homologs x reference sites): average-linkage clustering on the root-mean-square difference of
# two rows, over the sites both have, with values saturated at +-cap. Two rows with fewer than 10 sites in common get the
# largest difference possible, 2 * cap. Within each merge, the branch with the lower mean lrsd comes first.
cluster_order <- function(lrsd, cap) {
  if (nrow(lrsd) == 1) {
    return(1)
  }
  x <- pmax(pmin(lrsd, cap), -cap)
  present <- ifelse(is.na(x), 0, 1)
  x[is.na(x)] <- 0
  # for rows i and j, over the sites both have: sum (xi - xj)^2 = sum xi^2 + sum xj^2 - 2 sum xi xj
  n_common <- present %*% t(present)
  squares <- x^2 %*% t(present)
  sums <- squares + t(squares) - 2 * x %*% t(x)
  distance <- sqrt(pmax(sums, 0) / n_common)
  distance[n_common < 10] <- 2 * cap
  tree <- stats::as.dendrogram(stats::hclust(stats::as.dist(distance), method = "average"))
  tree <- stats::reorder(tree, wts = rowMeans(lrsd, na.rm = TRUE), agglo.FUN = mean)
  stats::order.dendrogram(tree)
}

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub("\"", "&quot;", x, fixed = TRUE)
}
