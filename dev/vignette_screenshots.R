# The two screenshots of view_superposition() in the vignette: vignettes/page-lrsd.png and vignettes/page-plddt.png.
# The page of the example family, without a mask, coloured by lrsd and by pLDDT. Needs Google Chrome.
#
#   Rscript dev/vignette_screenshots.R        (from the package folder)

devtools::load_all(quiet = TRUE)
chrome <- "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

folder <- "inst/extdata/fkbp"
alignment <- read_alignment(file.path(folder, "alignment.fasta"))
files <- data.frame(id = rownames(alignment), file = file.path(folder, paste0(rownames(alignment), ".pdb")))
plddt <- do.call(rbind, lapply(seq_len(nrow(files)), function(i) {
  atoms <- bio3d::read.pdb(files$file[i])$atom
  ca <- atoms[atoms$elety == "CA", ]
  data.frame(id = files$id[i], resno = ca$resno, insert = ca$insert, plddt = ca$b)
}))
superposition <- superpose(read_structures(files, alignment, plddt))

dir <- tempfile("screenshots")
dir.create(dir)
page <- readLines(view_superposition(superposition, file.path(dir, "page.html"), title = "FKBP", open = FALSE), encoding = "UTF-8")
end <- max(which(page == "</body>"))
for (measure in c("lrsd", "plddt")) {
  # choose the colours and the reference's columns by clicking the page's buttons, once it is drawn
  click <- sprintf("<script>setTimeout(() => { for (const id of ['columns-sites', 'colour-%s']) document.getElementById(id).click(); }, 1000);</script>", measure)
  file <- file.path(dir, paste0(measure, ".html"))
  writeLines(append(page, click, after = end - 1), file, useBytes = TRUE)
  png <- file.path(normalizePath("vignettes"), paste0("page-", measure, ".png"))
  system2(chrome, c(
    "--headless=new", paste0("--user-data-dir=", shQuote(file.path(dir, "profile"))), "--enable-unsafe-swiftshader",
    "--use-angle=swiftshader", "--hide-scrollbars", "--window-size=1400,860", "--virtual-time-budget=8000",
    paste0("--screenshot=", shQuote(png)), shQuote(paste0("file://", file))
  ), stdout = FALSE, stderr = FALSE)
  if (!file.exists(png)) stop("no screenshot: ", png)
}
