# The screenshot of view_structures() in the vignette, vignettes/page-lrsd.png: the page of the example family, coloured
# by lrsd, at the reference's sites. Needs Google Chrome.
#
#   Rscript dev/vignette_screenshots.R [folder]       (from the package folder; folder defaults to vignettes)

devtools::load_all(quiet = TRUE)
chrome <- "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
args <- commandArgs(trailingOnly = TRUE)
out_dir <- normalizePath(if (length(args) == 1) args[1] else "vignettes")

folder <- "inst/extdata/fkbp"
alignment <- read_alignment(file.path(folder, "alignment.fasta"))
files <- data.frame(id = rownames(alignment), file = file.path(folder, paste0(rownames(alignment), ".pdb")))
structures <- read_structures(files, alignment)

dir <- tempfile("screenshots")
dir.create(dir)
page <- readLines(view_structures(structures, "1d6o_A", file.path(dir, "page.html"), title = "FKBP", open = FALSE), encoding = "UTF-8")
end <- max(which(page == "</body>"))
# choose the colours and the reference's columns by clicking the page's buttons, once it is drawn
click <- "<script>setTimeout(() => { for (const id of ['columns-sites', 'colour-lrsd']) document.getElementById(id).click(); }, 1000);</script>"
file <- file.path(dir, "lrsd.html")
writeLines(append(page, click, after = end - 1), file, useBytes = TRUE)
png <- file.path(out_dir, "page-lrsd.png")
system2(chrome, c(
  "--headless=new", paste0("--user-data-dir=", shQuote(file.path(dir, "profile"))), "--enable-unsafe-swiftshader",
  "--use-angle=swiftshader", "--hide-scrollbars", "--window-size=1400,860", "--virtual-time-budget=8000",
  paste0("--screenshot=", shQuote(png)), shQuote(paste0("file://", file))
), stdout = FALSE, stderr = FALSE)
if (!file.exists(png)) stop("no screenshot: ", png)
