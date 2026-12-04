# Precompute the recluster vignette
#
# The vignette runs long analyses and downloads data from the internet, so it is
# executed once on your computer instead of during the CRAN checks.
# This script runs all the code in recluster.Rmd.orig and writes recluster.Rmd
# (code, printed results and figures already included). CRAN only formats it.
#
# Run it again every time you change recluster.Rmd.orig or the package functions
# used in the vignette.
#
# Usage (from the package folder, with recluster 3.5 installed):
#   source("vignettes/precompute.R")

for (p in c("knitr", "rmarkdown", "betapart", "sf", "rnaturalearth", "rnaturalearthdata")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

old_wd <- setwd("vignettes")

# remove figures and objects from a previous run
unlink(list.files(pattern = "^fig-.*\\.png$"))

# knit in a clean environment, from a copy with the .Rmd extension
src <- "recluster_source.Rmd"
file.copy("recluster.Rmd.orig", src, overwrite = TRUE)
knitr::knit(src, output = "recluster.Rmd", envir = new.env())
unlink(src)

# preview (needs pandoc: run inside RStudio, or see ?rmarkdown::pandoc_available)
if (rmarkdown::pandoc_available()) {
  rmarkdown::render("recluster.Rmd", output_dir = tempdir(), quiet = TRUE)
  browseURL(file.path(tempdir(), "recluster.html"))
} else {
  message("recluster.Rmd written. Pandoc not found: open the project in RStudio to preview it.")
}

setwd(old_wd)
