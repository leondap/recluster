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

# remove figures from a previous run
unlink(list.files(pattern = "^fig-.*\\.png$"))

knitr::knit("recluster.Rmd.orig", output = "recluster.Rmd")

# quick preview of the result
rmarkdown::render("recluster.Rmd", output_dir = tempdir(), quiet = TRUE)
browseURL(file.path(tempdir(), "recluster.html"))

setwd(old_wd)
