## Resubmission / update

This is an update of recluster (3.4 -> 3.5). Main changes are listed in NEWS.md:
bug fixes in `biodecrypt()`, `biodecrypt.cross()`, `recluster.region()` and
`recluster.boot()`, the unit of the `buffer` argument of `biodecrypt()` now in km,
and `recluster.dist()` deprecated in favour of the 'betapart' package.

## Test environments

* local: <OS>, R <version>: R CMD check --as-cran
* win-builder (R-release and R-devel)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

<to be filled in, e.g. with revdepcheck or tools::package_dependencies(reverse = TRUE)>
