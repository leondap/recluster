## Update

This is an update of recluster (3.5 -> 3.6). Main changes (see NEWS.md):

* the `biodecrypt` family now relies on 'sf' (with 'lwgeom' and 'units' for geodesic
  distances and areas); 'sp' is no longer used;
* bug fixes in `biodecrypt()`, `biodecrypt.cross()`, `recluster.region()`,
  `recluster.boot()`, `recluster.line()` and `recluster.test.dist()`;
* the `buffer` argument of `biodecrypt()` is now expressed in km;
* `recluster.dist()` is deprecated in favour of the 'betapart' package;
* a new vignette.

The vignette is precomputed (its source is excluded via .Rbuildignore), because it
downloads data and runs long analyses; building it on CRAN takes a few seconds.

## Test environments

* local Windows 11 x64, R 4.4.1: R CMD check --as-cran
* win-builder: R-release (4.6.2) and R-devel

## R CMD check results

0 errors | 0 warnings | 1 note (local only)

* checking for future file timestamps ... NOTE
  unable to verify current time

  This NOTE appears only on my local machine (time server not reachable) and is not
  related to the package. It does not appear on win-builder.

## Reverse dependencies

There are currently no reverse dependencies.
