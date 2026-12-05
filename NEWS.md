# recluster 3.6

## Breaking changes

* `biodecrypt()`: `buffer` is now expressed in **kilometres** (default `90`, i.e. 90 km).
  In previous versions (up to 3.5) it was expressed in metres (default `90000`): divide old values by 1000.
  The defaults of `biodecrypt.cross()` (`90`) and `biodecrypt.wrap()` (`0`-`160`) are now
  consistent with this unit.
* `biodecrypt()`: `mindist` is returned in km, `areas` and `intersections` in km^2
  (see the new `units` element of the output).
* `recluster.boot()` now uses the `method` argument for the bootstrap trees
  (previously it was ignored and `"average"` was always used).

## New features

* The `biodecrypt` family now uses 'sf' for all spatial operations; new argument `crs_area`
  in `biodecrypt()` to compute areas and overlaps in a chosen (e.g. equal-area) projection.
* `recluster.cons()` gains a `seed` argument for reproducible random re-orderings.

## Deprecations

* `recluster.dist()` is deprecated: dissimilarity matrices should be computed with the
  'betapart' package (or `vegan::designdist()` for custom indices). It still works but
  issues a warning; `?recluster.dist` lists the equivalent of each index.
* In `recluster.cons()`, `recluster.boot()`, `recluster.multi()`, `recluster.node.strength()`
  and `recluster.region()` the `dist` argument now accepts a function returning a `dist`
  object, e.g. `dist = function(x) betapart::beta.pair(x)$beta.sim`. Giving the index as a
  character string still works but is deprecated. The default (Simpson) gives no warning.

## Bug fixes

* `biodecrypt()` no longer fails when a taxon has fewer than `minimum` records or when no
  alpha hull can be built (convex hull fallback).
* `biodecrypt()` handles duplicated records explicitly and returns the attribution of every
  input record (`id2_all`, `id2_internal_all`, `kept`).
* `biodecrypt.cross()` no longer misaligns records (or fails) when the data contain
  duplicated records.
* `biodecrypt()`: initial `alpha` values larger than 20 are accepted; empty hulls (e.g.
  outside `polygon`) give a warning; input checks added; warnings are no longer
  suppressed globally.
* `biodecrypt()`: the `table` element is now a data frame, so that coordinates remain numeric
  when `id` is character (previously `biodecrypt.plot()` could fail in this case).
* `recluster.region()` now works with a `dist` object as input, and `members` is permuted
  together with the rows.
* `recluster.line()` returned a wrong intercept `q` for `type = "maxd"` and `type = "points"`
  (`-m*x1 - y1` instead of `y1 - m*x1`). With the default `centre = TRUE` of
  `recluster.rotate()` the error had no effect on the rotated coordinates.
* `recluster.test.dist()` no longer fails when no plot is open: plotting is now optional
  through the new argument `plot` (default `FALSE`). The permuted ratios are returned in
  the new element `permutations`.
* `recluster.boot()` with `boot < 5` and `recluster.node.strength()` with `levels < 5` no
  longer fail.

## Dependencies

* 'lwgeom' and 'units' added to Imports (geodesic distances and areas in `biodecrypt()`).
* 'sp' removed from Imports (no longer used).
* 'betapart' added to Suggests.
* Unused import of `picante::phylosor` removed.

## Documentation

* New vignette, "Analysing beta-diversity patterns and cryptic taxa with recluster"
  (`vignette("recluster")`), based on the README.
* Help pages of the `biodecrypt` family updated with units; help pages and examples
  updated to use 'betapart'; README updated.
