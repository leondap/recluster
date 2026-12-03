.recluster_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Valid, polygonal, non-empty geometries; works on both sf and sfc objects
.recluster_clean_geom <- function(x, crs_ref) {

  x <- .recluster_quiet(sf::st_make_valid(x))
  sf::st_crs(x) <- crs_ref

  gt <- unique(as.character(sf::st_geometry_type(x)))
  if (any(gt == "GEOMETRYCOLLECTION")) {
    x <- .recluster_quiet(sf::st_collection_extract(x, "POLYGON"))
  }

  empty <- sf::st_is_empty(x)
  if (inherits(x, "sf")) x[!empty, ] else x[!empty]
}


# Area in km^2
.recluster_area_safe <- function(x, crs_ref, crs_area = NULL) {

  x <- .recluster_clean_geom(x, crs_ref = crs_ref)
  if (length(sf::st_geometry(x)) == 0) return(0)

  if (!is.null(crs_area)) x <- sf::st_transform(x, crs_area)

  x <- .recluster_quiet(sf::st_union(sf::st_make_valid(x)))
  a <- .recluster_quiet(sf::st_area(x))
  sum(units::drop_units(units::set_units(a, "km^2")))
}


# Area of the intersection in km^2
.recluster_intersection_area_safe <- function(x, y, crs_ref, crs_area = NULL) {

  x <- .recluster_clean_geom(x, crs_ref = crs_ref)
  y <- .recluster_clean_geom(y, crs_ref = crs_ref)
  if (length(sf::st_geometry(x)) == 0 || length(sf::st_geometry(y)) == 0) return(0)

  if (!is.null(crs_area)) {
    x <- sf::st_transform(x, crs_area)
    y <- sf::st_transform(y, crs_area)
  }

  x <- .recluster_quiet(sf::st_union(sf::st_make_valid(x)))
  y <- .recluster_quiet(sf::st_union(sf::st_make_valid(y)))

  z <- try(.recluster_quiet(sf::st_intersection(x, y)), silent = TRUE)
  if (inherits(z, "try-error") || is.null(z) || all(sf::st_is_empty(z))) return(0)

  z <- .recluster_quiet(sf::st_make_valid(z))
  gt <- unique(as.character(sf::st_geometry_type(z)))
  if (any(gt == "GEOMETRYCOLLECTION")) {
    z <- .recluster_quiet(sf::st_collection_extract(z, "POLYGON"))
  }
  z <- z[!sf::st_is_empty(z)]
  if (length(z) == 0) return(0)

  a <- .recluster_quiet(sf::st_area(sf::st_union(z)))
  sum(units::drop_units(units::set_units(a, "km^2")))
}
