biodecrypt <- function(mat, id, alpha = NULL, ratio = 2.5, buffer = 90,
                       polygon = NULL, checkdist = TRUE, minimum = 7,
                       plot = FALSE, map = NULL, xlim = NULL, ylim = NULL,
                       main = NULL, crs_area = NULL) {

  # buffer, distances (mindist) are expressed in kilometres; areas in km^2

  if (!requireNamespace("lwgeom", quietly = TRUE)) {
    stop("Package 'lwgeom' is required by biodecrypt to compute geodesic ",
         "distances and areas. Please install it.")
  }

  quiet <- function(expr) suppressWarnings(suppressMessages(expr))

  # ---- input checks ---------------------------------------------------------
  mat <- as.matrix(mat)
  if (ncol(mat) != 2) {
    stop("mat must have two columns: longitude and latitude (decimal degrees).")
  }
  if (nrow(mat) != length(id)) {
    stop("mat and id must refer to the same number of records.")
  }
  storage.mode(mat) <- "double"
  if (anyNA(mat)) stop("mat contains missing coordinates.")
  if (!is.numeric(buffer) || length(buffer) != 1 || is.na(buffer) || buffer < 0) {
    stop("buffer must be a single non-negative number (kilometres).")
  }
  if (!is.numeric(ratio) || length(ratio) != 1 || is.na(ratio) || ratio <= 0) {
    stop("ratio must be a single positive number.")
  }

  res <- list()
  res$type <- "sep"

  old_s2 <- sf::sf_use_s2()
  quiet(sf::sf_use_s2(FALSE))
  on.exit(quiet(sf::sf_use_s2(old_s2)), add = TRUE)

  colnames(mat) <- c("Long", "Lat")

  # ---- duplicated records (same coordinates and same id) ---------------------
  n_input <- nrow(mat)
  key <- paste(mat[, 1], mat[, 2], id, sep = "_")
  kept <- which(!duplicated(key))
  map_to_kept <- match(key, key[kept])   # input row -> row in deduplicated data

  mat <- mat[kept, , drop = FALSE]
  id <- id[kept]

  # ---- taxa coding -----------------------------------------------------------
  unknown <- is.na(id) | id == 0 | id == "0"
  taxa_ids <- sort(unique(id[!unknown]))
  taxa <- length(taxa_ids)

  if (taxa < 1) stop("No known taxa in id.")

  id_internal <- rep(0, length(id))
  for (j in seq_along(taxa_ids)) {
    id_internal[!unknown & id == taxa_ids[j]] <- j
  }
  names(taxa_ids) <- seq_along(taxa_ids)

  if (is.null(alpha)) alpha <- rep(10, taxa)
  if (length(alpha) == 1) alpha <- rep(alpha, taxa)
  if (length(alpha) != taxa) {
    stop("alpha must have length 1 or the same number of known taxa.")
  }

  matpunti <- sf::st_as_sf(as.data.frame(mat), coords = c("Long", "Lat"), crs = 4326)
  crs_ref <- sf::st_crs(matpunti)

  if (!is.null(polygon)) {
    polygon <- quiet(sf::st_make_valid(sf::st_transform(polygon, crs_ref)))
  }

  if (is.null(xlim)) xlim <- range(mat[, 1])
  if (is.null(ylim)) ylim <- range(mat[, 2])

  if (plot) {
    plot(cbind(xlim, ylim), type = "n", main = main, xlab = "", ylab = "")
    if (!is.null(map)) plot(sf::st_geometry(map), add = TRUE)
  }

  convex_hull <- function(pts) {
    h <- quiet(sf::st_convex_hull(sf::st_union(pts)))
    .recluster_clean_geom(h, crs_ref = crs_ref)
  }

  n_geom <- function(x) length(sf::st_geometry(x))

  distances <- matrix(Inf, nrow(mat), taxa)   # km
  vectab <- matrix(0, nrow(mat), taxa + 1)
  hulls <- vector("list", taxa)
  hullpl <- vector("list", taxa)
  areas <- rep(NA_real_, taxa)               # km^2
  alphaused <- rep(NA_real_, taxa)

  # ---- hulls for each known taxon ---------------------------------------------
  for (spec in seq_len(taxa)) {

    taxsp <- which(id_internal == spec)
    hullas <- matpunti[taxsp, ]
    hull <- NULL
    hullspat <- NULL

    if (length(taxsp) >= minimum) {

      hullasp <- unique(mat[taxsp, , drop = FALSE])

      for (increasea in seq(alpha[spec], max(alpha[spec], 20), by = 1)) {

        hulltry <- try({
          hull_tmp <- alphahull::ahull(hullasp, alpha = increasea)
          hull_sf <- sf::st_as_sf(ah2sf(hull_tmp))
          sf::st_crs(hull_sf) <- crs_ref
          hull_sf <- .recluster_clean_geom(hull_sf, crs_ref = crs_ref)
          if (n_geom(hull_sf) == 0) stop("empty alpha hull")
          list(hull = hull_tmp, hullspat = hull_sf)
        }, silent = TRUE)

        if (!inherits(hulltry, "try-error")) {
          hull <- hulltry$hull
          hullspat <- hulltry$hullspat
          alphaused[spec] <- increasea
          break
        }
      }
    }

    # fewer than 'minimum' records, or no valid alpha hull: convex hull
    if (is.null(hullspat)) {
      hullspat <- convex_hull(hullas)
      hull <- hullspat
      alphaused[spec] <- NA
    }

    if (!is.null(polygon)) {
      hullspat <- quiet(sf::st_intersection(hullspat, polygon))
      hullspat <- .recluster_clean_geom(hullspat, crs_ref = crs_ref)
    }

    hulls[[spec]] <- hullspat
    hullpl[[spec]] <- hull

    if (n_geom(hullspat) == 0) {
      warning("The hull of taxon ", taxa_ids[spec],
              " is empty (e.g. it falls outside 'polygon'); ",
              "its records cannot be used to attribute unknown records.")
      areas[spec] <- 0
      next
    }

    if (plot) {
      plot(sf::st_geometry(hullspat), add = TRUE)
      plot(sf::st_geometry(hullas), add = TRUE, pch = 1, cex = 0.5)
    }

    areas[spec] <- .recluster_area_safe(hullspat, crs_ref = crs_ref, crs_area = crs_area)

    pointin <- unique(unlist(quiet(sf::st_contains(hullspat, matpunti))))
    if (length(pointin) > 0) vectab[pointin, spec] <- 1

    dist_matrix <- quiet(sf::st_distance(matpunti, hullspat))
    dist_matrix <- units::drop_units(units::set_units(dist_matrix, "km"))
    distances[, spec] <- apply(dist_matrix, 1, min)
  }

  vectab[, ncol(vectab)] <- rowSums(vectab[, seq_len(taxa), drop = FALSE])

  # ---- attribution of unknown records ------------------------------------------
  id2_internal <- id_internal

  uncertain2 <- which(vectab[, ncol(vectab)] == 0 & id_internal == 0)
  inside <- which(vectab[, ncol(vectab)] == 1 & id_internal == 0)

  # outside every hull: nearest hull, if the second one is far enough
  for (k in seq_along(uncertain2)) {
    d <- distances[uncertain2[k], ]
    ord <- order(d)
    od <- d[ord]
    if (length(od) > 1 && is.finite(od[1]) &&
        od[2] > buffer && (od[2] / od[1]) > ratio) {
      id2_internal[uncertain2[k]] <- ord[1]
    }
  }

  # inside exactly one hull: attributed if the other hulls are beyond buffer
  for (k in seq_along(inside)) {
    attr_sp <- which(vectab[inside[k], seq_len(taxa)] == 1)
    other <- distances[inside[k], -attr_sp]
    if (length(other) > 0 && min(other) > buffer) {
      id2_internal[inside[k]] <- attr_sp
    }
  }

  # the nearest identified record must belong to the attributed taxon
  if (checkdist) {
    check <- which(id2_internal > 0 & id_internal == 0)
    known <- which(id_internal > 0)
    use <- id_internal[known]
    for (ch in check) {
      d1 <- quiet(sf::st_distance(matpunti[ch, ], matpunti[known, ]))
      if (id2_internal[ch] != use[which.min(d1)]) id2_internal[ch] <- 0
    }
  }

  # ---- overlap among hulls ------------------------------------------------------
  intersect <- matrix(NA_real_, taxa, taxa)   # km^2
  sympatry <- matrix(NA_real_, taxa, taxa)
  mindist <- matrix(NA_real_, taxa, taxa)     # km

  if (taxa > 1) {
    for (k in 1:(taxa - 1)) {
      for (c in (k + 1):taxa) {

        if (n_geom(hulls[[k]]) == 0 || n_geom(hulls[[c]]) == 0) next

        inter_area <- .recluster_intersection_area_safe(
          hulls[[k]], hulls[[c]], crs_ref = crs_ref, crs_area = crs_area
        )
        intersect[k, c] <- intersect[c, k] <- inter_area

        denom <- areas[c] + areas[k] - inter_area
        sympatry[k, c] <- if (is.na(denom) || denom <= 0) NA else inter_area / denom
        sympatry[c, k] <- sympatry[k, c]

        dh <- quiet(sf::st_distance(hulls[[k]], hulls[[c]]))
        dh <- units::drop_units(units::set_units(dh, "km"))
        min_dist <- suppressWarnings(min(dh, na.rm = TRUE))
        if (is.infinite(min_dist)) min_dist <- NA
        mindist[k, c] <- mindist[c, k] <- min_dist
      }
    }
  }

  lab <- as.character(taxa_ids)
  dimnames(intersect) <- dimnames(sympatry) <- dimnames(mindist) <- list(lab, lab)
  diag(mindist) <- 0
  names(areas) <- names(alphaused) <- names(hulls) <- names(hullpl) <- lab

  # ---- back to the user's id coding ------------------------------------------------
  to_user_ids <- function(internal) {
    out <- rep(NA, length(internal))
    out[internal == 0] <- if (is.character(id)) "0" else 0
    out[internal > 0] <- as.character(taxa_ids[internal[internal > 0]])
    if (!is.character(id)) out <- suppressWarnings(as.numeric(out))
    out
  }
  id2 <- to_user_ids(id2_internal)

  if (plot) {
    plot(sf::st_geometry(matpunti), add = TRUE,
         col = as.numeric(as.factor(id2)), cex = 0.5)
  }

  n_unknown <- sum(id_internal == 0)

  res$areas <- areas
  res$intersections <- intersect
  res$sympatry <- sympatry
  res$mindist <- mindist
  res$NUR <- if (n_unknown > 0) sum(id2_internal == 0) / n_unknown * 100 else NA
  res$table <- cbind(mat, id2 = id2, id = id)
  res$hulls <- hulls
  res$hullpl <- hullpl
  res$alphaused <- alphaused
  res$taxa_ids <- taxa_ids
  res$crs_area <- crs_area
  res$table_internal <- cbind(mat, id2_internal = id2_internal, id_internal = id_internal)
  # attribution for every input record, duplicates included (same order as input)
  res$kept <- kept
  res$id2_all <- id2[map_to_kept]
  res$id2_internal_all <- id2_internal[map_to_kept]
  res$units <- c(buffer = "km", mindist = "km", areas = "km^2", intersections = "km^2")
  return(res)
}
