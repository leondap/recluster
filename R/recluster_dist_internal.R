# Internal (non-deprecated) dissimilarity machinery.
# recluster.dist() and the character form of the 'dist' argument are deprecated:
# users should pass a function returning a 'dist' object, e.g.
#   dist = function(x) betapart::beta.pair(x)$beta.sim


# Old recluster.dist() body, kept for backward compatibility ------------------
.recluster_dist_index <- function(mat, phylo = NULL, dist = "simpson") {

  mat <- as.matrix(mat)
  if (!is.numeric(mat)) stop("ERROR: not numeric matrix")
  if (any(rowSums(mat) == 0)) stop("ERROR: empty site(s) in matrix")

  options <- c("simpson", "sorensen", "nestedness", "beta3", "richness", "jaccard",
               "jturnover", "jnestedness", "phylosor", "phylosort", "phylosorpd",
               "unifrac", "unifract", "unifracpd")

  if (is.na(pmatch(dist[1], options))) {
    res <- vegan::designdist(mat, method = dist, terms = "binary")
    attr(res, "dist") <- dist
    return(res)
  }

  dist <- match.arg(dist, options)

  binary <- function(formula) vegan::designdist(mat, method = formula, terms = "binary")

  res <- switch(dist,
    simpson     = binary("(pmin(A,B)-J)/(pmin(A,B))"),
    beta3       = binary("2*((pmin(A,B)-J)/(A+B-J))"),
    jaccard     = binary("(A+B-2*J)/(A+B-J)"),
    jturnover   = binary("2*(pmin(A,B)-J)/(J+2*(pmin(A,B)-J))"),
    jnestedness = binary("(((pmax(A,B)-J)-(pmin(A,B)-J))/(A+B-J))*(J/(J+2*(pmin(A,B)-J)))"),
    sorensen    = binary("(A+B-2*J)/(A+B)"),
    richness    = binary("(abs((A-J)-(B-J)))/(A+B-J)"),
    nestedness  = binary("(abs(A-B)/(A+B))*(J/pmin(A,B))"),
    phylosor    = phylosor(mat, phylo),
    phylosort   = phylosort(mat, phylo),
    phylosorpd  = phylosorpd(mat, phylo),
    unifrac     = unifrac(mat, phylo),
    unifract    = unifract(mat, phylo),
    unifracpd   = unifracpd(mat, phylo)
  )
  attr(res, "dist") <- dist
  res
}


# Suggested replacement for each old index name ---------------------------------
.recluster_dist_replacement <- function(dist) {

  repl <- c(
    simpson     = "function(x) betapart::beta.pair(x)$beta.sim",
    sorensen    = "function(x) betapart::beta.pair(x)$beta.sor",
    nestedness  = "function(x) betapart::beta.pair(x)$beta.sne",
    jaccard     = "function(x) betapart::beta.pair(x, index.family = \"jaccard\")$beta.jac",
    jturnover   = "function(x) betapart::beta.pair(x, index.family = \"jaccard\")$beta.jtu",
    jnestedness = "function(x) betapart::beta.pair(x, index.family = \"jaccard\")$beta.jne",
    phylosor    = "function(x, phylo) betapart::phylo.beta.pair(x, phylo)$phylo.beta.sor",
    phylosort   = "function(x, phylo) betapart::phylo.beta.pair(x, phylo)$phylo.beta.sim",
    phylosorpd  = "function(x, phylo) betapart::phylo.beta.pair(x, phylo)$phylo.beta.sne",
    unifrac     = "function(x, phylo) betapart::phylo.beta.pair(x, phylo, index.family = \"jaccard\")$phylo.beta.jac",
    unifract    = "function(x, phylo) betapart::phylo.beta.pair(x, phylo, index.family = \"jaccard\")$phylo.beta.jtu",
    unifracpd   = "function(x, phylo) betapart::phylo.beta.pair(x, phylo, index.family = \"jaccard\")$phylo.beta.jne",
    beta3       = "function(x) vegan::designdist(x, \"2*((pmin(A,B)-J)/(A+B-J))\", terms = \"binary\")",
    richness    = "function(x) vegan::designdist(x, \"(abs((A-J)-(B-J)))/(A+B-J)\", terms = \"binary\")"
  )

  options <- names(repl)
  m <- pmatch(dist[1], options)
  if (is.na(m)) {
    return(paste0("function(x) vegan::designdist(x, \"", dist[1], "\", terms = \"binary\")"))
  }
  repl[[options[m]]]
}


.recluster_dist_deprecation_msg <- function(dist, what) {
  paste0(
    what, " is deprecated and will be removed in a future version of recluster.\n",
    "Pass a function returning a 'dist' object to the 'dist' argument instead, for example:\n",
    "  dist = ", .recluster_dist_replacement(dist), "\n",
    "(the 'betapart' package must be installed to use betapart indices)."
  )
}


# Turn the 'dist' argument into a function of the site x species matrix ----------
# - a function is used as it is; if it has a 'phylo' argument, 'phylo' is passed
# - a character string is the deprecated syntax: it still works, with a warning
#   (only when 'explicit' is TRUE, i.e. the user typed it; the default is silent)
.recluster_dist_fun <- function(dist, phylo = NULL, explicit = TRUE) {

  if (is.function(dist)) {
    f <- dist
    has_phylo <- "phylo" %in% names(formals(f))
    if (has_phylo && is.null(phylo)) {
      stop("The function passed to 'dist' needs a phylogeny: please provide 'phylo'.")
    }
    return(function(x) {
      d <- if (has_phylo) f(x, phylo = phylo) else f(x)
      .recluster_as_dist(d, x)
    })
  }

  if (is.character(dist) && length(dist) == 1) {
    if (explicit) {
      .Deprecated(msg = .recluster_dist_deprecation_msg(
        dist, what = paste0("Specifying 'dist' as a character string (\"", dist, "\")")
      ))
    }
    return(function(x) .recluster_dist_index(x, phylo = phylo, dist = dist))
  }

  stop("'dist' must be a function returning a 'dist' object ",
       "(e.g. dist = function(x) betapart::beta.pair(x)$beta.sim).")
}


.recluster_as_dist <- function(d, x) {
  if (inherits(d, "dist")) return(d)
  if (is.matrix(d) && nrow(d) == ncol(d)) return(stats::as.dist(d))
  stop("The function passed to 'dist' must return a 'dist' object (or a square matrix).")
}
