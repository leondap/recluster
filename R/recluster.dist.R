recluster.dist <- function(mat, phylo = NULL, dist = "simpson") {
  .Deprecated(msg = .recluster_dist_deprecation_msg(dist, what = "recluster.dist()"))
  .recluster_dist_index(mat, phylo = phylo, dist = dist)
}
