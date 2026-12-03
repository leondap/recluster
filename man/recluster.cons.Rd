\name{recluster.cons}
\alias{recluster.cons}
\title{
Consensus tree among re-sampled trees 
}
\description{
This function creates a series of trees by resampling the order of sites in the original dissimilarity matrix. Then, it computes a consensus among them. The resulting tree is independent of the original row order.
}
\usage{
recluster.cons(mat, phylo = NULL, tr = 100, p = 0.5, 
dist = "simpson", method = "average", blenghts=TRUE, select=FALSE, seed=NULL)
}
\arguments{
  \item{mat}{
A matrix containing sites (rows) and species (columns) or any dissimilarity matrix.
}
  \item{phylo}{
An ultrametric and rooted tree for species phylogeny having the same labels as in mat columns. Only required to compute phylogenitic beta-diversity indexes.
}
  \item{tr}{
The number of trees to be used for the consensus.
}
  \item{p}{
A numeric value between 0.5 and 1 giving the proportion for a clade to be represented in the consensus tree.
}
  \item{dist}{
The dissimilarity index. Preferably a function that takes the site x species matrix and returns a 
\code{dist} object, for example \code{function(x) betapart::beta.pair(x)$beta.sim} or 
\code{function(x) vegan::vegdist(x, "bray")}. If the function has an argument named \code{phylo}, the tree 
given in \code{phylo} is passed to it, e.g. \code{function(x, phylo) betapart::phylo.beta.pair(x, phylo)$phylo.beta.sor}. 
The Simpson index is used by default. Giving the name of an index as a character string 
(e.g. \code{"sorensen"}, or a \code{designdist} formula) is deprecated: it still works but issues a warning 
(see \code{\link{recluster.dist}} for the equivalent functions).
}
   \item{method}{
Any clustering method allowed by hclust.
}
   \item{blenghts}{
A logical indicating if non-negative least squares branch lengths should be computed.
}
   \item{select}{
A logical indicating if only trees having a fit higher than the median value in the least squares regression should be included in the consensus analysis.
}
\item{seed}{
Optional integer passed to \code{set.seed} at the start of the function, to make the random re-orderings reproducible. If \code{NULL} (default) the current random number stream is used.
}
}
\details{
According to the primitive "consensus" function from the "ape" package, p must range between 0.5 and 1. Select = TRUE can allow lowering polytomies by removing trees with topology showing particularly low correlation with the distance matrix. Row names are required.
}
\value{
	\item{cons}{
The consensus tree, an object of class phylo.
	}
	\item{trees}{
The trees used to construct the final consensus tree.
	}
	\item{RSS}{
The Residual Sum of Squares for the trees resulting if select=TRUE.
	}
}
\references{
Dapporto L., Ramazzotti M., Fattorini S., Talavera G., Vila R., Dennis R. 
"recluster: an unbiased clustering procedure for beta-diversity turnover"
Ecography (2013), 36:1070-1075.
}
\author{
Leonardo Dapporto and Matteo Ramazzotti
}
\examples{
#Faunistic turnover beta diversity
data(datamod,treemod)
tree<-recluster.cons(datamod,tr=10)
plot(tree$cons,direction="downwards")
}
\keyword{ cluster }
