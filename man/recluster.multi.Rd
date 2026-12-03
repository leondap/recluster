\name{recluster.multi}
\alias{recluster.multi}
\title{
Multiscale bootstrap based on a consensus tree
}
\description{
Given an initial tree and a data matrix, this function computes bootstrap for nodes as done by recluster.boot. Different levels of bootstrap can be computed by varying the proportions of species sampled from the original matrix.
}
\usage{
recluster.multi(tree, mat, phylo = NULL, tr = 100, p = 0.5, 
dist = "simpson", method = "average", boot = 1000, levels = 2, step = 1)
}
\arguments{
  \item{tree}{
A reference phylo tree for sites presumably constructed with recluster.cons function.
}
  \item{mat}{
The matrix used to construct the tree.
}
  \item{phylo}{
An ultrametric and rooted phylo tree for species having the same labels as in mat columns. Only required for phylogenetic beta-diversity indexes.
}
  \item{tr}{
The number of trees to be included in the consensus.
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
  \item{boot}{
The number of trees used for bootstrap computation.
}
  \item{levels}{
The number of levels to be used in multiscale bootstrap.
}
  \item{step}{
The increase in ratio between the first level (x1) and the next ones.
}
}
\details{
Computation can be time consuming. It is suggested to assess the degree of row bias by recluster.hist and recluster.node.strength to optimize the number of consensus trees before starting the analysis.
}
\value{
A matrix indicating the percentage of bootstrap trees replicating each node for each level.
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
data(datamod)
tree<-recluster.cons(datamod,tr=10)
multiboot<-recluster.multi(tree$cons,tr=10,boot=50,datamod,levels=2,step=1)
recluster.plot(tree$cons,multiboot,1,2,direction="downwards")
}

\keyword{ cluster }
