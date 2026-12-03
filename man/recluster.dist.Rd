\name{recluster.dist}
\alias{recluster.dist}
\title{
Compute a dissimilarity matrix using a battery of beta-diversity indices (deprecated)
}
\description{
\bold{This function is deprecated} and will be removed in a future version of \pkg{recluster}. 
It still works, but it issues a warning. Dissimilarity matrices should now be computed with the 
\pkg{betapart} package (see the table in Details), or with \code{\link[vegan]{designdist}} for 
indices not available in \pkg{betapart}. In the functions of \pkg{recluster} that have a \code{dist} 
argument, the index can be given as a function returning a \code{dist} object.

This function computes dissimilarity matrices based on the two most popular partitions of faunistic and phylogenitic beta-diversity. In particular Jaccard = beta3 + richness (Carvalho et al. 2012), Jaccard = Jturnover + Jnestedness (Baselga, 2012) and Sorensen = Simpson + nestedness (Baselga 2010) for faunistic indexes and Unifrac = Unifrac_turn + Unifrac_PD and PhyloSor = PhyloSor_turn + Phylosor_PD (Leprieur et al. 2012). Any other binary index can be included in brackets by using the syntax of designdist function of the vegan package.
}
\usage{
recluster.dist(mat, phylo=NULL, dist="simpson")
}
\arguments{
  \item{mat}{
A matrix containing sites (rows) and species (columns).
}
  \item{phylo}{
An ultrametric and rooted phylogenetic tree for species having the same labels as in mat columns. Only required for phylogenitic beta-diversity indexes.
}
  \item{dist}{
One among the 14 beta-diversity indexes \code{"simpson" "sorensen" "nestedness" "beta3" "richness" "jaccard" "jturnover" "jnestedness" "phylosor" "phylosort" "phylosorpd" "unifrac" "unifract" "unifracpd"}. Any custom binary dissimilarity can also be specified according to the syntax of designdist function of the vegan package.
}
}
\details{
Syntax for binary indices in designdist: J, number of common species; A and B, number of species in the first and in the second site. 

Replacements for each index (\code{x} is the site x species presence/absence matrix, \code{phylo} the tree):
\tabular{ll}{
\code{"simpson"} \tab \code{betapart::beta.pair(x)$beta.sim} \cr
\code{"sorensen"} \tab \code{betapart::beta.pair(x)$beta.sor} \cr
\code{"nestedness"} \tab \code{betapart::beta.pair(x)$beta.sne} \cr
\code{"jaccard"} \tab \code{betapart::beta.pair(x, index.family = "jaccard")$beta.jac} \cr
\code{"jturnover"} \tab \code{betapart::beta.pair(x, index.family = "jaccard")$beta.jtu} \cr
\code{"jnestedness"} \tab \code{betapart::beta.pair(x, index.family = "jaccard")$beta.jne} \cr
\code{"phylosor"} \tab \code{betapart::phylo.beta.pair(x, phylo)$phylo.beta.sor} \cr
\code{"phylosort"} \tab \code{betapart::phylo.beta.pair(x, phylo)$phylo.beta.sim} \cr
\code{"phylosorpd"} \tab \code{betapart::phylo.beta.pair(x, phylo)$phylo.beta.sne} \cr
\code{"unifrac"} \tab \code{betapart::phylo.beta.pair(x, phylo, index.family = "jaccard")$phylo.beta.jac} \cr
\code{"unifract"} \tab \code{betapart::phylo.beta.pair(x, phylo, index.family = "jaccard")$phylo.beta.jtu} \cr
\code{"unifracpd"} \tab \code{betapart::phylo.beta.pair(x, phylo, index.family = "jaccard")$phylo.beta.jne} \cr
\code{"beta3"} \tab \code{vegan::designdist(x, "2*((pmin(A,B)-J)/(A+B-J))", terms = "binary")} \cr
\code{"richness"} \tab \code{vegan::designdist(x, "(abs((A-J)-(B-J)))/(A+B-J)", terms = "binary")} \cr
custom formula \tab \code{vegan::designdist(x, "<formula>", terms = "binary")} \cr
}
\pkg{betapart} works on presence/absence data: abundance matrices should be converted first, 
e.g. with \code{(x > 0) * 1}.
}
\value{
An object of class dist (see vegan:designdist for further details)
}
\references{
Baselga A. 
"Partitioning the turnover and nestedness components of beta diversity." 
Global Ecol Biogeogr (2010), 19: 134-143.

Carvalho J. C., Cardoso P., Gomes P. 
"Determining the relative roles of species replacement and species richness differences in generating beta-diversity patterns." 
Global Ecol Biogeogr (2012), 21: 760-771. 

Leprieur F., Albouy C., De Bortoli J., Cowman P.F., Bellwood D.R., Mouillot D.  
"Quantifying Phylogenetic Beta Diversity: Distinguishing between 'True' Turnover of Lineages and Phylogenetic Diversity Gradients."
Plos One (2012), 7
}
\author{
Leonardo Dapporto and Matteo Ramazzotti
}
\seealso{
\code{\link[betapart]{beta.pair}}, \code{\link[betapart]{phylo.beta.pair}}, \code{\link[vegan]{designdist}}
}
\examples{
data(dataisl)
# deprecated (still works, with a warning)
d_old <- suppressWarnings(recluster.dist(dataisl))

\dontshow{if (requireNamespace("betapart", quietly = TRUE)) (if (getRversion() >= "3.4") withAutoprint else force)(\{ # examplesIf}
# new syntax
d_new <- betapart::beta.pair(dataisl)$beta.sim
all.equal(c(d_old), c(d_new))
\dontshow{\}) # examplesIf}
}
\keyword{ array }
