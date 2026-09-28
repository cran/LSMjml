\name{LSMdist}
\alias{LSMdist}

\title{
  Compute Latent Space Distances from a Fitted Latent Space Item Response Model}
\description{
  This function computes Euclidean distances in the fitted latent space of an object of class \code{LSMfit}: between persons and items (the quantity used directly by the model), and, optionally, between persons, or between items.}

\usage{
LSMdist(object, type = c("person-item", "person-person", "item-item", "all"))
}
\arguments{

  \item{object}{An object of class \code{LSMfit}, as returned by \code{\link{LSMfit}}.}

  \item{type}{Character string indicating which distances to return: \code{"person-item"} (the default), \code{"person-person"}, \code{"item-item"}, or \code{"all"}. See \bold{Details}.}

  }

\details{
  The person-item distances, \eqn{d(z_p,w_i)}, are the quantity used directly by the LSIRM (see \code{\link{LSMfit}}): \eqn{g(\pi_{pic}) = \theta_p + \beta_{ic} - d(z_p,w_i)}. \code{LSMdist} computes these, by default, as the Euclidean distance between every person's coordinates in \code{object$z} and every item's coordinates in \code{object$w}.

  Although only person-item distances are used in fitting the model, the common Euclidean metric across persons and items means distances between two persons, or between two items, can also be meaningfully computed from the same coordinates, even though these are not explicitly part of the model (see \code{\link{LSMfit}}). \code{type="person-person"} and \code{type="item-item"} return these, and \code{type="all"} returns all three as a list.

  For \code{ndim_z=0}, all distances are 0, since there is no latent space to compute a distance in.
}
\value{
  If \code{type} is \code{"person-item"}, \code{"person-person"}, or \code{"item-item"}, a matrix of Euclidean distances (\code{N} by \code{n}, \code{N} by \code{N}, or \code{n} by \code{n}, respectively, where \code{N} is the number of persons and \code{n} the number of items). If \code{type="all"}, a list with values
   \item{ person_item}{The \code{N} by \code{n} matrix of person-item distances.}
   \item{ person_person}{The \code{N} by \code{N} matrix of person-person distances.}
   \item{ item_item}{The \code{n} by \code{n} matrix of item-item distances.}
}
\author{ Dylan Molenaar \email{d.molenaar@uva.nl}}

\seealso{
\code{\link{LSMfit}} for fitting LSIRM models.
}
\examples{
 set.seed(1111)
 N=1000
 nit=20
 ndim_z=2
 dat_obj=LSMsim(N,nit,ndim_z)
 X=dat_obj$X

 #fit model
 results=LSMfit(X,2)

 #the N by n matrix of person-item distances used directly by the model
 D=LSMdist(results)

 #for a given person, the items ordered from closest (most "as expected")
 #to farthest (most challenging relative to theta and beta)
 order(D[1,])

 #distances between items, inferred (not directly modeled) from the same
 #coordinates
 D_items=LSMdist(results,type="item-item")
}
\keyword{models}
\keyword{multivariate}
