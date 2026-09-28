\name{LSMboot}
\alias{LSMboot}

\title{
  Bootstrap Standard Errors for Item Parameters of a Fitted Latent Space Item Response Model}
\description{
  This function computes nonparametric case-resampling bootstrap standard errors for the item parameters of a Latent Space Item Response Model (LSIRM) previously fit with \code{\link{LSMfit}}.}

\usage{
LSMboot(object, X, nboot=100, tol=NULL, ...)

}
\arguments{

  \item{object}{An object of class \code{LSMfit}, as returned by \code{\link{LSMfit}}.}

  \item{X}{The same \code{N} by \code{n} data matrix that was used to obtain \code{object} with \code{\link{LSMfit}}.}

  \item{nboot}{The number of bootstrap replications. Default is 100.}

  \item{tol}{Convergence criterion passed to \code{\link{LSMfit}} for each bootstrap replication (see \code{\link{LSMfit}}). If \code{NULL} (the default), a value of \code{.1} is used.}

  \item{...}{Currently not used.}

  }

\details{
  \code{LSMboot} implements a nonparametric case-resampling bootstrap for the LSIRM. In each of \code{nboot} replications, the \code{N} respondents (rows) of \code{X} are resampled with replacement, the model is refit to the resampled data with \code{\link{LSMfit}} (using the parameter estimates in \code{object} as starting values, via \code{object$as_starts}, and the same \code{penalty} and \code{C} that were used to obtain \code{object}), and the resulting parameter estimates are stored. After all replications, the standard deviation of the bootstrap estimates for each item parameter is taken as its bootstrap standard error.

  \code{LSMboot} only returns standard errors for the item parameters, \code{se_w} and \code{se_b}, not for the person parameters. Because respondents, not items, are resampled, item identity is preserved across all replications (item \eqn{i} in the resampled data is always the same item \eqn{i} as in \code{X}), so the bootstrap standard deviation of an item's estimates across replications is a meaningful standard error. This is not the case for the person parameters: since a given row of the resampled data corresponds to a different, essentially arbitrary, original respondent in every replication, and \code{LSMboot} does not track which original respondent contributed to which row across replications, the standard deviation of the estimates at a given row position across replications would not estimate the sampling uncertainty of any specific respondent's parameters. For this reason, person-level standard errors are not returned by \code{LSMboot}.

  If, for some item, a bootstrap replication happens to not include any respondent who used that item's highest response category (which can occur for items with a rarely used top category), \code{LSMboot} automatically reduces the number of category parameters estimated for that item in that replication. The corresponding entries of \code{output} (and, hence, of \code{se_b}) are \code{NA} for that replication.

}
\value{
  A list with values
   \item{ se_w}{A \code{n} by \code{R} matrix of bootstrap standard errors for the item coordinates \eqn{w_{ir}}.}
   \item{ se_b}{A vector of bootstrap standard errors for the item category parameters \eqn{b_i}.}
   \item{ output}{The \code{nboot} by \code{(R*(N+n)+N+length(object$b))} matrix of raw bootstrap parameter estimates (item coordinates, person coordinates, item category parameters, and person parameters, in that order), from which \code{se_w} and \code{se_b} are computed.}
}
\author{ Dylan Molenaar \email{d.molenaar@uva.nl}}

\seealso{
\code{\link{LSMfit}} for fitting LSIRM models.
}
\examples{
 set.seed(1111)
 N=200
 nit=15
 ndim_z=2
 dat_obj=LSMsim(N,nit,ndim_z)
 X=dat_obj$X

 #fit model
 results=LSMfit(X,2)

\donttest{
 #bootstrap the item parameters (use more than 20 replications in practice)
 boot_results=LSMboot(results,X,nboot=20)

 #bootstrap standard errors for the item coordinates
 boot_results$se_w
 }
}
\keyword{models}
\keyword{multivariate}
