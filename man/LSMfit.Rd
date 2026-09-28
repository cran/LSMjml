\name{LSMfit}
\alias{LSMfit}

\title{
  Fitting Latent Space Item Response Models using Joint Maximum Likelihood Estimation}
\description{
  This function fits a Latent Space Item Response Model (LSIRM) with an \code{R} dimensional latent space using penalized Joint Maximum Likelihood (pJML) or constrained Joint Maximum Likelihood (cJML) to observed binary or ordinal item scores. }

\usage{
LSMfit(X, ndim_z, penalty=NULL, C=NULL, starts="default",
       tol=.1e-2, silent=FALSE)

}
\arguments{

  \item{X}{A matrix of size \code{N} by \code{n} containing the binary or ordinal item scores, where \code{N} is
        the number of subjects and \code{n} is the number of items. The number of item score categories can be             different across items as long as the lowest score is coded 0 for all items. NA's are allowed.}

  \item{ndim_z}{Number of dimensions of the latent space, \code{R}.}

  \item{penalty}{The weight for the L2 penalty of pJML. If both \code{penalty} and \code{C} (see below) are
        \code{NULL} (the default), a pJML is used with a weight of 1 (i.e., standard normal prior on all parameters ).}

  \item{C}{The tuning parameter for cJML that determines the maximum size (Euclidean norm) of the person and item parameter vectors (see \bold{Details}). \code{C} is not itself the maximum norm: the actual maximum norms for the person and item parameter vectors are derived from \code{C} (and from \code{ndim_z} and the number of response categories), as described in \bold{Details}.}

  \item{starts}{Either a list containing starting values for the model parameters (see \bold{details}), a character string indicating the method of starting value calculation, or a single positive integer indicating the number of random starting sets to try (see \bold{details}). The character string options are:
        \describe{
              \item{"default"}{starting values are determined by first attempting \code{"ml"} (see below); if this does not succeed, \code{"wls"} is attempted next; if that also does not succeed, \code{20} random starting sets are tried, in the same way as when \code{starts} is set to a positive integer (see below and \bold{details}). Messages are printed to the screen indicating which step is used, unless \code{silent=TRUE}. This is the default.}
              \item{"wls"}{the starting values are determined by fitting a \code{R+1} dimensional item factor model directly to the ordinal item scores in \code{X}, using a weighted least squares estimator for ordered data (\code{lavaan::cfa} with \code{ordered=TRUE}), which relies on polychoric correlations internally as part of that single estimation step}
              \item{"ml"}{the starting values are determined by first computing the polychoric correlation matrix of \code{X} (via \code{psych::polychoric}), and then fitting a \code{R+1} dimensional linear factor model to that correlation matrix using normal theory maximum likelihood}
              \item{"mds"}{The starting values are determined via (metric) multidimensional scaling: an SVD is conducted on the double-centered data matrix.}
        }
        If a single positive integer \code{k} is given instead (e.g., \code{starts=10}), \code{k} independent random starting sets are drawn and each is used to fit the model to a loose tolerance of 1 (i.e., \code{tol=1}); the starting set that attains the highest log-likelihood among these \code{k} preliminary fits is then used as the starting values for the actual model fit, run at the tolerance given in argument \code{tol} (see \bold{details}).}

  \item{tol}{Convergence criterion: Iterations stop if the difference in loglikelihoods between two subsequent iterations is smaller than this number. Default is .001.}

  \item{silent}{Logical. If FALSE, iterations details are printed to the screen during estimation.}

  }

\details{
  \code{LSMfit} optimizes the joint likelihood function of the LSIRM described in Molenaar and Jeon (in press) using a variant of the alternating optimization algorithm by Chen et al. (2019) and using either a L2 regularization penalty similar to Bergner et al. (2022) or a constraint on the norms of the parameter vectors similar to Chen et al. (2019).
  For binary \eqn{X_{pi}}, the LISRM by Molenaar and Jeon is given by:
    \deqn{logit(E(X_{pi})) = \theta_p + b_i - (\Sigma_{r=1}^{R} (z_{pr}-w_{ir})^2)^{1/2}}

  where \eqn{\theta_p} is a person intercept, \eqn{b_i} is an item intercept, \eqn{R} denotes the dimension of the latent space, and \eqn{z_{pr}} and \eqn{w_{ir}} are respectively the person and item coordinates in the latent space. The matrix \eqn{\bold{W}} containing the \eqn{w_{ir}} parameters is constrained to an echelon structure (i.e., all elements from the upper triangle of submatrix \eqn{\bold{W}_{1:(R-1),1:(R-1)}} are fixed to 0.  Next, cJML estimation involves constraining the Euclidean norm of the person parameter vector \eqn{\tau_{1p}=[\theta_p,z_{p1},z_{p2},...,z_{pR}]} to be at most \eqn{C_1}, and the Euclidean norm of the item parameter vector \eqn{\tau_{2i}=[b_{i0},b_{i1},...,b_{i(C_i-1)},w_{i1},w_{i2},...,w_{iR}]} to be at most \eqn{C_2}. The bounds \eqn{C_1} and \eqn{C_2} are not set directly by the user; instead, they are both derived from the single tuning parameter \code{C} as
    \deqn{C_1=\frac{1}{2}C\sqrt{R-1}}
    \deqn{C_2=C\sqrt{R+C_i-1}}
  where \eqn{C_i} is the number of response categories of item \eqn{i}. That is, \code{C} tunes how large the person and item parameter vectors are allowed to be; larger values of \code{C} correspond to weaker (less restrictive) constraints. On the contrary, pJML estimation involves adding an L2 regularization penalty for all parameters to the joint likelihood function in such a way that the \code{penalty} parameter can be interpreted as the precision of a normal prior on the parameters.

  Using the \code{starts} argument, starting values can be provided in a list containing entries:
  \describe{
  \item{\code{z0}}{a \code{N} by \code{R} matrix with starting values for \eqn{z_{pr}}}
  \item{\code{w0}}{a \code{n} by \code{R} matrix with starting values for \eqn{w_{ir}}}
  \item{\code{b0}}{a \code{n} by \code{1} matrix with starting values for \eqn{b_i}}
  \item{\code{theta0}}{a \code{N} by \code{1} matrix with starting values for \eqn{\theta_p}}
  }
  Alternatively, starting values can be automatically determined by \code{LSMfit}. To this end, the following \code{R+1} factor model will be fit (omitting the item intercept):

  \deqn{g(E(X_{pi}))=\eta_{p0}+\Sigma_{r=1}^{R} \lambda_{ir} \eta_{pr}}

  where the \code{n} by \code{R} matrix of \eqn{\lambda_{ir}} parameters follows the echelon structure above, and \eqn{g(.)} is either the identity link or the probit link (see below). For \code{"wls"}, the model above is fit directly to the ordinal item scores in \eqn{\bold{X}} using a weighted least squares (WLS) estimator for ordered data with a probit link for \eqn{g(.)}, which relies on polychoric correlations internally as part of that single estimation step. For \code{"ml"}, the polychoric correlation matrix of \eqn{\bold{X}} is computed first, and the model above is then fit to this matrix using normal theory maximum likelihood (ML) estimation with an identity link for \eqn{g(.)} (i.e., the polychoric correlation matrix is treated as a product-moment correlation matrix). In both cases, the thresholds of the polychoric correlation matrix are taken as the basis for the starting values of \eqn{b_i}, the factor score estimates of \eqn{\eta_{p0}} are taken as starts for \eqn{\theta_p}, the estimates of \eqn{\eta_{pr}} are taken as the starts for \eqn{z_{pr}}, and the estimates of \eqn{\lambda_{ir}} are taken as a basis for the starting values of \eqn{w_{ir}}. The WLS approach is statistically the most rigorous approach but can be time consuming, while the ML approach is an ad-hoc approach but which is fast and turns out to work well in practice. When \code{starts="ml"} or \code{starts="wls"} is requested explicitly, and especially for models with \code{R>2}, fitting the factor model above may fail. In that case, \code{LSMfit} automatically substitutes a single set of random starting values for the requested method, with a warning.

  The default, \code{starts="default"}, uses a more thorough search instead of relying on this single automatic substitution. First, \code{"ml"} is attempted. If it does not succeed, \code{LSMfit} switches to \code{"wls"}. If \code{"wls"} does not succeed either, \code{LSMfit} switches to trying 20 random starting sets, in the same way as when \code{starts} is set to a positive integer (see below). Messages describing each switch (e.g. \code{starts = "ml" did not succeed; switching to starts = "wls"}) are printed to the screen unless \code{silent=TRUE}.

  \code{starts} can also be set to a positive integer \code{k} (e.g., \code{starts=10}), in which case \code{k} independent random starting sets are generated (in the same way as in the default above) and each is used to fit the model with a tolerance of 1. The candidate that reaches the highest log-likelihood is then used as the starting values for a final fit at the tolerance specified in \code{tol}.
  Ordinal items are internally accommodated by dummy coding the items with more than 2 score levels into \code{C-1} binary variables using a binary Guttmann expansion (see Tutz, 2020). Next, the dummy coded variables are submitted to the binary LSIRM above with the \eqn{w_{ir}} parameters equated for dummy coded variables that correspond to the same original items. In the resulting model, the estimates correspond closely to that of a graded response IRT model, atlhough the models are strictly not identical. The number of score levels can be different across items as long as the lowest score is coded 0 for all items.



}
\value{
  An object of class \code{LSMfit} with values
   \item{ theta}{ \eqn{\theta_p} estimates}
   \item{ b}{ \eqn{b_i} estimates}
   \item{ z}{ \eqn{z_{pr}} estimates}
   \item{ w}{ \eqn{z_{ir}} estimates}
   \item{ logL }{ value of the loglikelihood at convergence}
   \item{ starts}{ the starting values used}
   \item{ as_starts}{ a list containing the parameter estimates, suitable to be used as argument for \code{starts} in a new run }
   \item{ internal}{ various matrices used internally }
}
\references{

Bergner, Y., Halpin, P., & Vie, J. J. (2022). Multidimensional Item Response Theory in the Style of	Collaborative Filtering. \emph{Psychometrika}, \bold{87(1)}, 266-288.
https://doi.org/10.1007/s11336-021-09788-9

Chen, Y., Li, X., & Zhang, S. (2019). Joint maximum likelihood estimation for high-dimensional
exploratory item factor analysis. \emph{Psychometrika}, \bold{84(1)}, 124-146.
https://doi.org/10.1007/s11336-018-9646-5

Molenaar, D., & Jeon, M.J. (2026). Joint maximum likelihood estimation of latent space item response models. \emph{Psychometrika}, \bold{91}(1), 335-359. https://doi.org/10.1017/psy.2025.10068

Tutz, G. (2020). On the structure of ordered latent trait models. \emph{Journal of Mathematical Psychology}, \bold{96}, 102346. https://doi.org/10.1016/j.jmp.2020.102346.

}
\author{ Dylan Molenaar \email{d.molenaar@uva.nl}}

\seealso{
\code{\link{LSMselect}} for selecting the number of latent space dimensions using cross-validation.
\code{\link{LSMsim}} for simulating data according to the LSIRM.
\code{\link{LSMrotate}} for rotating item and person coordinates.

}
\examples{
 #
 # only binary items
 #

 # data sim with 1000 subjects and 20 binary items
 # according to 2 dimensional latent space model (R=2)
 set.seed(1111)
 N=1000
 nit=20
 ndim_z=2
 dat_obj=LSMsim(N,nit,ndim_z)
 X=dat_obj$X
 zt=dat_obj$par$zt      # rotated true z, see ?LSMsim and ?LSMrotate
 wt=dat_obj$par$wt      # rotated true w

 #fit model
 results=LSMfit(X,2)

 #plot the parameter recovery results
 oldpar=par(mfrow=c(2,2))

 s_p=sign(cor(results$z,zt))          # to correct for sign switches in the plots
 s_i=sign(cor(results$w,wt))

 plot(s_p[1,1]*zt[,1],results$z[,1]); abline(0,1)
 plot(s_p[2,2]*zt[,2],results$z[,2]); abline(0,1)
 plot(s_i[1,1]*wt[,1],results$w[,1]); abline(0,1)
 plot(s_i[2,2]*wt[,2],results$w[,2]); abline(0,1)

 par(oldpar)

\donttest{
 #
 # mixed scale items
 #

 # data sim with 1000 subjects and 20 mixed scale items
 # according to 2 dimensional latent space model (R=2)
 set.seed(1111)
 N=1000
 nit=20
 ndim_z=2
 nc=rpois(nit,2)+2   # number of response categories
                     # (between 2 and 7 for this seed)
 dat_obj=LSMsim(N,nit,ndim_z,nc=nc)
 X=dat_obj$X
 zt=dat_obj$par$zt      # rotated true z, see ?LSMsim and ?LSMrotate
 wt=dat_obj$par$wt      # rotated true w

 #fit model
 results=LSMfit(X,2)

 #plot the parameter recovery results
 oldpar=par(mfrow=c(2,2))

 s_p=sign(cor(results$z,zt))          # to correct for sign switches in the plots
 s_i=sign(cor(results$w,wt))

 plot(s_p[1,1]*zt[,1],results$z[,1]); abline(0,1)
 plot(s_p[2,2]*zt[,2],results$z[,2]); abline(0,1)
 plot(s_i[1,1]*wt[,1],results$w[,1]); abline(0,1)
 plot(s_i[2,2]*wt[,2],results$w[,2]); abline(0,1)

 par(oldpar)
 }
}
\keyword{models}
\keyword{multivariate}
