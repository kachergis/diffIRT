\name{summary}
\alias{summary.diffIRT}
\alias{print.diffIRT}
\alias{vcov.diffIRT}
\alias{logLik.diffIRT}
\alias{nobs.diffIRT}

\title{ Summarizing and extracting results of diffIRT fits}

\description{
  Summarizes the modeling results of a diffIRT object, and extracts the covariance matrix of the
  estimates, the log-likelihood and the number of observations.
}

\usage{
\method{summary}{diffIRT}(object, digits=3, \dots)
\method{print}{diffIRT}(x, digits=3, \dots)
\method{vcov}{diffIRT}(object, \dots)
\method{logLik}{diffIRT}(object, \dots)
\method{nobs}{diffIRT}(object, \dots)
}

\arguments{
  \item{object, x}{ a \code{diffIRT} object.}
  \item{digits}{integer; number of decimal places the output is rounded to.}
  \item{\dots}{ additional parameters, currently not used.}
}

\details{
  Parameter estimates are displayed, including the standard errors if these have been estimated (see the \code{se}
  argument of \code{\link{diffIRT}}. In addition, -2 times the log-likelihood function, AIC, BIC, sample size adjusted
  BIC, and DIC, are provided. \code{print} shows only the parameter estimates.

  \code{vcov} returns the covariance matrix of the free parameters on the internal scale used in the
  optimization (\code{log a[i]}, \code{v[i]} in the D model or \code{log v[i]} in the Q model, \code{log Ter[i]},
  \code{log omega[gamma]^2} and \code{log omega[theta]^2}), one row and column per free parameter in the
  numbering of \code{constrain}. It needs a model fitted with \code{se = TRUE}. The standard errors in
  \code{object$std.err} are their delta-method transformations to the reported scale.

  \code{logLik} returns the marginal log-likelihood with the number of free parameters as its \code{"df"}
  attribute and the number of persons as \code{"nobs"}, so \code{AIC} and \code{BIC} work; \code{nobs} returns
  the number of persons.
}
\value{
  \code{summary} and \code{print} print the results and return \code{object} (\code{x}) invisibly.
  \code{vcov}: a square matrix. \code{logLik}: an object of class \code{logLik}. \code{nobs}: an integer.
}

\author{Dylan Molenaar \email{d.molenaar@uva.nl}. \code{vcov}, \code{logLik} and \code{nobs} corrected in version 1.6.0 by George Kachergis.}

\seealso{
\code{\link{diffIRT}} for fitting diffusion IRT models.
}
\examples{
\donttest{

# simulate data according to D-diffusion model
data=simdiff(N=100,nit=10,model="D")

# fit a D-diffusion model
res=diffIRT(data$rt,data$x,model="D")

# use the summary function to obtain modeling results
summary(res)
logLik(res)
AIC(res)

# standard errors and the covariance matrix need se = TRUE
res.se=diffIRT(data$rt,data$x,model="D",se=TRUE)
sqrt(diag(vcov(res.se)))
}
}
\keyword{models}
\keyword{multivariate}

