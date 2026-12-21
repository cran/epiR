 \name{epi.betapertbuster}

\alias{epi.betapertbuster}

\title{Fit a scaled beta PERT distribution from elicited quantiles}

\description{
Estimates the minimum, maximum, lambda and shape parameters of a scaled beta PERT distribution from an elicited mode, 5th percentile and 95th percentile. Intended for quantities bounded between 0 and 1, such as prevalence, diagnostic sensitivity or specificity.
}

\usage{
epi.betapertbuster(mode, q05, q95, conf.level = 0.95, max.iter = 1000)
}

\arguments{
  \item{mode}{scalar, elicited most likely value, between 0 and 1. Because the optimiser starts at \code{min = 0.01} and \code{max = 0.99}, values outside this interval are likely to fail.}
  \item{q05}{scalar, elicited 5th percentile. Must be less than \code{mode}.}
  \item{q95}{scalar, elicited 95th percentile. Must be greater than \code{mode}.}
  \item{conf.level}{scalar, magnitude of the returned confidence interval for the estimated beta PERT distribution. Must be a single number between 0 and 1.}
  \item{max.iter}{scalar, maximum number of optimiser iterations.}
}

\value{
A list containing the following:

  \item{shape1, shape2}{Beta shape parameters.}
  \item{lambda}{fitted lambda.}
  \item{min, max}{fitted bounds.}
  \item{mode}{the mode as entered by the user (not recalculated from the fit).}
  \item{mean, median}{the simulated mean and median.}
  \item{variance}{the simulated variance.}  
  \item{lower, upper}{the lower and bound of the confidence interval of the estimated beta PERT distribution.}
  \item{upper}{the upper bound of the confidence interval of the estimated beta PERT distribution.}
  \item{fitted.q05, fitted.q95}{the simulated 5th and 95th percentiles of the estimated beta PERT distribution.} 
  \item{conf.level}{the magnitude of the confidence interval as entered by the user.}
  \item{exp}{character string summarising the elicited values.} 
}

\details{
\code{min}, \code{max} and \code{lambda} are chosen by \code{\link[stats]{optim}} (method \code{"L-BFGS-B"}) to minimise the sum of squared differences between the fitted and elicited 5th and 95th percentiles. Returned values \code{min} and \code{max} are constrained to [0, 1] and \code{lambda} to [0.01, 100]. With \eqn{m} the supplied mode, the parameterisation is:

\deqn{\mu = (m + \lambda\,min + \lambda\,max) / (2\lambda + 1)} 

\deqn{\alpha = \frac{(\mu - min)(2\lambda + 1)}{max - min} \cdot \frac{\lambda + 1}{\lambda}} 

\deqn{\beta = \alpha\,(max - \mu) / (\mu - min)}

This differs from the standard modified PERT distribution. In general, the mode of the fitted distribution is not equal to \code{mode}, and \code{lambda} is not comparable with the usual PERT shape parameter.

Three parameters are fitted to two quantiles, so the solution is not unique and depends on the optimiser's starting values. The optimiser convergence does not guarantee a close fit so compare \code{fitted.q05} and \code{fitted.q95} with \code{q05} and \code{q95}.

Summary statistics are estimated from 1 million random draws using the rounded parameter values. The function calls \code{set.seed(42)}, which changes the random number state of the calling session.
}

\references{
Vose D (2008). Risk Analysis: A Quantitative Guide. John Wiley and Sons, Chichester New York.
}

\author{
Simon Firestone and Ayesha Salgadu (Melbourne Veterinary School, Faculty of Science, The University of Melbourne, Parkville Victoria 3010, Australia).
}

\examples{
## EXAMPLE 1:
## Laboratory scientists are asked for their best guess for the diagnostic 
## sensitivity of a newly developed test. Their answer is 0.90 with 0.20
## and 0.95 as the lower and upper bounds of the 95\% confidence limits.

fit <- epi.betapertbuster(mode = 0.65, q05 = 0.20, q95 = 0.95, max.iter = 1000)

## Plot the density of the estimated beta PERT distribution:

\dontrun{
library(ggplot2)

dpert_fit <- function(x, fit) {
  range <- fit$max - fit$min
  dbeta((x - fit$min) / range, fit$shape1, fit$shape2) / range
}

ggplot() +
   theme_bw() +
   geom_function(fun = dpert_fit, args = list(fit = fit), n = 501) +
   scale_x_continuous(limits = c(fit$min, fit$max), name = "Value") +
   scale_y_continuous(name = "Density")
}

}
\keyword{univar}% at least one, from doc/KEYWORDS
\keyword{univar}% __ONLY ONE__ keyword per line
