 \name{epi.tcovar}

\alias{epi.tcovar}

\title{Minimum and maximum covariance between two diagnostic test results}

\description{
Calculates the feasible range of covariance between the results of two diagnostic tests among disease positive and among disease negative individuals, given the sensitivity and specificity of each test. Optionally returns a covariance set at a specified fraction of that range.
}

\usage{
epi.tcovar(se1, se2, sp1, sp2, f.pos = NULL, f.neg = NULL, 
   scale = c("max", "range"))
}

\arguments{
  \item{se1}{numeric vector, the diagnostic sensitivity of test 1 (0 to 1).}
  \item{se2}{numeric vector, the diagnostic sensitivity of test 2 (0 to 1).}
  \item{sp1}{numeric vector, the diagnostic specificity of test 1 (0 to 1).}
  \item{sp2}{numeric vector, the diagnostic specificity of test 2 (0 to 1).}
  \item{f.pos}{numeric vector (0 to 1) or \code{NULL}. The fraction used to set the covariance for disease positive individuals. If \code{NULL} (the default) no covariance is returned for disease positives.}
  \item{f.neg}{numeric vector (0 to 1) or \code{NULL}. The fraction used to set the covariance for disease negative individuals. If \code{NULL} (the default) no covariance is returned for disease negative.}
  \item{scale}{character string, how \code{f.pos} and \code{f.neg} are interpreted. Options are \code{"max"} (the default) and \code{"range"}. See Details.}
}

\details{
The covariance between two test results is the difference between the probability that both tests give the same result and the probability expected if the tests were independent. Among disease positive individuals this is 

\deqn{Cov_{pos} = P(T1+, T2+ | D+) - Se_1 Se_2}

and among disease negative individuals

\deqn{Cov_{neg} = P(T1-, T2- | D-) - Sp_1 Sp_2}

The feasible limits follow from the Frechet bounds on a joint probability:

\deqn{Cov_{pos} \in [\max(0, Se_1 + Se_2 - 1) - Se_1 Se_2,\ \min(Se_1, Se_2) - Se_1 Se_2]}

\deqn{Cov_{neg} \in [\max(0, Sp_1 + Sp_2 - 1) - Sp_1 Sp_2,\ \min(1 - Sp_1, 1 - Sp_2) - (1 - Sp_1)(1 - Sp_2)]}

The disease negative covariance is the same whether it is written in terms of the probability that both tests are negative or that both are false positive, because flipping both outcomes does not change a covariance.

Because the limits depend on \code{se1}, \code{se2}, \code{sp1} and \code{sp2}, a single covariance value that is feasible at the point estimate may be infeasible at the confidence limits of the sensitivity and specificity values. Setting the covariance as a fraction of its limits at each combination of sensitivity and specificity avoids this. When \code{f.pos} or \code{f.neg} is supplied, the covariance is calculated as:

\itemize{
   \item \code{scale = "max"}: \code{f * max}. A fraction of 0 is independence and 1 is maximum positive dependence. This is suitable where negative covariance is not biologically plausible (e.g., tests that detect the same antibody).
   \item \code{scale = "range"}: \code{min + f * (max - min)}. A fraction of 0 is the minimum covariance and 1 is the maximum. A value of 0.5 returns the midpoint of the feasible range, which can be negative.
}

If a specificity (or sensitivity) equals 1, the corresponding covariance must be zero, so \code{min}, \code{max} and \code{covar} are all zero.

The function is vectorised. Arguments may be vectors of equal length (e.g., the estimate, lower and upper confidence limits), or length 1, in which case they are recycled.
}

\value{
A list containing the following:

  \item{pos}{A data frame listing covariance for disease positive individuals, with columns \code{min}, \code{max} and, if \code{f.pos} was supplied, \code{covar.pos}.}
  \item{neg}{A data frame listing covariance for disease positive individuals, with columns \code{min}, \code{max} and, if \code{f.pos} was supplied, \code{covar.neg}.}
}

\references{
Kwerel SM (2006). Fr\'echet Bounds. In Kotz S, Read CB, Balakrishnan N, Vidakovic B, Johnson NL (Eds.), Encyclopedia of Statistical Sciences. John Wiley & Sons.
}

\note{
The returned covariance values use the same convention as the \code{covar.pos} and \code{covar.neg} arguments of \code{epiR::rsu.dxtest}. Check this on your own inputs by running \code{rsu.dxtest} using the point estimate of each test and comparing the series sensitivity \code{se1 * se2 + covar.pos} and specificity \code{1 - ((1 - sp1) * (1 - sp2) + covar.neg)}.
}

\seealso{
\code{\link{rsu.dxtest}}
}

\examples{
## EXAMPLE 1:
## The diagnostic sensitivity and specificity of the Rose Bengal plate test 
## (RBPT, test 1) for Brucella abortus in cattle are assumed to be 0.950 (95\% 
## CI 0.900 to 0.990) and 0.900 (95\% CI 0.750 to 0.950), respectively. 
## The diagnostic sensitivity and specificity of the indirect ELISA for 
## Brucella abortus in cattle is assumed to be 0.931 (95\% CI 0.889 to 0.960) 
## and 0.999 (95\% CI 0.994 to 1.000), respectively.

## What are the minimum and maximum covariance limits between the two tests 
## for disease-positive and disease-negative individuals?

epi.tcovar(se1 = 0.950, se2 = 0.931, sp1 = 0.900, sp2 = 0.999)

## $pos: min -0.00345, max 0.04655
## $neg: min -0.0001,  max 0.0009

## Covariance at 50% of the maximum and its confidence limits:
se <- matrix(c(0.950, 0.900, 0.990, 0.931, 0.889, 0.960), ncol = 3, 
   byrow = TRUE)
sp <- matrix(c(0.900, 0.750, 0.950, 0.999, 0.994, 1.000), ncol = 3, 
   byrow = TRUE)

cv <- epi.tcovar(se1 = se[1,], se2 = se[2,], sp1 = sp[1,], sp2 = sp[2,],
   f.pos = 0.5, f.neg = 0.5, scale = "max")
cv

}
\keyword{univar}% at least one, from doc/KEYWORDS
\keyword{univar}% __ONLY ONE__ keyword per line
