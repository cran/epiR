\name{epi.herdtest}

\alias{epi.herdtest}

\title{
Estimate the characteristics of diagnostic tests applied at the herd (group) level
}

\description{
Calculates the sensitivity and specificity of testing a random sample of individuals from a herd (group) of finite size with an imperfect test. A herd (group) is classified as positive if at least \code{k} sampled individuals test positive.
}

\usage{
epi.herdtest(se, sp, P, N, n, k)
}

\arguments{
  \item{se}{a vector of length one defining the sensitivity of the test used.}
  \item{sp}{a vector of length one defining the specificity of the test used.}
  \item{P}{scalar, the estimated within herd (group) true prevalence.}
  \item{N}{scalar integer, herd (group) )size.}
  \item{n}{scalar integer, the number of individuals to be tested per herd (group).}
  \item{k}{scalar integer from 1 to \code{n}, the number of test positive individuals required to classify the herd (group) as test positive.}
}

\details{
The number of diseased individuals in an infected herd (group) is \code{ceiling(P * N)}, with a minimum of 1. Sampling is without replacement, so the number of diseased individuals in a sample follows a hypergeometric distribution. True and false positives are binomial, and test results are assumed to be independent between individuals in the same herd (group).

Because of the minimum of one diseased individual, \code{HSe} is calculated for one diseased individual when \code{P = 0}.         
}

\value{
A list containing the following:

   \item{sfraction}{The sampling fraction, calculated as \code{n / N}.}
   \item{AP}{A data frame listing: \code{pos} the probability that an individual tests positive in an infected herd (group) and \code{free} the probability that an individual tests positive in an uninfected herd (group).}
   \item{herd}{A data frame listing: \code{HSe} herd sensitivity and \code{HSp} herd specificity.}
}

\references{
Dohoo I, Martin W, Stryhn H (2009). Veterinary Epidemiologic Research. AVC Inc, Charlottetown, Prince Edward Island, Canada, pp. 125 - 127. 
}

\author{
Ron Thornton, MPI New Zealand, PO Box 2526 Wellington, New Zealand.
}

\examples{
## EXAMPLE 1 (from Dohoo, Martin and Stryhn 2009, p 126):
## We want to estimate the herd-level sensitivity and specificity of 
## a testing regime using an individual animal test with diagnostic sensitivity 
## 0.391 and specificity 0.964. The estimated true prevalence of disease in the
## population is 0.12. Assume that 60 individuals will be tested per herd and 
## we have specified that two or more positive test results identify the herd
## as positive. What is the sensitivity and specificity of this testing 
## regime at the herd level?

epi.herdtest(se = 0.391, sp = 0.964, P = 0.12, N = 1E06, n = 60, k = 2)

## This testing regime returns a herd sensitivity of 0.96 and a herd
## specificity of 0.36. With a herd level sensitivity of 0.96 we can be 
## confident that we will declare a herd as disease positive if it truly is 
## disease positive. With a herd specficity of only 0.36, we will declare 0.64 
## of disease negative herds as infected, so false positives are a problem.


## EXAMPLE 2
## You have four herds with 5, 10, 50 and 100 animals in each. A total of 
## 5, 9, 17 and 19 animals are selected from each herd and tested using an
## ELISA with diagnostic sensitivity 0.889 and diagnostic specificity 0.994.
## What is the herd level sensitivity and specificity if the expected true 
## prevalence of disease in this population is 0.15 and at least one positive  
## test result is sufficient to declare the herd disease positive?

mapply(function(N, n) epi.herdtest(se = 0.889, sp = 0.994, P = 0.15, 
   N = N, n = n, k = 1)$herd$HSe,
   N = c(5,10,50,100), n = c(5,9,17,19))

mapply(function(N, n) epi.herdtest(se = 0.889, sp = 0.994, P = 0.15, 
   N = N, n = n, k = 1)$herd$HSp,
   N = c(5,10,50,100), n = c(5,9,17,19))

## HSe is 0.892, 0.969, 0.959, and 0.954. HSp is 0.970, 0.947, 0.903 and 0.892.

}

\keyword{univar}% at least one, from doc/KEYWORDS
\keyword{univar}% __ONLY ONE__ keyword per line
