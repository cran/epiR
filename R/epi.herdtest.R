epi.herdtest <- function(se, sp, P, N, n, k){
  
  stopifnot(se >= 0, se <= 1, sp >= 0, sp <= 1, P >= 0, P <= 1, n <= N, k >= 1, k <= n)
  
  # Probability of testing positive and negative:
  APpos <- P * se + (1 - P) * (1 - sp)
  
  # APFree is the probability of a positive result in an uninfected herd:
  APfree <- (1 - sp)
  AP.df <- data.frame(pos = APpos, free = APfree)
  
  # Sampling fraction:
  sfrac <- as.numeric(n / N)
  
  D <- max(1, ceiling(P * N - 1e-8))
  
  # Diseased animals in the sample:
  j <- 0:min(D, n)   
  
  # Probability of less than k positives, given j diseased sampled:
  pneg <- sapply(j, function(j){
    # True positives:
    x <- 0:min(j, k - 1)   
    sum(stats::dbinom(x = x, size = j, prob = se) * stats::pbinom(k - 1 - x, n - j, 1 - sp))
  })
  
  HSe <- 1 - sum(stats::dhyper(x = j, m = D, n = N - D, k = n) * pneg)
  HSp <- stats::pbinom(q = k - 1, size = n, prob = 1 - sp)
  
  rval.ls <- list(sfraction = sfrac, AP = AP.df, herd = data.frame(HSe = HSe, HSp = HSp))
  return(rval.ls)
}
