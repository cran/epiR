epi.tcovar <- function(se1, se2, sp1, sp2, f.pos = NULL, f.neg = NULL, scale = c("max", "range")){
  
  stopifnot(all(c(se1, se2, sp1, sp2) >= 0 & c(se1, se2, sp1, sp2) <= 1))
  scale <- match.arg(scale)
  
  # Frechet bounds for disease positive individuals:
  pos.df <- data.frame(
    min = pmax(0, se1 + se2 - 1) - se1 * se2,
    max = pmin(se1, se2) - se1 * se2)
  
  # Fréchet bounds for disease negative individuals (same whether written using Sp or FP):
  neg.df <- data.frame(
    min = pmax(0, sp1 + sp2 - 1) - sp1 * sp2,
    max = pmin(1 - sp1, 1 - sp2) - (1 - sp1) * (1 - sp2))
  
  # Covariance as a fraction f (0 to 1) of the feasible limits:
  #   scale = "max":   covar = f * max               (f = 0 is independence)
  #   scale = "range": covar = min + f * (max - min) (f = 0 is the minimum)
  frac <- function(b, f){
    if (is.null(f)) return(NULL)
    stopifnot(all(f >= 0 & f <= 1))
    if (scale == "max") f * b$max else b$min + f * (b$max - b$min)
  }
  pos.df$covar.pos <- frac(pos.df, f.pos)
  neg.df$covar.neg <- frac(neg.df, f.neg)
  
  list(pos = pos.df, neg = neg.df)
}