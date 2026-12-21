epi.betapertbuster <- function(mode, q05, q95, conf.level = 0.95, max.iter = 1000) {
  
  # -------------------------------------------------------------------------
  # Internal optimiser: fits min, max, and lambda to match q05 and q95
  # -------------------------------------------------------------------------
  fit_beta_pert_auto <- function(mode, q05, q95) {
    
    objective <- function(params) {
      min_val <- params[1]
      max_val <- params[2]
      lambda  <- params[3]
      
      if (min_val >= mode || max_val <= mode ||
          lambda <= 0.01  || min_val >= max_val) return(1e10)
      
      mean_val <- (mode + lambda * min_val + lambda * max_val) / (2 * lambda + 1)
      
      a <- ((mean_val - min_val) * (2 * lambda + 1)) / (max_val - min_val) * (lambda + 1) / lambda
      b <- a * (max_val - mean_val) / (mean_val - min_val)
      
      if (a <= 0 || b <= 0) return(1e10)
      
      est_q05  <- stats::qbeta(0.05, a, b) * (max_val - min_val) + min_val
      est_q95 <- stats::qbeta(0.95, a, b) * (max_val - min_val) + min_val
      
      return((est_q05 - q05)^2 + (est_q95 - q95)^2)
    }
    
    result <- tryCatch({
      stats::optim(
        par    = c(0.01, 0.99, 4),
        fn     = objective,
        method = "L-BFGS-B",
        lower  = c(0, 0, 0.01),
        upper  = c(1, 1, 100.00),
        control = list(maxit = max.iter)
      )
    }, error = function(e) NULL)
    
    if (is.null(result) || result$convergence != 0) return(NULL)
    
    min_val  <- result$par[1]
    max_val  <- result$par[2]
    lambda   <- result$par[3]
    
    mean_val <- (mode + lambda * min_val + lambda * max_val) / (2 * lambda + 1)
    
    a <- ((mean_val - min_val) * (2 * lambda + 1)) / (max_val - min_val) * (lambda + 1) / lambda
    b <- a * (max_val - mean_val) / (mean_val - min_val)
    
    list(shape1 = round(a, digits = 3), shape2 = round(b, digits = 3), lambda = round(lambda, digits = 3),
      min = round(min_val, digits = 3), max = round(max_val, digits = 3))
  }
  
  
  # -------------------------------------------------------------------------
  # Input validation
  # -------------------------------------------------------------------------
  if (q05 >= mode) {
    stop("Error: q05 must be less than the mode.")
  }
  if (q95 <= mode) {
    stop("Error: q95 must be greater than the mode.")
  }
  if (q05 >= q95) {
    stop("Error: q05 must be less than q95.")
  }
  if (conf.level <= 0 || conf.level >= 1) {
    stop("Error: conf.level must be between 0 and 1.")
  }
  
  # -------------------------------------------------------------------------
  # Fit the distribution
  # -------------------------------------------------------------------------
  fit <- fit_beta_pert_auto(mode = mode, q05 = q05, q95 = q95)
  
  if (is.null(fit)) {
    stop("Could not fit Beta-PERT distribution. Check that inputs are consistent.")
  }
  
  shape1  <- fit$shape1
  shape2  <- fit$shape2
  lambda  <- fit$lambda
  min_val <- fit$min
  max_val <- fit$max
  
  
  # -------------------------------------------------------------------------
  # Derive summary statistics on the scaled distribution
  # -------------------------------------------------------------------------
  # Draw a large sample scaled to [min_val, max_val]
  
  set.seed(42)
  samples <- stats::rbeta(n = 1e6, shape1 = shape1, shape2 = shape2) * (max_val - min_val) + min_val
  
  .mean <- mean(samples)
  .median <- stats::median(samples)
  .var <- stats::var(samples)
  
  # Confidence interval on the scaled distribution
  lower <- stats::quantile(samples, probs = (1 - conf.level) / 2, names = FALSE)
  upper <- stats::quantile(samples, probs = 1 - (1 - conf.level) / 2, names = FALSE)
  
  # Fitted 5th and 95th percentiles (for verification):
  fitted_q05  <- stats::quantile(samples, probs = 0.05, names = FALSE)
  fitted_q95 <- stats::quantile(samples, probs = 0.95, names = FALSE)
  
  
  # -------------------------------------------------------------------------
  # Expression summarising the elicitation
  # -------------------------------------------------------------------------
  exp <- paste0(
    "My best estimate of the mode is ", mode,
    ", with a 5th percentile of ", q05,
    " and a 95th percentile of ", q95, "."
  )
  
  
  # -------------------------------------------------------------------------
  # Return value (mirrors epi.betabuster style)
  # -------------------------------------------------------------------------
  rval.ls <- list(
    shape1     = shape1,
    shape2     = shape2,
    lambda     = lambda,
    min        = min_val,
    max        = max_val,
    mode       = mode,
    mean       = round(.mean, digits = 4),
    median     = round(.median, digits = 4),
    variance   = round(.var, digits = 6),
    lower      = round(lower, digits = 4),
    upper      = round(upper, digits = 4),
    fitted.q05 = round(fitted_q05, digits = 4),
    fitted.q95 = round(fitted_q95, digits = 4),
    conf.level = conf.level,
    exp        = exp)
  
  return(rval.ls)
}
