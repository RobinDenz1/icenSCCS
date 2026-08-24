
## the log-likelihood given the event times
loglik_const <- function(beta, d11, d01, d10, d00) {
  theta <- exp(beta)
  sum(log(d01 + theta * d11) - log((d01 + d00) + theta * (d11 + d10)))
}

## full fitting function that just maximizes the negative log-likelihood
fit_ic_sccs_const <- function(d_periods, optim_method="BFGS", ...) {
  
  fit <- optim(
    par = 0,
    fn = function(beta) {
      -loglik_const(beta, d11=d_periods$d11, d10=d_periods$d10,
                    d01=d_periods$d01, d00=d_periods$d00)
    },
    method = optim_method,
    hessian = TRUE,
    control = list(...)
  )

  beta_hat <- fit$par
  se_beta <- sqrt(1 / fit$hessian)
  
  out <- list(
    beta = beta_hat,
    RR = exp(beta_hat),
    SE = se_beta,
    lower = exp(beta_hat - 1.96 * se_beta),
    upper = exp(beta_hat + 1.96 * se_beta)
  )
  return(out)
}

## the log-likelihood with piece-wise constant / spline based baseline hazard
loglik_strat <- function(par, obj) {
  
  beta <- par[1]
  theta <- exp(beta)
  
  # equivalent to gamma in spline based method 
  lambda <- c(1, exp(par[-1]))
  
  # individual-level numerator and denominator
  N <- (obj$D01 + theta * obj$D11) %*% lambda
  D <- (obj$D01 + obj$D00 + theta * (obj$D11 + obj$D10)) %*% lambda
  
  return(sum(log(N) - log(D)))
}

## full fitting function that just maximizes the negative log-likelihood,
## assuming a piece-wise constant baseline hazard, or using splines
fit_ic_sccs_strat <- function(d_periods, optim_method="BFGS", ...) {
  
  K <- max(d_periods$k)
  obj <- prepare_ic_sccs(d_periods=d_periods, K=K)
  
  fit <- optim(
    par = c(0, rep(0, K-1)),
    fn = function(par) {
      -loglik_strat(par, obj=obj)
    },
    method = optim_method,
    hessian = FALSE,
    control = list(...)
  )
  
  # exposure effect
  beta_hat <- fit$par[1]
  
  # relative baseline hazards
  lambda_hat <- c(1, exp(fit$par[-1]))
  
  out <- list(
    beta = beta_hat,
    RR = exp(beta_hat),
    lambda = lambda_hat,
    convergence = fit$convergence,
    message = fit$message,
    logLik = -fit$value
  )
  
  return(out)
}
