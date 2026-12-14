
## the log-likelihood given the event times
loglik_const <- function(beta, d11, d01, d10, d00) {
  theta <- exp(beta)
  return(sum(log(d01 + theta * d11) - log((d01 + d00) + theta * (d11 + d10))))
}

## full fitting function that just maximizes the likelihood
## assuming a constant baseline hazard function
fit_ic_sccs_const <- function(d_periods, optim_method="BFGS", conf_int=TRUE,
                              conf_level=0.95, ...) {
  
  # run numerical optimization
  fit <- stats::optim(
    par = 0,
    fn = function(beta) {
      -loglik_const(beta, d11=d_periods$d11, d10=d_periods$d10,
                    d01=d_periods$d01, d00=d_periods$d00)
    },
    method = optim_method,
    hessian = conf_int,
    control = list(...)
  )
  
  # check convergence
  if (fit$convergence != 0) {
    warning("Optimization did not converge: ", fit$message, call.=FALSE)
  }
  
  # main effect
  beta_hat <- fit$par
  
  if (conf_int) {
    
    # standard error
    se_beta <- sqrt(1 / fit$hessian[1,1])
    
    # wald test
    z_beta <- beta_hat / se_beta
    p_value <- 2 * stats::pnorm(-abs(z_beta))
    
    # confidence interval on log-scale
    beta_lower <- beta_hat + stats::qnorm((1 - conf_level) / 2) * se_beta
    beta_upper <- beta_hat + stats::qnorm(1 - (1 - conf_level) / 2) * se_beta
    
    # confidence interval on IRR scale
    IRR_lower <- exp(beta_lower)
    IRR_upper <- exp(beta_upper)
  } else {
    se_beta <- z_beta <- p_value <- beta_lower <- beta_upper <-
      IRR_lower <- IRR_upper <- NULL
  }
  
  # put together output
  out <- list(
    beta = beta_hat,
    IRR = exp(beta_hat),
    SE = se_beta,
    CI_beta = c(lower=beta_lower, upper=beta_upper),
    CI_IRR = c(lower=IRR_lower, upper=IRR_upper),
    z = z_beta,
    p_value = p_value,
    lambda = NULL,
    gamma = NULL,
    hessian = fit$hessian,
    vcov = if (conf_int) 1 / fit$hessian else NULL,
    logLik = -fit$value,
    convergence = fit$convergence,
    message = fit$message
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
fit_ic_sccs_strat <- function(d_periods, optim_method="BFGS", conf_int=TRUE,
                              conf_level=0.95, kind="piecewise", ...) {
  
  # final data preparation
  K <- max(d_periods$k)
  obj <- prepare_ic_sccs(d_periods=d_periods, K=K)
  
  # run numerical optimization
  fit <- stats::optim(
    par = c(0, rep(0, K-1)),
    fn = function(par) {
      -loglik_strat(par, obj=obj)
    },
    method = optim_method,
    hessian = conf_int,
    control = list(...)
  )
  
  # check convergence
  if (fit$convergence != 0) {
    warning("Optimization did not converge: ", fit$message, call.=FALSE)
  }
  
  # exposure effect
  beta_hat <- fit$par[1]
  
  # relative baseline hazards
  lambda_hat <- c(1, exp(fit$par[-1]))
  
  # try to estimate variance-covariance matrix
  if (conf_int) {
    vcov <- tryCatch(
      solve(fit$hessian),
      error = function(e) {
        warning("Could not invert the Hessian. ",
                "The observed information may be singular or ill-conditioned.",
                call.=FALSE)
        return(NA)
        }
    )
    vcov <- (vcov + t(vcov)) / 2
    se_beta <- sqrt(vcov[1, 1])
    
    # wald test
    z_beta <- beta_hat / se_beta
    p_value <- 2 * stats::pnorm(-abs(z_beta))
    
    # confidence interval on log-scale
    beta_lower <- beta_hat + stats::qnorm((1 - conf_level) / 2) * se_beta
    beta_upper <- beta_hat + stats::qnorm(1 - (1 - conf_level) / 2) * se_beta
    
    # confidence interval on IRR scale
    IRR_lower <- exp(beta_lower)
    IRR_upper <- exp(beta_upper)
    
  } else {
    vcov <- se_beta <- z_beta <- p_value <- beta_lower <- beta_upper <-
      IRR_lower <- IRR_upper <- NULL
  }
  
  if (kind=="piecewise") {
    lambda <- lambda_hat
    gamma <- NULL
  } else if (kind=="smooth") {
    lambda <- NULL
    gamma <- lambda_hat
  }
  
  # put together output
  out <- list(
    beta = beta_hat,
    IRR = exp(beta_hat),
    SE = se_beta,
    CI_beta = c(lower=beta_lower, upper=beta_upper),
    CI_IRR = c(lower=IRR_lower, upper=IRR_upper),
    z = z_beta,
    p_value = p_value,
    lambda = lambda,
    gamma = gamma,
    hessian = fit$hessian,
    vcov = vcov,
    logLik = -fit$value,
    convergence = fit$convergence,
    message = fit$message
  )
  
  return(out)
}
