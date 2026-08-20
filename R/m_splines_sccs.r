
get_mspline_data <- function(data, knots, degree=3,
                             Boundary.knots=c(0, 1000)) {
  
  # calculate the integrated M-spline basis at every
  # start and stop time appearing in the data.
  I_start <- splines2::iSpline(
    x = data$start,
    knots = knots,
    degree = degree,
    Boundary.knots = Boundary.knots,
    intercept = TRUE
  )
  
  I_stop <- splines2::iSpline(
    x = data$stop,
    knots = knots,
    degree = degree,
    Boundary.knots = Boundary.knots,
    intercept = TRUE
  )
  
  # each column corresponds to one M-spline basis function.
  # integral of M_j(t) over (start, stop].
  spline_durations <- I_stop - I_start
  
  K <- ncol(spline_durations)
  
  # put the spline integrals into a long data.table
  d_long <- data.table(
    .id = data$.id,
    A = data$A,
    Y = data$Y
  )
  
  d_long <- cbind(
    d_long,
    as.data.table(spline_durations)
  )
  
  # Rename spline columns
  setnames(
    d_long,
    old = names(d_long)[4:(3 + K)],
    new = paste0("M", seq_len(K))
  )
  
  # Aggregate within person and A/Y category
  d_long <- d_long[, lapply(.SD, sum), by = .(.id, A, Y),
                   .SDcols = paste0("M", seq_len(K))]
  
  # Put A/Y categories into separate columns
  d_long[, strata := paste0("d", A, Y)]
  
  # Convert to wide format
  d_wide <- melt(
    d_long,
    id.vars = c(".id", "A", "Y", "strata"),
    measure.vars = paste0("M", seq_len(K)),
    variable.name = "basis",
    value.name = "value"
  )
  
  d_wide <- dcast(d_wide, .id + basis ~ strata, value.var="value", fill=0)
  
  # Convert basis name M1, M2, ... to integer
  d_wide[, j := as.integer(sub("M", "", basis))]
  d_wide[, basis := NULL]
  
  setorder(d_wide, .id, j)
  
  return(d_wide)
}

prepare_mspline_sccs <- function(d_periods, K) {
  
  ids <- unique(d_periods$.id)
  
  D01 <- matrix(0, nrow = length(ids), ncol = K)
  D11 <- matrix(0, nrow = length(ids), ncol = K)
  D00 <- matrix(0, nrow = length(ids), ncol = K)
  D10 <- matrix(0, nrow = length(ids), ncol = K)
  
  i <- match(d_periods$.id, ids)
  j <- d_periods$j
  
  D01[cbind(i, j)] <- d_periods$d01
  D11[cbind(i, j)] <- d_periods$d11
  D00[cbind(i, j)] <- d_periods$d00
  D10[cbind(i, j)] <- d_periods$d10
  
  list(
    D01 = D01,
    D11 = D11,
    D00 = D00,
    D10 = D10,
    n = length(ids),
    K = K
  )
}

loglik_mspline <- function(par, obj) {
  
  beta <- par[1]
  theta <- exp(beta)
  
  # Relative M-spline coefficients
  gamma <- c(1, exp(par[-1]))
  
  # Numerator
  N <- (obj$D01 + theta * obj$D11) %*% gamma
  
  # Denominator
  D <- (obj$D01 + obj$D00 + theta * (obj$D11 + obj$D10)) %*% gamma
  
  sum(log(N) - log(D))
}

fit_ic_sccs_mspline <- function(d_periods) {
  
  K <- max(d_periods$j)
  
  obj <- prepare_mspline_sccs(
    d_periods = d_periods,
    K = K
  )
  
  fit <- optim(
    par = c(0, rep(0, K - 1)),
    fn = function(par) {
      -loglik_mspline(
        par,
        obj = obj
      )
    },
    method = "BFGS"
  )
  
  beta_hat <- fit$par[1]
  
  gamma_hat <- c(
    1,
    exp(fit$par[-1])
  )
  
  out <- list(
    beta = beta_hat,
    RR = exp(beta_hat),
    gamma = gamma_hat,
    K = K,
    convergence = fit$convergence,
    logLik = -fit$value
  )
  return(out)
}
