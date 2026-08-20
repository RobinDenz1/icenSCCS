
## given start-stop data, extract event times and exposure times
extract_times <- function(data, only_exposed=TRUE) {
  
  # extract event and exposure times only for individuals who were ever
  # exposed and who experienced an event
  data[, any_Y := any(Y), by=.id]
  data[, any_A := any(A), by=.id]
  
  if (only_exposed) {
    data <- subset(data, any_A==TRUE & any_Y==TRUE)
  } else {
    data <- subset(data, any_Y==TRUE)
  }
  
  # extract times
  d_events <- times_from_start_stop(data=data, id=".id", name="Y", type="event",
                                    time_name=".time")
  d_exposures <- times_from_start_stop(data=data, id=".id", name="A",
                                       type="var", time_name=".time")
  
  out <- list(d_events=d_events,
              d_exposures=d_exposures)
  return(out)
}

## apply censoring + create event periods
# NOTE: for convenience, I am gonna look at the case where we have event
#       observations every "cens_width" days, so that everyones events
#       are interval-censored on the same grid
apply_interval_censoring <- function(d_events, cens_width) {
  
  d_events[, start := (floor(.time / cens_width))*cens_width]
  d_events[, stop := (floor(.time / cens_width) + 1)*cens_width]
  d_events[, .time := NULL]
  d_events[, Y := 1]
  d_events <- unique(d_events)
  
  return(d_events)
}

## given exact exposure times and interval-censored events
## obtain a start-stop dataset appropriate for further processing
get_full_start_stop <- function(d_exposures, d_events, tau, cuts=NULL) {
  
  # create exposure periods
  d_exposures[, start := .time]
  d_exposures[, stop := .time + tau]
  d_exposures[, .time := NULL]
  d_exposures[, A := 1]
  
  if (!is.null(cuts)) {
    # create dataset of cut-points
    d_cuts <- data.table(start=cuts, stop=shift(cuts, -1))
    d_cuts <- subset(d_cuts, !is.na(stop))
    d_cuts[, k := seq_len(.N)]
    
    # fill with .ids
    ids <- unique(c(d_exposures$.id, d_events$.id))
    d_cuts <- d_cuts[rep(seq_len(length(cuts)-1), each=length(ids))]
    d_cuts[, .id := rep(ids, times=length(cuts)-1)]
    setkey(d_cuts, .id, start)
    
    dlist <- list(d_exposures, d_events, d_cuts)
  } else {
    dlist <- list(d_exposures, d_events)
  }
  
  # create needed start-stop data format
  d_cens <- merge_start_stop(dlist=dlist, by=".id", first_time=0,
                             last_time=1000, defaults=list(A=0, Y=0))
  d_cens[, dur := stop - start]

  return(d_cens)
}

## calculates the required integrals d_{ayik} per person
get_period_data <- function(data) {
  
  if ("k" %in% colnames(data)) {
    d_times <- data[, .(value = sum(dur)), by=c(".id", "A", "Y", "k")]
    d_times[, strata := paste0("d", A, Y)]
    d_times <- dcast(d_times, .id + k ~ strata, value.var="value", fill=0)
  } else {
    d_times <- data[, .(value = sum(dur)), by=c(".id", "A", "Y")]
    d_times[, strata := paste0("d", A, Y)]
    d_times <- dcast(d_times, .id ~ strata, value.var="value", fill=0)
  }

  return(d_times)
}

## the log-likelihood given the event times
loglik_const <- function(beta, d11, d01, d10, d00) {
  theta <- exp(beta)
  sum(log(d01 + theta * d11) - log((d01 + d00) + theta * (d11 + d10)))
}

## full fitting function that just maximizes the negative log-likelihood
fit_ic_sccs_const <- function(d11, d01, d10, d00) {

  fit <- optim(
    par = 0,
    fn = function(beta) {
      -loglik_const(beta, d11=d11, d10=d10, d01=d01, d00=d00)
    },
    method = "BFGS",
    hessian = TRUE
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

## pre-process the periods data into fitting matrices, so we can
## calculate the log-likelihood using matrix multiplication
prepare_ic_sccs <- function(d_periods, K) {
  
  ids <- unique(d_periods$.id)
  
  # Put everything into n x K matrices
  D01 <- matrix(0, nrow=length(ids), ncol=K)
  D11 <- matrix(0, nrow=length(ids), ncol=K)
  D00 <- matrix(0, nrow=length(ids), ncol=K)
  D10 <- matrix(0, nrow=length(ids), ncol=K)
  
  i <- match(d_periods$.id, ids)
  k <- d_periods$k
  
  D01[cbind(i, k)] <- d_periods$d01
  D11[cbind(i, k)] <- d_periods$d11
  D00[cbind(i, k)] <- d_periods$d00
  D10[cbind(i, k)] <- d_periods$d10
  
  out <- list(
    D01 = D01,
    D11 = D11,
    D00 = D00,
    D10 = D10,
    n = length(ids),
    K = K
  )
  
  return(out)
}

## the log-likelihood with piece-wise constant baseline hazard
loglik_pcbh <- function(par, obj) {
  
  beta <- par[1]
  theta <- exp(beta)
  
  lambda <- c(1, exp(par[-1]))
  
  # individual-level numerator and denominator
  N <- (obj$D01 + theta * obj$D11) %*% lambda
  D <- (obj$D01 + obj$D00 + theta * (obj$D11 + obj$D10)) %*% lambda
  
  sum(log(N) - log(D))
}

## full fitting function that just maximizes the negative log-likelihood,
## assuming a piece-wise constant baseline hazard
fit_ic_sccs_pcbh <- function(d_periods, K) {
  
  obj <- prepare_ic_sccs(d_periods=d_periods, K=K)
  
  fit <- optim(
    par = c(0, rep(0, K-1)),
    fn = function(par) {
      -loglik_pcbh(par, obj=obj)
    },
    method = "BFGS",
    hessian = FALSE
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
