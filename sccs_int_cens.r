
## from a start-stop dataset with exact exposure and event times,
## obtain a start-stop dataset with interval-censored events
apply_interval_censoring <- function(data, tau, cens_width, cuts=NULL) {

  # extract event and exposure times only for individuals who were ever
  # exposed and who experienced an event
  data[, any_Y := any(Y), by=.id]
  data[, any_A := any(A), by=.id]
  data <- subset(data, any_A & any_Y)

  d_events <- times_from_start_stop(data=data, id=".id", name="Y", type="event",
                                    time_name=".time")
  d_exposures <- times_from_start_stop(data=data, id=".id", name="A",
                                       type="var", time_name=".time")

  # NOTE: for convenience, I am gonna look at the case where we have event
  #       observations every "cens_width" days, so that everyones events
  #       are interval-censored on the same grid

  # apply censoring + create event periods
  d_events[, start := (floor(.time / cens_width))*cens_width]
  d_events[, stop := (floor(.time / cens_width) + 1)*cens_width]
  d_events[, .time := NULL]
  d_events[, Y := 1]
  d_events <- unique(d_events)

  # create exposure periods
  d_exposures[, start := .time]
  d_exposures[, stop := .time + tau]
  d_exposures[, .time := NULL]
  d_exposures[, A := 1]
  
  if (!is.null(cuts)) {
    # create dataset of cut-points
    d_cuts <- data.table(start=cuts, stop=shift(cuts, -1))
    d_cuts <- subset(d_cuts, !is.na(stop))
    d_cuts[, .cut := paste0("(", start, ", ", stop, "]")]
    
    # fill with .ids
    ids <- unique(data$.id)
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

## given start-stop data with interval-censored events,
## transform to (weighted) duration counts per person
get_period_data <- function(data, weighted=FALSE) {
  
  # if specified, calculate baseline hazard weighted durations instead
  if (weighted) {
    basehazf <- get_basehaz_int(data)
    times <- sort(unique(c(data$start, data$stop)))
    data[, dur := integrate_basehaz(start=start, stop=stop, times=times,
                                    basehaz=basehazf)]
  }
  
  # aggregate per person and type of period
  d_times <- data[, .(value = sum(dur)), by=c(".id", "A", "Y")]
  d_times[, strata := paste0("a", A, "y", Y)]
  d_times <- dcast(d_times, .id ~ strata, value.var="value", fill=0)

  return(d_times)
}

## given interval censored data, return a function that gives the
## "baseline hazard" given time points
get_basehaz_int <- function(data) {
  
  # extract all event durations that do not overlap with any exposures
  data[, .any_overlap := any(A & Y), by=.id]
  d_basehaz <- subset(data, .any_overlap == FALSE & Y == TRUE)
  
  # estimate baseline hazard using turnbull estimator
  ic_obj <- icenReg::ic_np(formula=as.matrix(
    d_basehaz[, c("start", "stop")]
  ))
  
  # create interpolation function
  int_length <- ic_obj$T_bull_Intervals[2,] - ic_obj$T_bull_Intervals[1,]
  y <- c(0, ic_obj$p_hat / int_length)
  
  basehazf <- stepfun(x=ic_obj$T_bull_Intervals[1,], y=y)
  
  return(basehazf)
}

## vectorised exact integral calculation for start-stop periods
integrate_basehaz <- function(start, stop, times, basehazf) {
  
  # evaluate the step function at all possible x values
  y <- basehazf(times)
  
  # area contributed by each step
  dx <- diff(times)
  step_area <- y[-length(y)] * dx
  
  # cumulative integral from the first x value onwards
  cum_area <- c(0, cumsum(step_area))
  
  # map start/stop values to their positions in times
  i_start <- match(start, times)
  i_stop  <- match(stop, times)
  
  # integral from start to stop
  out <- cum_area[i_stop] - cum_area[i_start]
  return(out)
}

## the log-likelihood given the event times
loglik <- function(beta, a1y1, a0y1, a1y0, a0y0) {
  theta <- exp(beta)

  sum(
    log(a0y1 + theta * a1y1) -
      log((a0y1 + a0y0) + theta * (a1y1 + a1y0))
  )
}

## full fitting function that just maximizes the negative log-likelihood
fit_ic_sccs <- function(a1y1, a0y1, a1y0, a0y0) {

  fit <- optim(
    par = 0,
    fn = function(beta) {
      -loglik(beta, a1y1=a1y1, a1y0=a1y0, a0y1=a0y1, a0y0=a0y0)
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
