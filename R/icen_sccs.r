
## main function of the package, estimates the SCCS with
## interval-censored events
#' @importFrom data.table copy
#' @importFrom data.table as.data.table
#' @importFrom data.table setnames
#' @export
icen_sccs <- function(exposures, events, id, risk_period, max_t,
                      time="time", start="start", stop="stop",
                      basehaz="constant", cuts=NULL, knots=NULL, degree=3,
                      optim_method="BFGS", ...) {
  
  check_inputs_icen_sccs(exposures=exposures, events=events, id=id,
                         risk_period=risk_period, max_t=max_t,
                         time=time, start=start, stop=stop, basehaz=basehaz,
                         cuts=cuts, knots=knots, degree=degree)
  
  d_exposures <- as.data.table(copy(exposures))
  d_events <- as.data.table(copy(events))
  
  # rename for internal consistency
  setnames(d_exposures, old=c(id, time), new=c(".id", ".time"))
  setnames(d_events, old=c(id, start, stop), new=c(".id", ".start", ".stop"))
  
  # correct id - event representation
  ltimes <- prepare_times(list(d_exposures=d_exposures, d_events=d_events))
  
  # create dataset with needed periods
  if (is.null(cuts)) {
    cuts <- c(0, knots, max_t)
  }
  
  d_full <- get_full_start_stop(
    d_exposures = ltimes$d_exposures,
    d_events = ltimes$d_events,
    tau = risk_period,
    max_t = max_t,
    cuts = cuts
  )
  
  # calculate period durations / M-spline integrals
  if (basehaz %in% c("constant", "piecewise")) {
    d_periods <- get_period_data(data=d_full)
  } else if (basehaz=="spline") {
    d_periods <- get_mspline_data(data=d_full, knots=knots, degree=degree,
                                  boundary_knots=c(0, max_t))
  }
  
  # get maximum likelihood estimate
  if (basehaz=="constant") {
    fit <- fit_ic_sccs_const(d_periods, optim_method=optim_method, ...)
  } else if (basehaz %in% c("piecewise", "spline")) {
    fit <- fit_ic_sccs_strat(d_periods, optim_method=optim_method, ...)
  }
  
  # put together output
  # TODO: what should it look like?
  out <- list(
    d_periods=d_periods,
    fit=fit
  )
  
  return(out)
}
