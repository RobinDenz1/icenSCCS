
## main function of the package, estimates the SCCS with
## interval-censored events
#' @importFrom data.table copy
#' @importFrom data.table as.data.table
#' @importFrom data.table setnames
#' @export
icen_sccs <- function(exposures, events, id, risk_period, obs_start=0,
                      obs_end, time="time", start="start", stop="stop",
                      conf_int=TRUE, conf_level=0.95,
                      basehaz="constant", cuts=NULL, knots=NULL, degree=3,
                      optim_method="BFGS", ...) {
  
  check_inputs_icen_sccs(exposures=exposures, events=events, id=id,
                         risk_period=risk_period, obs_start=obs_start,
                         obs_end=obs_end, time=time, start=start, stop=stop,
                         basehaz=basehaz, cuts=cuts, knots=knots, degree=degree,
                         conf_int=conf_int, conf_level=conf_level)
  
  d_exposures <- as.data.table(copy(exposures))
  d_events <- as.data.table(copy(events))
  
  # rename for internal consistency
  setnames(d_exposures, old=c(id, time), new=c(".id", ".time"))
  setnames(d_events, old=c(id, start, stop), new=c(".id", ".start", ".stop"))
  
  if (is.data.frame(obs_start)) {
    obs_start <- as.data.table(copy(obs_start))
    setnames(obs_start, old=c(id, time), new=c(".id", ".time"))
  }
  
  if (is.data.frame(obs_end)) {
    obs_end <- as.data.table(copy(obs_end))
    setnames(obs_end, old=c(id, time), new=c(".id", ".time"))
  }
  
  # correct id - event representation
  ltimes <- prepare_times(list(d_exposures=d_exposures, d_events=d_events),
                          obs_start=obs_start, obs_end=obs_end)
  
  if (basehaz=="constant" && !is.null(cuts)) {
    warning("Argument 'cuts' is ignored if basehaz='constant'.", call.=FALSE)
    cuts <- NULL
  }
  
  # create dataset with needed periods
  d_full <- get_full_start_stop(
    d_exposures = ltimes$d_exposures,
    d_events = ltimes$d_events,
    tau = risk_period,
    obs_start = ltimes$obs_start,
    obs_end = ltimes$obs_end,
    cuts = cuts
  )
  
  # calculate period durations / M-spline integrals
  if (basehaz %in% c("constant", "piecewise")) {
    d_periods <- get_period_data(data=d_full)
  } else if (basehaz=="smooth") {
    requireNamespace("splines2", quietly=TRUE)
    d_periods <- get_mspline_data(data=d_full, knots=knots, degree=degree,
                                  boundary_knots=c(min(d_full$.start),
                                                   max(d_full$.stop)))
  }
  
  # get maximum likelihood estimate
  if (basehaz=="constant") {
    out <- fit_ic_sccs_const(d_periods, optim_method=optim_method,
                             conf_int=conf_int, conf_level=conf_level, ...)
  } else if (basehaz %in% c("piecewise", "smooth")) {
    out <- fit_ic_sccs_strat(d_periods, optim_method=optim_method,
                             conf_int=conf_int, conf_level=conf_level,
                             kind=basehaz, ...)
  }
  
  # put together output
  out$inputs <- list(
    exposures = exposures,
    events = events,
    id = id,
    risk_period = risk_period,
    obs_start = obs_start,
    obs_end = obs_end,
    min_t = min(d_full$.start),
    max_t = max(d_full$.stop),
    time = time,
    start = start,
    stop = stop,
    conf_int = conf_int,
    conf_level = conf_level,
    basehaz = basehaz,
    cuts = cuts,
    knots = knots,
    degree = degree,
    optim_method = optim_method
  )
  out$d_periods <- d_periods
  class(out) <- "icenSCCS"
  
  return(out)
}
