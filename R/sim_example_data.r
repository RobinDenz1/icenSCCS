
## simulate some example data with interval-censored events
#' @importFrom data.table :=
#' @importFrom data.table copy
#' @importFrom simDAG empty_dag
#' @importFrom simDAG node
#' @importFrom simDAG node_td
#' @importFrom simDAG sim_discrete_event
#' @export
sim_example_data <- function(n, irr, risk_period=40, basehaz="constant",
                             cens_width=100, max_t=1000,
                             keep_overlap_events=FALSE) {
  
  any_Y <- Y <- .id <- NULL
  
  check_inputs_sim_example_data(n=n, irr=irr, basehaz=basehaz,
                                cens_width=cens_width, max_t=max_t,
                                risk_period=risk_period)
  
  requireNamespace("simDAG", quietly=TRUE)
  
  if (basehaz=="constant") {
    basehaz_Y <- basehaz_constant
  } else if (basehaz=="piecewise") {
    basehaz_Y <- basehaz_piecewise
  } else if (basehaz=="smooth") {
    basehaz_Y <- basehaz_smooth
  }
  
  # define causal DAG
  dag <- empty_dag() +
    node("U", type="rnorm") +
    node_td("A", type="next_time", formula= ~ U*log(2), model="cox",
            surv_dist=basehaz_exposure, extrapolate=TRUE,
            basehaz_grid=seq(0.5, max_t + 1000, 0.5),
            event_duration=risk_period) +
    node_td("Y", type="next_time", model="cox", surv_dist=basehaz_Y,
            basehaz_grid=seq(0.5, max_t + 1000, 0.5),
            formula= ~ U*log(3) + A*eval(log(irr)),
            event_duration=1, immunity_duration=1, extrapolate=TRUE)
  
  # raw data with exact events
  data <- sim_discrete_event(dag=dag, n_sim=n, max_t=max_t,
                             censor_at_max_t=TRUE, target_event="Y")
  
  # take only individuals who every experienced an event
  data[, any_Y := any(Y), by=.id]
  data <- subset(data, any_Y==TRUE)
  
  # extract exact event times
  d_events <- times_from_start_stop(
    data = data,
    id = ".id",
    name = "Y",
    type = "event",
    time_name = ".time"
  )
  
  # extract exact exposure times
  d_exposures <- times_from_start_stop(
    data = data,
    id = ".id",
    name = "A",
    type = "var",
    time_name = ".time"
  )
  
  # make the events interval-censored
  d_events_cens <- apply_interval_censoring(
    d_events = copy(d_events),
    cens_width = cens_width,
    max_t = max_t,
    keep_overlap_events = keep_overlap_events
  )
  
  # put all datasets together
  out <- list(
    full = data,
    exposures = d_exposures,
    events = d_events,
    events_cens = d_events_cens
  )
  
  return(out)
}

## apply censoring + create event periods
# NOTE: for convenience, we are gonna look at the case where we have event
#       observations every "cens_width" days, so that everyones events
#       are interval-censored on the same grid
#' @importFrom data.table :=
#' @importFrom data.table setcolorder
apply_interval_censoring <- function(d_events, cens_width, max_t,
                                     keep_overlap_events=FALSE,
                                     offset=0) {
  
  start <- stop <- .time <- NULL
  
  d_events[, stop  := offset + ceiling((.time - offset) / cens_width) * 
             cens_width]
  d_events[, start := stop - cens_width]
  d_events[, stop  := pmin(stop, max_t)]
  d_events[, .time := NULL]
  
  if (!keep_overlap_events) {
    d_events <- unique(d_events)
  }
  
  setcolorder(d_events, neworder=c(colnames(d_events)[1], "start", "stop"))
  
  return(d_events)
}

## constant baseline hazard
basehaz_constant <- function(t) {
  return(rep(0.00002, length(t)))
}

## smooth baseline hazard shape
smooth_shape <- function(t) {
  out <- 1 +
    # broad oscillation
    0.25 * cos(2 * pi * t / 900) +
    
    # medium-frequency oscillation
    0.18 * sin(2 * pi * t / 260 + 0.4) +
    
    # three localized peaks
    0.55 * exp(-0.5 * ((t - 240) / 45)^2) +
    0.75 * exp(-0.5 * ((t - 630) / 60)^2) +
    0.50 * exp(-0.5 * ((t - 900) / 40)^2)
  return(out)
}

## scaling factor used to ensure same cumulative baseline hazard,
## 0.0108 / integrate(smooth_shape, lower = 0, upper = 1080)$value
basehaz_smooth <- function(t) {
  return(8.033459e-06 * 2 * smooth_shape(t))
}

## piece-wise constant baseline hazard
basehaz_piecewise <- function(t) {
  
  # baseline hazard at pieces
  h <- c(0.000005, 0.000008, 0.000020, 0.000010, 0.000006,
         0.000007, 0.000015, 0.000018, 0.000008, 0.000005,
         0.000004)
  widths <- c(rep(100, 10), 80)
  
  # normalize to cumulative hazard = 0.0216 over [0, 1080]
  h <- h * (0.0216 / sum(h * widths))
  
  # piecewise constant lookup
  i <- findInterval(t, seq(100, 1000, by=100)) + 1L
  
  return(h[i])
}

## smooth seasonal exposure baseline hazard
exposure_shape <- function(t) {
  phase <- 2 * pi * (t - 300) / 365
  out <- 1 + 0.50 * cos(phase) + 0.15 * cos(2 * phase)
  return(out)
}

## exposure baseline hazard with the constant coming from:
## integrate(exposure_shape, lower=0, upper=1080)$value / 1080
basehaz_exposure <- function(t) {
  return(0.001 * exposure_shape(t) / 0.9970182)
}
