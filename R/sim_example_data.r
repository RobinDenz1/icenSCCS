
## simulate some example data with interval-censored events
#' @importFrom data.table :=
#' @importFrom simDAG empty_dag
#' @importFrom simDAG node
#' @importFrom simDAG node_td
#' @importFrom simDAG sim_discrete_event
#' @export
sim_example_data <- function(n, rr, risk_period=40, basehaz="constant",
                             cens_width=100, max_t=1000) {
  
  any_Y <- Y <- .id <- NULL
  
  check_inputs_sim_example_data(n=n, rr=rr, basehaz=basehaz,
                                cens_width=cens_width, max_t=max_t,
                                risk_period=risk_period)
  
  requireNamespace("simDAG", quietly=TRUE)
  
  # define causal DAG
  dag <- empty_dag() +
    node("U", type="rnorm") +
    node_td("A", type="next_time", formula= ~ log(0.001) + U*log(2),
            link="log", event_duration=risk_period, immunity_duration=Inf) +
    node_td("Y", type="next_time",
            formula= ~ log(0.00001) + U*log(3) + A*eval(log(rr)),
            link="log", event_duration=1, immunity_duration=Inf)
  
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
    d_events = d_events, cens_width=cens_width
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
apply_interval_censoring <- function(d_events, cens_width) {
  
  start <- stop <- .time <- NULL
  
  d_events[, start := (floor(.time / cens_width))*cens_width]
  d_events[, stop := (floor(.time / cens_width) + 1)*cens_width]
  d_events[, .time := NULL]
  d_events <- unique(d_events)
  
  return(d_events)
}
