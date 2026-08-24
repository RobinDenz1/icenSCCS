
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
  d_events <- unique(d_events)
  
  return(d_events)
}

prob_Y <- function(data, log_rr) {
  base_p <- fcase(
    data$.time < 100, 0.00001,
    data$.time >= 100 & data$.time < 200, 0.001,
    data$.time >= 200 & data$.time < 300, 0.0000001,
    data$.time >= 300 & data$.time < 400, 0.0001,
    data$.time >= 400 & data$.time < 500, 0.00005,
    data$.time >= 500 & data$.time < 600, 0.0005,
    data$.time >= 600 & data$.time < 700, 0.000001,
    data$.time >= 700 & data$.time < 800, 0.00001,
    data$.time >= 800 & data$.time < 900, 0.0000001,
    data$.time >= 900, 0.0001
  )
  
  p <- base_p * 0.1 * 3^data$U * exp(log_rr)^data$A
  return(p)
}

## generates a single dataset
create_data <- function(n_sim, tau, log_rr, scenario=1) {
  
  # define DAG
  if (scenario==1) {
    dag <- empty_dag() +
      node("U", type="rnorm") +
      node_td("A", type="next_time", formula= ~ log(0.001) + U*log(2),
              link="log", event_duration=tau, immunity_duration=Inf) +
      node_td("Y", type="next_time",
              formula= ~ log(0.00001) + U*log(3) + A*eval(log_rr),
              link="log", event_duration=1, immunity_duration=Inf)
    
    data <- sim_discrete_event(dag, n_sim=n_sim, max_t=1000,
                               censor_at_max_t=TRUE, target_event="Y")
  } else if (scenario==2) {
    dag <- empty_dag() +
      node("U", type="rbernoulli") +
      node_td("A", type="next_time", formula= ~ log(0.001) + U*log(2),
              link="log", event_duration=tau, immunity_duration=Inf) +
      node_td("Y", type="next_time", prob_fun=prob_Y, distr_fun=rtexp,
              event_duration=1, immunity_duration=1, log_rr=log_rr)
    
    data <- sim_discrete_event(dag, n_sim=n_sim, max_t=1000,
                               censor_at_max_t=TRUE, target_event="Y",
                               redraw_at_t = seq(100, 900, 100))
  }
  
  return(data)
}
