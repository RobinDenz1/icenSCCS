
## estimate either standard or spline-based SCCS
estimate_sccs <- function(data, spline=FALSE, cuts=NULL, df, conf_int=FALSE) {
  
  data <- copy(data)
  
  # keep only individuals with at least one event
  data[, any_Y := any(Y), by=.id]
  data <- subset(data, any_Y == TRUE)
  
  # extract event times
  d_events <- times_from_start_stop(data, id=".id", name="Y", type="event",
                                    time_name=".time")
  
  # new start-stop data, ignoring everything but A
  d_sccs <- simplify_start_stop(data, id=".id", cols="A")
  
  # add time-categories if spline based method is used
  if (spline) {
    
    # create dataset of cut-points
    d_cuts <- data.table(start=cuts, stop=shift(cuts, -1))
    d_cuts <- subset(d_cuts, !is.na(stop))
    d_cuts[, k := seq_len(.N)]
    
    # fill with .ids
    ids <- unique(d_sccs$.id)
    d_cuts <- d_cuts[rep(seq_len(length(cuts)-1), each=length(ids))]
    d_cuts[, .id := rep(ids, times=length(cuts)-1)]
    setkey(d_cuts, .id, start)
    
    d_sccs <- merge_start_stop(d_sccs, d_cuts, by=".id")
  }
  
  # re-add outcome indicator
  d_sccs[, outcome := FALSE]
  d_sccs[d_events,
         on = ".id",
         outcome := outcome | (start < .time & .time <= stop)]
  
  # add interval length
  d_sccs[, interval := (stop - start)]
  
  # fit conditional Poisson model
  if (!spline) {
    sccs_mod <- survival::clogit(outcome ~ A + strata(.id) +
                                   offset(log(interval)), data=d_sccs)
  } else {
    d_sccs[, time_point := (start + stop) / 2]
    sccs_mod <- survival::clogit(outcome ~ A + strata(.id) +
                                   offset(log(interval)) + ns(time_point, df=df),
                                 data=d_sccs)
  }
  
  if (conf_int) {
    ci <- as.vector(confint(sccs_mod)[1,1:2])
    SE <- sqrt(vcov(sccs_mod)["ATRUE", "ATRUE"])
  } else {
    ci <- c(NA, NA)
    SE <- NA
  }
  names(ci) <- c("lower", "upper")
  beta <- as.vector(coef(sccs_mod))[1]
  out <- list(beta=beta, CI_beta=ci, SE=SE)
  
  return(out)
}

## given simulated data, returns a "full" start-stop dataset in which
## an exact event time is included that was derived from some imputation
## method, using only the interval-censored information
impute_icens <- function(ldata, risk_period, type="midpoint", max_t) {
  
  # prepare exposures
  d_exposures <- copy(ldata$exposures)
  d_exposures[, start := .time]
  d_exposures[, stop := start + risk_period]
  d_exposures[, .time := NULL]
  d_exposures[, A := TRUE]
  
  # prepare events
  d_events <- copy(ldata$events_cens)
  
  if (type=="midpoint") {
    d_events[, time := start + ((stop - start) / 2)]
  } else if (type=="random") {
    d_events[, time := stats::runif(n=.N, min=start, max=stop)]
  }
  
  d_events[, start := NULL]
  d_events[, stop := NULL]
  
  # put back together as start-stop data
  d_full <- merge_start_stop(
    dlist=list(d_exposures),
    by=".id",
    event_times=d_events,
    first_time=0,
    last_time=max_t,
    defaults=list(A=0)
  )
  
  setnames(d_full, old="status", new="Y")
  
  return(d_full)
}
