
## prepare data to represent multiple events as essentially different
## copies of the same individual
#' @importFrom data.table .N
#' @importFrom data.table :=
#' @importFrom data.table merge.data.table
prepare_times <- function(ltimes, obs_start, obs_end) {
  
  .id_event <- .id <- NULL
  
  # new id for id - event combinations
  ltimes$d_events[, .id_event := paste0(.id, "_", seq_len(.N)), by=.id]
  
  # repeat all exposures per individual for each event
  # NOTE: this keeps only individuals with at least one event and
  #       at least one exposure instance, which is fine because
  #       (1) individuals without events do not contribute
  #       (2) individuals without exposure but with event(s) are retained
  #           in later computations, because d_events directly enters the
  #           merge_start_stop() call with all=TRUE
  ltimes$d_exposures <- merge.data.table(
    ltimes$d_exposures,
    ltimes$d_events[, c(".id", ".id_event")],
    by = ".id",
    allow.cartesian = TRUE,
    all.x = FALSE,
    all.y = FALSE
  )
  
  # replace id in observation start data.frame (if supplied)
  if (is.data.frame(obs_start)) {
    obs_start <- merge.data.table(obs_start,
                                  ltimes$d_events[, c(".id", ".id_event")],
                                  by=".id", all.x=TRUE, allow.cartesian=TRUE)
    obs_start[, .id := .id_event]
    obs_start[, .id_event := NULL]
  }
  
  # replace id in observation end data.frame (if supplied)
  if (is.data.frame(obs_end)) {
    obs_end <- merge.data.table(obs_end,
                                ltimes$d_events[, c(".id", ".id_event")],
                                by=".id", all.x=TRUE, allow.cartesian=TRUE)
    obs_end[, .id := .id_event]
    obs_end[, .id_event := NULL]
  }
  
  # replace .id with .id_event
  ltimes$d_events[, .id := .id_event]
  ltimes$d_events[, .id_event := NULL]
  
  ltimes$d_exposures[, .id := .id_event]
  ltimes$d_exposures[, .id_event := NULL]
  
  ltimes$obs_start <- obs_start
  ltimes$obs_end <- obs_end
  
  return(ltimes)
}

## given exact exposure times and interval-censored events
## obtain a start-stop dataset appropriate for further processing
#' @importFrom data.table :=
#' @importFrom data.table data.table
#' @importFrom data.table setkey
#' @importFrom data.table .N
get_full_start_stop <- function(d_exposures, d_events, tau, obs_start,
                                obs_end, cuts=NULL) {
  
  .start <- .stop <- .time <- A <- Y <- k <- .id <- dur <- .observed <- NULL
  
  # create exposure periods
  d_exposures[, .start := .time]
  d_exposures[, .stop := .time + tau]
  d_exposures[, .time := NULL]
  d_exposures[, A := 1]
  
  # set Y = 1 for event duration
  d_events[, Y := 1]
  
  if (!is.null(cuts)) {
    # create dataset of cut-points
    d_cuts <- data.table(.start=cuts, .stop=shift(cuts, -1))
    d_cuts <- subset(d_cuts, !is.na(.stop))
    d_cuts[, k := seq_len(.N)]
    
    # fill with .ids
    ids <- unique(c(d_exposures$.id, d_events$.id))
    d_cuts <- d_cuts[rep(seq_len(length(cuts)-1), each=length(ids))]
    d_cuts[, .id := rep(ids, times=length(cuts)-1)]
    setkey(d_cuts, .id, .start)
    
    dlist <- list(d_exposures, d_events, d_cuts)
  } else {
    dlist <- list(d_exposures, d_events)
  }
  
  # defining the start and end of the observation period
  if (is.data.frame(obs_start) && is.data.frame(obs_end)) {
    setnames(obs_start, old=".time", new=".start")
    setnames(obs_end, old=".time", new=".stop")
    
    obs <- merge(obs_start, obs_end, by=".id", all=TRUE)
    obs[, .observed := TRUE]
  } else if (is.data.frame(obs_start) && !is.data.frame(obs_end)) {
    obs <- copy(as.data.table(obs_start))
    setnames(obs, old=".time", new=".start")
    obs[, .stop := obs_end]
    obs[, .observed := TRUE]
  } else if (!is.data.frame(obs_start) && is.data.frame(obs_end)) {
    obs <- copy(as.data.table(obs_end))
    setnames(obs, old=".time", new=".stop")
    obs[, .start := obs_start]
    obs[, .observed := TRUE]
  }
  
  # first_time and last_time arguments are only needed when no individual-
  # specific information is supplied
  if (is.data.frame(obs_start) || is.data.frame(obs_end)) {
    dlist[[length(dlist) + 1]] <- obs
    first_time <- last_time <- NULL
    defaults <- list(A=0, Y=0, .observed=FALSE)
  } else {
    first_time <- obs_start
    last_time <- obs_end
    defaults <- list(A=0, Y=0)
  }
  
  # create needed start-stop data format
  d_cens <- merge_start_stop(dlist=dlist, by=".id", first_time=first_time,
                             last_time=last_time, defaults=defaults,
                             start=".start", stop=".stop", all.x=TRUE,
                             all.y=TRUE)
  
  # handle unobserved time frames
  if (".observed" %in% colnames(d_cens)) {
    d_cens <- subset(d_cens, .observed==TRUE)
    d_cens[, .observed := NULL]
  }
  
  # calculate duration
  d_cens[, dur := .stop - .start]
  
  return(d_cens)
}

## calculates the required integrals per person used for
## estimation with piece-wise constant baseline hazard or
## constant baseline hazard
#' @importFrom data.table :=
#' @importFrom data.table dcast
get_period_data <- function(data) {
  
  . <- dur <- strata <- A <- Y <- NULL
  
  if ("k" %in% colnames(data)) {
    d_times <- data[, .(value = sum(dur)), by=c(".id", "A", "Y", "k")]
    d_times[, strata := paste0("d", A, Y)]
    d_times <- dcast(d_times, .id + k ~ strata, value.var="value", fill=0)
  } else {
    d_times <- data[, .(value = sum(dur)), by=c(".id", "A", "Y")]
    d_times[, strata := paste0("d", A, Y)]
    d_times <- dcast(d_times, .id ~ strata, value.var="value", fill=0)
  }
  
  d_times <- ensure_strata_cols(d_times)
  
  return(d_times)
}

## calculates the integrals of all M_m(t) spline functions for each required
## time period contained in the data
#' @importFrom splines2 iSpline
#' @importFrom data.table :=
#' @importFrom data.table data.table
#' @importFrom data.table as.data.table
#' @importFrom data.table setnames
#' @importFrom data.table melt.data.table
#' @importFrom data.table dcast
#' @importFrom data.table setorder
get_mspline_data <- function(data, knots, degree, boundary_knots) {
  
  . <- .SD <- .id <- A <- Y <- strata <- k <- basis <- NULL
  
  # calculate the integrated M-spline basis at every
  # start and stop time appearing in the data
  I_start <- iSpline(
    x = data$.start,
    knots = knots,
    degree = degree,
    Boundary.knots = boundary_knots,
    intercept = TRUE
  )
  
  I_stop <- iSpline(
    x = data$.stop,
    knots = knots,
    degree = degree,
    Boundary.knots = boundary_knots,
    intercept = TRUE
  )
  
  # each column corresponds to one M-spline basis function
  # integral of M_j(t) over (start, stop]
  spline_durations <- I_stop - I_start
  K <- ncol(spline_durations)
  
  # put the spline integrals into a long data.table
  d_long <- data.table(
    .id = data$.id,
    A = data$A,
    Y = data$Y
  )
  d_long <- cbind(d_long, as.data.table(spline_durations))
  setnames(d_long, old=names(d_long)[4:(3 + K)], new=paste0("M", seq_len(K)))
  
  # aggregate within person and A/Y category
  d_long <- d_long[, lapply(.SD, sum), by=.(.id, A, Y),
                   .SDcols=paste0("M", seq_len(K))]
  d_long[, strata := paste0("d", A, Y)]
  
  # convert to wide format
  d_wide <- melt.data.table(
    d_long,
    id.vars = c(".id", "A", "Y", "strata"),
    measure.vars = paste0("M", seq_len(K)),
    variable.name = "basis",
    value.name = "value"
  )
  
  d_wide <- dcast(d_wide, .id + basis ~ strata, value.var="value", fill=0)
  d_wide <- ensure_strata_cols(d_wide)
  
  # convert basis name M1, M2, ... to integer
  d_wide[, k := as.integer(sub("M", "", basis))]
  d_wide[, basis := NULL]
  
  setorder(d_wide, .id, k)
  
  return(d_wide)
}

## pre-process the periods data into fitting matrices, so we can
## calculate the log-likelihood using matrix multiplication
prepare_ic_sccs <- function(d_periods, K) {
  
  ids <- unique(d_periods$.id)
  
  # put everything into n x K matrices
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

## make sure that all strata are in the data
#' @importFrom data.table set
ensure_strata_cols <- function(data, cols=c("d00", "d01", "d10", "d11")) {
  for (col in setdiff(cols, names(data))) {
    set(data, j=col, value=0)
  }
  return(data)
}
