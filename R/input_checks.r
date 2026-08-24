
## works similar to stopifnot() but allows a custom message in
## a more convenient fashion
stopifnotm <- function(assert, ...) {
  if (!assert) {
    stop(paste(..., collapse=""), call.=FALSE)
  }
}

## similar to stopifnotm() but just returns a warning
warnifnotm <- function(assert, ...) {
  if (!assert) {
    warning(paste(..., collapse=""), call.=FALSE)
  }
}

## input checks for the icen_sccs() function
check_inputs_icen_sccs <- function(exposures, events, id, risk_period, max_t,
                                   time, start, stop, basehaz, cuts, knots,
                                   degree) {
  
  # supplied data.frames have correct format
  stopifnotm(is.data.frame(exposures) && ncol(exposures)==2,
             "'exposure' must be a data.frame with exactly two columns.")
  stopifnotm(is.data.frame(events) && ncol(events)==3,
             "'events' must be a data.frame with exactly three columns.")
  # supplied column-names have correct format
  stopifnotm(length(id)==1 && is.character(id),
             "'id' must be a single character string, specifying the",
             " person identifier in 'exposures' and 'events'.")
  stopifnotm(length(time)==1 && is.character(time),
             "'time' must be a single character string, specifying the",
             " column including the exact exposure times in 'exposures'.")
  stopifnotm(length(start)==1 && is.character(start),
             "'start' must be a single character string, specifying the",
             " column including the left side of the censoring interval",
             " in 'events'.")
  stopifnotm(length(stop)==1 && is.character(stop),
             "'stop' must be a single character string, specifying the",
             " column including the right side of the censoring interval",
             " in 'events'.")
  # supplied column names exist
  stopifnotm(id %in% colnames(exposures), "Column ", id, " not found in",
             " 'exposures'.")
  stopifnotm(id %in% colnames(events), "Column ", id, " not found in",
             " 'events'.")
  stopifnotm(time %in% colnames(exposures), "Column ", time, " not found in",
             " 'exposures'.")
  stopifnotm(start %in% colnames(events), "Column ", start, " not found in",
             " 'events'.")
  stopifnotm(stop %in% colnames(events), "Column ", stop, " not found in",
             " 'events'.")
  # columns have correct format
  stopifnotm(is.numeric(exposures[[time]]), "Column ", time, " in 'exposures'",
             " must be numeric.")
  stopifnotm(is.numeric(events[[start]]), "Column ", start, " in 'events'",
             " must be numeric.")
  stopifnotm(is.numeric(events[[stop]]), "Column ", stop, " in 'events'",
             " must be numeric.")
  # scalar numbers
  stopifnotm(length(risk_period)==1 && is.numeric(risk_period) &&
               risk_period > 0, "'risk_period' must be a single number > 0.")
  stopifnotm(length(max_t)==1 && is.numeric(max_t) &&
               max_t > 0, "'max_t' must be a single number > 0.")
  stopifnotm(length(degree)==1 && is.numeric(degree) &&
               degree > 0, "'degree' must be a single number > 0.")
  # basehaz
  stopifnotm(length(basehaz)==1 && is.character(basehaz) &&
               basehaz %in% c("constant", "piecewise", "spline"),
             "'basehaz' must be either 'constant', 'piecewise' or 'spline'.")
  # cuts
  stopifnotm(is.null(cuts) | (is.numeric(cuts) && length(cuts) > 1),
             "'cuts' must be a numeric vector, containing at least 2 values",
             " or NULL.")
  # knots
  stopifnotm(is.null(knots) | (is.numeric(knots) && length(knots) > 1),
             "'knots' must be a numeric vector or NULL.")
}
