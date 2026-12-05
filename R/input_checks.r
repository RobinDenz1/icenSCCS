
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
check_inputs_icen_sccs <- function(exposures, events, id, risk_period,
                                   time, start, stop, basehaz, cuts, knots,
                                   degree, conf_int, conf_level, obs_start,
                                   obs_end) {
  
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
  stopifnotm(length(degree)==1 && is.numeric(degree) &&
               degree > 0, "'degree' must be a single number > 0.")
  stopifnotm(length(conf_level)==1 && is.numeric(conf_level) &&
               conf_level >= 0 && conf_level <= 1,
             "'conf_level' must be a single number between 0 and 1.")
  # basehaz
  stopifnotm(length(basehaz)==1 && is.character(basehaz) &&
               basehaz %in% c("constant", "piecewise", "smooth"),
             "'basehaz' must be either 'constant', 'piecewise' or 'smooth'.")
  # cuts
  stopifnotm(is.null(cuts) | (is.numeric(cuts) && length(cuts) > 1),
             "'cuts' must be a numeric vector, containing at least 2 values",
             " or NULL.")
  # knots
  stopifnotm(is.null(knots) | (is.numeric(knots) && length(knots) > 1),
             "'knots' must be a numeric vector or NULL.")
  # conf_int
  stopifnotm(length(conf_int)==1 && is.logical(conf_int),
             "'conf_int' must be either TRUE or FALSE.")
  # obs_start
  stopifnotm(is.data.frame(obs_start) ||
               (length(obs_start)==1 && is.numeric(obs_start)),
             "'obs_start' must either be a single number or a ",
             "data.frame containing one entry for each 'id' in 'exposures'.")
  # obs_end
  stopifnotm(is.data.frame(obs_end) ||
               (length(obs_end)==1 && is.numeric(obs_end)),
             "'obs_end' must either be a single number or a data.frame",
             "containing one entry for each 'id' in 'exposures'.")
  
  if (is.data.frame(obs_start)) {
    stopifnotm(id %in% colnames(obs_start),
               "'id' must be the name of a column in 'obs_start'.")
    stopifnotm(time %in% colnames(obs_start),
               "'time' must be the name of a column in 'obs_start'.")
    stopifnotm(all(exposures[[id]] %in% obs_start[[id]]),
               "If 'obs_start' is supplied as a data.frame, it should",
               "include an entry for every 'id' in 'exposures'.")
  }
  
  if (is.data.frame(obs_end)) {
    stopifnotm(id %in% colnames(obs_end),
               "'id' must be the name of a column in 'obs_end'.")
    stopifnotm(time %in% colnames(obs_end),
               "'time' must be the name of a column in 'obs_end'.")
    stopifnotm(all(exposures[[id]] %in% obs_end[[id]]),
               "If 'obs_end' is supplied as a data.frame, it should",
               "include an entry for every 'id' in 'exposures'.")
  }
  
  # combinations of arguments that need to be specified
  if (basehaz=="piecewise" && is.null(cuts)) {
    stop("'cuts' needs to be specified if basehaz='piecewise'.", call.=FALSE)
  } else if (basehaz=="smooth" && is.null(knots)) {
    stop("'knots' needs to be specified if basehaz='smooth'.", call.=FALSE)
  }
  
  # should not use "cuts" with spline based baseline hazard
  if (!is.null(cuts) && basehaz=="smooth") {
    warning("Specifying 'cuts' with basehaz='smooth' should have no effect",
            " on the estimates, but may result in significantly longer",
            " computation times. We recommend setting cuts=NULL.", call.=FALSE)
  }
}

## input checks for the sim_example_data() function
check_inputs_sim_example_data <- function(n, irr, basehaz, cens_width, max_t,
                                          risk_period) {
  
  stopifnotm(length(n)==1 && is.numeric(n) && n > 0,
             "'n' must be a single positive number.")
  stopifnotm(length(irr)==1 && is.numeric(irr) && irr > 0,
             "'irr' must be a single positive number.")
  stopifnotm(length(cens_width)==1 && is.numeric(cens_width) && cens_width > 0,
             "'cens_width' must be a single positive number.")
  stopifnotm(length(max_t)==1 && is.numeric(max_t) && max_t > 0,
             "'max_t' must be a single positive number.")
  stopifnotm(length(risk_period)==1 && is.numeric(risk_period) && 
               risk_period > 0,
             "'risk_period' must be a single positive number.")
  stopifnotm(length(basehaz)==1 && is.character(basehaz) &&
               basehaz %in% c("constant", "piecewise", "smooth"),
             "'basehaz' must be either 'constant', 'piecewise' or 'smooth'.")
}
