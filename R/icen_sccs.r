
## main function of the package, estimates the SCCS with
## interval-censored events
#' @importFrom data.table copy
#' @importFrom data.table as.data.table
#' @importFrom data.table setnames
#' @export
icen_sccs <- function(exposures, events, id, risk_period, max_t,
                      time="time", start="start", stop="stop",
                      conf_int=TRUE, conf_level=0.95,
                      basehaz="constant", cuts=NULL, knots=NULL, degree=3,
                      optim_method="BFGS", ...) {
  
  check_inputs_icen_sccs(exposures=exposures, events=events, id=id,
                         risk_period=risk_period, max_t=max_t,
                         time=time, start=start, stop=stop, basehaz=basehaz,
                         cuts=cuts, knots=knots, degree=degree,
                         conf_int=conf_int, conf_level=conf_level)
  
  d_exposures <- as.data.table(copy(exposures))
  d_events <- as.data.table(copy(events))
  
  # rename for internal consistency
  setnames(d_exposures, old=c(id, time), new=c(".id", ".time"))
  setnames(d_events, old=c(id, start, stop), new=c(".id", ".start", ".stop"))
  
  # correct id - event representation
  ltimes <- prepare_times(list(d_exposures=d_exposures, d_events=d_events))
  
  if (basehaz=="constant" && !is.null(cuts)) {
    warning("Argument 'cuts' is ignored if basehaz='constant'.", call.=FALSE)
    cuts <- NULL
  }
  
  # create dataset with needed periods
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
  } else if (basehaz=="smooth") {
    requireNamespace("splines2", quietly=TRUE)
    d_periods <- get_mspline_data(data=d_full, knots=knots, degree=degree,
                                  boundary_knots=c(0, max_t))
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
    max_t = max_t,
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

## S3 summary method for icenSCCS objects
#' @exportS3Method
summary.icenSCCS <- function(object, digits=3, ...) {
  
  if (!inherits(object, "icenSCCS")) {
    stop("object must be of class 'icenSCCS'")
  }
  
  inp <- object$inputs
  
  exposures <- inp$exposures
  events <- inp$events
  id <- inp$id
  
  # study information
  n <- length(unique(c(exposures[[id]], events[[id]])))
  n_exposure_instances <- nrow(exposures)
  n_event_intervals <- nrow(events)
  
  cat("\n")
  cat("==============================================\n")
  cat("Interval-censored Self-Controlled Case Series\n")
  cat("==============================================\n\n")
  
  cat("Study information:\n")
  cat(sprintf("  Individuals:           %d\n", n))
  cat(sprintf("  Exposure instances:    %d\n", n_exposure_instances))
  cat(sprintf("  Event intervals:       %d\n", n_event_intervals))
  cat(sprintf("  Risk period:           %s\n", format(inp$risk_period)))
  cat(sprintf("  Observation period:    [0, %s]\n", format(inp$max_t)))
  cat("\n")
  
  # estimation results
  cat("Estimation results:\n\n")
  
  beta <- object$beta
  RR <- object$RR
  
  if (!is.null(object$SE)) {
    
    ci <- object$CI_RR
    conf_pct <- 100 * inp$conf_level
    
    # build a table to store the output in
    results <- data.frame(
      Estimate = beta,
      SE = object$SE,
      RR = RR,
      CI_lower = ci[["lower"]],
      CI_upper = ci[["upper"]],
      z = object$z,
      p_value = object$p_value,
      row.names = "Exposure",
      check.names = FALSE
    )
    
    names(results) <- c("log(RR)", "SE", "RR", paste0(conf_pct, "% CI lower"),
                        paste0(conf_pct, "% CI upper"), "z", "p-value")
    
    ## format the display without destroying the underlying names
    results_print <- results
    results_print[["log(RR)"]] <- formatC(results[["log(RR)"]], format="f",
                                          digits=digits)
    results_print[["SE"]] <- formatC(results[["SE"]], format="f", digits=digits)
    results_print[["RR"]] <-formatC(results[["RR"]], format="f", digits=digits)
    
    results_print[[paste0(conf_pct, "% CI lower")]] <- formatC(
      results[[paste0(conf_pct, "% CI lower")]],
      format = "f",
      digits = digits
    )
    
    results_print[[paste0(conf_pct, "% CI upper")]] <- formatC(
      results[[paste0(conf_pct, "% CI upper")]],
      format = "f",
      digits = digits
    )
    
    results_print[["z"]] <- formatC(results[["z"]], format="f", digits=digits)
    results_print[["p-value"]] <- ifelse(
      results[["p-value"]] < 0.001, "<0.001", formatC(results[["p-value"]],
                                                      format="f", digits=3)
    )
    
    print(results_print, row.names=FALSE)
    
  } else {
    results <- data.frame(
      Estimate = beta,
      RR = RR,
      row.names = "Exposure",
      check.names = FALSE
    )
    
    names(results) <- c("log(RR)", "RR")
    
    results[["log(RR)"]] <- formatC(results[["log(RR)"]], format="f",
                                    digits=digits)
    results[["RR"]] <- formatC(results[["RR"]], format="f", digits=digits)
    
    print(results, row.names=FALSE)
  }
  
  # stuff on optimization
  cat("\nOptimization:\n")
  cat(sprintf("  Method:                %s\n", inp$optim_method))
  
  if (!is.null(object$convergence)) {
    status <- ifelse(object$convergence == 0, "converged", "did not converge")
    cat(sprintf("  Status:                %s\n", status))
  }
  
  if (!is.null(object$message) && nzchar(object$message)) {
    cat(sprintf("  Message:               %s\n", object$message))
  }
  
  cat(sprintf("  Log-likelihood:        %.*f\n", digits, object$logLik))
  cat("\n")
  
  invisible(results)
}

## S3 print method for icenSCCS objects
#' @exportS3Method
print.icenSCCS <- function(x, digits=3, ...) {
  
  if (!inherits(x, "icenSCCS")) {
    stop("object must be of class 'icenSCCS'")
  }
  
  inp <- x$inputs
  
  # basic information
  n <- length(unique(c(inp$exposures[[inp$id]], inp$events[[inp$id]])))
  conf_pct <- 100 * inp$conf_level
  
  cat("\n")
  cat("Interval-censored Self-Controlled Case Series\n")
  cat("\n")
  
  cat(sprintf("n = %d, exposure instances = %d, event intervals = %d\n", n,
              nrow(inp$exposures), nrow(inp$events)))
  
  # main estimate
  if (!is.null(x$SE)) {
    
    cat("\n")
    cat(sprintf("Exposure effect: RR = %.*f", digits, x$RR))
    cat(sprintf(" (%.*f%% CI %.*f, %.*f)", 0, conf_pct, digits,
                x$CI_RR[["lower"]], digits, x$CI_RR[["upper"]]))
    
    cat(sprintf(", p %s\n",
      ifelse(x$p_value < 0.001, "< 0.001",
             paste0("= ", formatC(x$p_value, format="f", digits=3)))
    ))
    
  } else {
    
    cat("\n")
    cat(sprintf("Exposure effect: RR = %.*f\n", digits, x$RR))
  }
  
  # optimization status
  if (!is.null(x$convergence)) {
    status <- ifelse(x$convergence == 0, "converged", "did not converge")
    cat(sprintf("Optimization: %s (%s)\n", status, inp$optim_method))
  }
  
  cat("\n")
  invisible(x)
}
