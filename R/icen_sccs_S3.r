
## S3 summary method for icenSCCS objects
#' @exportS3Method
summary.icenSCCS <- function(object, digits=3, ...) {
  
  if (!inherits(object, "icenSCCS")) {
    stop("object must be of class 'icenSCCS'", call.=FALSE)
  }
  
  inp <- object$inputs
  
  exposures <- inp$exposures
  events <- inp$events
  id <- inp$id
  
  # study information
  n <- length(unique(events[[id]]))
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
  cat(sprintf("  Observation period:    [%s, %s]\n", format(inp$min_t),
              format(inp$max_t)))
  cat("\n")
  
  # estimation results
  cat("Estimation results:\n\n")
  
  beta <- object$beta
  IRR <- object$IRR
  
  if (!is.null(object$SE)) {
    
    ci <- object$CI_IRR
    conf_pct <- 100 * inp$conf_level
    
    # build a table to store the output in
    results <- data.frame(
      Estimate = beta,
      SE = object$SE,
      IRR = IRR,
      CI_lower = ci[["lower"]],
      CI_upper = ci[["upper"]],
      z = object$z,
      p_value = object$p_value,
      row.names = "Exposure",
      check.names = FALSE
    )
    
    names(results) <- c("log(IRR)", "SE", "IRR", paste0(conf_pct, "% CI lower"),
                        paste0(conf_pct, "% CI upper"), "z", "p-value")
    
    ## format the display without destroying the underlying names
    results_print <- results
    results_print[["log(IRR)"]] <- formatC(results[["log(IRR)"]], format="f",
                                          digits=digits)
    results_print[["SE"]] <- formatC(results[["SE"]], format="f", digits=digits)
    results_print[["IRR"]] <- formatC(results[["IRR"]], format="f",
                                      digits=digits)
    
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
      IRR = IRR,
      row.names = "Exposure",
      check.names = FALSE
    )
    
    names(results) <- c("log(IRR)", "IRR")
    
    results[["log(IRR)"]] <- formatC(results[["log(IRR)"]], format="f",
                                     digits=digits)
    results[["IRR"]] <- formatC(results[["IRR"]], format="f", digits=digits)
    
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
    stop("object must be of class 'icenSCCS'", call.=FALSE)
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
    cat(sprintf("Exposure effect: IRR = %.*f", digits, x$IRR))
    cat(sprintf(" (%.*f%% CI %.*f, %.*f)", 0, conf_pct, digits,
                x$CI_IRR[["lower"]], digits, x$CI_IRR[["upper"]]))
    
    cat(sprintf(", p %s\n",
                ifelse(x$p_value < 0.001, "< 0.001",
                       paste0("= ", formatC(x$p_value, format="f", digits=3)))
    ))
    
  } else {
    cat("\n")
    cat(sprintf("Exposure effect: IRR = %.*f\n", digits, x$IRR))
  }
  
  # optimization status
  if (!is.null(x$convergence)) {
    status <- ifelse(x$convergence == 0, "converged", "did not converge")
    cat(sprintf("Optimization: %s (%s)\n", status, inp$optim_method))
  }
  
  cat("\n")
  invisible(x)
}

## S3 method to quickly extract all model coefficients
#' @exportS3Method
coef.icenSCCS <- function(object, ...) {
  
  if (object$inputs$basehaz=="constant") {
    out <- object$beta
    names(out) <- "Exposure"
  } else if (object$inputs$basehaz=="piecewise") {
    out <- c(object$beta, object$lambda[-1])
    names_lambda <- paste0(
      "lambda_(",
      object$inputs$cuts[1:(length(object$inputs$cuts)-1)], ", ",
      object$inputs$cuts[-1], "]"
    )[-1]
    names(out) <- c("Exposure", names_lambda)
  } else if (object$inputs$basehaz=="smooth") {
    out <- c(object$beta, object$gamma[-1])
    names(out) <- c("Exposure",
                    paste0("gamma_", seq_len(length(object$gamma)-1)))
  }
  
  return(out)
}

## S3 function to conveniently return the variance covariance matrix
#' @exportS3Method
vcov.icenSCCS <- function(object, ...) {
  
  if (is.null(object$hessian)) {
    stop("No variance covariance matrix was estimated, use conf_int=TRUE",
         " in the original icen_sccs() call and try again.", call.=FALSE)
  }
  
  coef_obj <- stats::coef(object)
  mat <- object$vcov
  rownames(mat) <- names(coef_obj)
  colnames(mat) <- names(coef_obj)
  return(mat)
}

## S3 function to conveniently return the log-likelihood
#' @exportS3Method
logLik.icenSCCS <- function(object, ...) {
  
  # number of estimated parameters
  df <- length(stats::coef(object))
  
  # number of individual-level likelihood contributions
  nobs <- length(unique(object$d_periods$.id))
  
  return(structure(
    object$logLik,
    df = df,
    nobs = nobs,
    class = "logLik"
  ))
}
