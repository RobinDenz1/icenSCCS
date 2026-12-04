
## suppress cat() output
quiet <- function(x) {
  sink(tempfile())
  on.exit(sink())
  invisible(force(x))
}

make_s3_test_object <- function(basehaz = "constant",
                                conf_int = TRUE,
                                extra_exposure_only_id = FALSE,
                                min_t = 0) {
  exposures <- data.frame(
    id = c("a", "a", "b"),
    time = c(1, 3, 6)
  )

  if (extra_exposure_only_id) {
    exposures <- rbind(exposures, data.frame(id = "c", time = 8))
  }

  events <- data.frame(
    id = c("a", "b"),
    start = c(4, 7),
    stop = c(5, 8)
  )

  inputs <- list(
    exposures = exposures,
    events = events,
    id = "id",
    risk_period = 2,
    obs_start = min_t,
    obs_end = 10,
    min_t = min_t,
    max_t = 10,
    time = "time",
    start = "start",
    stop = "stop",
    conf_int = conf_int,
    conf_level = 0.95,
    basehaz = basehaz,
    cuts = if (basehaz == "piecewise") c(0, 5, 10) else NULL,
    knots = if (basehaz == "smooth") c(3, 7) else NULL,
    degree = 2,
    optim_method = "BFGS"
  )

  beta <- log(2)
  
  if (conf_int) {
    se <- 0.2
  } else {
    se <- NULL
  }
  
  if (conf_int) {
    ci_beta <- c(lower = beta - stats::qnorm(0.975) * se,
                 upper = beta + stats::qnorm(0.975) * se)
  } else {
    ci_beta <- c(lower = NULL, upper = NULL)
  }
  
  if (conf_int) {
    ci_irr <- exp(ci_beta)
  } else {
    ci_irr <- c(lower = NULL, upper = NULL)
  }

  if (basehaz == "constant") {
    hessian <- if (conf_int) matrix(25, nrow = 1, ncol = 1) else NULL
    vcov_mat <- if (conf_int) matrix(0.04, nrow = 1, ncol = 1) else NULL
    lambda <- NULL
    gamma <- NULL
  } else if (basehaz == "piecewise") {
    hessian <- if (conf_int) diag(c(25, 16)) else NULL
    vcov_mat <- if (conf_int) diag(c(0.04, 0.0625)) else NULL
    lambda <- c(1, 2)
    gamma <- NULL
  } else {
    hessian <- if (conf_int) diag(c(25, 16, 9, 4)) else NULL
    vcov_mat <- if (conf_int) diag(1 / c(25, 16, 9, 4)) else NULL
    lambda <- NULL
    gamma <- c(1, 1.5, 2, 2.5)
  }

  out <- list(
    beta = beta,
    IRR = exp(beta),
    SE = se,
    CI_beta = ci_beta,
    CI_IRR = ci_irr,
    z = if (conf_int) beta / se else NULL,
    p_value = if (conf_int) 2 * stats::pnorm(-abs(beta / se)) else NULL,
    lambda = lambda,
    gamma = gamma,
    hessian = hessian,
    vcov = vcov_mat,
    logLik = -10.4,
    convergence = 0,
    message = NULL,
    inputs = inputs
  )

  class(out) <- "icenSCCS"
  return(out)
}

test_that("summary.icenSCCS returns the inferential results table", {
  object <- make_s3_test_object()

  result <- quiet(summary(object))

  expect_s3_class(result, "data.frame")
  expect_equal(rownames(result), "Exposure")
  expect_equal(
    names(result),
    c("log(IRR)", "SE", "IRR", "95% CI lower", "95% CI upper", "z", "p-value")
  )
  expect_equal(result[["log(IRR)"]], log(2))
  expect_equal(result[["IRR"]], 2)

  output <- capture.output(summary(object))
  expect_true(any(grepl("Study information:", output, fixed = TRUE)))
  expect_true(any(grepl("Estimation results:", output, fixed = TRUE)))
  expect_true(any(grepl("Optimization:", output, fixed = TRUE)))
  expect_true(any(grepl("Log-likelihood:", output, fixed = TRUE)))
})

test_that("summary.icenSCCS handles fits without confidence intervals", {
  object <- make_s3_test_object(conf_int = FALSE)

  result <- quiet(summary(object))
  output <- capture.output(summary(object))

  expect_equal(names(result), c("log(IRR)", "IRR"))
  expect_equal(result[["IRR"]], "2.000")
  expect_false(any(grepl("CI lower", output, fixed = TRUE)))
  expect_false(any(grepl("p-value", output, fixed = TRUE)))
})

test_that("summary.icenSCCS rejects objects of the wrong class", {
  expect_error(
    icenSCCS:::summary.icenSCCS(list()),
    "object must be of class 'icenSCCS'"
  )
})

test_that("print.icenSCCS reports estimates and returns the object invisibly", {
  object <- make_s3_test_object()

  output <- capture.output(returned <- print(object))

  expect_identical(returned, object)
  expect_true(any(grepl("Interval-censored Self-Controlled Case Series", output,
                        fixed = TRUE)))
  expect_true(any(grepl("Exposure effect: IRR = 2.000", output, fixed=TRUE)))
  expect_true(any(grepl("Optimization: converged (BFGS)", output, fixed=TRUE)))
})

test_that("print.icenSCCS handles fits without confidence intervals", {
  object <- make_s3_test_object(conf_int = FALSE)
  output <- capture.output(print(object))

  expect_true(any(grepl("Exposure effect: IRR = 2.000", output, fixed = TRUE)))
  expect_false(any(grepl("CI", output, fixed = TRUE)))
  expect_false(any(grepl("p =", output, fixed = TRUE)))
})

test_that("print.icenSCCS rejects objects of the wrong class", {
  expect_error(
    icenSCCS:::print.icenSCCS(list()),
    "object must be of class 'icenSCCS'"
  )
})

test_that("coef.icenSCCS extracts the constant-baseline exposure coefficient", {
  object <- make_s3_test_object(basehaz = "constant")
  result <- stats::coef(object)

  expect_equal(unname(result), log(2))
  expect_named(result, "Exposure")
})

test_that("coef.icenSCCS extracts piecewise baseline coefficients", {
  object <- make_s3_test_object(basehaz = "piecewise")
  result <- stats::coef(object)

  expect_equal(unname(result), c(log(2), 2))
  expect_named(result, c("Exposure", "lambda_(5, 10]"))
})

test_that("coef.icenSCCS extracts smooth baseline coefficients", {
  object <- make_s3_test_object(basehaz = "smooth")
  result <- stats::coef(object)

  expect_equal(unname(result), c(log(2), 1.5, 2, 2.5))
  expect_named(result, c("Exposure", "gamma_1", "gamma_2", "gamma_3"))
})

test_that(
  "vcov.icenSCCS returns the covariance matrix with coefficient names", {
  
  constant <- make_s3_test_object(basehaz = "constant")
  V_constant <- stats::vcov(constant)

  expect_equal(V_constant, matrix(0.04, 1, 1,
                                  dimnames = list("Exposure", "Exposure")))

  piecewise <- make_s3_test_object(basehaz = "piecewise")
  V_piecewise <- stats::vcov(piecewise)
  expect_equal(rownames(V_piecewise), names(stats::coef(piecewise)))
  expect_equal(colnames(V_piecewise), names(stats::coef(piecewise)))
  expect_equal(unname(diag(V_piecewise)), c(0.04, 0.0625))
})

test_that(
  "vcov.icenSCCS gives an informative error when inference was disabled", {
    
  object <- make_s3_test_object(conf_int = FALSE)

  expect_error(
    stats::vcov(object),
    "No variance covariance matrix was estimated"
  )
})

test_that("logLik.icenSCCS returns the fitted log-likelihood", {
  object <- make_s3_test_object()
  expect_equal(as.vector(stats::logLik(object)), object$logLik)
})

test_that("logLik.icenSCCS follows the standard logLik interface", {
  object <- make_s3_test_object(basehaz = "piecewise")
  result <- stats::logLik(object)
  
  ll <- stats::logLik(object)
  
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), object$logLik)
  expect_equal(attr(ll, "df"), length(coef(object)))
  expect_equal(attr(ll, "nobs"),
               length(unique(object$d_periods$.id)))
  
  # Compatibility with standard model selection functions
  expect_equal(
    stats::AIC(object),
    -2 * object$logLik + 2 * length(coef(object))
  )
  
  expect_equal(
    stats::BIC(object),
    -2 * object$logLik +
      log(length(unique(object$d_periods$.id))) * length(coef(object))
  )
})

test_that("summary and print count only individuals represented by events", {
  object <- make_s3_test_object(extra_exposure_only_id=TRUE)

  summary_output <- capture.output(summary(object))
  print_output <- capture.output(print(object))

  # Individual c has exposure information but no event and is therefore
  # removed from the likelihood data by prepare_times().
  expect_true(any(grepl("Individuals:           2",
                        summary_output, fixed=TRUE)))
  expect_true(any(grepl("n = 3,", print_output, fixed=TRUE)))
})

test_that("summary reports the actual minimum observation time", {
  object <- make_s3_test_object(min_t = 2)
  output <- capture.output(summary(object))

  expect_true(any(grepl("Observation period:    [2, 10]", output, fixed=TRUE)))
})
