
# A simple two-person dataset with a closed-form MLE at beta = 0.
make_simple_periods <- function() {
  out <- data.table::data.table(
    .id = c(1L, 2L),
    d00 = c(0, 1),
    d01 = c(1, 0),
    d10 = c(1, 0),
    d11 = c(0, 1)
  )
  return(out)
}

test_that("loglik_const agrees with hand-calculated values", {
  
  d <- make_simple_periods()

  # at beta = 0, theta = 1. Each person's contribution is log(1 / 2).
  expect_equal(
    icenSCCS:::loglik_const(
      beta = 0,
      d11 = d$d11,
      d01 = d$d01,
      d10 = d$d10,
      d00 = d$d00
    ),
    -2 * log(2),
    tolerance = 1e-12
  )

  # at beta = log(2), the two contributions are log(1 / 3) and log(2 / 3).
  expect_equal(
    icenSCCS:::loglik_const(
      beta = log(2),
      d11 = d$d11,
      d01 = d$d01,
      d10 = d$d10,
      d00 = d$d00
    ),
    log(2) - 2 * log(3),
    tolerance = 1e-12
  )
})

test_that("loglik_const is invariant to the ordering of individuals", {
  
  d <- make_simple_periods()

  ll_original <- icenSCCS:::loglik_const(
    beta = 0.4,
    d11 = d$d11,
    d01 = d$d01,
    d10 = d$d10,
    d00 = d$d00
  )

  d <- d[rev(seq_len(nrow(d)))]
  ll_reordered <- icenSCCS:::loglik_const(
    beta = 0.4,
    d11 = d$d11,
    d01 = d$d01,
    d10 = d$d10,
    d00 = d$d00
  )

  expect_equal(ll_reordered, ll_original)
})

test_that("loglik_strat agrees with a hand-calculated two-stratum likelihood", {
  
  obj <- list(
    D01 = rbind(c(2, 1), c(0, 3)),
    D11 = rbind(c(1, 2), c(4, 0)),
    D00 = rbind(c(3, 4), c(2, 1)),
    D10 = rbind(c(5, 0), c(1, 2))
  )

  # theta = 2 and lambda = (1, 3). The two individual contributions are
  # log(19 / 44) and log(17 / 36), respectively.
  expect_equal(
    icenSCCS:::loglik_strat(par = c(log(2), log(3)), obj = obj),
    log(19 / 44) + log(17 / 36),
    tolerance = 1e-12
  )
})

test_that(
  "loglik_strat reduces to loglik_const when all baseline multipliers are one",
  {
  obj <- list(
    D01 = rbind(c(2, 1), c(0, 3)),
    D11 = rbind(c(1, 2), c(4, 0)),
    D00 = rbind(c(3, 4), c(2, 1)),
    D10 = rbind(c(5, 0), c(1, 2))
  )
  beta <- 0.35

  ll_strat <- icenSCCS:::loglik_strat(
    par = c(beta, 0),
    obj = obj
  )

  ll_const <- icenSCCS:::loglik_const(
    beta = beta,
    d01 = rowSums(obj$D01),
    d11 = rowSums(obj$D11),
    d00 = rowSums(obj$D00),
    d10 = rowSums(obj$D10)
  )

  expect_equal(ll_strat, ll_const, tolerance = 1e-12)
})

test_that(
  "fit_ic_sccs_const recovers the closed-form estimate and Wald inference", {
  
  d <- make_simple_periods()
  fit <- icenSCCS:::fit_ic_sccs_const(d_periods = d)

  # for this dataset, l(beta) = beta - 2 * log(1 + exp(beta)); hence
  # beta_hat = 0, the observed information is 1/2, and SE = sqrt(2).
  expected_se <- sqrt(2)
  expected_ci_beta <- c(
    lower = stats::qnorm(0.025) * expected_se,
    upper = stats::qnorm(0.975) * expected_se
  )

  expect_equal(as.numeric(fit$beta), 0, tolerance = 1e-5)
  expect_equal(as.numeric(fit$IRR), 1, tolerance = 1e-5)
  expect_equal(as.numeric(fit$SE), expected_se, tolerance = 1e-4)
  expect_equal(as.numeric(fit$z), 0, tolerance = 1e-5)
  expect_equal(as.numeric(fit$p_value), 1, tolerance = 1e-5)
  expect_equal(fit$CI_beta, expected_ci_beta, tolerance = 1e-4)
  expect_equal(
    unname(fit$CI_IRR),
    exp(unname(expected_ci_beta)),
    tolerance = 1e-4
  )
  expect_equal(as.numeric(fit$logLik), -2 * log(2), tolerance = 1e-5)
  expect_equal(dim(fit$hessian), c(1L, 1L))
  expect_equal(dim(fit$vcov), c(1L, 1L))
  expect_equal(as.numeric(fit$vcov), 2, tolerance = 1e-4)
  expect_null(fit$lambda)
  expect_null(fit$gamma)
})

test_that(
  "fit_ic_sccs_const omits inferential quantities when conf_int is FALSE", {
  
  d <- make_simple_periods()
  fit <- icenSCCS:::fit_ic_sccs_const(d_periods = d, conf_int = FALSE)

  expect_equal(as.numeric(fit$beta), 0, tolerance = 1e-5)
  expect_equal(as.numeric(fit$IRR), 1, tolerance = 1e-5)
  expect_null(fit$SE)
  expect_null(fit$CI_beta)
  expect_null(fit$CI_IRR)
  expect_null(fit$z)
  expect_null(fit$p_value)
  expect_null(fit$hessian)
  expect_null(fit$vcov)
})

test_that(
  "fit_ic_sccs_const warns when optimization does not converge", {
  
    d <- data.table::data.table(
    .id = c(1L, 2L),
    d00 = c(0, 1),
    d01 = c(1, 0),
    d10 = c(3, 0),
    d11 = c(0, 2)
  )

  expect_warning(
    icenSCCS:::fit_ic_sccs_const(
      d_periods = d,
      conf_int = FALSE,
      maxit = 1
    ),
    "Optimization did not converge"
  )
})

make_two_strata_periods <- function() {
  d01 <- rbind(
    c(3, 1), c(1, 3), c(5, 4), c(2, 5), c(5, 2)
  )
  d11 <- rbind(
    c(5, 2), c(3, 2), c(4, 1), c(1, 5), c(1, 5)
  )
  d00 <- rbind(
    c(4, 4), c(4, 1), c(1, 1), c(1, 5), c(3, 1)
  )
  d10 <- rbind(
    c(2, 1), c(5, 4), c(1, 2), c(4, 3), c(2, 3)
  )

  data.table::data.table(
    .id = rep(seq_len(nrow(d01)), each = 2),
    k = rep(1:2, times = nrow(d01)),
    d01 = as.vector(t(d01)),
    d11 = as.vector(t(d11)),
    d00 = as.vector(t(d00)),
    d10 = as.vector(t(d10))
  )
}

test_that(
  "fit_ic_sccs_strat fits multiple baseline strata and returns Wald inference",
  {
  
  d <- make_two_strata_periods()
  K <- max(d$k)
  obj <- icenSCCS:::prepare_ic_sccs(d_periods = d, K = K)

  fit <- icenSCCS:::fit_ic_sccs_strat(
    d_periods = d,
    kind = "piecewise"
  )

  fitted_par <- c(as.numeric(fit$beta), log(fit$lambda[-1]))
  expect_equal(length(fit$lambda), 2L)
  expect_true(all(is.finite(fit$lambda)))
  expect_true(all(fit$lambda > 0))
  expect_equal(fit$lambda[[1]], 1)
  expect_null(fit$gamma)
  expect_equal(
    as.numeric(fit$logLik),
    as.numeric(icenSCCS:::loglik_strat(fitted_par, obj)),
    tolerance = 1e-7
  )

  expect_true(is.finite(fit$SE))
  expect_true(fit$SE > 0)
  expect_true(all(is.finite(fit$vcov)))
  expect_equal(dim(fit$vcov), c(2L, 2L))
  expect_equal(fit$vcov, t(fit$vcov), tolerance = 1e-10)
  expect_equal(fit$z, fit$beta / fit$SE, tolerance = 1e-8)
  expect_equal(fit$p_value, 2 * stats::pnorm(-abs(fit$z)), tolerance = 1e-8)
  expect_equal(unname(fit$CI_IRR), exp(unname(fit$CI_beta)), tolerance = 1e-8)
})

test_that(
  "fit_ic_sccs_strat maps baseline parameters to gamma for smooth hazards", {
  
  d <- make_two_strata_periods()

  fit_piecewise <- icenSCCS:::fit_ic_sccs_strat(
    d_periods = d,
    kind = "piecewise",
    conf_int = FALSE
  )
  fit_smooth <- icenSCCS:::fit_ic_sccs_strat(
    d_periods = d,
    kind = "smooth",
    conf_int = FALSE
  )

  expect_equal(fit_smooth$beta, fit_piecewise$beta, tolerance = 1e-8)
  expect_equal(fit_smooth$gamma, fit_piecewise$lambda, tolerance = 1e-8)
  expect_null(fit_smooth$lambda)
  expect_null(fit_smooth$SE)
  expect_null(fit_smooth$CI_beta)
  expect_null(fit_smooth$CI_RR)
  expect_null(fit_smooth$z)
  expect_null(fit_smooth$p_value)
  expect_null(fit_smooth$hessian)
  expect_null(fit_smooth$vcov)
})

test_that("fit_ic_sccs_strat works with a single baseline stratum", {
  
  d <- make_simple_periods()
  d[, k := 1L]

  fit <- icenSCCS:::fit_ic_sccs_strat(
    d_periods = d,
    kind = "piecewise"
  )

  expect_equal(as.numeric(fit$beta), 0, tolerance = 1e-5)
  expect_equal(as.numeric(fit$IRR), 1, tolerance = 1e-5)
  expect_equal(as.numeric(fit$SE), sqrt(2), tolerance = 1e-4)
  expect_equal(as.numeric(fit$lambda), 1)
  expect_null(fit$gamma)
  expect_equal(as.numeric(fit$logLik), -2 * log(2), tolerance = 1e-5)
})
