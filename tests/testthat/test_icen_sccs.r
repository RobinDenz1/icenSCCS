
# simulate some example data
set.seed(1234)
ldata <- sim_example_data(n=20000, rr=2.5, risk_period=40)

test_that("constant basehaz", {
  
  # with conf_int
  fit1 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "constant"
  )
  
  expect_equal(round(fit1$RR, 3), 2.768)
  expect_equal(round(fit1$CI_RR, 3), c(lower=1.952, upper=3.925))
  
  # without conf_int
  fit2 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "constant",
    conf_int = FALSE
  )
  
  expect_equal(round(fit2$RR, 3), 2.768)
  expect_equal(fit2$CI_RR, NULL)
  expect_equal(fit2$hessian, NULL)
  
  # summary() snapshots
  expect_snapshot(summary(fit1))
  expect_snapshot(summary(fit2))
  
  # plot() snapshots
  expect_snapshot(print(fit1))
  expect_snapshot(print(fit2))
  
  # plot() snapshots
  expect_snapshot_output(plot(fit1))
  expect_snapshot_output(plot(fit2))
  
  # coef()
  expect_equal(as.vector(coef(fit1)), fit1$beta)
  expect_equal(as.vector(coef(fit2)), fit2$beta)
})

test_that("with piece-wise constant basehaz", {
  
  # pieces are 50 time units long
  fit1 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "piecewise",
    cuts = seq(0, 1000, 50)
  )
  
  # pieces are 100 time units long
  fit2 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "piecewise",
    cuts = seq(0, 1000, 100)
  )
  
  # same as fit1, but no conf_int
  fit3 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "piecewise",
    cuts = seq(0, 1000, 50),
    conf_int = FALSE
  )
  
  expect_equal(round(fit1$RR, 3), 3.471)
  expect_equal(round(fit2$RR, 3), 2.995)
  expect_equal(round(fit3$RR, 3), 3.471)
  
  expect_true(length(fit1$lambda)==20)
  expect_true(length(fit2$lambda)==10)
  expect_equal(fit1$gamma, NULL)
  
  expect_equal(fit3$hessian, NULL)
  
  # summary() snapshots
  expect_snapshot(summary(fit1))
  expect_snapshot(summary(fit2))
  expect_snapshot(summary(fit3))
  
  # print() snapshots
  expect_snapshot(print(fit1))
  expect_snapshot(print(fit2))
  expect_snapshot(print(fit3))
  
  # plot() snapshots
  expect_snapshot_output(plot(fit1))
  expect_snapshot_output(plot(fit2))
  
  # coef()
  expect_equal(as.vector(coef(fit1)), c(fit1$beta, fit1$lambda[-1]))
  expect_equal(as.vector(coef(fit2)), c(fit2$beta, fit2$lambda[-1]))
  expect_equal(as.vector(coef(fit3)), c(fit3$beta, fit3$lambda[-1]))
})

test_that("with smooth basehaz", {
  
  # 4 interior knots
  fit1 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "smooth",
    knots = c(100, 300, 600, 700)
  )
  
  # 8 interior knots
  fit2 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "smooth",
    knots = c(100, 110, 300, 600, 700, 730, 800, 900)
  )
  
  # same as fit1, but no conf_int and different degree
  fit3 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "smooth",
    knots = c(100, 300, 600, 700),
    degree = 4,
    conf_int = FALSE
  )
  
  expect_equal(round(fit1$RR, 3), 3.057)
  expect_equal(round(fit2$RR, 3), 3.082)
  expect_equal(round(fit3$RR, 3), 3.080)
  
  expect_true(length(fit1$gamma)==8)
  expect_true(length(fit2$gamma)==12)
  expect_equal(fit1$lambda, NULL)
  
  expect_equal(fit3$hessian, NULL)
  
  # summary() snapshots
  expect_snapshot(summary(fit1))
  expect_snapshot(summary(fit2))
  expect_snapshot(summary(fit3))
  
  # print() snapshots
  expect_snapshot(print(fit1))
  expect_snapshot(print(fit2))
  expect_snapshot(print(fit3))
  
  # plot() snapshots
  expect_snapshot_output(plot(fit1))
  expect_snapshot_output(plot(fit2))
  expect_snapshot_output(plot(fit3, time_grid=0:1000))
  
  # coef()
  expect_equal(as.vector(coef(fit1)), c(fit1$beta, fit1$gamma[-1]))
  expect_equal(as.vector(coef(fit2)), c(fit2$beta, fit2$gamma[-1]))
  expect_equal(as.vector(coef(fit3)), c(fit3$beta, fit3$gamma[-1]))
})

test_that("some S3 methods checks", {
  
  fit1 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    max_t = 1000,
    basehaz = "smooth",
    knots = c(100, 110, 300, 800, 900)
  )
  
  expect_equal(stats::logLik(fit1), fit1$logLik)
  expect_equal(stats::vcov(fit1), fit1$vcov, ignore_attr="dimnames")
  
  ci <- as.vector(suppressWarnings(stats::confint(fit1, parm="Exposure")))
  expect_equal(ci, as.vector(fit1$CI_beta))
})
