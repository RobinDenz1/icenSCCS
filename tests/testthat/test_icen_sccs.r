
# simulate some example data
set.seed(1234)
ldata <- sim_example_data(n=20000, irr=2.5, risk_period=40)

test_that("constant basehaz", {
  
  # with conf_int
  fit1 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    obs_end = 1000,
    basehaz = "constant"
  )
  
  expect_equal(round(fit1$IRR, 3), 2.139)
  expect_equal(round(fit1$CI_IRR, 3), c(lower=1.582, upper=2.892))
  
  # without conf_int
  fit2 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    obs_end = 1000,
    basehaz = "constant",
    conf_int = FALSE
  )
  
  expect_equal(round(fit2$IRR, 3), 2.139)
  expect_equal(fit2$CI_IRR, NULL)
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
    obs_end = 1000,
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
    obs_end = 1000,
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
    obs_end = 1000,
    basehaz = "piecewise",
    cuts = seq(0, 1000, 50),
    conf_int = FALSE
  )
  
  expect_equal(round(fit1$IRR, 3), 2.282)
  expect_equal(round(fit2$IRR, 3), 2.139)
  expect_equal(round(fit3$IRR, 3), 2.282)
  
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
    obs_end = 1000,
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
    obs_end = 1000,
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
    obs_end = 1000,
    basehaz = "smooth",
    knots = c(100, 300, 600, 700),
    degree = 4,
    conf_int = FALSE
  )
  
  expect_equal(round(fit1$IRR, 3), 2.207)
  expect_equal(round(fit2$IRR, 3), 2.231)
  expect_equal(round(fit3$IRR, 3), 2.212)
  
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

test_that("using different start times per individual", {
  
  set.seed(1234455)
  ldata2 <- sim_example_data(n=20000, irr=2.5, risk_period=40)
  
  # a single start time > 0
  fit1 <- icen_sccs(
    exposures = ldata2$exposures,
    events = ldata2$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    obs_start = 4,
    obs_end = 1000,
    basehaz = "constant"
  )
  fit1$d_periods[, sum := d00 + d01 + d10 + d11]
  
  expect_true(all(round(fit1$d_periods$sum)==996))
  
  # varying start times
  set.seed(1234)
  d_start <- data.frame(.id=unique(ldata2$full$.id),
                        .time=runif(n=length(unique(ldata2$full$.id)), 0, 4))
  
  fit2 <- suppressWarnings(
    icen_sccs(
      exposures = ldata2$exposures,
      events = ldata2$events_cens,
      id = ".id",
      time = ".time",
      risk_period = 40,
      obs_start = d_start,
      obs_end = 1000,
      basehaz = "constant"
    )
  )
  fit2$d_periods[, sum := d00 + d01 + d10 + d11]
  
  expect_true(all(fit2$d_periods$sum > 996))
})

test_that("using different end times per individual", {
  
  # varying end times
  set.seed(1234)
  d_stop <- data.frame(
    .id = unique(ldata$full$.id),
    .time = runif(n=length(unique(ldata$full$.id)), 990, 1000)
  )
  
  fit2 <- suppressWarnings(
    icen_sccs(
      exposures = ldata$exposures,
      events = ldata$events_cens,
      id = ".id",
      time = ".time",
      risk_period = 40,
      obs_start = 0,
      obs_end = d_stop,
      basehaz = "constant"
    )
  )
  fit2$d_periods[, sum := d00 + d01 + d10 + d11]
  
  expect_true(all(fit2$d_periods$sum > 990))
})

test_that("using different start and end times per individual", {
  
  # varying end times
  set.seed(1234)
  
  d_start <- data.frame(.id=unique(ldata$full$.id),
                        .time=runif(n=length(unique(ldata$full$.id)), 0, 4))
  
  d_stop <- data.frame(
    .id = unique(ldata$full$.id),
    .time = runif(n=length(unique(ldata$full$.id)), 990, 1000)
  )
  
  fit2 <- suppressWarnings(
    icen_sccs(
      exposures = ldata$exposures,
      events = ldata$events_cens,
      id = ".id",
      time = ".time",
      risk_period = 40,
      obs_start = d_start,
      obs_end = d_stop,
      basehaz = "constant"
    )
  )
  fit2$d_periods[, sum := d00 + d01 + d10 + d11]
  
  expect_true(all(fit2$d_periods$sum > 986))
})

test_that("some S3 methods checks", {
  
  fit1 <- icen_sccs(
    exposures = ldata$exposures,
    events = ldata$events_cens,
    id = ".id",
    time = ".time",
    risk_period = 40,
    obs_end = 1000,
    basehaz = "smooth",
    knots = c(100, 110, 300, 800, 900)
  )
  
  expect_equal(as.vector(stats::logLik(fit1)), fit1$logLik)
  expect_equal(stats::vcov(fit1), fit1$vcov, ignore_attr="dimnames")
  
  ci <- as.vector(suppressWarnings(stats::confint(fit1, parm="Exposure")))
  expect_equal(ci, as.vector(fit1$CI_beta))
})

test_that("all individuals with events are retained", {
  
  # individuals with:
  #   - no event, no exposure -> never enter the data
  #   - no event, with exposure -> are removed from further computations
  #   - with event, no exposure -> are retained because they may contribute
  #     to the estimation of baseline hazard parameters
  #   - with event, with exposure -> are retained (most important)
  
  set.seed(13245)
  ldata <- sim_example_data(n=1000, irr=2.5, basehaz="smooth")
  
  fit <- icen_sccs(exposures=ldata$exposures,
                   events=ldata$events_cens,
                   id=".id",
                   risk_period=40,
                   obs_end=1080,
                   time=".time",
                   start="start",
                   stop="stop",
                   basehaz="constant")
  
  # not everyone who has an event was exposed, yet all events are retained
  expect_false(all(ldata$events$.id %in% ldata$exposures$.id))
  expect_equal(uniqueN(fit$d_periods$.id), nrow(ldata$events_cens))
  
  # individuals with exposure but no event are removed
  ldata$exposures <- rbind(ldata$exposures, data.table(.id=1001, .time=20))
  
  fit2 <- icen_sccs(exposures=ldata$exposures,
                    events=ldata$events_cens,
                    id=".id",
                    risk_period=40,
                    obs_end=1080,
                    time=".time",
                    start="start",
                    stop="stop",
                    basehaz="constant")
  expect_equal(fit$d_periods, fit2$d_periods)
})
