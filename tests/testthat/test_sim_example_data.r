
test_that("general test cases", {
  
  set.seed(123444)
  
  ldata1 <- sim_example_data(n=100, irr=3, risk_period=20, basehaz="constant",
                             cens_width=100, max_t=1000)
  ldata2 <- sim_example_data(n=100, irr=3, risk_period=20, basehaz="piecewise",
                             cens_width=100, max_t=1000)
  ldata3 <- sim_example_data(n=100, irr=3, risk_period=20, basehaz="smooth",
                             cens_width=100, max_t=1000)
  
  # correct amount of objects returned
  expect_equal(length(ldata1), 4)
  expect_equal(length(ldata2), 4)
  expect_equal(length(ldata3), 4)
  
  # correct size in overall data
  expect_equal(ncol(ldata1$full), 7)
  expect_equal(ncol(ldata2$full), 7)
  expect_equal(ncol(ldata3$full), 7)
  
  # correct size in exact exposures
  expect_equal(ncol(ldata1$exposures), 2)
  expect_equal(ncol(ldata2$exposures), 2)
  expect_equal(ncol(ldata3$exposures), 2)
  
  # correct size in exact events
  expect_equal(ncol(ldata1$events), 2)
  expect_equal(ncol(ldata2$events), 2)
  expect_equal(ncol(ldata3$events), 2)
  
  # correct size in interval-censored events
  expect_equal(ncol(ldata1$events_cens), 3)
  expect_equal(ncol(ldata2$events_cens), 3)
  expect_equal(ncol(ldata3$events_cens), 3)
})

# Keep simulation tests reproducible. The tests deliberately avoid checking
# exact simulated sample sizes or estimates, which are stochastic and depend
# on the simulator implementation.

make_small_simulation <- function(basehaz = "constant", ...) {
  sim_example_data(
    n = 600,
    irr = 2.5,
    risk_period = 40,
    basehaz = basehaz,
    cens_width = 100,
    max_t = 1000,
    ...
  )
}

expect_simulation_structure <- function(x, max_t, cens_width) {
  
  expect_named(x, c("full", "exposures", "events", "events_cens"))
  expect_true(all(vapply(x, data.table::is.data.table, logical(1))))
  
  expect_true(all(c(".id", "start", "stop", "A", "Y") %in%
                    names(x$full)))
  expect_true(all(c(".id", ".time") %in% names(x$exposures)))
  expect_true(all(c(".id", ".time") %in% names(x$events)))
  expect_true(all(c(".id", "start", "stop") %in%
                    names(x$events_cens)))
  
  # Only individuals with at least one event are retained in the full data.
  expect_setequal(unique(x$full$.id), unique(x$events$.id))
  expect_true(all(x$full[, any(Y), by = .id]$V1))
  
  # Censoring intervals must be nonempty and contained in follow-up.
  expect_true(all(x$events_cens$start < x$events_cens$stop))
  expect_true(all(x$events_cens$stop <= max_t))
  expect_true(all(x$events_cens$stop - x$events_cens$start <= cens_width))
  
  # Every reported interval must contain at least one exact event for that ID.
  if (nrow(x$events_cens) > 0) {
    for (i in seq_len(nrow(x$events_cens))) {
      exact_times <- x$events$.time[x$events$.id == x$events_cens$.id[i]]
      expect_true(any(exact_times > x$events_cens$start[i] &
                        exact_times <= x$events_cens$stop[i]))
    }
  }
  
  invisible(x)
}

test_that("sim_example_data returns the documented four datasets", {
  set.seed(20261204)
  out <- make_small_simulation()
  
  expect_simulation_structure(out, max_t = 1000, cens_width = 100)
  expect_true(nrow(out$full) > 0)
  expect_true(nrow(out$events) > 0)
})

test_that("sim_example_data supports all baseline hazard options", {
  for (baseline in c("constant", "piecewise", "smooth")) {
    set.seed(4182)
    out <- make_small_simulation(basehaz = baseline)
    
    expect_simulation_structure(out, max_t = 1000, cens_width = 100)
    expect_gt(nrow(out$events), 0)
  }
})

test_that("sim_example_data is reproducible given the same random seed", {
  set.seed(91273)
  out1 <- sim_example_data(
    n = 150, irr = 2, risk_period = 30, basehaz = "constant",
    cens_width = 50, max_t = 500
  )
  
  set.seed(91273)
  out2 <- sim_example_data(
    n = 150, irr = 2, risk_period = 30, basehaz = "constant",
    cens_width = 50, max_t = 500
  )
  
  expect_equal(out1, out2)
})

test_that("sim_example_data keeps overlap events when requested", {
  # Use a fixed seed and compare the underlying simulated data. With
  # keep_overlap_events=TRUE, interval-censoring must retain one row per exact
  # event, even when multiple events fall in the same interval.
  set.seed(7631)
  out <- sim_example_data(
    n = 600, irr = 2.5, risk_period = 40, basehaz = "constant",
    cens_width = 100, max_t = 1000, keep_overlap_events = TRUE
  )
  
  expect_simulation_structure(out, max_t = 1000, cens_width = 100)
  expect_equal(nrow(out$events_cens), nrow(out$events))
})

test_that("apply_interval_censoring removes overlapping duplicate intervals by default", {
  events <- data.table::data.table(
    .id = c(1L, 1L, 1L, 2L),
    .time = c(11, 12, 21, 15)
  )
  
  out <- icenSCCS:::apply_interval_censoring(
    data.table::copy(events), cens_width = 10, max_t = 23
  )
  data.table::setorder(out, .id, start, stop)
  
  expected <- data.table::data.table(
    .id = c(1L, 1L, 2L),
    start = c(10, 20, 10),
    stop = c(20, 23, 20)
  )
  data.table::setorder(expected, .id, start, stop)
  
  expect_equal(out, expected)
})

test_that("apply_interval_censoring retains overlapping events when requested", {
  events <- data.table::data.table(
    .id = c(1L, 1L, 1L, 2L),
    .time = c(11, 12, 21, 15)
  )
  
  out <- icenSCCS:::apply_interval_censoring(
    data.table::copy(events), cens_width = 10, max_t = 23,
    keep_overlap_events = TRUE
  )
  
  expect_equal(nrow(out), nrow(events))
  expect_false(".time" %in% names(out))
  expect_equal(sum(out$.id == 1L & out$start == 10 & out$stop == 20), 2L)
})

test_that("apply_interval_censoring respects a nonzero grid offset", {
  events <- data.table::data.table(
    .id = 1L,
    .time = c(5, 6, 15, 16)
  )
  
  out <- icenSCCS:::apply_interval_censoring(
    data.table::copy(events), cens_width = 10, max_t = 22,
    keep_overlap_events = TRUE, offset = 5
  )
  data.table::setorder(out, start, stop)
  
  expect_equal(out$start, c(-5, 5, 5, 15))
  expect_equal(out$stop, c(5, 15, 15, 22))
})

test_that("baseline hazard functions are vectorized and nonnegative", {
  times <- c(0, 50, 100, 250, 500, 750, 1000, 1080)
  
  for (fun in list(
    icenSCCS:::basehaz_constant,
    icenSCCS:::basehaz_piecewise,
    icenSCCS:::basehaz_smooth,
    icenSCCS:::basehaz_exposure
  )) {
    values <- fun(times)
    expect_length(values, length(times))
    expect_true(all(is.finite(values)))
    expect_true(all(values > 0))
  }
})

test_that("event baseline hazard options have the same cumulative hazard", {
  cumulative_hazards <- c(
    constant = integrate(icenSCCS:::basehaz_constant, 0, 1080)$value,
    piecewise = integrate(icenSCCS:::basehaz_piecewise, 0, 1080)$value,
    smooth = integrate(icenSCCS:::basehaz_smooth, 0, 1080)$value
  )
  
  expect_equal(unname(cumulative_hazards), rep(0.0216, 3), tolerance = 1e-4)
})

test_that("sim_example_data rejects invalid scalar arguments", {
  expect_error(sim_example_data(n = 0, irr = 2), "'n' must")
  expect_error(sim_example_data(n = 10, irr = 0), "'irr' must")
  expect_error(sim_example_data(n = 10, irr = 2, risk_period = 0),
               "risk_period")
  expect_error(sim_example_data(n = 10, irr = 2, cens_width = 0),
               "cens_width")
  expect_error(sim_example_data(n = 10, irr = 2, max_t = 0), "max_t")
  expect_error(sim_example_data(n = 10, irr = 2, basehaz = "unknown"),
               "basehaz")
})
