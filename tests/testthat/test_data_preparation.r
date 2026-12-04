
test_that("prepare_times expands records to person-event combinations", {
  
  ltimes <- list(
    d_exposures = data.table::data.table(
      .id = c(1L, 1L, 2L),
      .time = c(2, 5, 3)
    ),
    d_events = data.table::data.table(
      .id = c(1L, 1L, 2L),
      .start = c(4, 8, 7),
      .stop = c(4.5, 8.5, 7.5)
    )
  )

  obs_start <- data.table::data.table(.id = c(1L, 2L), .time = c(0, 1))
  obs_end <- data.table::data.table(.id = c(1L, 2L), .time = c(10, 11))

  out <- icenSCCS:::prepare_times(ltimes, obs_start, obs_end)

  expect_equal(
    out$d_events[order(.id)],
    data.table::data.table(
      .id = c("1_1", "1_2", "2_1"),
      .start = c(4, 8, 7),
      .stop = c(4.5, 8.5, 7.5)
    )
  )

  expect_equal(
    out$d_exposures[order(.id, .time)],
    data.table::data.table(
      .id = c("1_1", "1_1", "1_2", "1_2", "2_1"),
      .time = c(2, 5, 2, 5, 3)
    )
  )

  expect_equal(
    out$obs_start[order(.id)],
    data.table::data.table(
      .id = c("1_1", "1_2", "2_1"),
      .time = c(0, 0, 1)
    )
  )

  expect_equal(
    out$obs_end[order(.id)],
    data.table::data.table(
      .id = c("1_1", "1_2", "2_1"),
      .time = c(10, 10, 11)
    )
  )
})

test_that("prepare_times leaves scalar observation limits unchanged", {
  ltimes <- list(
    d_exposures = data.table::data.table(.id = 1L, .time = 2),
    d_events = data.table::data.table(.id = 1L, .start = 4, .stop = 5)
  )

  out <- icenSCCS:::prepare_times(ltimes, obs_start = 0, obs_end = 10)

  expect_identical(out$obs_start, 0)
  expect_identical(out$obs_end, 10)
})

test_that(
  "get_full_start_stop partitions time into exposure and event periods", {
  
  out <- icenSCCS:::get_full_start_stop(
    d_exposures = data.table::data.table(.id = 1L, .time = 2),
    d_events = data.table::data.table(.id = 1L, .start = 5, .stop = 7),
    tau = 3,
    obs_start = 0,
    obs_end = 10
  )

  expect_equal(
    out[, .(.start, .stop, A, Y, dur)],
    data.table::data.table(
      .start = c(0, 2, 5, 7),
      .stop = c(2, 5, 7, 10),
      A = c(0L, 1L, 0L, 0L),
      Y = c(0L, 0L, 1L, 0L),
      dur = c(2, 3, 2, 3)
    )
  )
  expect_equal(sum(out$dur), 10)
})

test_that(
  "get_full_start_stop splits intervals at baseline hazard cut points", {
  
  cuts <- c(0, 4, 8, 10)

  out <- icenSCCS:::get_full_start_stop(
    d_exposures = data.table::data.table(.id = 1L, .time = 2),
    d_events = data.table::data.table(.id = 1L, .start = 5, .stop = 7),
    tau = 3,
    obs_start = 0,
    obs_end = 10,
    cuts = cuts
  )

  expect_true(all(out$.stop > out$.start))
  expect_true(all(out$.start >= 0 & out$.stop <= 10))
  expect_true(all(out$.stop <= c(4, 8, 10)[out$k]))
  expect_equal(out$k, as.integer(findInterval(out$.start, cuts)))
  expect_equal(sum(out$dur), 10)
})

test_that("get_full_start_stop respects individual observation windows", {
  
  out <- icenSCCS:::get_full_start_stop(
    d_exposures = data.table::data.table(.id = 1L, .time = 2),
    d_events = data.table::data.table(.id = 1L, .start = 5, .stop = 7),
    tau = 3,
    obs_start = data.table::data.table(.id = 1L, .time = 1),
    obs_end = data.table::data.table(.id = 1L, .time = 9)
  )

  expect_equal(min(out$.start), 1)
  expect_equal(max(out$.stop), 9)
  expect_equal(sum(out$dur), 8)
})

test_that("get_period_data aggregates durations and creates all four strata", {
  
  data <- data.table::data.table(
    .id = c(1L, 1L, 1L, 2L, 2L),
    A = c(0L, 1L, 1L, 0L, 0L),
    Y = c(0L, 0L, 1L, 1L, 0L),
    dur = c(2, 3, 4, 5, 1)
  )

  out <- icenSCCS:::get_period_data(data)[order(.id)]

  expect_equal(out$.id, c(1L, 2L))
  expect_equal(out$d00, c(2, 1))
  expect_equal(out$d01, c(0, 5))
  expect_equal(out$d10, c(3, 0))
  expect_equal(out$d11, c(4, 0))
})

test_that("get_period_data retains baseline hazard strata", {
  
  data <- data.table::data.table(
    .id = rep(1L, 4),
    A = c(0L, 1L, 0L, 1L),
    Y = c(0L, 0L, 1L, 1L),
    k = c(1L, 1L, 2L, 2L),
    dur = c(2, 3, 4, 5)
  )

  out <- icenSCCS:::get_period_data(data)[order(k)]

  expect_equal(out$k, c(1L, 2L))
  expect_equal(out$d00, c(2, 0))
  expect_equal(out$d01, c(0, 4))
  expect_equal(out$d10, c(3, 0))
  expect_equal(out$d11, c(0, 5))
})

test_that("get_mspline_data returns integrated spline durations by stratum", {
  
  data <- data.table::data.table(
    .id = rep(1L, 4),
    .start = c(0, 2, 4, 6),
    .stop = c(2, 4, 6, 10),
    A = c(0L, 0L, 1L, 1L),
    Y = c(0L, 1L, 0L, 1L),
    dur = c(2, 2, 2, 4)
  )
  
  knots <- 5
  degree <- 2
  boundary_knots <- c(0, 10)

  out <- icenSCCS:::get_mspline_data(data, knots, degree, boundary_knots)
  out <- out[order(k)]

  integrated_basis <- splines2::iSpline(
    x = c(0, 2, 4, 6, 10),
    knots = knots,
    degree = degree,
    Boundary.knots = boundary_knots,
    intercept = TRUE
  )

  expect_equal(out$k, seq_len(ncol(integrated_basis)))
  expect_equal(out$d00,
               as.numeric(integrated_basis[2, ] - integrated_basis[1, ]))
  expect_equal(out$d01,
               as.numeric(integrated_basis[3, ] - integrated_basis[2, ]))
  expect_equal(out$d10,
               as.numeric(integrated_basis[4, ] - integrated_basis[3, ]))
  expect_equal(out$d11,
               as.numeric(integrated_basis[5, ] - integrated_basis[4, ]))
})

test_that("prepare_ic_sccs fills matrices in person and cut-point order", {
  d_periods <- data.table::data.table(
    .id = c("b", "a", "b"),
    k = c(2L, 1L, 1L),
    d00 = c(1, 5, 6),
    d01 = c(2, 3, 4),
    d10 = c(10, 50, 60),
    d11 = c(20, 30, 40)
  )

  out <- icenSCCS:::prepare_ic_sccs(d_periods, K=2)

  expect_equal(out$n, 2)
  expect_equal(out$K, 2)
  expect_equal(out$D00, matrix(c(6, 1, 5, 0), nrow=2, byrow=TRUE))
  expect_equal(out$D01, matrix(c(4, 2, 3, 0), nrow=2, byrow=TRUE))
  expect_equal(out$D10, matrix(c(60, 10, 50, 0), nrow=2, byrow=TRUE))
  expect_equal(out$D11, matrix(c(40, 20, 30, 0), nrow=2, byrow=TRUE))
})

test_that(
  "ensure_strata_cols adds absent strata without changing existing values", {
  data <- data.table::data.table(.id=1L, d00=4, extra="keep")

  out <- icenSCCS:::ensure_strata_cols(data)

  expect_equal(out$d00, 4)
  expect_equal(out$extra, "keep")
  expect_equal(out$d01, 0)
  expect_equal(out$d10, 0)
  expect_equal(out$d11, 0)
})
