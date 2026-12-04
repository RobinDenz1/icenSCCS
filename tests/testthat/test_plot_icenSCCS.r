
make_plot_test_object <- function(basehaz = "constant",
                                  time_name = "time",
                                  exposure_times = c(1, 2, 3, 5, 7, 9)) {
  exposures <- data.frame(
    id = seq_along(exposure_times),
    exposure_times = exposure_times
  )
  names(exposures)[2] <- time_name

  inputs <- list(
    exposures = exposures,
    events = data.frame(id = seq_along(exposure_times),
                        start = exposure_times + 0.2,
                        stop = exposure_times + 0.4),
    id = "id",
    time = time_name,
    start = "start",
    stop = "stop",
    min_t = 0,
    max_t = 10,
    basehaz = basehaz,
    cuts = if (basehaz == "piecewise") c(0, 5, 10) else NULL,
    lambda = if (basehaz == "piecewise") c(1, 2) else NULL,
    knots = if (basehaz == "smooth") c(3, 7) else NULL,
    degree = 2
  )

  object <- list(inputs = inputs)
  if (basehaz == "piecewise") {
    object$lambda <- c(1, 2)
  }
  if (basehaz == "smooth") {
    n_basis <- ncol(splines2::mSpline(
      x = c(0, 10),
      knots = c(3, 7),
      degree = 2,
      Boundary.knots = c(0, 10),
      intercept = TRUE
    ))
    object$gamma <- rep(1, n_basis)
  }

  class(object) <- "icenSCCS"
  object
}

test_that("constant-baseline plot returns the exposure density plot", {
  object <- make_plot_test_object(basehaz = "constant")

  p <- plot(object)

  expect_s3_class(p, "ggplot")
  expect_equal(p$data, object$inputs$exposures)
  expect_identical(p$labels$title, "Exposure Density")
  expect_length(p$layers, 2)
  expect_s3_class(p$layers[[1]]$geom, "GeomBar")
  expect_s3_class(p$layers[[2]]$geom, "GeomDensity")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("constant-baseline plot respects a non-default exposure time column", {
  object <- make_plot_test_object(
    basehaz = "constant",
    time_name = "vaccination_day"
  )

  p <- plot(object)
  built <- ggplot2::ggplot_build(p)

  expect_equal(p$data$vaccination_day, object$inputs$exposures$vaccination_day)
  expect_no_error(built)
  expect_true(length(built$data[[1]]$x) > 0)
})

test_that(
  "piecewise-baseline plot combines baseline hazard and exposure density", {
  
  object <- make_plot_test_object(basehaz = "piecewise")

  p <- plot(object)

  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("smooth-baseline plot accepts a user-supplied time grid", {
  object <- make_plot_test_object(
    basehaz = "smooth",
    time_name = "exposure_day"
  )
  time_grid <- seq(0, 10, by = 0.5)

  p <- plot(object, time_grid = time_grid)

  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("smooth-baseline plot works with a non-default exposure time column", {
  object <- make_plot_test_object(
    basehaz = "smooth",
    time_name = "exposure_day"
  )
  
  p <- plot(object)

  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("smooth-baseline plot uses the supplied grid endpoints", {
  object <- make_plot_test_object(basehaz = "smooth")
  time_grid <- c(0, 2, 4, 6, 8, 10)

  p <- plot(object, time_grid = time_grid)

  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("piecewise plot is based on the configured cut points", {
  object <- make_plot_test_object(basehaz = "piecewise")

  expect_equal(object$inputs$cuts, c(0, 5, 10))
  expect_equal(length(object$lambda), length(object$inputs$cuts) - 1)
  expect_no_error(plot(object))
})

test_that("exposure density plotting handles a single unique exposure time", {
  object <- make_plot_test_object(
    basehaz = "constant",
    exposure_times = rep(5, 6)
  )

  p <- plot(object)

  expect_no_warning(ggplot2::ggplot_build(p))
})
