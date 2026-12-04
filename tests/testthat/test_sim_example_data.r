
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
