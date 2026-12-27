toy_limits <- c(a = 4L, oh = 6L, hd = 3L)

test_that("a row with only a late event sets the start of the window", {
  toy <- toy_structure()
  ll <- data.frame(
    onset = as.Date(c("2025-01-05", NA)),
    report = as.Date(c(NA, NA)),
    hosp = as.Date(c(NA, NA)),
    death = as.Date(c(NA, "2025-01-10"))
  )
  d <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-20"), max_delay = toy_limits,
    primary = "uniform"
  ))
  # The death is 9 days of maximum delay from its root.
  expect_identical(
    as.integer(attr(d, "date_min")), as.integer(as.Date("2025-01-01"))
  )
})

test_that("the start is the earliest recorded root when every row has one", {
  toy <- toy_structure()
  ll <- data.frame(
    onset = as.Date(c("2025-01-05", "2025-01-03")),
    report = as.Date(c("2025-01-06", NA)),
    hosp = as.Date(c(NA, "2025-01-08")),
    death = as.Date(c(NA, NA))
  )
  d <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-20"), max_delay = toy_limits,
    primary = "uniform"
  ))
  expect_identical(
    as.integer(attr(d, "date_min")), as.integer(as.Date("2025-01-03"))
  )
})

test_that("building the model reports the start of the default window", {
  toy <- toy_structure()
  expect_message(
    as_epidist_tree_model(
      toy_linelist(), toy$delays,
      obs_date = as.Date("2025-01-10"), max_delay = toy_limits,
      primary = "uniform"
    ),
    "root window"
  )
  expect_no_message(
    as_epidist_tree_model(
      toy_linelist(), toy$delays,
      obs_date = as.Date("2025-01-10"), max_delay = toy_limits,
      date_min = as.Date("2025-01-01"), primary = "uniform"
    ),
    message = "root window"
  )
})

test_that("a default max_delay from few recorded delays warns", {
  delays <- epidisttree_delays("onset", "report")
  few <- data.frame(
    onset = as.Date("2025-01-01") + 0:9,
    report = as.Date("2025-01-01") + 0:9 + 3
  )
  expect_warning(
    suppressMessages(epidisttree::as_epidist_tree_model(
      few, delays,
      primary = "uniform"
    )),
    "fewer than 20 recorded delays"
  )
  many <- data.frame(
    onset = as.Date("2025-01-01") + 0:39,
    report = as.Date("2025-01-01") + 0:39 + rep(1:4, 10)
  )
  expect_no_warning(
    suppressMessages(epidisttree::as_epidist_tree_model(
      many, delays,
      primary = "uniform"
    ))
  )
  expect_no_warning(suppressMessages(epidisttree::as_epidist_tree_model(
    few, delays,
    max_delay = 10, primary = "uniform"
  )))
})
