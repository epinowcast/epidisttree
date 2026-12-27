test_that("no number is turned into a date without an origin", {
  # R before 4.3 stops at `as.Date(<number>)` without `origin`.
  suppressMessages(trace(
    "as.Date.numeric",
    tracer = quote(
      if (missing(origin)) stop("'origin' must be supplied", call. = FALSE)
    ),
    where = baseenv(), print = FALSE
  ))
  withr::defer(suppressMessages(untrace("as.Date.numeric", where = baseenv())))
  expect_error(as.Date(1), "'origin' must be supplied")

  delays <- epidisttree_delays("onset", "report")
  start <- as.Date("2025-01-01")
  sim <- simulate_epidisttree(
    30, delays,
    mean = c(onsetreport = 3), sd = c(onsetreport = 2),
    start = start, end = start + 20, obs_date = start + 20
  )
  # Leaving out `date_min` prints the date the root window starts on.
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = start + 20, max_delay = 15
  ))
  fit <- made_up_fit(data, brms::bf(mu ~ 1), ndraws = 10L)
  draws <- suppressWarnings(epidisttree_date_draws(fit))
  expect_s3_class(draws$date, "Date")
  dates <- epidisttree_summarise_dates(draws, obs_date = start + 20)
  expect_s3_class(dates$median, "Date")
  predicted <- suppressWarnings(epidisttree_predicted_draws(fit))
  expect_s3_class(predicted$.prediction, "Date")
  projected <- suppressWarnings(epidisttree_projected_draws(fit))
  expect_s3_class(projected$projected, "Date")
  expect_s3_class(
    plot_epidisttree_events(data, obs_date = start + 20), "ggplot"
  )
  expect_s3_class(
    plot_epidisttree_dates(draws, obs_date = start + 20), "ggplot"
  )
})
