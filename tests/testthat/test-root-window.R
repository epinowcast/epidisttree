toy_limits <- c(a = 4L, oh = 6L, hd = 3L)

test_that("the root of each row falls on or after the window start", {
  toy <- toy_structure()
  set.seed(7)
  n <- 60
  onset <- as.Date("2025-01-01") + sample(0:30, n, replace = TRUE)
  ll <- data.frame(
    onset = onset,
    report = onset + sample(0:3, n, replace = TRUE),
    hosp = onset + sample(0:5, n, replace = TRUE),
    death = onset + sample(6:8, n, replace = TRUE)
  )
  # Rows keep a single recorded date, often a late one, so that the start
  # depends on the path from the root.
  for (i in seq_len(n)) {
    keep <- sample.int(4, sample.int(2, 1))
    ll[i, setdiff(1:4, keep)] <- NA
  }
  ll <- ll[rowSums(!is.na(ll)) > 0, ]
  d <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-02-20"), max_delay = toy_limits,
    primary = "uniform"
  ))
  st <- attr(d, "structure")
  since <- .edt_event_limit(st, toy_limits)
  dates <- vapply(
    ll[st$events], as.integer, integer(nrow(ll))
  )
  start <- as.integer(attr(d, "date_min"))
  for (i in seq_len(nrow(dates))) {
    for (g in seq_len(nrow(since))) {
      ok <- !is.na(dates[i, ]) & !is.na(since[g, ])
      if (!any(ok) || sum(ok) < sum(!is.na(dates[i, ]))) next
      # The earliest root that every recorded date allows.
      expect_gte(max(dates[i, ok] - since[g, ok]), start)
    }
  }
  expect_lte(start, min(dates, na.rm = TRUE))
})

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
