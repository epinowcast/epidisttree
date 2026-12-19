interval_delays <- function() {
  return(epidisttree_delays(c("onset", "onset"), c("report", "hosp")))
}

interval_linelist <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", NA)),
    onset_end = as.Date(c("2025-01-03", NA, NA)),
    report = as.Date(c("2025-01-06", "2025-01-05", "2025-01-08")),
    hosp = as.Date(c(NA, "2025-01-06", "2025-01-09")),
    hosp_end = as.Date(c(NA, "2025-01-08", "2025-01-09"))
  ))
}

interval_model <- function(ll, ...) {
  return(suppressMessages(as_epidist_tree_model(
    ll, interval_delays(),
    obs_date = as.Date("2025-01-12"), max_delay = 8, primary = "uniform", ...
  )))
}

test_that("upper dates are stored as relative ends next to the first days", {
  d <- interval_model(
    interval_linelist(), upper = c(onset = "onset_end", hosp = "hosp_end")
  )
  expect_identical(d$edt_d1, c(0L, 0L, .edt_missing_date))
  # The end of an interval is relative to the same anchor.
  expect_identical(d$edt_u1, c(2L, 0L, .edt_missing_date))
  expect_identical(d$edt_d2, c(5L, 3L, 0L))
  expect_identical(d$edt_u2, d$edt_d2)
  expect_identical(d$edt_d3, c(.edt_missing_date, 4L, 1L))
  expect_identical(d$edt_u3, c(.edt_missing_date, 6L, 1L))
  # The end columns are not kept as covariates.
  expect_false(any(c("onset_end", "hosp_end") %in% names(d)))
})

test_that("without upper dates every end is its first day", {
  d <- interval_model(interval_linelist()[c("onset", "report", "hosp")])
  expect_identical(d$edt_u1, d$edt_d1)
  expect_identical(d$edt_u2, d$edt_d2)
  expect_identical(d$edt_u3, d$edt_d3)
})

test_that("upper dates that make no interval are refused", {
  ll <- interval_linelist()
  expect_error(
    interval_model(ll, upper = c(oops = "onset_end")),
    "events"
  )
  expect_error(
    interval_model(ll, upper = c(onset = "nope")),
    "nope"
  )
  early <- ll
  early$onset_end[1] <- as.Date("2024-12-30")
  expect_error(
    interval_model(early, upper = c(onset = "onset_end")),
    "before"
  )
  # An end with no first day.
  lone <- ll
  lone$onset_end[3] <- as.Date("2025-01-05")
  expect_error(
    interval_model(lone, upper = c(onset = "onset_end")),
    "first day"
  )
  # An end after the observation time.
  late <- ll
  late$onset_end[1] <- as.Date("2025-01-20")
  expect_error(
    interval_model(late, upper = c(onset = "onset_end")),
    "on or before"
  )
})

test_that("the R likelihood of an interval of one day is the single date's", {
  toy <- toy_structure()
  D <- 5L
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth)
    dates <- c(1L, 3L, NA, 7L)
    for (e in 1:4) {
      up <- dates
      single <- .edt_upward(
        dates, 1L, 12L, 0L, 12L, pars, toy$st, D
      )$loglik
      same <- .edt_upward(
        dates, 1L, 12L, 0L, 12L, pars, toy$st, D, upper = up
      )$loglik
      expect_identical(same, single)
    }
  }
})

test_that("with no errors an interval is the sum over its days", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D, growth = TRUE)
  pars$perror <- rep(0, length(pars$perror))
  dates <- c(1L, 3L, NA, 7L)
  for (e in c(1L, 2L, 4L)) {
    for (width in c(2L, 4L)) {
      up <- dates
      up[e] <- dates[e] + width - 1L
      interval <- .edt_upward(
        dates, 1L, 14L, 0L, 14L, pars, toy$st, D, upper = up
      )
      days <- lapply(dates[e] + seq_len(width) - 1L, function(d) {
        x <- dates
        x[e] <- d
        return(.edt_upward(x, 1L, 14L, 0L, 14L, pars, toy$st, D)$loglik)
      })
      expect_equal(
        exp(interval$loglik), Reduce(`+`, lapply(days, exp)),
        tolerance = 1e-12,
        label = paste("event", e, "width", width)
      )
    }
  }
})
