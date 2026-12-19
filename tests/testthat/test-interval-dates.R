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
    single <- .edt_upward(dates, 1L, 12L, 0L, 12L, pars, toy$st, D)$loglik
    same <- .edt_upward(
      dates, 1L, 12L, 0L, 12L, pars, toy$st, D, upper = dates
    )$loglik
    expect_identical(same, single)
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

# The Stan likelihood of one row, with the last day of each date.
interval_stan_ll <- function(fns, st, pars, dates, upper, tobs, win, D) {
  sd <- dates
  sd[is.na(sd)] <- .edt_missing_date
  su <- upper
  su[is.na(su)] <- .edt_missing_date
  return(fns$epidisttree_ll(
    sd, su, 1L, tobs, 0L, win, win,
    lapply(pars$pmf, function(m) m[1, ]),
    lapply(pars$pmf, function(m) cumsum(m[1, ])),
    rep(pars$perror, 4), 1, matrix(0, 0, 0), numeric(0),
    rep(pars$pmiss, 4), 0, 0L, numeric(1),
    rows(st$active), rows(st$parent), rows(st$pdelay), rows(st$order),
    st$depth, st$depth * (D - 1L), D, 0L, tobs
  ))
}

test_that("the Stan likelihood of dates known to a range of days matches R", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  data <- as_epidist_tree_model(
    toy_linelist(), toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = D, primary = "uniform"
  )
  fns <- compile_edt_functions(data)
  pars <- toy_pars(D, n = 1)
  ev <- c("onset", "report", "hosp", "death")
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    recorded <- which(!is.na(dates))
    widths <- list(
      rep(1L, 4), rep(2L, 4), rep(3L, 4), c(2L, 1L, 3L, 1L), c(1L, 3L, 1L, 2L)
    )
    for (win in c(1L, 5L)) {
      for (w in widths) {
        upper <- pmin(dates + w - 1L, x$tobs)
        upper[is.na(dates)] <- NA
        up <- .edt_upward(
          dates, 1L, x$tobs, 0L, win, pars, toy$st, D, upper = upper
        )
        got <- interval_stan_ll(
          fns, toy$st, pars, dates, upper, x$tobs, win, D
        )
        expect_equal(
          got, up$loglik + up$lnorm,
          tolerance = 1e-10, label = paste(case, win, toString(w))
        )
      }
    }
    expect_gt(length(recorded), 0L)
  }
})

test_that("a leaf's message over a range of days sums its pmf over them", {
  skip_if_no_cmdstan()
  fns <- compile_edt_functions(as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  ))
  D <- 6L
  pmf <- as.numeric(.edt_pmf("lognormal", list(0.8, 0.5), D))
  lo <- -10L
  n <- 20L
  t <- lo + seq_len(n) - 1L
  tlim <- 12L
  perror <- 0.1
  log_kept <- log(0.8)
  log_err <- log(0.05)
  for (range in list(c(1L, 3L), c(2L, 2L), c(0L, 4L))) {
    got <- as.numeric(fns$epidisttree_leaf_msg(
      n, lo, range[1], range[2], 1L, 0L, pmf, cumsum(pmf), D, tlim, perror,
      0.2, log_kept, log_err, numeric(0), 0L, tlim
    ))
    fo <- vapply(t, function(s) {
      y <- seq(range[1], range[2]) - s
      return(sum(pmf[y[y >= 0 & y < D] + 1]))
    }, numeric(1))
    fc <- cumsum(pmf)[pmin(pmax(tlim - t, 0), D - 1) + 1]
    fc[tlim - t < 0] <- 0
    expect_equal(
      got, log_kept + log((1 - perror) * fo + exp(log_err) * fc),
      tolerance = 1e-10, label = toString(range)
    )
  }
})

test_that("a range of days needs a uniform error family", {
  ll <- interval_linelist()
  d <- interval_delays()
  data <- suppressMessages(as_epidist_tree_model(
    ll, d, upper = c(onset = "onset_end", hosp = "hosp_end"),
    obs_date = as.Date("2025-01-12"), max_delay = 8L, primary = "uniform"
  ))
  expect_no_error(epidist::epidist_family(data, epidisttree_family()))
  laplace <- epidisttree_family(error = "laplace")
  expect_error(
    epidist::epidist_family(data, laplace), "uniform error"
  )
  expect_error(
    as_epidist_tree_latent_model(
      ll, d, upper = c(onset = "onset_end"),
      obs_date = as.Date("2025-01-12"), max_delay = 8L
    ),
    "latent"
  )
})
