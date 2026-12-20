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
    interval_linelist(),
    upper = c(onset = "onset_end", hosp = "hosp_end")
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
  # A range that starts after the observation time.
  late <- ll
  late$onset[1] <- as.Date("2025-01-20")
  late$onset_end[1] <- as.Date("2025-01-21")
  expect_error(
    interval_model(late, upper = c(onset = "onset_end")),
    "on or before"
  )
})

test_that("an end after the observation time is set to it", {
  ll <- interval_linelist()
  ll$onset_end[1] <- as.Date("2025-01-20")
  expect_message(
    as_epidist_tree_model(
      ll, interval_delays(),
      upper = c(onset = "onset_end"),
      obs_date = as.Date("2025-01-12"), max_delay = 8, primary = "uniform"
    ),
    "obs_date"
  )
  d <- interval_model(ll, upper = c(onset = "onset_end"))
  # The observation date is 2025-01-12, 11 days after the first onset.
  expect_identical(d$edt_u1[1], 11L)
})

test_that("columns named <event>_upr are the last days by default", {
  ll <- interval_linelist()
  named <- interval_model(
    ll,
    upper = c(onset = "onset_end", hosp = "hosp_end")
  )
  names(ll)[names(ll) == "onset_end"] <- "onset_upr"
  names(ll)[names(ll) == "hosp_end"] <- "hosp_upr"
  default <- interval_model(ll)
  expect_identical(default, named)
  # One column can be named while the other is found.
  names(ll)[names(ll) == "onset_upr"] <- "onset_end"
  mixed <- interval_model(ll, upper = c(onset = "onset_end"))
  expect_identical(mixed, named)
})

test_that("the R likelihood of an interval of one day is the single date's", {
  toy <- toy_structure()
  D <- 5L
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth)
    dates <- c(1L, 3L, NA, 7L)
    single <- .edt_upward(dates, 1L, 12L, 0L, 12L, pars, toy$st, D)$loglik
    same <- .edt_upward(
      dates, 1L, 12L, 0L, 12L, pars, toy$st, D,
      upper = dates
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
        dates, 1L, 14L, 0L, 14L, pars, toy$st, D,
        upper = up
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
  first <- dates
  first[is.na(first)] <- .edt_missing_date
  su <- upper
  su[is.na(su)] <- .edt_missing_date
  return(fns$epidisttree_ll(
    first, su, 1L, tobs, 0L, win, win,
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
          dates, 1L, x$tobs, 0L, win, pars, toy$st, D,
          upper = upper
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

test_that("the latent time model does not take ranges of days", {
  expect_error(
    as_epidist_tree_latent_model(
      interval_linelist(), interval_delays(),
      upper = c(onset = "onset_end"),
      obs_date = as.Date("2025-01-12"), max_delay = 8L
    ),
    "latent"
  )
})

test_that("a wrong range of days has the mean kernel over its days", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  for (kind in list("laplace", c("uniform", "normal"))) {
    pars <- toy_errors(toy_pars(D, growth = TRUE), kind)
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      upper <- dates + c(1L, 0L, 2L, 1L)
      upper <- pmin(upper, x$tobs)
      upper[is.na(dates)] <- NA
      tref <- x$tobs - 14L
      up <- .edt_upward(
        dates, 1L, x$tobs, tref, 15L, pars, toy$st, D,
        upper = upper
      )
      for (s in 1:2) {
        bf <- brute_loglik(
          dates, 1L, x$tobs, tref, 15L, pars, toy$st, D,
          s = s,
          upper = upper
        )
        expect_equal(
          up$loglik[s], bf,
          tolerance = 1e-8, label = paste(toString(kind), case, s)
        )
      }
      one <- .edt_upward(
        dates, 1L, x$tobs, tref, 15L, pars, toy$st, D,
        upper = dates
      )
      expect_identical(
        one$loglik, .edt_upward(
          dates, 1L, x$tobs, tref, 15L, pars, toy$st, D
        )$loglik
      )
    }
  }
})

test_that("the Stan likelihood of ranges of days matches R with kernels", {
  skip_if_no_cmdstan()
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(647)
  kinds <- list("laplace", c("uniform", "laplace"), c("normal", "uniform"))
  for (i in 1:40) {
    D <- sample(c(4L, 7L), 1)
    growth <- stats::runif(1) < 0.5
    pars <- random_pars(D, growth, stats::runif(1) < 0.5, 4)
    kind <- kinds[[sample.int(length(kinds), 1)]]
    theta <- stats::runif(length(kind))
    pars <- toy_errors(pars, kind, theta = theta / sum(theta))
    pars$errorscale <- stats::runif(2, 0.5, 5)
    pars$errorsd <- stats::runif(2, 0.5, 4)
    pars$error_reach <- sample.int(8L, 1)
    x <- random_case(st, D)
    upper <- pmin(x$dates + sample(0:3, 4, replace = TRUE), x$tobs)
    tref <- min(x$dates, na.rm = TRUE) - sample(c(0L, 3L, 10L), 1)
    win <- x$tobs - tref + 1L
    up <- .edt_upward(
      x$dates, 1L, x$tobs, tref, win, pars, st, D,
      upper = upper
    )
    expected <- up$loglik[1] + up$lnorm[1]
    err <- stan_errors(fns, pars)
    first <- ifelse(is.na(x$dates), .edt_missing_date, x$dates)
    su <- ifelse(is.na(upper), .edt_missing_date, upper)
    pm <- if (is.matrix(pars$pmiss)) pars$pmiss[1, ] else rep(pars$pmiss[1], 4)
    got <- stan_ll(
      fns, first, 1L, x$tobs, tref, win,
      lapply(pars$pmf, function(m) m[1, ]),
      .edt_event_matrix(pars$perror, 2L, 4L)[1, ], err$pu,
      err$kwt, err$kth, pm, if (growth) pars$pgrowth[1] else 0,
      as.integer(growth), numeric(1), rows(st$active), rows(st$parent),
      rows(st$pdelay), rows(st$order), st$depth, st$depth * (D - 1L), D,
      0L,
      uppers = su
    )
    expect_equal(
      got, expected,
      tolerance = 1e-10, label = paste(toString(kind), i)
    )
  }
})

# The Stan lpmf of a model with a covariate and the R likelihood summed over
# its rows, for `ll` with the last days in `upper`.
interval_model_lp <- function(ll, upper) {
  toy <- toy_structure()
  max_d <- 6L
  base <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = Inf, max_delay = max_d, primary = "uniform", quad_nodes = 5L,
    upper = upper
  ))
  fam <- epidist::epidist_family(base, brms::lognormal())
  f <- brms::bf(mu ~ 1) + brms::lf(muoh ~ x)
  agg <- suppressMessages(epidist::epidist_transform_data_model(
    base, fam, epidist::epidist_formula(base, fam, f)
  ))
  dps <- unlist(.edt_delay_dpars(attr(agg, "delays")))
  dp <- as.list(ifelse(startsWith(dps, "mu"), 1, 0.6))
  names(dp) <- dps
  dp <- c(dp, list(perror = 0.1, pmiss = 0.2))
  dp <- dp[setdiff(names(dp), names(.edt_fixed(agg)))]
  by_row <- list(muoh = 0.5 + 0.7 * agg$x)
  fns <- compile_edt_functions(agg)
  lpmf_args <- edt_lpmf_args(agg, c(dp[setdiff(names(dp), "muoh")], by_row))
  prep <- mock_prep(agg, dp)
  prep$dpars$muoh <- matrix(by_row$muoh, nrow = 1)
  expected <- sum(vapply(
    seq_len(nrow(agg)), .edt_log_lik, numeric(1),
    prep = prep
  ))
  return(list(
    stan = do.call(fns$tree_lpmf, lpmf_args), r = expected, data = agg
  ))
}

test_that("a model with ranges of days matches R and a one day range", {
  skip_if_no_cmdstan()
  ll <- data.frame(
    onset = as.Date("2025-01-01") + c(0, 1, 2, 3, 4, 5),
    report = as.Date("2025-01-03") + c(0, 1, NA, 3, 4, NA),
    hosp = as.Date(NA),
    death = as.Date("2025-01-07") + c(0, 1, 2, 4, 3, 5),
    x = c(0, 1, 0, 1, 0, 1)
  )
  ll$onset_end <- ll$onset + c(2, 0, 1, 0, 3, 1)
  ll$death_end <- ll$death + c(0, 2, 1, 0, 0, 2)
  ranged <- interval_model_lp(
    ll, c(onset = "onset_end", death = "death_end")
  )
  expect_equal(ranged$stan, ranged$r, tolerance = 1e-8)
  # Ranges of one day are the single dates.
  ll$onset_end <- ll$onset
  ll$death_end <- ll$death
  one <- interval_model_lp(ll, c(onset = "onset_end", death = "death_end"))
  single <- interval_model_lp(
    ll[setdiff(names(ll), c("onset_end", "death_end"))], NULL
  )
  expect_identical(one$stan, single$stan)
  expect_identical(one$r, single$r)
})

test_that("the likelihood recovers a delay from dates known to a week", {
  withr::local_seed(11)
  delays <- epidisttree_delays("onset", "report")
  obs_date <- as.Date("2025-04-01")
  sim <- simulate_epidisttree(
    600, delays,
    mean = 4, sd = 2,
    start = as.Date("2025-01-01"), end = as.Date("2025-03-25"),
    pmiss = 0.02, perror = 0.01, obs_date = obs_date
  )
  ll <- sim$observed
  # The onset is known only to its week, a range of seven days.
  week <- as.Date("1970-01-05") + 7 * floor(
    (as.integer(ll$onset) - as.integer(as.Date("1970-01-05"))) / 7
  )
  ranged <- ll
  ranged$onset <- week
  ranged$onset_end <- week + 6
  ranged <- ranged[!is.na(ranged$onset) & ranged$onset_end <= obs_date, ]
  collapsed <- ranged
  collapsed$onset <- collapsed$onset + 3
  collapsed$onset_end <- NULL
  D <- 14L
  prep <- function(data, ...) {
    return(suppressMessages(as_epidist_tree_model(
      data, delays,
      obs_date = obs_date, max_delay = D, primary = "uniform", ...
    )))
  }
  rd <- prep(ranged, upper = c(onset = "onset_end"))
  cd <- prep(collapsed)
  total_ll <- function(d, sd) {
    st <- attr(d, "structure")
    cols <- paste0("edt_d", seq_along(st$events))
    ucols <- paste0("edt_u", seq_along(st$events))
    pars <- list(
      pmf = list(.edt_pmf("lognormal", list(
        log(4) - log(1 + (sd / 4)^2) / 2, sqrt(log(1 + (sd / 4)^2))
      ), D)),
      perror = 0.01, pmiss = 0.02
    )
    return(sum(vapply(seq_len(nrow(d)), function(i) {
      dates <- unlist(as.data.frame(d)[i, cols], use.names = FALSE)
      upper <- unlist(as.data.frame(d)[i, ucols], use.names = FALSE)
      dates[dates == .edt_missing_date] <- NA
      upper[upper == .edt_missing_date] <- NA
      return(d$n[i] * .edt_upward(
        dates, d$edt_pathway[i], d$edt_tobs[i], d$edt_tref[i], d$edt_win[i],
        pars, st, D,
        ewin = d$edt_ewin[i], upper = upper
      )$loglik)
    }, numeric(1))))
  }
  grid <- c(1.25, 1.6, 2, 2.5, 3, 3.75)
  ranged_ll <- vapply(grid, total_ll, d = rd, numeric(1))
  collapsed_ll <- vapply(grid, total_ll, d = cd, numeric(1))
  expect_identical(grid[which.max(ranged_ll)], 2)
  # Collapsing the week to its middle adds its width to the delay's spread.
  expect_gt(grid[which.max(collapsed_ll)], 2.5)
})

test_that("a range with a last contact before the observation time matches R", {
  skip_if_no_cmdstan()
  ll <- data.frame(
    onset = as.Date("2025-01-01") + c(0, 1, 2, 3, 4),
    report = as.Date("2025-01-04") + c(0, 1, 2, 2, 3),
    hosp = as.Date(c("2025-01-06", NA, "2025-01-08", NA, NA))
  )
  ll$onset_upr <- ll$onset + c(2, 0, 1, 0, 3)
  ll$report_upr <- ll$report + c(0, 1, 0, 0, 0)
  ll$last_contact <- as.Date("2025-01-12") + c(0, 0, 0, 0, 0)
  fit_lp <- function(data) {
    base <- suppressMessages(as_epidist_tree_model(
      data, interval_delays(),
      obs_date = as.Date("2025-01-20"), last_contact = "last_contact",
      max_delay = 8, primary = "uniform"
    ))
    fam <- epidist::epidist_family(base, brms::lognormal())
    agg <- suppressMessages(epidist::epidist_transform_data_model(
      base, fam, epidist::epidist_formula(base, fam, brms::bf(mu ~ 1))
    ))
    dps <- unlist(.edt_delay_dpars(attr(agg, "delays")))
    dp <- as.list(ifelse(startsWith(dps, "mu"), 1, 0.6))
    names(dp) <- dps
    dp <- c(dp, list(perror = 0.1, pmiss = 0.2))
    dp <- dp[setdiff(names(dp), names(.edt_fixed(agg)))]
    prep <- mock_prep(agg, dp)
    r <- sum(vapply(seq_len(nrow(agg)), .edt_log_lik, numeric(1), prep = prep))
    fns <- compile_edt_functions(agg)
    stan <- do.call(fns$tree_lpmf, edt_lpmf_args(agg, dp))
    return(list(stan = stan, r = r, data = agg))
  }
  ranged <- fit_lp(ll)
  expect_true(any(
    ranged$data$edt_u1 > ranged$data$edt_d1 & ranged$data$edt_d1 > -1e5
  ))
  expect_equal(ranged$stan, ranged$r, tolerance = 1e-8)
  # Two rows that differ only by the end of a range are not merged.
  two <- ll[c(1, 1), ]
  two$onset_upr <- two$onset + c(1, 3)
  pair <- fit_lp(two)
  expect_equal(nrow(pair$data[pair$data$n > 0, ]), 2L)
  expect_equal(pair$stan, pair$r, tolerance = 1e-8)
})
