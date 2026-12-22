test_that("a last contact date at the observation time changes nothing", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  # The log likelihoods of the main branch before the last contact date, by
  # case and draw, for a root window of 3 days.
  main <- c(
    -7.0647627402051318, -7.6023109123151569, -6.8029214261517277,
    -6.8408759892115398, -11.0979126982964615, -10.1929407762188369,
    -4.8743849368192800, -5.1209957033510731, -9.1365111619417814,
    -7.4040886945149849, -9.2021055010185808, -8.5542743589158885
  )
  default <- numeric()
  censored <- numeric()
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    default <- c(default, .edt_upward(
      dates, 1L, x$tobs, 0L, 3L, pars, toy$st, D
    )$loglik)
    censored <- c(censored, .edt_upward(
      dates, 1L, x$tobs, 0L, 3L, pars, toy$st, D,
      tcens = x$tobs
    )$loglik)
  }
  expect_equal(default, main, tolerance = 1e-12)
  expect_equal(censored, main, tolerance = 1e-12)
})

test_that("a last contact before the observation time matches brute force", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    for (tc in unique(pmax(0L, c(0L, 1L, 3L, x$tobs - 2L)))) {
      if (tc > x$tobs) next
      up <- .edt_upward(
        dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
        tcens = tc
      )
      for (s in 1:2) {
        bf <- brute_loglik(
          dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
          s = s, tcens = tc
        )
        expect_equal(up$loglik[s], bf,
          tolerance = 1e-8, label = paste(case, tc, s)
        )
      }
    }
  }
})

test_that("a last contact limits a wrong record of every event but the entry", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  entry <- match("report", toy$st$events)
  for (case in c("all_observed", "onset_missing", "implausible")) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    # The days a wrong date falls on, which a last contact shortens to the
    # days up to it for every event but the entry.
    for (ewin in c(1L, 12L)) {
      for (tc in c(2L, 5L)) {
        up <- .edt_upward(
          dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
          entry = entry, ewin = ewin, tcens = tc
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
            s = s, entry = entry, ewin = ewin, tcens = tc
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-8, label = paste(case, ewin, tc, s)
          )
        }
      }
    }
  }
})

test_that("an unrecorded entry event is censored like any other", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  entry <- match("report", toy$st$events)
  x <- toy_cases()$hosp_missing
  dates <- x$dates[match(toy$st$events, ev)]
  dates[entry] <- NA
  up <- .edt_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
    entry = entry, tcens = 2L
  )
  for (s in 1:2) {
    bf <- brute_loglik(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
      s = s, entry = entry, tcens = 2L
    )
    expect_equal(up$loglik[s], bf, tolerance = 1e-8)
  }
})

test_that("an earlier last contact leaves unrecorded events uninformative", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  x <- toy_cases()$only_report
  dates <- x$dates[match(toy$st$events, ev)]
  # The report is the entry event, so a last contact does not limit its
  # wrong record.
  entry <- match("report", toy$st$events)
  up <- function(tc) {
    return(.edt_upward(
      dates, 1L, 12L, 0L, 1L, pars, toy$st, D,
      entry = entry, tcens = tc
    )$loglik)
  }
  # With nothing but the report recorded, censoring after it can only make
  # the other events less constrained, so the likelihood does not fall.
  expect_true(all(up(1L) >= up(12L) - 1e-12))
  expect_false(isTRUE(all.equal(up(1L), up(12L))))
})

test_that("the Stan likelihood censors and limits wrong records as R does", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )
  fns <- compile_edt_functions(data)
  ev <- c("onset", "report", "hosp", "death")
  report <- match("report", toy$st$events)
  for (perror in c(0.05, 0.3)) {
    for (entry in c(0L, report)) {
      pars <- toy_pars(D, n = 1)
      pars$perror <- perror
      # A window of 14 days runs past the observation time, so late roots, the
      # ones the off-grid tails of a row without a last contact cover, are on
      # the grid.
      for (win in c(1L, 4L, 14L)) {
        for (case in names(toy_cases())) {
          x <- toy_cases()[[case]]
          dates <- x$dates[match(toy$st$events, ev)]
          sd <- dates
          sd[is.na(sd)] <- .edt_missing_date
          for (tc in unique(c(0L, 2L, x$tobs - 1L, x$tobs))) {
            if (tc < 0L || tc > x$tobs) next
            up <- .edt_upward(
              dates, 1L, x$tobs, 0L, win, pars, toy$st, D,
              entry = entry, tcens = tc
            )
            pmf <- lapply(pars$pmf, function(m) m[1, ])
            ll_stan <- fns$epidisttree_ll(
              sd, sd, 1L, x$tobs, 0L, win, win, pmf, lapply(pmf, cumsum),
              rep(pars$perror, 4), 1, matrix(0, 0, 0), numeric(0),
              rep(pars$pmiss, 4), 0, 0L, numeric(1),
              rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
              rows(toy$st$order), toy$st$depth, toy$st$depth * (D - 1L), D,
              entry, tc
            )
            expect_equal(ll_stan, up$loglik + up$lnorm,
              tolerance = 1e-10, label = paste(perror, entry, win, case, tc)
            )
          }
        }
      }
    }
  }
})

censor_data <- function(...) {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "hosp")
  )
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03")),
    report = as.Date(c("2025-01-04", NA, "2025-01-06")),
    hosp = as.Date(c(NA, NA, "2025-01-08")),
    last_contact = as.Date(c("2025-01-05", NA, "2025-01-08"))
  )
  return(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform",
    ...
  ))
}

test_that("without a last contact date unrecorded events censor at obs_date", {
  d <- suppressMessages(censor_data())
  expect_identical(d$edt_tcens, d$edt_tobs)
})

test_that("a column of last contact dates gives each row's censoring time", {
  d <- suppressMessages(censor_data(last_contact = "last_contact"))
  # Days from each row's first recorded date, and `obs_date` for `NA`.
  expect_identical(d$edt_tcens, c(4L, d$edt_tobs[2], 5L))
  expect_identical(d$edt_tobs, c(9L, 8L, 7L))
  # A recorded date on the last contact date is kept.
  expect_identical(d$edt_d3[3], 5L)
})

test_that("last contact dates after the observation time are an error", {
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    contact = as.Date("2025-01-20")
  )
  expect_error(
    as_epidist_tree_model(
      ll, epidisttree_delays("onset", "report"),
      obs_date = as.Date("2025-01-10"), max_delay = 5,
      primary = "uniform", last_contact = "contact"
    ),
    "on or before"
  )
})

test_that("last contact dates before the first recorded date are an error", {
  ll <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-07"),
    contact = as.Date("2025-01-02")
  )
  expect_error(
    as_epidist_tree_model(
      ll, epidisttree_delays("onset", "report"),
      obs_date = as.Date("2025-01-10"), max_delay = 5,
      primary = "uniform", last_contact = "contact"
    ),
    "first recorded"
  )
})

test_that("a last contact date before the entry event's date is an error", {
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-07"),
    contact = as.Date("2025-01-05")
  )
  expect_error(
    as_epidist_tree_model(
      ll, epidisttree_delays("onset", "report"),
      obs_date = as.Date("2025-01-10"), max_delay = 5,
      primary = "uniform", entry = "report", last_contact = "contact"
    ),
    "entry"
  )
})

after_contact_data <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03")),
    report = as.Date(c("2025-01-03", "2025-01-04", "2025-01-05")),
    hosp = as.Date(c("2025-01-07", "2025-01-08", NA)),
    contact = as.Date(c("2025-01-06", "2025-01-06", "2025-01-06"))
  ))
}

after_contact_model <- function(ll, ..., build = as_epidist_tree_model) {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  return(build(
    ll, delays,
    obs_date = as.Date("2025-01-10"), max_delay = 8, primary = "uniform",
    last_contact = "contact", ...
  ))
}

test_that("a recorded date after the last contact date is an error", {
  ll <- after_contact_data()
  # The message names the event, the number of rows and an example.
  expect_error(after_contact_model(ll), "hosp")
  expect_error(after_contact_model(ll), "2 rows")
  expect_error(after_contact_model(ll), "2025-01-07")
  # One event in one row is singular.
  ll$hosp[2] <- as.Date("2025-01-06")
  expect_error(after_contact_model(ll), "1 row")
  # Every event over the limit is named.
  ll$report[3] <- as.Date("2025-01-09")
  err <- expect_error(after_contact_model(ll))
  expect_match(conditionMessage(err), "report")
  expect_match(conditionMessage(err), "hosp")
})

test_that("a recorded date on the last contact date is kept", {
  ll <- after_contact_data()
  ll$hosp <- as.Date(c("2025-01-06", "2025-01-06", NA))
  expect_no_error(suppressMessages(after_contact_model(ll)))
  # A row with no last contact date is not checked.
  ll <- after_contact_data()
  ll$contact[1:2] <- NA
  expect_no_error(suppressMessages(after_contact_model(ll)))
})

test_that("a range counts by its first day for the last contact check", {
  ll <- after_contact_data()
  ll$hosp <- as.Date(c("2025-01-05", "2025-01-06", NA))
  ll$hosp_upr <- ll$hosp + c(3, 2, 0)
  # A range that starts on or before the last contact date is kept.
  expect_no_error(suppressMessages(
    after_contact_model(ll, upper = c(hosp = "hosp_upr"))
  ))
  ll$hosp[2] <- as.Date("2025-01-07")
  ll$hosp_upr[2] <- as.Date("2025-01-09")
  expect_error(
    after_contact_model(ll, upper = c(hosp = "hosp_upr")), "1 row"
  )
})

test_that("the latent model has the same last contact check", {
  expect_error(
    after_contact_model(
      after_contact_data(),
      build = as_epidist_tree_latent_model
    ),
    "hosp"
  )
})

test_that("an entry event is checked against the last contact date only once", {
  ll <- after_contact_data()
  ll$contact <- as.Date("2025-01-02")
  ll$hosp <- as.Date(NA)
  ll$onset[] <- as.Date("2025-01-01")
  # The entry event after the last contact date keeps its own error.
  expect_error(after_contact_model(ll, entry = "report"), "entry")
})

test_that("a last contact without an observation date makes rows censored", {
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    contact = as.Date("2025-01-04")
  )
  d <- as_epidist_tree_model(
    ll, epidisttree_delays("onset", "report"),
    obs_date = Inf, max_delay = 5, primary = "uniform",
    last_contact = "contact"
  )
  expect_true(.edt_is_inf(d$edt_tobs))
  expect_identical(d$edt_tcens, 3L)
  expect_false(.edt_uncensored(d))
})

test_that("the Stan lpmf censors rows at their last contact dates", {
  skip_if_no_cmdstan()
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  data <- suppressMessages(as_epidist_tree_model(
    data.frame(
      onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03")),
      report = as.Date(c("2025-01-04", NA, "2025-01-06")),
      hosp = as.Date(c(NA, NA, "2025-01-08")),
      last_contact = as.Date(c("2025-01-05", "2025-01-04", NA))
    ),
    with_families(delays),
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform",
    last_contact = "last_contact"
  ))
  expect_true(any(data$edt_tcens < data$edt_tobs))
  st <- attr(data, "structure")
  D <- attr(data, "max_delay")
  delay_dpars <- unlist(.edt_delay_dpars(attr(data, "delays")))
  dpars <- stats::setNames(
    rep(list(1.2, 0.5), length(delay_dpars) / 2), delay_dpars
  )
  dpars <- c(dpars, list(perror = 0.05, pmiss = 0.2))
  fns <- compile_edt_functions(data)
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dpars))
  pars <- list(
    pmf = lapply(seq_along(D), function(k) {
      return(.edt_pmf("lognormal", list(1.2, 0.5), D[k], max(D)))
    }),
    perror = 0.05, pmiss = 0.2
  )
  dates <- data_dates(data)
  dates[dates == .edt_missing_date] <- NA
  expected <- sum(vapply(seq_len(nrow(data)), function(i) {
    return(data$n[i] * .edt_upward(
      dates[i, ], data$edt_pathway[i], data$edt_tobs[i], data$edt_tref[i],
      data$edt_win[i], pars, st, D,
      ewin = data$edt_ewin[i], tcens = data$edt_tcens[i]
    )$loglik)
  }, numeric(1)))
  expect_equal(lp, expected, tolerance = 1e-8)
})

test_that("a fixed pmiss does not keep the pattern of a censored row", {
  toy <- toy_structure()
  ll <- toy_linelist()
  ll$contact <- as.Date(c("2025-01-07", NA, "2025-01-04"))
  data <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = Inf, max_delay = 5L, primary = "uniform",
    last_contact = "contact"
  ))
  expect_true(all(.edt_is_inf(data$edt_tobs)))
  expect_false(all(.edt_is_inf(data$edt_tcens)))
  dp <- toy_dpars(n = 3)
  dp$pmiss <- NULL
  attr(data, "edt_fixed") <- c(.edt_fixed(data), list(pmiss = 0.3))
  withr::local_seed(3)
  prep <- mock_prep(data, dp)
  epred <- prep$family$posterior_epred(prep)
  mc <- function(i) {
    rw <- .edt_prep_row(i, prep)
    reps <- .edt_replicate(
      rw$dates, rw$g, rw$tobs, rw$tref, rw$win, rw$pars,
      rw$info$structure, rw$info$max_delay,
      entry = rw$entry, copies = 4000L, ewin = rw$ewin, tcens = rw$tcens
    )
    return(rowMeans(matrix(rowSums(!is.na(reps)), nrow = prep$ndraws)))
  }
  for (i in which(!.edt_is_inf(data$edt_tcens))) {
    expect_equal(epred[, i], mc(i), tolerance = 0.03, info = i)
    # Not the number recorded, which an uncensored row with a fixed pmiss has.
    expect_false(isTRUE(all.equal(
      epred[, i], rep(sum(!is.na(.edt_prep_row(i, prep)$dates)), 3)
    )))
  }
})

test_that("the Stan lpmf without last contact dates is the main branch's", {
  skip_if_no_cmdstan()
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03")),
    report = as.Date(c("2025-01-04", NA, "2025-01-06")),
    hosp = as.Date(c(NA, NA, "2025-01-08"))
  )
  data <- suppressMessages(as_epidist_tree_model(
    ll, with_families(delays),
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  ))
  delay_dpars <- unlist(.edt_delay_dpars(attr(data, "delays")))
  dpars <- stats::setNames(
    rep(list(1.2, 0.5), length(delay_dpars) / 2), delay_dpars
  )
  dpars <- c(dpars, list(perror = 0.05, pmiss = 0.2))
  fns <- compile_edt_functions(data)
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dpars))
  # The value the main branch gives, which the R log-likelihood matches to
  # 1e-14. The root window starts on 1 January, the earliest recorded onset.
  expect_equal(lp, -19.927732015767308, tolerance = 1e-12)
})

test_that("the lpmf matches log_lik with last contact dates and entry events", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  ll <- toy_linelist()
  ll$contact <- as.Date(c("2025-01-08", "2025-01-06", "2025-01-04"))
  # An unrecorded root, an unrecorded entry event and entry events that
  # are the root or an ancestor of unrecorded events.
  for (entry in list(NULL, "hosp", "report")) {
    # Nodes and the grid, and error kernels, take different Stan paths.
    for (qn in c(1L, 5L)) {
      for (error in list("uniform", c("uniform", "normal"))) {
        data <- suppressMessages(as_epidist_tree_model(
          ll, toy$delays,
          max_delay = 6L, entry = entry, quad_nodes = qn,
          obs_date = as.Date("2025-01-10"), primary = "uniform",
          last_contact = "contact"
        ))
        expect_true(any(data$edt_tcens < data$edt_tobs))
        attr(data, "error") <- error
        attr(data, "error_reach") <- .edt_error_reach(error)
        data$n <- c(1, 3, 2)
        fns <- compile_edt_functions(data)
        dp <- toy_dpars(n = 1)
        dp$perror <- 0.3
        spec <- .edt_dpar_spec(data)
        extra <- list(errorscale = 2, errorsd = 1.5, errorthetanormal = 0.4)
        dp <- c(dp, extra[intersect(names(extra), spec$dpars)])
        prep <- mock_prep(data, dp)
        r <- vapply(
          seq_len(nrow(data)), prep$family$log_lik, numeric(1),
          prep = prep
        )
        lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
        expect_equal(
          sum(r), lp,
          tolerance = 1e-6, label = paste(toString(entry), qn, toString(error))
        )
      }
    }
  }
})

censor_open_delays <- function() {
  return(epidisttree_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  ))
}

censor_open_linelist <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03", NA)),
    hosp = as.Date(c("2025-01-04", "2025-01-05", "2025-01-06", "2025-01-07")),
    death = as.Date(c("2025-01-10", NA, NA, NA)),
    discharge = as.Date(c(NA, "2025-01-20", NA, NA))
  ))
}

test_that("the lpmf with open rows censors them as the R mixture does", {
  skip_if_no_cmdstan()
  ll <- censor_open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  ll$contact <- as.Date(
    c("2025-01-12", "2025-01-20", "2025-01-06", "2025-01-09")
  )
  data <- suppressMessages(as_epidist_tree_model(
    ll, with_families(censor_open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform", last_contact = "contact"
  ))
  expect_true(any(data$edt_tcens < data$edt_tobs))
  st <- attr(data, "structure")
  D <- attr(data, "max_delay")
  delay_dpars <- unlist(.edt_delay_dpars(attr(data, "delays")))
  dpars <- stats::setNames(
    rep(list(1.2, 0.5), length(delay_dpars) / 2), delay_dpars
  )
  dpars <- c(dpars, list(perror = 0.05, pmiss = 0.2, ppathdead = -0.4))
  fns <- compile_edt_functions(data)
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dpars))
  pars <- list(
    pmf = lapply(seq_along(D), function(k) {
      return(.edt_pmf("lognormal", list(1.2, 0.5), D[k], max(D)))
    }),
    perror = 0.05, pmiss = 0.2
  )
  lpp <- c(0, -0.4) - log(sum(exp(c(0, -0.4))))
  dates <- data_dates(data)
  dates[dates == .edt_missing_date] <- NA
  expected <- sum(vapply(seq_len(nrow(data)), function(i) {
    set <- which(bitwAnd(data$edt_paths[i], c(1L, 2L)) > 0)
    return(data$n[i] * .edt_mix_loglik(
      dates[i, ], set, lpp, data$edt_tobs[i], data$edt_tref[i],
      data$edt_win[i], list(pars, pars), st, D,
      ewin = data$edt_ewin[i], tcens = data$edt_tcens[i]
    ))
  }, numeric(1)))
  expect_equal(lp, expected, tolerance = 1e-8)
})

test_that("the lpmf matches log_lik with last contact dates and growth", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  ll <- toy_linelist()
  ll$contact <- as.Date(c("2025-01-08", "2025-01-06", "2025-01-04"))
  data <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"),
    primary = "expgrowth", last_contact = "contact"
  ))
  expect_true(any(data$edt_tcens < data$edt_tobs))
  data$n <- c(1, 3, 2)
  fns <- compile_edt_functions(data)
  dp <- c(toy_dpars(n = 1), pgrowth = 0.05)
  prep <- mock_prep(data, dp)
  r <- vapply(
    seq_len(nrow(data)), prep$family$log_lik, numeric(1),
    prep = prep
  )
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
  expect_equal(sum(r), lp, tolerance = 1e-6)
})

test_that("rows with last contacts at different gaps match log_lik together", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  ll <- toy_linelist()
  ll <- ll[c(1, 2, 3, 1, 2, 3), ]
  # Gaps to the observation date of 2, 4, 6, 2 and 5 days, and a row with
  # no last contact.
  ll$contact <- as.Date(c(
    "2025-01-08", "2025-01-06", "2025-01-04", "2025-01-08", NA, "2025-01-05"
  ))
  data <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    max_delay = 6L, quad_nodes = 1L, obs_date = as.Date("2025-01-10"),
    primary = "uniform", last_contact = "contact"
  ))
  fns <- compile_edt_functions(data)
  dp <- toy_dpars(n = 1)
  dp$perror <- 0.3
  prep <- mock_prep(data, dp)
  r <- vapply(
    seq_len(nrow(data)), prep$family$log_lik, numeric(1),
    prep = prep
  )
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
  expect_equal(lp, sum(data$n * r), tolerance = 1e-8)
  # The tables have room for the gaps the rows have, and none without a last
  # contact.
  expect_identical(
    fns$epidisttree_cens_slots(c(9L, 9L, 9L, 9L), c(7L, 9L, 2L, 7L), 6L),
    c(0L, 0L, 1L, 0L, 0L, 2L)
  )
  expect_identical(
    fns$epidisttree_cens_slots(c(9L, 9L), c(9L, 9L), 6L), integer(6)
  )
})
