# Without censoring the missingness probability does not inform the delays,
# the error probability or the true dates, so it is fixed unless the formula
# names it.

uncensored_data <- function(obs_date = Inf) {
  return(suppressMessages(as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = obs_date, primary = "uniform"
  )))
}

pmiss_prep <- function(data, formula) {
  fam <- epidist::epidist_family(data, brms::lognormal())
  f <- epidist::epidist_formula(data, fam, formula)
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, f)
  )
  return(list(
    formula = f, data = agg,
    prior = epidist::epidist_prior(agg, fam, f, NULL)
  ))
}

test_that("pmiss is fixed when no row is censored", {
  out <- pmiss_prep(uncensored_data(), mu ~ 1)
  expect_identical(out$formula$pfix$pmiss, 0.5)
  expect_false("pmiss" %in% out$prior$dpar)
  expect_identical(attr(out$data, "edt_fixed")$pmiss, 0.5)
  # A finite observation time keeps pmiss, even long after every date,
  # because a late root makes every date wrong and the events after it may
  # not have happened.
  far <- pmiss_prep(uncensored_data(as.Date("2026-01-01")), mu ~ 1)
  expect_null(far$formula$pfix$pmiss)
})

test_that("pmiss is estimated when a row is censored", {
  out <- pmiss_prep(uncensored_data(as.Date("2025-01-07")), mu ~ 1)
  expect_null(out$formula$pfix$pmiss)
  expect_true("pmiss" %in% out$prior$dpar)
})

test_that("a formula frees pmiss without censoring", {
  data <- uncensored_data()
  out <- pmiss_prep(data, brms::bf(mu ~ 1, pmiss ~ 1))
  expect_null(out$formula$pfix$pmiss)
  expect_true("pmiss" %in% out$prior$dpar)
  # Naming an offset frees pmiss too, so the offset has a rate to shift.
  off <- pmiss_prep(data, brms::bf(mu ~ 1, pmisshosp ~ 1))
  expect_null(off$formula$pfix$pmiss)
  expect_null(off$formula$pfix$pmisshosp)
  expect_true(all(c("pmiss", "pmisshosp") %in% off$prior$dpar))
  expect_identical(off$formula$pfix$pmissdeath, 0)
})

test_that("without censoring pmiss only scales the likelihood", {
  data <- uncensored_data()
  st <- attr(data, "structure")
  D <- max(attr(data, "max_delay"))
  dates <- as.integer(unlist(
    as.data.frame(data)[1, paste0("edt_d", seq_along(st$events))]
  ))
  dates[dates == .edt_missing_date] <- NA
  ll <- function(mu, pmiss) {
    dp <- toy_dpars(n = 1)
    pars <- list(
      pmf = list(
        .edt_pmf("lognormal", list(mu, dp$sigma), D),
        .edt_pmf("gamma", list(dp$muoh, dp$shapeoh), D),
        .edt_pmf("weibull", list(dp$muhd, dp$shapehd), D)
      ),
      perror = dp$perror, pmiss = pmiss
    )
    return(.edt_upward(
      dates, data$edt_pathway[1], data$edt_tobs[1], data$edt_tref[1],
      data$edt_win[1], pars, st, D,
      ewin = data$edt_ewin[1]
    )$loglik)
  }
  expect_equal(
    ll(0.8, 0.2) - ll(0.8, 0.6), ll(1.4, 0.2) - ll(1.4, 0.6),
    tolerance = 1e-10
  )
  expect_false(isTRUE(all.equal(ll(0.8, 0.2), ll(1.4, 0.2))))
})

test_that("draws report a pmiss the model fixes at its fixed value", {
  data <- uncensored_data()
  dp <- toy_dpars(n = 200)
  dp$perror <- rep(1e-6, 200)
  dp$pmiss <- NULL
  prep <- mock_prep(data, dp)
  draws <- .edt_prob_draws(prep, data, toy_index(200), rows = 1:2)
  n_events <- length(attr(data, "structure")$events)
  expect_identical(draws$pmiss, rep(0.5, 400 * n_events))
  expect_true("perror" %in% names(draws))
  # Each replicate keeps the recorded events of its row.
  withr::local_seed(5)
  st <- attr(data, "structure")
  dcols <- paste0("edt_d", seq_along(st$events))
  for (i in seq_len(nrow(data))) {
    recorded <- sum(unlist(as.data.frame(data)[i, dcols]) != .edt_missing_date)
    yrep <- prep$family$posterior_predict(i, prep)
    expect_true(all(yrep == recorded))
  }
  # The expected count is the recorded count too.
  recorded <- rowSums(.edt_model_dates(data) != .edt_missing_date)
  epred <- prep$family$posterior_epred(prep)
  expect_identical(
    epred, matrix(as.numeric(recorded), 200, nrow(data), byrow = TRUE)
  )
  # A freed pmiss is reported, and replicates vary in which events they
  # record.
  dp$pmiss <- rep(0.3, 200)
  prep <- mock_prep(data, dp)
  draws <- .edt_prob_draws(prep, data, toy_index(200), rows = 1:2)
  expect_identical(draws$pmiss, rep(0.3, 400 * n_events))
  yrep <- prep$family$posterior_predict(1, prep)
  expect_gt(length(unique(yrep)), 1)
})

test_that("a user-fixed pmiss is reported when rows are censored", {
  data <- uncensored_data(as.Date("2025-01-07"))
  dp <- toy_dpars(n = 20)
  dp$pmiss <- NULL
  attr(data, "edt_fixed") <- c(.edt_fixed(data), list(pmiss = 0.3))
  prep <- mock_prep(data, dp)
  draws <- .edt_prob_draws(prep, data, toy_index(20), rows = 1)
  n_events <- length(attr(data, "structure")$events)
  expect_identical(draws$pmiss, rep(0.3, 20 * n_events))
})

test_that("draws without pmiss keep per-event error probabilities", {
  data <- uncensored_data()
  dp <- toy_dpars(n = 20)
  dp$pmiss <- NULL
  dp$perrorhosp <- rep(1, 20)
  prep <- mock_prep(data, dp)
  draws <- .edt_prob_draws(prep, data, toy_index(20), rows = 1)
  expect_true(all(c("event", "perror", "pmiss") %in% names(draws)))
  hosp <- draws$perror[draws$event == "hosp"]
  expect_equal(hosp, stats::plogis(stats::qlogis(dp$perror) + 1),
    tolerance = 1e-12
  )
})

test_that("a fit's Stan code without censoring has no pmiss prior", {
  skip_if_no_cmdstan()
  code <- suppressMessages(epidist::epidist(
    uncensored_data(),
    formula = mu ~ 1, family = brms::lognormal(), fn = brms::make_stancode
  ))
  expect_no_match(code, "Intercept_pmiss", fixed = TRUE)
  expect_true(stan_syntax_ok(cmdstanr::write_stan_file(code)))
})

test_that("replicated line lists keep the recorded events without pmiss", {
  data <- uncensored_data()
  st <- attr(data, "structure")
  D <- max(attr(data, "max_delay"))
  dp <- toy_dpars(n = 50)
  pars <- list(
    pmf = list(
      .edt_pmf("lognormal", list(dp$mu, dp$sigma), D),
      .edt_pmf("gamma", list(dp$muoh, dp$shapeoh), D),
      .edt_pmf("weibull", list(dp$muhd, dp$shapehd), D)
    ),
    perror = dp$perror, pmiss = rep(0.5, 50), pmiss_fixed = TRUE
  )
  withr::local_seed(6)
  dcols <- paste0("edt_d", seq_along(st$events))
  for (i in seq_len(nrow(data))) {
    dates <- as.integer(unlist(as.data.frame(data)[i, dcols]))
    dates[dates == .edt_missing_date] <- NA
    rep_dates <- .edt_replicate(
      dates, data$edt_pathway[i], data$edt_tobs[i], data$edt_tref[i],
      data$edt_win[i], pars, st, D,
      ewin = data$edt_ewin[i]
    )
    unrecorded <- matrix(is.na(dates), nrow(rep_dates), length(dates),
      byrow = TRUE
    )
    expect_identical(as.vector(is.na(rep_dates)), as.vector(unrecorded))
  }
  # With pmiss estimated the recorded events vary between replicates.
  pars$pmiss_fixed <- FALSE
  dates <- as.integer(unlist(as.data.frame(data)[1, dcols]))
  dates[dates == .edt_missing_date] <- NA
  rep_dates <- .edt_replicate(
    dates, data$edt_pathway[1], data$edt_tobs[1], data$edt_tref[1],
    data$edt_win[1], pars, st, D,
    ewin = data$edt_ewin[1]
  )
  expect_gt(length(unique(rowSums(!is.na(rep_dates)))), 1)
})
