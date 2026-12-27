skip_if_no_cmdstan()
skip_if_not_installed("loo")

test_that("a fit gives log_lik, posterior predictions and loo", {
  withr::local_seed(1)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(
    as_epidist_tree_model(
      sim$observed, delays,
      obs_date = as.Date("2025-02-20"), max_delay = 40, primary = "uniform"
    )
  )
  fit <- suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1
  ))
  ll <- brms::log_lik(fit)
  expect_identical(dim(ll), c(100L, nrow(fit$data)))
  expect_true(all(is.finite(ll)))
  pp <- brms::posterior_predict(fit)
  expect_identical(dim(pp), dim(ll))
  expect_true(all(pp >= 0 & pp <= 3))
  expect_s3_class(suppressWarnings(loo::loo(fit)), "loo")
  # brms' expected values work, as for other epidist models.
  epred <- brms::posterior_epred(fit)
  expect_identical(dim(epred), dim(ll))
  expect_identical(nrow(fitted(fit)), nrow(fit$data))

  # An intercept-only fit has one stratum, so no strata columns.
  dd <- epidisttree_delay_summary_draws(fit, ndraws = 10)
  expect_identical(names(dd)[1:4], c(".row", ".chain", ".iteration", ".draw"))
  expect_identical(nrow(dd), 2L * 10L)
  # A subset of draws has no chain or iteration, as in tidybayes.
  expect_true(all(is.na(dd$.chain) & is.na(dd$.iteration)))
  expect_setequal(dd$.draw, 1:10)
  # By default the parameters are drawn for the rows the model was fitted to.
  picked <- epidisttree_delay_parameter_draws(fit, draw_ids = c(5, 2))
  expect_identical(nrow(picked), 2L * 2L * nrow(fit$data))
  # Draws picked by id have no chain either. As in epidist, `.draw` numbers
  # them within the subset, which brms keeps in stored order.
  expect_true(all(is.na(picked$.chain)))
  expect_setequal(picked$.draw, 1:2)
  mu <- brms::as_draws_matrix(fit, variable = "b_Intercept")[c(2, 5), 1]
  expect_equal(
    unique(picked$mu[picked$delay == "onset to report"]),
    as.numeric(mu),
    tolerance = 1e-10
  )
  expect_false("mean" %in% names(picked))
  # epidist's own summaries describe the first delay, with no family given.
  ds <- epidist::delay_summary_draws(fit)
  first <- epidisttree_delay_summary_draws(fit)
  first <- first[first$delay == "onset to report", ]
  expect_s3_class(first, "epidisttree_delay_draws")
  expect_identical(ds$.draw, first$.draw)
  expect_equal(ds$mean, first$mean, tolerance = 1e-10)
  # Rows from epidist_newdata() predict like the fitted rows.
  nd <- epidist::epidist_newdata(data)
  from_nd <- epidisttree_prob_draws(fit, newdata = nd)
  from_fit <- epidisttree_prob_draws(fit, newdata = fit$data[1, ])
  n_events <- length(attr(data, "structure")$events)
  expect_identical(nrow(from_nd), 100L * n_events)
  expect_equal(from_nd$perror, from_fit$perror, tolerance = 1e-12)
  expect_equal(from_nd$pmiss, from_fit$pmiss, tolerance = 1e-12)
  all_draws <- epidisttree_prob_draws(fit)
  expect_s3_class(all_draws, "tbl_df")
  expect_identical(all_draws$.iteration, rep(1:100, n_events))
  expect_identical(
    nrow(epidisttree_prob_draws(fit, ndraws = 10)), 10L * n_events
  )
  # Asking for every draw keeps the chains and iterations.
  every <- epidisttree_prob_draws(fit, ndraws = 100)
  expect_identical(every$.iteration, rep(1:100, n_events))
  expect_false(anyNA(every$.chain))

  draws <- epidisttree_date_draws(fit, data, ndraws = 5)
  expect_length(unique(draws$.draw), 5L)
})

test_that("a fit with a root curve gives dates and the curve", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3), pgrowth = 0.05,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-20"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(
    as_epidist_tree_model(
      sim$observed, delays,
      obs_date = as.Date("2025-02-20"), max_delay = 40, primary = "curve"
    )
  )
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5)),
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1
  ))
  ll <- brms::log_lik(fit)
  expect_true(all(is.finite(ll)))
  # The parameters the package fixes have draws, but no rows in the summary.
  expect_true("perroronset" %in% brms::variables(fit))
  rows <- suppressWarnings(summary(fit))
  expect_identical(nrow(rows$spec_pars), 0L)
  expect_false("lroot_Intercept" %in% rownames(rows$fixed))
  expect_true("perror_Intercept" %in% rownames(rows$fixed))
  curve <- epidisttree_root_draws(fit, ndraws = 10)
  expect_identical(nrow(curve), 10L * attr(data, "edt_W"))
  expect_equal(
    as.vector(tapply(curve$prior, curve$.draw, sum)), rep(1, 10),
    tolerance = 1e-8
  )
  expect_identical(min(curve$date), attr(data, "date_min"))
  # The curve is the smooth on the days of the window, scaled to sum to one.
  window <- fit$data[fit$data$edt_unit == 0, ]
  lroot <- brms::posterior_linpred(fit, dpar = "lroot", newdata = window)
  every <- epidisttree_root_draws(fit)
  expect_equal(
    every$prior, as.vector(exp(lroot) / rowSums(exp(lroot))),
    tolerance = 1e-8
  )
  dates <- epidisttree_summarise_dates(
    epidisttree_date_draws(fit, data, ndraws = 10),
    obs_date = as.Date("2025-02-20")
  )
  expect_true(all(dates$median <= as.Date("2025-02-20"), na.rm = TRUE))
})

test_that("a fit starts away from the mode where every date is wrong", {
  # With `brms`'s default initial values, one chain of this fit starts at a
  # high perror and stays where every recorded date is wrong.
  d <- epidisttree_delays(
    from = c("onset", "onset"), to = c("death", "recovery"),
    pathway = list("died", "recovered")
  )
  start <- as.Date("2025-01-01")
  sim <- withr::with_seed(404, simulate_epidisttree(
    1000, d,
    mean = c(10, 15), sd = c(5, 6), start = start, end = start + 60,
    pgrowth = 0.05, pathway_probs = c(0.3, 0.7), pmiss = 0, perror = 0,
    max_delay = Inf
  ))
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, d,
    pathway = "pathway", obs_date = Inf, id = "id"
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 2, cores = 2, iter = 1000, seed = 26,
    refresh = 0, silent = 2
  ))
  draws <- posterior::as_draws_df(fit)
  expect_lt(max(posterior::summarise_draws(fit)$rhat, na.rm = TRUE), 1.05)
  perror <- tapply(stats::plogis(draws$b_perror_Intercept), draws$.chain, max)
  expect_true(all(perror < 0.05))
})

test_that("a delay without an intercept fits, by sampling and meanfield", {
  delays <- epidisttree_delays("onset", "report")
  sim <- withr::with_seed(1, simulate_epidisttree(
    60, delays,
    mean = 4, sd = 2,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10")
  ))
  sim$observed$grp <- rep_len(c("a", "b"), nrow(sim$observed))
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = Inf, max_delay = 20, primary = "uniform"
  ))
  for (algorithm in c("sampling", "meanfield")) {
    fit <- suppressMessages(suppressWarnings(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 0 + grp), family = brms::lognormal(),
      prior = brms::set_prior("normal(1, 1)", class = "b"),
      backend = "cmdstanr", algorithm = algorithm, chains = 1, iter = 1000,
      refresh = 0, seed = 1
    )))
    draws <- as.matrix(fit, variable = c("b_grpa", "b_grpb"))
    expect_true(all(is.finite(draws)))
    # The mean of the log for a mean of 4 and a standard deviation of 2.
    expect_equal(
      unname(colMeans(draws)), rep(log(4) - log(1.25) / 2, 2),
      tolerance = 0.25
    )
  }
})

test_that("loo moment matching works on a cmdstanr fit", {
  # brms compiles the model with rstan here.
  withr::local_seed(1)
  delays <- epidisttree_delays(from = "a", to = "b", name = "ab")
  sim <- simulate_epidisttree(
    100, delays,
    mean = 1, sd = 0.5,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    max_delay = 10
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    primary = "uniform", obs_date = Inf
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    backend = "cmdstanr", chains = 1, iter = 200, refresh = 0, seed = 1,
    save_pars = brms::save_pars(all = TRUE)
  ))
  by_person <- suppressWarnings(loo::loo(fit))
  # Every person is matched, whatever their Pareto k.
  mm <- suppressWarnings(
    loo::loo(fit, moment_match = TRUE, k_threshold = -1)
  )
  expect_s3_class(mm, "loo")
  expect_false(identical(mm$pointwise, by_person$pointwise))
  # With small Pareto k both are right, so they agree.
  expect_lt(max(loo::pareto_k_values(by_person)), 0.7)
  apart <- mm$pointwise[, "elpd_loo"] - by_person$pointwise[, "elpd_loo"]
  expect_lt(max(abs(apart)), 0.05)
})

test_that("a fit recovers the values its formula simulated", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  formula <- brms::bf(
    mu ~ 1, muonsethosp ~ age + (1 | district), pmiss ~ age
  )
  people <- data.frame(
    age = rep(c("old", "young"), 200), district = rep(letters[1:10], each = 40),
    stringsAsFactors = FALSE
  )
  set.seed(1)
  sim <- suppressMessages(simulate_epidisttree(
    data = people, delays = delays, formula = formula,
    values = c(
      b_Intercept = 1, b_muonsethosp_Intercept = 1.6,
      b_muonsethosp_ageyoung = -0.7,
      sd_district__muonsethosp_Intercept = 0.4,
      b_pmiss_Intercept = -2, b_pmiss_ageyoung = 1.2
    ),
    dpars = list(
      onsetreport = list(sigma = 0.5), onsethosp = list(sigma = 0.4)
    ),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    obs_date = as.Date("2025-02-20")
  ))
  # The wrong dates fall between these dates.
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    date_min = as.Date("2025-01-01"), obs_date = as.Date("2025-02-20"),
    max_delay = 30, primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), backend = "cmdstanr",
    chains = 2, cores = 2, iter = 600, refresh = 0, seed = 1
  )))
  expect_lt(max(brms::rhat(fit), na.rm = TRUE), 1.05)
  truth <- sim$true_pars
  draws <- as.matrix(fit)
  expect_true(all(truth$variable %in% colnames(draws)))
  z <- vapply(seq_len(nrow(truth)), function(i) {
    x <- draws[, truth$variable[i]]
    return((truth$value[i] - mean(x)) / stats::sd(x))
  }, numeric(1))
  # The limit is passed by chance in 1% of fits with this many values.
  expect_lt(max(abs(z)), stats::qnorm(1 - 0.01 / (2 * length(z))))
})
