skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if_not_installed("loo")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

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
  curve <- epidisttree_root_draws(fit, ndraws = 10)
  expect_identical(nrow(curve), 10L * attr(data, "edt_W"))
  expect_equal(
    as.vector(tapply(curve$prior, curve$.draw, sum)), rep(1, 10),
    tolerance = 1e-8
  )
  expect_identical(min(curve$date), attr(data, "date_min"))
  dates <- .edt_summarise_draws(
    epidisttree_date_draws(fit, data, ndraws = 10),
    obs_date = as.Date("2025-02-20")
  )
  expect_true(all(dates$estimate <= as.Date("2025-02-20"), na.rm = TRUE))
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

test_that("a gamma shape below 1 is recovered from starts above 1", {
  delays <- epidisttree_delays(from = "onset", to = "report")
  # A gamma with mean 4 and shape 0.5.
  sim <- withr::with_seed(7, simulate_epidisttree(
    300, delays,
    mean = 4, sd = 4 / sqrt(0.5), family = stats::Gamma(link = "log"),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0, perror = 0, max_delay = 60
  ))
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    primary = "uniform", obs_date = Inf, max_delay = 60
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = stats::Gamma(link = "log"),
    backend = "cmdstanr", chains = 2, cores = 2, iter = 1000, seed = 1,
    refresh = 0, silent = 2
  ))
  expect_lt(max(posterior::summarise_draws(fit)$rhat, na.rm = TRUE), 1.05)
  shape <- exp(posterior::as_draws_df(fit)$b_shape_Intercept)
  interval <- stats::quantile(shape, c(0.005, 0.995), names = FALSE)
  expect_lt(interval[1], 0.5)
  expect_gt(interval[2], 0.5)
  expect_lt(interval[2], 1)
})

test_that("loo moment matching works on a cmdstanr fit", {
  # brms compiles the model with rstan here, which fails on the CI runners.
  skip_on_ci()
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
  mm <- suppressWarnings(loo::loo(fit, moment_match = TRUE))
  expect_s3_class(mm, "loo")
  expect_equal(
    mm$estimates["elpd_loo", "Estimate"],
    suppressWarnings(loo::loo(fit))$estimates["elpd_loo", "Estimate"],
    tolerance = 1e-6
  )
})
