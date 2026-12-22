skip_on_cran()
skip_if_no_cmdstan()

test_that("a latent time model fits through brms", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    20, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-20"),
    obs_date = as.Date("2025-01-25"), pmiss = 0.2, perror = 0.05
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10, primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 40, warmup = 20,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
  # The scaled time within each recorded day is a parameter of the model.
  u <- draws[, startsWith(colnames(draws), "edt_u_raw["), drop = FALSE]
  expect_gt(ncol(u), 0)
  expect_true(all(is.finite(u)))
  w <- draws[, startsWith(colnames(draws), "edt_w_raw["), drop = FALSE]
  expect_identical(ncol(w), ncol(u))
  expect_true(all(is.finite(w)))
})

test_that("the latent time model passes each data column to its argument", {
  withr::local_seed(3)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    20, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-20"),
    obs_date = as.Date("2025-01-25"), pmiss = 0.2, perror = 0.05
  )
  observed <- sim$observed
  recorded <- observed[c("onset", "report", "hosp")]
  # Every recorded date is on or before the last contact date.
  observed$contact <- pmax(
    do.call(pmax, c(recorded, na.rm = TRUE)), as.Date("2025-01-23")
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    observed, delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10, primary = "uniform",
    last_contact = "contact"
  ))
  expect_true(any(data$edt_tcens < data$edt_tobs))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", empty = TRUE
  )))
  sd <- brms::standata(fit)
  vars <- fit$family$vars
  vint <- sub("\\[.*", "", grep("^vint", vars, value = TRUE))
  n_e <- length(attr(data, "structure")$events)
  cols <- c(
    "edt_pathway", "edt_tobs", "edt_tcens", "edt_tref", "edt_win",
    "edt_ewin", paste0("edt_d", seq_len(n_e))
  )
  for (j in seq_along(cols)) {
    expect_equal(
      as.numeric(sd[[vint[j]]]), as.numeric(data[[cols[j]]]),
      label = cols[j]
    )
  }
})

test_that("a latent time model fit refuses what it cannot yet do", {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "hosp"),
    name = c("a", "b")
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    data.frame(
      onset = as.Date(c("2025-01-01", "2025-01-03", "2025-01-02")),
      report = as.Date(c("2025-01-03", "2025-01-04", NA)),
      hosp = as.Date(c(NA, "2025-01-06", "2025-01-05"))
    ),
    delays,
    obs_date = as.Date("2025-01-10"), max_delay = 8,
    primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", empty = TRUE
  )))
  fam <- fit$family
  expect_error(fam$posterior_predict(1, NULL), "not yet supported")
  expect_error(fam$posterior_epred(NULL), "not yet supported")
})

latent_unsupported_data <- function() {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "hosp"),
    name = c("a", "b")
  )
  linelist <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-03", "2025-01-02")),
    report = as.Date(c("2025-01-03", "2025-01-04", NA)),
    hosp = as.Date(c(NA, "2025-01-06", "2025-01-05"))
  )
  return(list(delays = delays, linelist = linelist))
}

test_that("a latent time model fits with a gengamma delay", {
  withr::local_seed(9)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    obs_date = as.Date("2025-02-05"), pmiss = 0.1, perror = 0.05
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-05"), max_delay = 15, primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1),
    family = epidisttree_family(brms::lognormal(), onsethosp = "gengamma"),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

test_that("a latent time model stops for threading", {
  x <- latent_unsupported_data()
  data <- suppressMessages(as_epidist_tree_latent_model(
    x$linelist, x$delays,
    obs_date = as.Date("2025-01-10"), max_delay = 8, primary = "uniform"
  ))
  expect_error(
    suppressMessages(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1), family = brms::lognormal(),
      backend = "cmdstanr", threads = brms::threading(2), empty = TRUE
    )),
    "threading"
  )
})

test_that("a latent time model stops for pathway covariates", {
  delays <- epidisttree_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  )
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03", NA)),
    hosp = as.Date(c("2025-01-04", "2025-01-05", "2025-01-06", "2025-01-07")),
    death = as.Date(c("2025-01-10", NA, NA, NA)),
    discharge = as.Date(c(NA, "2025-01-20", NA, NA))
  )
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  ll$outcome <- c("died", "lived", NA, NA)
  data <- suppressMessages(as_epidist_tree_latent_model(
    ll, delays,
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  ))
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 0 + outcome))
  expect_error(
    suppressMessages(epidist::epidist_transform_data_model(data, fam, form)),
    "follows the pathway"
  )
})

test_that("a latent time model starts each event after its parent", {
  x <- latent_unsupported_data()
  data <- suppressMessages(as_epidist_tree_latent_model(
    x$linelist, x$delays,
    obs_date = as.Date("2025-01-10"), max_delay = 8, primary = "uniform"
  ))
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1))
  args <- epidist::epidist_fit_args(data, list(chains = 2), fam, form)
  expect_length(args$init, 2)
  u <- stats::plogis(args$init[[1]]$edt_u_raw * sqrt(nrow(data)))
  expect_identical(dim(u), c(nrow(data), 3L))
  expect_true(all(u > 0 & u < 1))
  # The onset is the root, so each other event starts after it.
  expect_true(all(u[, 2:3] > u[, 1]))
  # An init from the user is kept.
  kept <- epidist::epidist_fit_args(
    data, list(chains = 2, init = 0.1), fam, form
  )
  expect_identical(kept$init, 0.1)
})

test_that("a latent time model with no wrong dates starts and fits", {
  withr::local_seed(3)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    20, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-20"),
    obs_date = as.Date("2025-01-25"), pmiss = 0, perror = 0
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10, primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, perror = 0), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 40, warmup = 20,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

test_that("a latent time model with no missing dates starts and fits", {
  withr::local_seed(4)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    20, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-20"),
    obs_date = as.Date("2025-01-25"), pmiss = 0, perror = 0.05
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10, primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, pmiss = 0), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 40, warmup = 20,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

test_that("a latent time model with nothing wrong or missing fits", {
  # Without wrong dates every delay must be within `max_delay`.
  withr::local_seed(5)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    20, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-20"),
    obs_date = as.Date("2025-01-25"), pmiss = 0, perror = 0
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-01-25"), max_delay = 30, primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, perror = 0, pmiss = 0),
    family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 40, warmup = 20,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

smooth_latent_data <- function(site = FALSE) {
  withr::local_seed(2, .local_envir = parent.frame())
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    obs_date = as.Date("2025-02-20"), pmiss = 0.2, perror = 0.05
  )
  if (site) {
    sim$observed$site <- factor(rep_len(c("a", "b"), 40))
  }
  return(suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 10
  )))
}

test_that("a latent time model fits with the default smooth root curve", {
  data <- smooth_latent_data()
  expect_identical(attr(data, "primary"), "curve")
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
  expect_true("b_lroot_Intercept" %in% colnames(draws))
  # What the package fixes has draws, but no rows in the summary.
  rows <- suppressWarnings(summary(fit))
  expect_identical(nrow(rows$spec_pars), 0L)
  expect_false("lroot_Intercept" %in% rownames(rows$fixed))
  # The rows that hold the days of the window have no times to sample.
  u <- draws[, startsWith(colnames(draws), "edt_u_raw["), drop = FALSE]
  expect_identical(ncol(u), 3L * sum(fit$data$n > 0))
})

test_that("a latent time model takes a root curve for each group", {
  data <- smooth_latent_data(site = TRUE)
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(
      mu ~ 1, lroot ~ s(root_day, k = 4, by = site)
    ),
    family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
    refresh = 0, seed = 1
  )))
  expect_setequal(unique(fit$data$edt_curve), 1:2)
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

test_that("a latent time model fit has the log likelihood of the marginal model", { # nolint: line_length_linter.
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    20, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-20"),
    obs_date = as.Date("2025-01-25"), pmiss = 0.2, perror = 0.05
  )
  make <- function(f, nodes) {
    return(suppressMessages(f(
      sim$observed, delays,
      obs_date = as.Date("2025-01-25"), max_delay = 10,
      primary = "uniform", quad_nodes = nodes
    )))
  }
  fit_with <- function(data, ...) {
    return(suppressMessages(suppressWarnings(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1), family = brms::lognormal(),
      backend = "cmdstanr", ...
    ))))
  }
  latent <- fit_with(
    make(as_epidist_tree_latent_model, 3L),
    chains = 1, iter = 60, warmup = 30, refresh = 0, seed = 1
  )
  ll <- brms::log_lik(latent)
  expect_identical(nrow(ll), 30L)
  expect_true(all(is.finite(ll)))
  # The fit has 3 nodes a day, and the log likelihood uses 5, as the
  # marginal model with 5 nodes does at the same draws.
  marginal <- fit_with(make(as_epidist_tree_model, 5L), empty = TRUE)
  marginal$fit <- latent$fit
  expect_equal(
    rowSums(brms::log_lik(marginal)), rowSums(ll),
    tolerance = 1e-8
  )
  # So `loo` means the same as for the marginal model.
  expect_s3_class(suppressWarnings(loo::loo(latent)), "loo")
  # The true dates are drawn from the same posterior too. The marginal
  # model holds individuals with the same dates in one row, so both fits
  # take the same rows.
  rows <- make(as_epidist_tree_model, 5L)
  dates_of <- function(fit) {
    withr::local_seed(4)
    return(epidisttree_date_draws(fit, rows, ndraws = 10))
  }
  dates <- dates_of(latent)
  expect_true(any(is.na(dates$recorded) & !is.na(dates$date)))
  expect_equal(dates, dates_of(marginal), tolerance = 1e-10)
  # Without new data there is one individual for each of the line list.
  own <- epidisttree_date_draws(latent, ndraws = 1)
  expect_identical(nrow(own), 3L * nrow(sim$observed))
})

test_that("a latent time model fit recovers the delays", {
  withr::local_seed(4)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    pmiss = 0.1, perror = 0.05
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    max_delay = 20, primary = "uniform"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 2, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  # The lognormal location is log(mean) - sigma^2 / 2 for each delay.
  est <- apply(
    draws[, c("b_Intercept", "b_muonsethosp_Intercept")], 2, stats::median
  )
  expect_equal(unname(est), c(0.915, 1.455), tolerance = 0.3)
})

test_that("a latent time model fits with an error kernel", {
  withr::local_seed(8)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    obs_date = as.Date("2025-02-05"), pmiss = 0.1, perror = 0.1
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-05"), max_delay = 15, primary = "uniform"
  ))
  for (error in list("laplace", c("uniform", "normal"))) {
    fit <- suppressMessages(suppressWarnings(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1),
      family = epidisttree_family(brms::lognormal(), error = error),
      backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
      refresh = 0, seed = 1
    )))
    draws <- posterior::as_draws_matrix(fit$fit)
    expect_true(all(is.finite(draws[, "lp__"])), label = toString(error))
  }
})

test_that("a latent time model fits with an entry event", {
  withr::local_seed(5)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    obs_date = as.Date("2025-02-05"), pmiss = 0.1, perror = 0.05
  )
  observed <- sim$observed[!is.na(sim$observed$report), ]
  data <- suppressWarnings(suppressMessages(as_epidist_tree_latent_model(
    observed, delays,
    obs_date = as.Date("2025-02-05"), entry = "report", max_delay = 15,
    primary = "uniform"
  )))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

test_that("a latent time model fits with last contact dates", {
  withr::local_seed(6)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    obs_date = as.Date("2025-02-05"), pmiss = 0.1, perror = 0.05
  )
  observed <- sim$observed
  dates <- observed[c("onset", "report", "hosp")]
  # Every recorded date is on or before the last contact date.
  latest <- do.call(pmax, c(dates, na.rm = TRUE))
  observed$contact <- pmax(latest, as.Date("2025-02-01"))
  data <- suppressMessages(as_epidist_tree_latent_model(
    observed, delays,
    obs_date = as.Date("2025-02-05"), max_delay = 15, primary = "uniform",
    last_contact = "contact"
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

test_that("a latent time model fits with ranges of days", {
  withr::local_seed(7)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    obs_date = as.Date("2025-02-05"), pmiss = 0.1, perror = 0.05
  )
  observed <- sim$observed
  gap <- rep_len(c(0, 2), nrow(observed))
  observed$onset_upr <- observed$onset + gap
  data <- suppressMessages(as_epidist_tree_latent_model(
    observed, delays,
    obs_date = as.Date("2025-02-05"), max_delay = 15, primary = "uniform"
  ))
  expect_true(any(data$edt_u1 > data$edt_d1))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
    refresh = 0, seed = 1
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  expect_true(all(is.finite(draws[, "lp__"])))
})

test_that("a gamma shape below 1 is recovered from starts above 1", {
  delays <- epidisttree_delays(from = "onset", to = "report")
  # A gamma with mean 4 and shape 0.5.
  sim <- withr::with_seed(7, simulate_epidisttree(
    150, delays,
    mean = 4, sd = 4 / sqrt(0.5), family = stats::Gamma(link = "log"),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0, perror = 0, max_delay = 60
  ))
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    primary = "uniform", obs_date = Inf, max_delay = 60
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = stats::Gamma(link = "log"),
    backend = "cmdstanr", chains = 2, cores = 2, iter = 800, seed = 1,
    refresh = 0, silent = 2
  ))
  expect_lt(max(posterior::summarise_draws(fit)$rhat, na.rm = TRUE), 1.05)
  shape <- exp(posterior::as_draws_df(fit)$b_shape_Intercept)
  interval <- stats::quantile(shape, c(0.005, 0.995), names = FALSE)
  expect_lt(interval[1], 0.5)
  expect_gt(interval[2], 0.5)
  expect_lt(interval[2], 1)
})
