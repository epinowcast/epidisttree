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
  # The time within each recorded day is a parameter of the model.
  u <- draws[, startsWith(colnames(draws), "edt_u["), drop = FALSE]
  expect_gt(ncol(u), 0)
  expect_true(all(u >= 0 & u <= 1))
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
  observed$contact <- as.Date("2025-01-23")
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
  expect_error(fam$log_lik(1, NULL), "not yet supported")
  expect_error(fam$posterior_predict(1, NULL), "not yet supported")
  expect_error(fam$posterior_epred(NULL), "not yet supported")
})
