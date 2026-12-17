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
  u <- draws[, grepl("^edt_u\\[", colnames(draws)), drop = FALSE]
  expect_gt(ncol(u), 0)
  expect_true(all(u >= 0 & u <= 1))
})
