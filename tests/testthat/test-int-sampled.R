skip_on_cran()
skip_if_no_cmdstan()

test_that("the sampled time model fits and recovers the delays", {
  withr::local_seed(4)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    pmiss = 0.1, perror = 0.05
  )
  data <- suppressMessages(as_epidist_tree_sampled_model(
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
  expect_true(all(is.finite(draws[, "lp__"])))
  u <- draws[, startsWith(colnames(draws), "edt_u["), drop = FALSE]
  w <- draws[, startsWith(colnames(draws), "edt_w["), drop = FALSE]
  expect_true(all(u >= 0 & u <= 1))
  expect_true(all(w >= 0 & w <= 1))
  # The lognormal location is log(mean) - sigma^2 / 2 for each delay.
  est <- apply(
    draws[, c("b_Intercept", "b_muonsethosp_Intercept")], 2, stats::median
  )
  expect_equal(unname(est), c(0.915, 1.455), tolerance = 0.3)
})
