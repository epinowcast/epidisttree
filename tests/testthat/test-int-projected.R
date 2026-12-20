skip_on_cran()
skip_if_no_cmdstan()

test_that("projected counts from a fit cover the fully reported line list", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  cut <- as.Date("2025-02-01")
  x <- sim_cut_final(5, 1500, delays, sim_dpars, cut)
  data <- suppressMessages(as_epidist_tree_model(
    x$early, delays,
    obs_date = cut, id = "id", date_min = as.Date("2025-01-01")
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 2, iter = 500, warmup = 250,
    refresh = 0, seed = 1
  )))
  withr::local_seed(6)
  counts <- epidisttree_projected_draws(
    fit,
    obs_date = as.Date(x$final_date), ndraws = 200
  ) |>
    dplyr::filter(!is.na(projected)) |>
    dplyr::count(.draw, event)
  for (e in names(x$truth)) {
    n_e <- counts$n[counts$event == e]
    expect_equal(mean(n_e), x$truth[[e]], tolerance = 0.05)
    qs <- stats::quantile(n_e, c(0.005, 0.995))
    expect_gte(x$truth[[e]], qs[[1]])
    expect_lte(x$truth[[e]], qs[[2]])
  }
})
