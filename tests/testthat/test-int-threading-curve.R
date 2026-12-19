skip_on_cran()
skip_if_no_cmdstan()
skip_if_not_installed("callr")

test_that("a threaded fit with a root curve matches the unthreaded one", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    obs_date = as.Date("2025-02-10")
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-10"), max_delay = 15, primary = "curve",
    date_min = as.Date("2025-01-01")
  ))
  # The rows holding the curve's window fall in several slices.
  expect_same_density(
    data, brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5))
  )
})
