skip_on_cran()
skip_if_no_cmdstan()
skip_if_not_installed("callr")

test_that("a threaded fit matches the unthreaded log density", {
  withr::local_seed(1)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  obs <- sim$observed
  # Several strata, so slices cut across them.
  obs$grp <- rep_len(c("a", "b", "c"), nrow(obs))
  # Per-row observation times, so rows differ in their normaliser.
  last <- do.call(pmax, c(obs[c("onset", "report", "hosp")], na.rm = TRUE))
  obs$obs <- pmax(last, as.Date("2025-02-10"))
  # Duplicate rows, so some aggregated rows have weights above one.
  obs <- rbind(obs, obs[1:10, ])
  data <- suppressMessages(as_epidist_tree_model(
    obs, delays,
    obs_date = "obs", max_delay = 15, primary = "uniform"
  ))
  sdata <- expect_same_density(
    data, brms::bf(mu ~ grp, perror ~ grp, pmiss ~ grp)
  )
  expect_true(any(sdata$vreal1 > 1))
})
