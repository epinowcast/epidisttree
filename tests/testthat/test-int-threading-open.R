skip_on_cran()
skip_if_no_cmdstan()
skip_if_not_installed("callr")

test_that("a threaded fit with open pathways and a root curve matches the unthreaded one", { # nolint: line_length_linter.
  withr::local_seed(3)
  delays <- epidisttree_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  )
  end <- as.Date("2025-03-01")
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(4, 6, 10), sd = c(2, 3, 4),
    pathway_probs = c(alive = 0.6, dead = 0.4),
    start = as.Date("2025-01-01"), end = end, obs_date = end
  )
  obs <- sim$observed
  # The pathway is known only once the outcome is recorded.
  obs$pathway <- NA_character_
  obs$pathway[!is.na(obs$death)] <- "dead"
  obs$pathway[!is.na(obs$discharge)] <- "alive"
  obs$grp <- rep_len(c("a", "b"), nrow(obs))
  data <- suppressMessages(as_epidist_tree_model(
    obs, delays,
    pathway = "pathway", obs_date = end, max_delay = 15,
    primary = "curve", date_min = as.Date("2025-01-01")
  ))
  expect_true(attr(data, "edt_open"))
  # The rows holding the curve's window fall in several slices.
  sdata <- expect_same_density(data, brms::bf(
    mu ~ grp, ppathdead ~ grp, lroot ~ s(root_day, k = 5)
  ))
  expect_gt(sum(sdata$vreal1 == 0), 6)
})
