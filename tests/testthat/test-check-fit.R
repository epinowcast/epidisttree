# A prepared fit of the toy data, with `perror` and any offsets given as
# probabilities and logit offsets for each draw.
wrong_data <- function() {
  out <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  out$edt_unit <- seq_len(nrow(out))
  return(out)
}

wrong_means <- function(perror, chain = seq_along(perror), ...) {
  toy <- wrong_data()
  dp <- toy_dpars(n = length(perror))
  dp$perror <- perror
  extra <- list(...)
  dp[names(extra)] <- extra
  index <- toy_index(length(perror))
  index$.chain <- chain
  return(.edt_wrong_mode(mock_prep(toy, dp), index))
}

test_that("a chain with perror near 1 beside others that are not warns", {
  means <- wrong_means(c(0.05, 0.05, 0.99, 0.05))
  expect_identical(means$flagged, c(FALSE, FALSE, TRUE, FALSE))
  expect_warning(.edt_warn_wrong_mode(means), "chain 3")
  expect_warning(
    .edt_warn_wrong_mode(means),
    class = "epidisttree_wrong_mode"
  )
})

test_that("every chain stuck, or a single chain, warns", {
  expect_warning(
    .edt_warn_wrong_mode(wrong_means(c(0.97, 0.99, 0.95))),
    "chains 1, 2, and 3"
  )
  expect_warning(
    .edt_warn_wrong_mode(wrong_means(0.99)),
    class = "epidisttree_wrong_mode"
  )
})

test_that("chains away from the mode do not warn", {
  expect_no_warning(.edt_warn_wrong_mode(wrong_means(c(0.05, 0.2, 0.1))))
})

test_that("the warning can be muffled by its class", {
  means <- wrong_means(0.99)
  expect_no_warning(suppressWarnings(
    .edt_warn_wrong_mode(means),
    classes = "epidisttree_wrong_mode"
  ))
})

test_that("a per-event offset near 1 warns and names the event", {
  means <- wrong_means(c(0.05, 0.05), perrorhosp = c(0, 8))
  expect_true("hosp" %in% means$event)
  expect_identical(means$flagged[means$event == "hosp"], c(FALSE, TRUE))
  expect_false(any(means$flagged[means$event == "onset"]))
  expect_warning(.edt_warn_wrong_mode(means), "hosp")
})

test_that("a fixed perror with free offsets is judged per event", {
  toy <- wrong_data()
  dp <- toy_dpars(n = 2)
  dp$perror <- NULL
  dp$perrorhosp <- c(-2, 6)
  prep <- mock_prep(toy, dp)
  prep$dpars$perror <- 0.05
  index <- toy_index(2)
  index$.chain <- 1:2
  means <- .edt_wrong_mode(prep, index)
  hosp <- means$perror[means$event == "hosp"]
  expect_lt(hosp[1], 0.05)
  expect_gt(hosp[2], 0.9)
})

test_that("covariates in perror are averaged over the rows", {
  toy <- wrong_data()
  dp <- toy_dpars(n = 3)
  prep <- mock_prep(toy, dp)
  rows <- nrow(toy)
  # Half the rows have a wrong-date probability near 1.
  prep$dpars$perror <- matrix(
    rep_len(c(0.99, 0.05), rows), 3, rows,
    byrow = TRUE
  )
  index <- toy_index(3)
  index$.chain <- 1L
  means <- .edt_wrong_mode(prep, index)
  expect_equal(
    means$perror, mean(prep$dpars$perror[1, ]),
    tolerance = 1e-12
  )
  expect_false(any(means$flagged))
})

test_that("draws without a chain form one group", {
  means <- wrong_means(c(0.99, 0.98), chain = NA_integer_)
  expect_identical(nrow(means), 1L)
  expect_true(is.na(means$.chain))
  expect_warning(.edt_warn_wrong_mode(means), "in the draws")
})

test_that("every function that prepares draws runs the check", {
  toy <- wrong_data()
  local_mocked_bindings(
    .edt_prepare_draws = function(object, newdata, ndraws, ...) {
      dp <- toy_dpars(n = 3)
      dp$perror <- rep(0.99, 3)
      return(list(prep = mock_prep(toy, dp), index = toy_index(3)))
    }
  )
  expect_warning(
    .edt_prepare(NULL, NULL),
    class = "epidisttree_wrong_mode"
  )
})

test_that("a fit that does not treat every date as wrong passes", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  withr::local_seed(1)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 40, primary = "uniform"
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 2,
    iter = 200, refresh = 0, seed = 1
  ))
  expect_no_warning(epidisttree_check_fit(fit))
  means <- epidisttree_check_fit(fit)
  expect_identical(sort(unique(means$.chain)), 1:2)
  expect_false(any(means$flagged))
})

test_that("checking a fit warns when a delay outgrows its maximum", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  withr::local_seed(1)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 8), sd = c(2, 6),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 8, primary = "uniform"
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 2,
    iter = 200, refresh = 0, seed = 1
  ))
  # Both delays are cut short, so each warns.
  expect_warning(
    expect_warning(epidisttree_check_fit(fit), "\"onsetreport\" delay"),
    "\"onsethosp\" delay"
  )
})
