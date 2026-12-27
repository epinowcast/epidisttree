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

# A fit with made-up draws. The first delay has a median of about one day, and
# the other two have means of about four days. `errorscale` is the log of the
# kernel's scale.
check_fit_with <- function(max_delay, errorscale = 0) {
  skip_if_not_installed("rstan")
  model <- suppressMessages(as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = max_delay, obs_date = as.Date("2025-01-10"),
    primary = "uniform"
  ))
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    model,
    family = epidisttree_family(error = c("uniform", "laplace")), empty = TRUE
  )))
  fit <- add_made_up_draws(fit, seed = 1, ndraws = 20L)
  draws <- fit$fit@sim$samples[[1]]
  draws$b_errorscale_Intercept <- rep(errorscale, 20)
  # `summary()` also reads the settings and divergences of the sampler.
  attr(draws, "args") <- list(control = list(adapt_delta = 0.8))
  attr(draws, "sampler_params") <- list(divergent__ = rep(0, 20))
  fit$fit@sim$samples[[1]] <- draws
  return(fit)
}

test_that("epidisttree_check_fit() returns each of its checks", {
  fit <- check_fit_with(60)
  expect_no_warning(epidisttree_check_fit(fit))
  good <- epidisttree_check_fit(fit)
  expect_named(good, c("wrong_dates", "error_reach", "delay_tail"))
  for (check in good) {
    expect_s3_class(check, "tbl_df")
    expect_false(any(check$flagged))
  }
  expect_named(
    good$error_reach, c("parameter", "reach", "needed", "flagged")
  )
  expect_identical(good$error_reach$parameter, "errorscale")
  expect_named(
    good$delay_tail, c("delay", "max_delay", "beyond", ".row", "flagged")
  )
  expect_identical(good$delay_tail$delay, toy_structure()$delays$name)
  expect_true(all(good$delay_tail$max_delay == 60))

  bad <- suppressWarnings(epidisttree_check_fit(check_fit_with(6, 4)))
  expect_identical(bad$delay_tail$flagged, c(FALSE, TRUE, TRUE))
  expect_identical(bad$delay_tail$flagged, bad$delay_tail$beyond > 0.001)
  expect_true(bad$error_reach$flagged)
  expect_gt(bad$error_reach$needed, bad$error_reach$reach)
})

test_that("a fit with uniform errors has no kernel to check", {
  checks <- suppressWarnings(
    epidisttree_check_fit(made_up_fit(wrong_data(), ndraws = 4L))
  )
  expect_identical(nrow(checks$error_reach), 0L)
  expect_type(checks$error_reach$flagged, "logical")
})

test_that("summary() gives the warning of every check once", {
  warned <- testthat::capture_warnings(summary(check_fit_with(6, 4)))
  expect_length(grep("needs an error kernel", warned, fixed = TRUE), 1L)
  expect_length(grep("of its mass beyond its", warned, fixed = TRUE), 2L)
})

test_that("a fit that does not treat every date as wrong passes", {
  skip_if_no_cmdstan()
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
  checks <- epidisttree_check_fit(fit)
  expect_identical(sort(unique(checks$wrong_dates$.chain)), 1:2)
  for (check in checks) expect_false(any(check$flagged))
})

test_that("checking a fit warns when a delay outgrows its maximum", {
  skip_if_no_cmdstan()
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
