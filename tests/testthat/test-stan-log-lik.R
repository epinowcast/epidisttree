# The row log-likelihoods of the Stan likelihood against the R likelihood.

# `brms::log_lik()` with the Stan program on or off.
# With the program on, the R likelihood fails, so a fall back is an error.
log_lik_with <- function(fit, stan) {
  withr::local_options(epidisttree.stan_log_lik = stan)
  if (stan) {
    testthat::local_mocked_bindings(
      .edt_upward = function(...) {
        stop("the R likelihood was used", call. = FALSE)
      },
      .package = "epidisttree"
    )
  }
  return(brms::log_lik(fit))
}

# The program's values for every row of the fit, `NULL` if it cannot be used.
stan_log_lik <- function(fit) {
  withr::local_options(epidisttree.stan_log_lik = TRUE)
  return(.edt_stan_log_lik(brms::prepare_predictions(fit)))
}

log_lik_tolerance <- 1e-8

two_delay_fit <- function(primary, seed) {
  withr::local_seed(seed)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-20"),
    obs_date = as.Date("2025-02-20")
  )
  model_data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 40, primary = primary
  ))
  return(suppressMessages(suppressWarnings(epidist::epidist(
    model_data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 60, warmup = 30, refresh = 0, seed = 1
  ))))
}

test_that("the Stan row log-likelihood matches the R one", {
  skip_if_no_cmdstan()
  fit <- two_delay_fit("uniform", 1)
  got <- stan_log_lik(fit)
  expect_false(is.null(got))
  expect_equal(
    log_lik_with(fit, TRUE), log_lik_with(fit, FALSE),
    tolerance = log_lik_tolerance
  )
  # A smaller block of draws gives the same values.
  withr::local_options(epidisttree.log_lik_block = 7L)
  expect_identical(stan_log_lik(fit), got)
})

test_that("the Stan row log-likelihood matches the R one for open rows", {
  skip_if_no_cmdstan()
  for (derived in c(TRUE, FALSE)) {
    fit <- open_fit(derived)$fit
    expect_false(is.null(stan_log_lik(fit)))
    expect_equal(
      log_lik_with(fit, TRUE), log_lik_with(fit, FALSE),
      tolerance = log_lik_tolerance
    )
  }
})

test_that("the Stan row log-likelihood matches with a root curve", {
  skip_if_no_cmdstan()
  fit <- two_delay_fit("curve", 2)
  expect_false(is.null(stan_log_lik(fit)))
  expect_equal(
    log_lik_with(fit, TRUE), log_lik_with(fit, FALSE),
    tolerance = log_lik_tolerance
  )
})

test_that("the Stan row log-likelihood matches with a root curve and rows per pathway", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  fit <- open_fit(TRUE, "curve")$fit
  expect_true(any(fit$data$edt_unit == -1))
  expect_equal(
    log_lik_with(fit, TRUE), log_lik_with(fit, FALSE),
    tolerance = log_lik_tolerance
  )
})

test_that("the R likelihood is used when the Stan one is turned off", {
  skip_if_no_cmdstan()
  fit <- open_fit(FALSE)$fit
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  expect_null(.edt_stan_log_lik(brms::prepare_predictions(fit)))
})
