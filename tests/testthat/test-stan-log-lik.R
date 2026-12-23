# The row log-likelihoods of the Stan likelihood against the R likelihood.

# `brms::log_lik()` of a fit or its `brmsprep`, with the Stan program on or off.
# With the program on, the R likelihood fails, so a fall back is an error.
log_lik_with <- function(x, stan) {
  withr::local_options(epidisttree.stan_log_lik = stan)
  if (stan) {
    testthat::local_mocked_bindings(
      .edt_upward = function(...) {
        stop("the R likelihood was used", call. = FALSE)
      },
      .package = "epidisttree"
    )
  }
  return(brms::log_lik(x))
}

# The program's values for every row, `NULL` if it cannot be used.
stan_log_lik <- function(prep) {
  withr::local_options(epidisttree.stan_log_lik = TRUE)
  return(.edt_stan_log_lik(prep))
}

log_lik_tolerance <- 1e-8

# The `brmsprep` of a model that is not sampled, with free parameters that
# differ by draw, so only the program for the log-likelihood is compiled.
# The fits below check the draws and predictors `brms` gives.
unsampled_prep <- function(data, formula = brms::bf(mu ~ 1), ndraws = 30L) {
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), empty = TRUE
  )))
  prep <- newdata_prep(fit, ndraws = ndraws)
  free <- vapply(prep$dpars, is.matrix, logical(1))
  by_draw <- seq(0.8, 1.2, length.out = ndraws)
  prep$dpars[free] <- lapply(prep$dpars[free], function(x) x * by_draw)
  # As `brms` marks a custom family, so its `log_lik()` takes the `prep`.
  prep$family$fun <- "custom"
  return(prep)
}

two_delay_data <- function(primary, seed) {
  withr::local_seed(seed)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-20"),
    obs_date = as.Date("2025-02-20")
  )
  return(suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 40, primary = primary
  )))
}

test_that("the Stan row log-likelihood matches the R one", {
  skip_if_no_cmdstan()
  prep <- unsampled_prep(two_delay_data("uniform", 1))
  got <- stan_log_lik(prep)
  expect_false(is.null(got))
  expect_equal(
    log_lik_with(prep, TRUE), log_lik_with(prep, FALSE),
    tolerance = log_lik_tolerance
  )
  # A smaller block of draws gives the same values.
  withr::local_options(epidisttree.log_lik_block = 7L)
  expect_identical(stan_log_lik(prep), got)
})

test_that("the Stan row log-likelihood matches the R one for open rows", {
  skip_if_no_cmdstan()
  formulas <- list(
    brms::bf(mu ~ 0 + outcome, pmisshosp ~ 0 + pathway), brms::bf(mu ~ 1)
  )
  for (formula in formulas) {
    prep <- unsampled_prep(open_sim(60, 5), formula)
    expect_false(is.null(stan_log_lik(prep)))
    expect_equal(
      log_lik_with(prep, TRUE), log_lik_with(prep, FALSE),
      tolerance = log_lik_tolerance
    )
  }
})

test_that("the Stan row log-likelihood matches with a root curve", {
  skip_if_no_cmdstan()
  prep <- unsampled_prep(two_delay_data("curve", 2))
  expect_false(is.null(stan_log_lik(prep)))
  expect_equal(
    log_lik_with(prep, TRUE), log_lik_with(prep, FALSE),
    tolerance = log_lik_tolerance
  )
})

test_that("the Stan row log-likelihood of a fit matches with a root curve and rows per pathway", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  fit <- open_fit(TRUE, "curve")$fit
  expect_true(any(fit$data$edt_unit == -1))
  expect_equal(
    log_lik_with(fit, TRUE), log_lik_with(fit, FALSE),
    tolerance = log_lik_tolerance
  )
})

test_that("the R likelihood is used when the Stan one is turned off", {
  prep <- unsampled_prep(open_sim(60, 5))
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  expect_null(.edt_stan_log_lik(prep))
})

# A fit with each part of the data that changes the likelihood of a row: a
# last contact, an entry event, a range of days, an error kernel and an
# error probability of one event's own.
full_fit <- function() {
  withr::local_seed(3)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  last <- as.Date("2025-01-25")
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = last, obs_date = last
  )
  rows <- as.data.frame(sim$observed)[c("onset", "report", "hosp")]
  # The line list holds those with a report.
  rows <- rows[!is.na(rows$report), ]
  latest <- do.call(pmax, c(unname(as.list(rows)), na.rm = TRUE))
  rows$contact <- pmin(latest + rep_len(c(0, 2, 30), nrow(rows)), last)
  rows$hosp_end <- pmin(rows$hosp + rep_len(0:2, nrow(rows)), rows$contact)
  model_data <- suppressMessages(as_epidist_tree_model(
    rows, delays,
    obs_date = last, max_delay = 20, primary = "uniform", entry = "report",
    last_contact = "contact", upper = c(hosp = "hosp_end")
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    model_data,
    formula = brms::bf(mu ~ 1, perrorhosp ~ 1),
    family = epidisttree_family(
      brms::lognormal(),
      error = c("uniform", "laplace")
    ),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30, refresh = 0,
    seed = 1
  )))
  return(fit)
}

test_that("the Stan row log-likelihood matches the R one with every option", {
  skip_if_no_cmdstan()
  fit <- full_fit()
  used <- fit$data
  expect_true(any(used$edt_tcens < used$edt_tobs))
  expect_true(any(used$edt_u3 > used$edt_d3 | used$edt_u2 > used$edt_d2))
  got <- stan_log_lik(brms::prepare_predictions(fit))
  expect_false(is.null(got))
  expect_equal(
    log_lik_with(fit, TRUE), log_lik_with(fit, FALSE),
    tolerance = log_lik_tolerance
  )
  # When the program fails, one warning says so and R gives every row.
  reference <- log_lik_with(fit, FALSE)
  withr::local_options(epidisttree.stan_log_lik = TRUE)
  testthat::local_mocked_bindings(
    .edt_log_lik_model = function(...) stop("no program", call. = FALSE)
  )
  expect_warning(brms::log_lik(fit), "no program")
  expect_identical(suppressWarnings(brms::log_lik(fit)), reference)
})
