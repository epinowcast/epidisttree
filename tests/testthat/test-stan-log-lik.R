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
  got <- stan_log_lik(fit)
  expect_false(is.null(got))
  expect_equal(
    log_lik_with(fit, TRUE), log_lik_with(fit, FALSE),
    tolerance = log_lik_tolerance
  )
  # New data give the values of the rows they hold.
  ids <- c(5L, 2L)
  withr::local_options(epidisttree.stan_log_lik = TRUE)
  expect_equal(
    unname(brms::log_lik(fit, newdata = used[ids, ])),
    unname(brms::log_lik(fit)[, ids]),
    tolerance = 1e-12
  )
  # When the program fails, one warning says so and R gives every row.
  reference <- log_lik_with(fit, FALSE)
  testthat::local_mocked_bindings(
    .edt_log_lik_model = function(...) stop("no program", call. = FALSE)
  )
  expect_warning(brms::log_lik(fit), "no program")
  expect_identical(suppressWarnings(brms::log_lik(fit)), reference)
})
