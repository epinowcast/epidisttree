# Predictions for rows given as `newdata`. A row has the same likelihood
# whichever other rows are with it, so rows of the fitted data must give what
# they give in the fit.

empty_fit <- function(data, formula = brms::bf(mu ~ 1)) {
  return(suppressWarnings(suppressMessages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), empty = TRUE
  ))))
}

row_log_lik <- function(prep) {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  return(vapply(seq_len(prep$nobs), function(i) {
    return(prep$family$log_lik(i, prep)[1])
  }, numeric(1)))
}

expect_same_log_lik <- function(fit, rows, log_lik = row_log_lik) {
  in_fit <- log_lik(newdata_prep(fit))
  got <- log_lik(newdata_prep(fit, fit$data[rows, ]))
  expect_equal(got, in_fit[rows], tolerance = 1e-10)
  return(invisible(NULL))
}

test_that("log_lik of an open row does not depend on the other rows", {
  fit <- empty_fit(open_sim(40, 3))
  expect_same_log_lik(fit, rev(which(fit$data$n > 0)))
  expect_same_log_lik(fit, c(9, 2, 9))
})

test_that("log_lik of new data with rows per pathway takes each individual's", {
  fit <- empty_fit(open_sim(40, 3), brms::bf(mu ~ outcome))
  d <- fit$data
  units <- rev(unique(d$edt_unit[d$n > 0]))[1:6]
  rows <- unlist(lapply(units, function(u) which(d$edt_unit == u)))
  expect_same_log_lik(fit, rows)
  # Without the row of the other pathway its parameters are not known.
  alone <- newdata_prep(fit, d[which(d$n > 0)[1:3], ])
  expect_error(row_log_lik(alone), "one row for each pathway")
})

test_that("a root curve is read by day from new data in any order", {
  fit <- empty_fit(open_sim(40, 3, "curve"))
  window <- which(fit$data$edt_unit == 0)
  expect_same_log_lik(fit, c(rev(window), 7, 3))
  without <- newdata_prep(fit, fit$data[c(7, 3), ])
  expect_error(row_log_lik(without), "days of the root window")
})

test_that("posterior_predict of new rows uses their own pathways", {
  skip_on_cran()
  fit <- empty_fit(open_sim(40, 3))
  # A row known to be alive among open rows, first in the new data.
  known <- which(fit$data$edt_paths == 1 & fit$data$n > 0)[1]
  open <- which(fit$data$edt_paths == 3 & fit$data$n > 0)[1]
  mean_count <- function(rows, i) {
    prep <- newdata_prep(fit, fit$data[rows, ], ndraws = 4000L)
    withr::local_seed(1)
    return(mean(prep$family$posterior_predict(i, prep)))
  }
  for (row in c(known, open)) {
    expect_equal(
      mean_count(c(row, 1, 2), 1L), mean_count(seq_len(row), row),
      tolerance = 1e-12
    )
  }
})

test_that("predictions do not reuse those of other rows of the same size", {
  fit <- empty_fit(open_sim(40, 3))
  # An interrupted call leaves its cache.
  first <- newdata_prep(fit, fit$data[1:4, ])
  first$family$log_lik(1L, first)
  second <- newdata_prep(fit, fit$data[11:14, ])
  expect_equal(
    row_log_lik(second), row_log_lik(newdata_prep(fit))[11:14],
    tolerance = 1e-10
  )
})

test_that("the Stan row log-likelihood of new data matches the fitted rows", {
  skip_on_cran()
  skip_if_no_cmdstan()
  stan_ll <- function(prep) {
    withr::local_options(epidisttree.stan_log_lik = TRUE)
    return(unname(.edt_stan_log_lik(prep)[1, ]))
  }
  plain <- empty_fit(open_sim(40, 3))
  expect_same_log_lik(plain, c(12, 5, 5, 20, 1), stan_ll)
  expect_same_log_lik(plain, rev(which(plain$data$n > 0)), stan_ll)
  curve <- empty_fit(open_sim(40, 3, "curve"), brms::bf(mu ~ outcome))
  d <- curve$data
  units <- rev(unique(d$edt_unit[d$n > 0]))[1:6]
  rows <- c(
    rev(which(d$edt_unit == 0)),
    unlist(lapply(units, function(u) which(d$edt_unit == u)))
  )
  expect_same_log_lik(curve, rows, stan_ll)
  # Both match the R likelihood.
  new <- newdata_prep(curve, d[rows, ])
  expect_equal(stan_ll(new), row_log_lik(new), tolerance = 1e-8)
})

test_that("draws of the parameters need only the covariates in new data", {
  for (primary in c("curve", "uniform")) {
    lroot <- if (primary == "curve") list(lroot ~ s(root_day, k = 5) + grp)
    formula <- do.call(brms::bf, c(
      list(mu ~ age + outcome, perror ~ grp, ppathdead ~ grp), lroot
    ))
    fit <- made_up_fit(open_sim(40, 3, primary), formula)
    # The covariates of two people, the later one first.
    rows <- fit$data[which(fit$data$n > 0)[c(7, 2)], ]
    own <- as.data.frame(rows)[c("age", "grp", "outcome")]
    # One person has each outcome.
    own$outcome <- c("died", "lived")
    full <- rows
    full$outcome <- own$outcome
    full$edt_paths <- c(2L, 1L)
    full$edt_pathway <- 2:1
    draws <- list(
      epidisttree_delay_parameter_draws, epidisttree_prob_draws,
      function(...) epidisttree_delay_summary_draws(..., method = "analytic"),
      epidisttree_pathway_draws
    )
    if (primary == "curve") {
      draws <- c(draws, epidisttree_root_draws)
    }
    for (f in draws) {
      expect_identical(
        f(fit, newdata = own), f(fit, newdata = full),
        info = primary
      )
      expect_error(f(fit, newdata = own["age"]), "grp")
      # Some of the model's columns, so the rest are not filled in.
      expect_error(f(fit, newdata = cbind(own, n = 1)), "'y'")
    }
    # A date needs the records.
    expect_error(epidisttree_date_draws(fit, newdata = own), "newdata")
    expect_error(epidisttree_predicted_draws(fit, newdata = own), "newdata")
  }
})

test_that("draws at `fit$data` leave out the days of the root curve", {
  skip_if_not_installed("rstan")
  fit <- made_up_fit(open_sim(40, 3, "curve"), ndraws = 4L)
  people <- which(fit$data$n > 0)
  expect_lt(length(people), nrow(fit$data))
  for (draws in list(
    epidisttree_delay_parameter_draws, epidisttree_delay_summary_draws,
    epidisttree_prob_draws, epidisttree_pathway_draws, epidisttree_root_draws
  )) {
    all_rows <- suppressWarnings(draws(fit, newdata = fit$data))
    expect_identical(unique(all_rows$.row), seq_along(people))
    expect_identical(
      suppressWarnings(draws(fit, newdata = fit$data[people, ])), all_rows
    )
  }
})

test_that("draws are given at every row of covariates picked from a fit", {
  skip_if_not_installed("rstan")
  # A covariate that comes from the pathway gives each individual a row for
  # each pathway, and those of its other pathways have a count of 0.
  fit <- made_up_fit(
    open_sim(40, 3, "curve"), brms::bf(mu ~ outcome),
    ndraws = 4L
  )
  others <- fit$data[fit$data$n == 0 & fit$data$edt_unit > 0, ]
  picked <- others[!duplicated(others$outcome), ]
  expect_gt(nrow(picked), 1)
  counted <- picked
  counted$n <- 1
  for (draws in list(
    epidisttree_delay_parameter_draws, epidisttree_delay_summary_draws,
    epidisttree_prob_draws, epidisttree_pathway_draws, epidisttree_root_draws
  )) {
    got <- suppressWarnings(draws(fit, newdata = picked))
    expect_identical(unique(got$.row), seq_len(nrow(picked)))
    expect_identical(got, suppressWarnings(draws(fit, newdata = counted)))
  }
})

test_that("draws of dates say that they need the data of the model", {
  skip_if_not_installed("rstan")
  fit <- made_up_fit(open_sim(40, 3), ndraws = 4L)
  for (draws in list(epidisttree_date_draws, epidisttree_projected_draws)) {
    expect_error(draws(fit, newdata = fit$data), "as_epidist_tree_model")
  }
})

test_that("a covariate whose name starts with n is not read as the count", {
  rows <- data.frame(nights = c(0, 2))
  expect_identical(.edt_drop_window_rows(rows), rows)
})
