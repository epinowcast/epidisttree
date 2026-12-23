# `loo()` and `waic()` of a fit have one value for each person, in the order
# of the line list, whatever the model does with its rows.

skip_if_not_installed("loo")
skip_if_not_installed("rstan")

quiet_loo <- function(fit, ...) {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  return(suppressWarnings(suppressMessages(loo::loo(fit, ...))))
}

# Two people are the same as two others, so some models merge them.
people_data <- function(primary = "uniform") {
  data <- open_sim(25, 3, primary)
  data <- data[c(seq_len(nrow(data)), 2, 5), ]
  data$edt_unit <- seq_len(nrow(data))
  return(data)
}

latent_people <- function(data) {
  class(data) <- c("epidist_tree_latent_model", class(data))
  return(data)
}

# Each person's log-likelihood, from the person's own dates. The rows of the
# fit are found by those dates and not by the order it keeps.
by_dates <- function(fit, data) {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  key <- function(d) {
    cols <- grep("^edt_([du][0-9]|tobs|tref|paths)", names(d), value = TRUE)
    return(do.call(paste, as.list(as.data.frame(d)[sort(cols)])))
  }
  rows <- fit$data[fit$data$n > 0, ]
  at <- match(key(data), key(rows))
  ll <- suppressMessages(brms::log_lik(fit))
  return(unname(sweep(ll, 2, rows$n, "/")[, at]))
}

test_that("loo() has a value for each person in the order of the line list", {
  data <- people_data()
  fits <- list(
    merged = made_up_fit(data),
    pathway = made_up_fit(data, brms::bf(mu ~ outcome)),
    curve = made_up_fit(people_data("curve")),
    latent = made_up_fit(latent_people(data))
  )
  expect_lt(sum(fits$merged$data$n > 0), nrow(data))
  for (name in names(fits)) {
    used <- if (name == "curve") people_data("curve") else data
    ll <- by_dates(fits[[name]], used)
    got <- quiet_loo(fits[[name]])
    # The effective sample size is of the draws as one chain.
    r_eff <- loo::relative_eff(exp(ll), chain_id = rep(1, nrow(ll)))
    want <- suppressWarnings(loo::loo(ll, r_eff = r_eff))
    expect_equal(
      unname(got$pointwise), unname(want$pointwise),
      tolerance = 1e-8, label = name
    )
    expect_equal(got$estimates, want$estimates, tolerance = 1e-8, label = name)
    expect_equal(
      loo::pareto_k_values(got), loo::pareto_k_values(want),
      tolerance = 1e-8, label = name
    )
    expect_equal(dim(got), dim(want), label = name)
  }
})

test_that("waic() has a value for each person too", {
  data <- people_data()
  fit <- made_up_fit(data)
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  got <- suppressWarnings(loo::waic(fit))
  want <- suppressWarnings(loo::waic(by_dates(fit, data)))
  expect_equal(unname(got$pointwise), unname(want$pointwise), tolerance = 1e-8)
  expect_equal(got$estimates, want$estimates, tolerance = 1e-8)
})

test_that("the standard error of a comparison pairs each person's values", {
  data <- people_data()
  fits <- list(
    made_up_fit(data),
    made_up_fit(data, brms::bf(mu ~ outcome), seed = 2),
    made_up_fit(latent_people(data), seed = 3)
  )
  loos <- lapply(fits, quiet_loo)
  elpd <- vapply(fits, function(fit) {
    ll <- by_dates(fit, data)
    r_eff <- loo::relative_eff(exp(ll), chain_id = rep(1, nrow(ll)))
    return(suppressWarnings(loo::loo(ll, r_eff = r_eff))$pointwise[, 1])
  }, numeric(nrow(data)))
  for (pair in list(1:2, 2:3, c(1, 3))) {
    expect_no_warning(got <- loo::loo_compare(loos[pair]))
    diff <- elpd[, pair[1]] - elpd[, pair[2]]
    expect_equal(min(got[, "elpd_diff"]), -abs(sum(diff)), tolerance = 1e-8)
    expect_equal(
      max(got[, "se_diff"]), sqrt(length(diff) * stats::var(diff)),
      tolerance = 1e-8
    )
  }
})

test_that("loo() of several fits compares them", {
  data <- people_data()
  a <- made_up_fit(data)
  b <- made_up_fit(data, brms::bf(mu ~ outcome), seed = 2)
  both <- quiet_loo(a, b)
  expect_s3_class(both, "loolist")
  expect_named(both$loos, c("a", "b"))
  apart <- list(a = quiet_loo(a), b = quiet_loo(b))
  expect_equal(both$loos$a$pointwise, apart$a$pointwise)
  expect_equal(
    unclass(both$diffs)[, "se_diff"],
    unclass(loo::loo_compare(apart))[, "se_diff"]
  )
  expect_output(print(both), "elpd_diff")
  expect_null(quiet_loo(a, b, compare = FALSE)$diffs)
  named <- quiet_loo(a, b, model_names = c("one", "two"))
  expect_named(named$loos, c("one", "two"))
})

test_that("loo_compare() warns when the people are not the same", {
  data <- people_data()
  other <- data[rev(seq_len(nrow(data))), ]
  first <- quiet_loo(made_up_fit(data))
  second <- quiet_loo(made_up_fit(other))
  expect_warning(loo::loo_compare(first, second), "yhash")
})
