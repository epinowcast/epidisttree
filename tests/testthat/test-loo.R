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
  people <- open_sim(25, 3, primary)
  people <- people[c(seq_len(nrow(people)), 2, 5), ]
  people$edt_unit <- seq_len(nrow(people))
  return(people)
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

# The relative effective sample size of draws from one chain.
one_chain_eff <- function(ll) {
  return(suppressWarnings(
    loo::relative_eff(exp(ll), chain_id = rep(1, nrow(ll)))
  ))
}

test_that("loo() has a value for each person in the order of the line list", {
  people <- people_data()
  fits <- list(
    merged = made_up_fit(people),
    pathway = made_up_fit(people, brms::bf(mu ~ outcome)),
    curve = made_up_fit(people_data("curve")),
    latent = made_up_fit(latent_people(people))
  )
  expect_lt(sum(fits$merged$data$n > 0), nrow(people))
  for (name in names(fits)) {
    used <- if (name == "curve") people_data("curve") else people
    ll <- by_dates(fits[[name]], used)
    got <- quiet_loo(fits[[name]])
    r_eff <- one_chain_eff(ll)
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
  people <- people_data()
  fit <- made_up_fit(people)
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  got <- suppressWarnings(loo::waic(fit))
  want <- suppressWarnings(loo::waic(by_dates(fit, people)))
  expect_equal(unname(got$pointwise), unname(want$pointwise), tolerance = 1e-8)
  expect_equal(got$estimates, want$estimates, tolerance = 1e-8)
})

test_that("the standard error of a comparison pairs each person's values", {
  people <- people_data()
  fits <- list(
    made_up_fit(people),
    made_up_fit(people, brms::bf(mu ~ outcome), seed = 2),
    made_up_fit(latent_people(people), seed = 3)
  )
  loos <- lapply(fits, quiet_loo)
  elpd <- vapply(fits, function(fit) {
    ll <- by_dates(fit, people)
    r_eff <- one_chain_eff(ll)
    return(suppressWarnings(loo::loo(ll, r_eff = r_eff))$pointwise[, 1])
  }, numeric(nrow(people)))
  for (pair in list(1:2, 2:3, c(1, 3))) {
    got <- expect_no_warning(loo::loo_compare(loos[pair]))
    diff <- elpd[, pair[1]] - elpd[, pair[2]]
    expect_equal(min(got[, "elpd_diff"]), -abs(sum(diff)), tolerance = 1e-8)
    expect_equal(
      max(got[, "se_diff"]), sqrt(length(diff) * stats::var(diff)),
      tolerance = 1e-8
    )
  }
})

test_that("loo() of several fits compares them", {
  people <- people_data()
  a <- made_up_fit(people)
  b <- made_up_fit(people, brms::bf(mu ~ outcome), seed = 2)
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  both <- suppressWarnings(loo::loo(a, b))
  expect_s3_class(both, "loolist")
  expect_named(both$loos, c("a", "b"))
  apart <- list(a = quiet_loo(a), b = quiet_loo(b))
  expect_identical(both$loos$a$pointwise, apart$a$pointwise)
  expect_identical(
    unclass(both$diffs)[, "se_diff"],
    unclass(loo::loo_compare(apart))[, "se_diff"]
  )
  expect_output(print(both), "elpd_diff")
  expect_null(quiet_loo(a, b, compare = FALSE)$diffs)
  named <- quiet_loo(a, b, model_names = c("one", "two"))
  expect_named(named$loos, c("one", "two"))
})

test_that("loo_compare() warns when the people are not the same", {
  people <- people_data()
  other <- people[rev(seq_len(nrow(people))), ]
  first <- quiet_loo(made_up_fit(people))
  second <- quiet_loo(made_up_fit(other))
  expect_warning(loo::loo_compare(first, second), "yhash")
})

test_that("loo() takes new rows, with a value for each person", {
  people <- people_data()
  fit <- made_up_fit(people)
  rows <- fit$data[which(fit$data$n > 0)[c(4, 1, 3)], ]
  rows$n <- c(1, 2, 1)
  got <- quiet_loo(fit, newdata = rows)
  all <- quiet_loo(fit)
  at <- match(c(4, 1, 1, 3), .edt_fit_people(fit)$row)
  expect_equal(got$pointwise, all$pointwise[at, ], tolerance = 1e-8)
})

test_that("loo() keeps the importance weights of each person", {
  people <- people_data()
  fit <- made_up_fit(people)
  got <- quiet_loo(fit, save_psis = TRUE)
  ll <- by_dates(fit, people)
  want <- suppressWarnings(loo::loo(
    ll,
    r_eff = one_chain_eff(ll),
    save_psis = TRUE
  ))
  expect_equal(
    unname(stats::weights(got$psis_object)),
    unname(stats::weights(want$psis_object)),
    tolerance = 1e-8
  )
})

test_that("a loo object goes from people to rows and back", {
  fit <- made_up_fit(people_data(), brms::bf(mu ~ outcome))
  at <- .edt_fit_people(fit)
  by_person <- quiet_loo(fit)
  rows <- .edt_loo_rows(by_person, at)
  expect_identical(nrow(rows$pointwise), sum(fit$data$n > 0))
  expect_equal(.edt_expand_loo(rows, at), by_person, tolerance = 1e-12)
  other <- quiet_loo(made_up_fit(people_data()[-1, ]))
  expect_error(.edt_loo_rows(other, at), "not of this fit")
})

test_that("reloo() stops for identical people in one row", {
  fit <- made_up_fit(people_data())
  expect_error(brms::reloo(fit), "identical people")
})
