# `loo()` and `waic()` of a fit have one value for each person, in the order
# of the line list, whatever the model does with its rows.

skip_if_not_installed("loo")
skip_if_not_installed("rstan")

quiet_loo <- function(fit, ...) {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  return(suppressWarnings(suppressMessages(loo::loo(fit, ...))))
}

quiet_loo_weights <- function(...) {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  return(suppressWarnings(suppressMessages(loo::loo_model_weights(...))))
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
    both$diffs[, "se_diff"],
    loo::loo_compare(apart)[, "se_diff"]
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
test_that("a criterion kept with a fit has one value for each person", {
  people <- people_data()
  fit <- made_up_fit(people)
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  kept <- suppressWarnings(brms::add_criterion(fit, c("loo", "waic")))
  for (what in c("loo", "waic")) {
    fresh <- suppressWarnings(getExportedValue("loo", what)(fit))
    again <- suppressWarnings(getExportedValue("loo", what)(kept))
    expect_identical(nrow(again$pointwise), nrow(people), label = what)
    expect_equal(again$pointwise, fresh$pointwise, label = what)
    expect_equal(again$estimates, fresh$estimates, label = what)
    # A criterion with a value for each row is not used.
    kept$criteria[[what]]$pointwise <- fresh$pointwise[-1, ]
    attr(kept$criteria[[what]], "yhash") <- "rows"
    again <- suppressWarnings(getExportedValue("loo", what)(kept))
    expect_equal(again$pointwise, fresh$pointwise, label = what)
  }
})

test_that("a new formula keeps the order of the line list", {
  people <- people_data()
  people$grp <- rep_len(c("b", "a", "c"), nrow(people))
  fit <- made_up_fit(people, brms::bf(mu ~ grp))
  args <- epidist::epidist_fit_args(
    structure(fit$data, class = c("epidist_tree_model", "data.frame")),
    list(formula. = mu ~ 1),
    family = fit$family, formula = fit$formula
  )
  got <- args$formula.$family$edt_store$people
  before <- .edt_fit_people(fit)
  expect_identical(got$hash, before$hash)
  # Each person is on a row with their own dates.
  cols <- grep("^edt_([du][0-9]|tobs|tref)", names(people), value = TRUE)
  after <- as.data.frame(args$newdata)
  after <- after[after$n > 0, ][got$row, cols]
  first <- as.data.frame(people)[cols]
  expect_equal(after, first, ignore_attr = TRUE)
  # The fit keeps its own rows.
  expect_identical(.edt_fit_people(fit), before)
})

test_that("model weights pair each person's values", {
  people <- people_data()
  a <- made_up_fit(people)
  b <- made_up_fit(people, brms::bf(mu ~ outcome), seed = 2)
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  elpd <- cbind(
    quiet_loo(a)$pointwise[, "elpd_loo"], quiet_loo(b)$pointwise[, "elpd_loo"]
  )
  want <- as.numeric(loo::stacking_weights(elpd))
  got <- suppressWarnings(loo::loo_model_weights(a, b))
  expect_named(got, c("a", "b"))
  expect_equal(as.numeric(got), want, tolerance = 1e-6)
  got <- suppressWarnings(brms::model_weights(a, b))
  expect_named(got, c("a", "b"))
  expect_equal(as.numeric(got), want, tolerance = 1e-6)
  got <- suppressWarnings(
    loo::loo_model_weights(a, b, method = "pseudobma", BB = FALSE)
  )
  want <- as.numeric(loo::pseudobma_weights(elpd, BB = FALSE))
  expect_equal(as.numeric(got), want, tolerance = 1e-6)
  aic <- suppressWarnings(brms::model_weights(a, b, weights = "loo"))
  expect_equal(as.numeric(aic), want, tolerance = 1e-6)
  other <- made_up_fit(people[rev(seq_len(nrow(people))), ])
  expect_error(quiet_loo_weights(a, other), "same people")
})

test_that("moment matching has the fit's own posterior and one person's data", {
  people <- people_data()
  fits <- list(
    merged = made_up_fit(people),
    pathway = made_up_fit(people, brms::bf(mu ~ outcome)),
    curve = made_up_fit(people_data("curve")),
    latent = made_up_fit(latent_people(people))
  )
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  asked <- new.env()
  local_mocked_bindings(.edt_brms_method = function(what) {
    if (what != "loo_moment_match") {
      return(utils::getS3method(what, "brmsfit", envir = asNamespace("brms")))
    }
    return(function(x, loo, newdata, check, k_threshold, ...) {
      asked$x <- x
      asked$k_threshold <- k_threshold
      asked$ll <- vapply(seq_len(nrow(newdata)), function(i) {
        return(as.vector(
          brms::log_lik(x, newdata = newdata[i, , drop = FALSE])
        ))
      }, numeric(brms::ndraws(x)))
      loo$pointwise[, "elpd_loo"] <- seq_len(nrow(newdata))
      return(loo)
    })
  })
  for (name in names(fits)) {
    fit <- fits[[name]]
    used <- if (name == "curve") people_data("curve") else people
    at <- .edt_fit_people(fit)$row
    got <- suppressWarnings(loo::loo_moment_match(fit))
    # The posterior is that of everyone.
    expect_identical(asked$x$data, fit$data, label = name)
    expect_equal(
      asked$ll[, at], by_dates(fit, used),
      tolerance = 1e-8, label = name
    )
    expect_equal(unname(got$pointwise[, "elpd_loo"]), at, label = name)
    expect_equal(got$estimates["elpd_loo", 1], sum(at), label = name)
  }
  # `loo()` takes the same route.
  got <- suppressWarnings(loo::loo(
    fits$merged,
    moment_match = TRUE, k_threshold = 0.5
  ))
  expect_identical(asked$x$data, fits$merged$data)
  expect_identical(asked$k_threshold, 0.5)
  at <- .edt_fit_people(fits$merged)$row
  expect_identical(unname(got$pointwise[, "elpd_loo"]), as.numeric(at))
  # A loo object of other people is refused.
  other <- quiet_loo(made_up_fit(people[-1, ]))
  expect_error(loo::loo_moment_match(fits$merged, other), "not of this fit")
})

# A fit of the marginal model of epidist, whose fits have the same class.
epidist_marginal_fit <- function(seed = 1) {
  withr::local_seed(3)
  n <- 30
  onset <- as.Date("2025-01-01") + sample(0:20, n, TRUE)
  linelist <- data.frame(
    onset = onset, report = onset + sample.int(9, n, TRUE),
    end = as.Date("2025-02-10")
  )
  model <- suppressMessages(epidist::as_epidist_marginal_model(
    epidist::as_epidist_linelist_data(
      linelist,
      pdate_lwr = "onset", sdate_lwr = "report", obs_date = "end"
    )
  ))
  return(made_up_fit(model, seed = seed))
}

test_that("loo(), waic() and weights of another epidist model are of brms", {
  fits <- list(epidist_marginal_fit(1), epidist_marginal_fit(2))
  plain <- lapply(fits, function(fit) {
    class(fit) <- setdiff(class(fit), "epidist_fit")
    return(fit)
  })
  expect_false(identical(class(fits[[1]]), class(plain[[1]])))
  each <- list(loo = loo::loo, waic = loo::waic)
  for (name in names(each)) {
    got <- suppressWarnings(each[[name]](fits[[1]], model_names = "one"))
    want <- suppressWarnings(each[[name]](plain[[1]], model_names = "one"))
    expect_identical(got$pointwise, want$pointwise, label = name)
    got <- suppressWarnings(
      each[[name]](fits[[1]], fits[[2]], model_names = c("one", "two"))
    )
    want <- suppressWarnings(
      each[[name]](plain[[1]], plain[[2]], model_names = c("one", "two"))
    )
    expect_identical(got$diffs, want$diffs, label = name)
  }
  weigh <- function(x) {
    return(suppressWarnings(
      loo::loo_model_weights(x[[1]], x[[2]], model_names = c("one", "two"))
    ))
  }
  expect_identical(weigh(fits), weigh(plain))
})

test_that("a fit of another epidist model goes on to the next method", {
  fit <- epidist_marginal_fit()
  class(fit) <- c("epidist_fit", "next_fit", "brmsfit")
  asked <- function(x, ...) {
    return(list(class = class(x), given = list(...)))
  }
  # Methods defined here are found from here.
  loo.next_fit <- asked
  waic.next_fit <- asked
  kfold.next_fit <- asked
  reloo.next_fit <- asked
  loo_moment_match.next_fit <- asked
  loo_model_weights.next_fit <- asked
  a <- list(class = class(fit), given = list(k_threshold = 0.5, extra = 1))
  loo <- loo::loo
  waic <- loo::waic
  kfold <- loo::kfold
  reloo <- brms::reloo
  loo_moment_match <- loo::loo_moment_match
  loo_model_weights <- loo::loo_model_weights
  expect_identical(loo(fit, k_threshold = 0.5, extra = 1), a)
  expect_identical(waic(fit, k_threshold = 0.5, extra = 1), a)
  expect_identical(reloo(fit, k_threshold = 0.5, extra = 1), a)
  expect_identical(loo_moment_match(fit, k_threshold = 0.5, extra = 1), a)
  expect_identical(loo_model_weights(fit, k_threshold = 0.5, extra = 1), a)
  a$given <- list(K = 5, group = "age")
  expect_identical(kfold(fit, K = 5, group = "age"), a)
})

test_that("loo() and waic() give brms a name for the fit in its warnings", {
  fit <- made_up_fit(people_data())
  asked <- new.env()
  brms_method <- .edt_brms_method
  local_mocked_bindings(.edt_brms_method = function(what) {
    return(function(x, ...) {
      asked$names <- c(asked$names, deparse(substitute(x)))
      return(brms_method(what)(x, ...))
    })
  })
  quiet_loo(fit)
  withr::with_options(
    list(epidisttree.stan_log_lik = FALSE),
    suppressWarnings(suppressMessages(loo::waic(fit)))
  )
  expect_identical(asked$names, c("fit", "fit"))
})
