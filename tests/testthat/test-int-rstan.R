skip_on_cran()
# Opt in: rstan compiles can break with header updates (stan-dev/rstan#1204).
skip_if_not(
  nzchar(Sys.getenv("EPIDISTTREE_TEST_RSTAN")), "rstan test is opt-in"
)
skip_if_not_installed("rstan")
# rstan compiles against these headers but does not install them.
skip_if_not_installed("BH")
skip_if_not_installed("RcppEigen")

# Draw `i` of `fit` as the named parameter list that `rstan::unconstrain_pars()`
# takes for the model of `template`. Empty parameters have no draws.
draw_pars <- function(fit, template, i) {
  draws <- rstan::extract(fit, permuted = FALSE)[i, 1, ]
  pars <- template@model_pars
  pars <- pars[pars != "lp__"]
  return(lapply(stats::setNames(pars, pars), function(p) {
    dims <- template@par_dims[[p]]
    if (length(dims) > 0 && prod(dims) == 0) {
      return(array(numeric(0), dim = dims))
    }
    vals <- unname(draws[grep(paste0("^", p, "(\\[|$)"), names(draws))])
    if (length(dims) == 0) {
      return(vals)
    }
    return(array(vals, dim = dims))
  }))
}

test_that("a fit with the default rstan backend runs", {
  data <- two_delay_data()
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), chains = 1, cores = 1,
    iter = 200, refresh = 0, seed = 1
  )))
  expect_identical(fit$backend, "rstan")
  expect_pcd_cpp(rstan_binary(fit$fit@stanmodel), label = "rstan model")
  expect_true(all(is.finite(brms::log_lik(fit))))

  skip_if_no_cmdstan()
  cfit <- suppressWarnings(suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1, rename = FALSE,
    # Keep the smooth's raw coefficients, which brms drops by default.
    save_pars = brms::save_pars(all = TRUE)
  )))
  # rstan's log density at cmdstanr's draws matches cmdstanr's `lp__`.
  lp <- rstan::extract(cfit$fit, pars = "lp__", permuted = FALSE)[, 1, 1]
  idx <- c(10, 50, 100)
  rstan_lp <- vapply(idx, function(i) {
    upars <- rstan::unconstrain_pars(fit$fit, draw_pars(cfit$fit, fit$fit, i))
    return(rstan::log_prob(fit$fit, upars))
  }, numeric(1))
  expect_equal(rstan_lp, unname(lp[idx]), tolerance = 1e-6)
})

test_that("moment matching leaves out one of the people in a row", {
  withr::local_seed(1)
  delays <- epidisttree_delays("a", "b", name = "ab")
  sim <- simulate_epidisttree(
    150, delays,
    mean = 2, sd = 1,
    start = as.Date("2025-01-01"), end = as.Date("2025-01-08"),
    max_delay = 10
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = Inf
  ))
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    data,
    chains = 1, cores = 1, iter = 1000, refresh = 0, seed = 1,
    save_pars = brms::save_pars(all = TRUE)
  )))
  rows <- fit$data[fit$data$n > 0, ]
  expect_gt(mean(rows$n), 2)
  expect_gt(sum(fit$data$n == 0), 0)
  by_person <- suppressWarnings(loo::loo(fit))
  # Every person is matched, whatever their Pareto k.
  matched <- suppressWarnings(
    loo::loo_moment_match(fit, by_person, k_threshold = -1)
  )
  expect_identical(as.integer(sum(fit$data$n)), nrow(data))
  expect_identical(nrow(by_person$pointwise), nrow(data))
  expect_identical(dim(matched$pointwise), dim(by_person$pointwise))
  expect_false(identical(matched$pointwise, by_person$pointwise))
  # With small Pareto k both are right, so they agree.
  expect_lt(max(loo::pareto_k_values(by_person)), 0.7)
  apart <- function(x) {
    return(x$pointwise[, "elpd_loo"] - by_person$pointwise[, "elpd_loo"])
  }
  expect_lt(max(abs(apart(matched))), 0.05)
  expect_lt(abs(sum(apart(matched))), 0.3)
  # They do not agree with the posterior of one person in each row.
  once <- fit
  once$data$n <- pmin(once$data$n, 1)
  wrong <- suppressWarnings(
    loo::loo_moment_match(once, by_person, k_threshold = -1)
  )
  expect_gt(abs(sum(apart(wrong))), 0.3)
})

test_that("a Weibull delay has a gradient at a very short lag", {
  # The probability of these lags is below 1e-16, where the gradient of
  # Stan's `weibull_lcdf()` is not a number with StanHeaders 2.32.
  delays <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("weibull")
  )
  linelist <- data.frame(onset = as.Date("2025-01-01") + 0:3)
  linelist$report <- linelist$onset + 2
  data <- suppressMessages(as_epidist_tree_latent_model(
    linelist, delays,
    obs_date = Inf, max_delay = 60
  ))
  spec <- .edt_dpar_spec(data)
  fixed <- spec$dpars %in% names(.edt_fixed(data))
  dp <- stats::setNames(ifelse(fixed, "0.1", "[0.1]'"), spec$dpars)
  dp[spec$delay[[1]]] <- c("[exp(log_mean)]'", "[exp(log_shape)]'")
  at <- toString(dp)
  code <- paste(
    edt_functions_code(data),
    "data { int what; real lag; }",
    "parameters { real log_mean; real log_shape; }",
    "model {",
    "  if (what == 1) {",
    "    target += epidisttree_latent_delay_place(",
    "      1, 1,", at, ", 0.5, lag, 60, 60, 0)[1];",
    "  } else if (what == 2) {",
    "    target += epidisttree_delay_lcdf_k(1, 1,", at, ", lag);",
    "  } else {",
    "    target += epidisttree_latent_quantile(1, 1,", at, ", lag, 0, 60);",
    "  }",
    "}",
    sep = "\n"
  )
  model <- rstan::stan_model(model_code = code)
  gradient <- function(what, lag, shape) {
    fit <- suppressWarnings(rstan::sampling(
      model,
      data = list(what = what, lag = lag), chains = 0
    ))
    out <- rstan::grad_log_prob(fit, log(c(5, shape)))
    return(c(attr(out, "log_prob"), out))
  }
  for (case in list(c(6, 1e-3), c(6, 1e-6), c(3, 1e-6), c(300, 40))) {
    shape <- case[1]
    lag <- case[2]
    label <- paste("shape", shape, "lag", lag)
    # The range starts at the lag, so nearly all of the delay is after it and
    # the lag placed is the median, or the maximum delay for the last case.
    if (lag < 1) {
      placed <- gradient(1L, lag, shape)
      median <- stats::qweibull(0.5, shape, 5 / gamma(1 + 1 / shape))
      expect_equal(placed[1:2], rep(median, 2), tolerance = 1e-6, label = label)
      expect_true(is.finite(placed[3]), label = label)
    }
    # The log of the probability is `lz`, or 0 once the probability is 1.
    scale <- function(shape) 5 / gamma(1 + 1 / shape)
    lz <- function(shape) shape * log(lag / scale(shape))
    slope <- (lz(shape * exp(1e-5)) - lz(shape * exp(-1e-5))) / 2e-5
    expect_equal(
      gradient(2L, lag, shape),
      if (lag < 1) c(lz(shape), -shape, slope) else c(0, 0, 0),
      tolerance = 1e-6, label = label
    )
  }
  # The lag at a log probability of -800, which rounds to 0 as a probability.
  found <- gradient(3L, -800, 60)
  exact <- 5 / gamma(1 + 1 / 60) * exp(-800 / 60)
  expect_equal(found[1:2], rep(exact, 2), tolerance = 1e-6)
  expect_true(is.finite(found[3]))
})
