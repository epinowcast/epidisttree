skip_on_cran()
skip_if_no_cmdstan()

test_that("a fitted root curve per site is the curve brms predicts", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  observed <- sim$observed
  observed$site <- rep_len(c("a", "b", "c"), nrow(observed))
  data <- suppressMessages(as_epidist_tree_model(
    observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 20
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(
      mu ~ 1, lroot ~ s(root_day, by = site, k = 3) + (1 | site)
    ),
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 60, refresh = 0, seed = 1, sig_figs = 18
  )))
  draws <- posterior::as_draws_matrix(fit$fit)
  prep <- brms::prepare_predictions(fit)
  W <- attr(data, "edt_W")
  curves <- fit$data$edt_curve
  expect_identical(sort(unique(curves)), 1:3)
  for (c in 1:3) {
    i <- which(curves == c & fit$data$n > 0)[1]
    expected <- .edt_root_curve(prep, i = i)
    stan <- draws[, sprintf("edt_lq[%d,%d]", seq_len(W), c), drop = FALSE]
    stan <- matrix(as.numeric(stan), nrow(stan))
    expect_equal(stan, unname(expected),
      tolerance = 1e-10, label = paste("curve", c)
    )
  }
})

test_that("a fit with the default root curve gives draws for its data rows", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 40
  ))
  expect_identical(attr(data, "primary"), "curve")
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 100, refresh = 0, seed = 1
  )))
  n_rows <- sum(fit$data$n > 0)
  # The rows that hold the days of the root window have no delays to draw.
  draws <- epidisttree_delay_parameter_draws(fit)
  expect_length(unique(draws$.row), n_rows)
  expected_rows <- as.integer(n_rows * brms::ndraws(fit) * nrow(delays))
  expect_identical(nrow(draws), expected_rows)
  # They are not observations, so log_lik, loo and pp_check leave them out.
  ll <- brms::log_lik(fit)
  expect_identical(ncol(ll), n_rows)
  expect_true(all(is.finite(ll)))
  expect_identical(ncol(brms::posterior_predict(fit, ndraws = 5)), n_rows)
  # A window row's log-likelihood is the same in every draw, which gives it
  # an infinite Pareto k.
  loo_fit <- suppressWarnings(brms::loo(fit))
  # It has a value for each person, as a row can hold several.
  expect_identical(nrow(loo_fit$pointwise), as.integer(sum(fit$data$n)))
  expect_true(all(is.finite(loo::pareto_k_values(loo_fit))))
  # The days of the window stay in each refit.
  cv <- suppressWarnings(suppressMessages(brms::kfold(
    fit,
    K = 2, refresh = 0, save_fits = TRUE
  )))
  expect_identical(dim(cv$pointwise), c(as.integer(sum(fit$data$n)), 3L))
  expect_true(all(is.finite(cv$pointwise)))
  refit <- brms::standata(cv$fits[[1, "fit"]])
  whole <- brms::standata(fit)
  expect_identical(ncol(whole$Xs_lroot), 3L)
  expect_identical(refit$Xs_lroot, whole$Xs_lroot)
  expect_lt(sum(refit$vreal1), sum(whole$vreal1))
  p <- brms::pp_check(fit, type = "bars", ndraws = 5)
  expect_s3_class(p, "ggplot")
  expect_identical(sum(p$data$y_obs), n_rows)
})

test_that("fitted root curves of other brms terms match brms's", {
  withr::local_seed(3)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 20
  ))
  W <- attr(data, "edt_W")
  terms <- list(
    lroot ~ gp(root_day, k = 5),
    lroot ~ t2(root_day, k = 4),
    lroot ~ poly(root_day, 2)
  )
  for (lroot in terms) {
    fit <- suppressMessages(suppressWarnings(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1, lroot), family = brms::lognormal(),
      backend = "cmdstanr", chains = 1, iter = 20, refresh = 0, seed = 1,
      sig_figs = 18
    )))
    draws <- posterior::as_draws_matrix(fit$fit)
    prep <- brms::prepare_predictions(fit)
    i <- which(fit$data$n > 0)[1]
    stan <- draws[, sprintf("edt_lq[%d,1]", seq_len(W)), drop = FALSE]
    stan <- matrix(as.numeric(stan), nrow(stan))
    expect_equal(stan, unname(.edt_root_curve(prep, i = i)),
      tolerance = 1e-10, label = deparse(lroot)
    )
  }
})

test_that("a fitted non-linear root curve is the curve brms predicts", {
  withr::local_seed(4)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  observed <- sim$observed
  observed$site <- rep_len(c("a", "b"), nrow(observed))
  # `size` is also used by a delay, so brms computes it for every row.
  formula <- brms::bf(
    mu ~ 1, brms::nlf(lroot ~ slope * day + size),
    brms::nlf(day ~ root_day * exp(size)), brms::nlf(sigma ~ size),
    slope ~ site + (1 | site), size ~ 1
  )
  prior <- brms::set_prior("normal(0, 0.1)", nlpar = "slope") +
    brms::set_prior("normal(0, 0.1)", nlpar = "size")
  for (as_model in list(as_epidist_tree_model, as_epidist_tree_latent_model)) {
    data <- suppressMessages(as_model(
      observed, delays,
      obs_date = as.Date("2025-02-20"), max_delay = 20
    ))
    fit <- suppressMessages(suppressWarnings(epidist::epidist(
      data,
      formula = formula, family = brms::lognormal(), prior = prior,
      backend = "cmdstanr", chains = 1, iter = 20, refresh = 0, seed = 1,
      init = 0.1, sig_figs = 18
    )))
    draws <- posterior::as_draws_matrix(fit$fit)
    prep <- brms::prepare_predictions(fit)
    W <- attr(data, "edt_W")
    for (c in 1:2) {
      i <- which(fit$data$edt_curve == c & fit$data$n > 0)[1]
      stan <- draws[, sprintf("edt_lq[%d,%d]", seq_len(W), c), drop = FALSE]
      stan <- matrix(as.numeric(stan), nrow(stan))
      expect_equal(stan, unname(.edt_root_curve(prep, i = i)),
        tolerance = 1e-10, label = paste("curve", c)
      )
    }
    roots <- epidisttree_root_draws(fit, ndraws = 2)
    expect_identical(sort(unique(roots$site)), c("a", "b"))
    expect_true(all(is.finite(brms::log_lik(fit))))
  }
})

test_that("a fitted Gaussian process per group is the curve brms predicts", {
  withr::local_seed(5)
  delays <- epidisttree_delays("onset", "report")
  sim <- simulate_epidisttree(
    45, delays,
    mean = 3, sd = 2,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    obs_date = as.Date("2025-01-25")
  )
  observed <- sim$observed
  # Groups of different sizes, whose rows are not together.
  observed$site <- rep_len(c("a", "b", "c", "a", "a"), nrow(observed))
  # An exact process with a long length scale has a nearly singular covariance
  # matrix, whose Cholesky factor in Stan and in R differs by rounding. These
  # are short, and differ by group.
  short <- brms::set_prior(
    paste0("constant(", c(0.03, 0.04, 0.05), ")"),
    class = "lscale", coef = paste0("gproot_daysite", c("a", "b", "c")),
    dpar = "lroot"
  )
  curves <- list(
    lroot ~ gp(root_day, by = site, k = 5),
    lroot ~ gp(root_day, by = site),
    lroot ~ site * root_day + gp(root_day, by = site, k = 5, gr = FALSE)
  )
  for (as_model in list(as_epidist_tree_model, as_epidist_tree_latent_model)) {
    data <- suppressMessages(as_model(
      observed, delays,
      obs_date = as.Date("2025-01-25"), max_delay = 15
    ))
    W <- attr(data, "edt_W")
    for (lroot in curves) {
      fit <- suppressMessages(suppressWarnings(epidist::epidist(
        data,
        formula = brms::bf(mu ~ 1, lroot), family = brms::lognormal(),
        prior = short,
        backend = "cmdstanr", chains = 1, iter = 20, refresh = 0, seed = 1,
        init = 0.1, sig_figs = 18
      )))
      draws <- posterior::as_draws_matrix(fit$fit)
      prep <- brms::prepare_predictions(fit)
      expect_identical(sort(unique(fit$data$edt_curve)), 1:3)
      for (c in 1:3) {
        i <- which(fit$data$edt_curve == c & fit$data$n > 0)[1]
        stan <- draws[, sprintf("edt_lq[%d,%d]", seq_len(W), c), drop = FALSE]
        stan <- matrix(as.numeric(stan), nrow(stan))
        expect_equal(stan, unname(.edt_root_curve(prep, i = i)),
          tolerance = 1e-10, label = paste(deparse1(lroot), "curve", c)
        )
      }
    }
  }
})
