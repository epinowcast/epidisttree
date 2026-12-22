pp_data <- function() {
  return(as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"),
    primary = "uniform"
  ))
}

test_that(".edt_delay_draws() returns long draws with epidist summaries", {
  data <- pp_data()
  dp <- toy_dpars(n = 3)
  prep <- mock_prep(data, dp)
  idx <- toy_index(3)
  out <- .edt_delay_draws(prep, data, idx, rows = 1:2)
  expect_s3_class(out, "epidisttree_delay_draws")
  expect_identical(nrow(out), 3L * 2L * 3L)
  expect_identical(
    names(out)[1:9],
    c(
      ".row", ".chain", ".iteration", ".draw", "delay", "from", "to",
      "delay_pathways", "family"
    )
  )
  expect_true(all(c("mu", "sigma", "shape", "mean", "sd") %in% names(out)))
  ln <- out[out$delay == "onset to report", ]
  expect_equal(ln$mean, rep(exp(0.8 + 0.5^2 / 2), 6), tolerance = 1e-12)
  expect_true(all(is.na(ln$shape)))
  gm <- out[out$delay == "onset to hosp", ]
  expect_equal(gm$mu, rep(2, 6), tolerance = 1e-12)
  expect_equal(gm$mean, rep(2, 6), tolerance = 1e-12)
  expect_equal(gm$sd, rep(2 / sqrt(2), 6), tolerance = 1e-12)
  wb <- out[out$delay == "hosp to death", ]
  expect_equal(wb$mean, rep(2.5, 6), tolerance = 1e-12)
})

test_that(".edt_delay_draws() puts the strata columns first", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 2))
  idx <- toy_index(2)
  strata <- data.frame(pathway = c("a", "b"), stringsAsFactors = FALSE)
  out <- .edt_delay_draws(prep, data, idx, rows = 1:2, strata = strata)
  expect_identical(
    names(out)[1:6],
    c("pathway", ".row", ".chain", ".iteration", ".draw", "delay")
  )
  expect_identical(out$pathway, strata$pathway[out$.row])
  expect_true("delay_pathways" %in% names(out))
  probs <- .edt_prob_draws(prep, data, idx, rows = 1:2, strata = strata)
  expect_named(
    probs,
    c(
      "pathway", ".row", ".chain", ".iteration", ".draw", "event", "perror",
      "pmiss"
    )
  )
  expect_identical(probs$pathway, strata$pathway[probs$.row])
})

test_that("the default newdata has one row per stratum, not per root day", {
  ll <- rbind(toy_linelist(), toy_linelist())
  ll$site <- rep(c("a", "b"), each = 3)
  delays <- toy_structure()$delays
  data <- as_epidist_tree_model(
    ll, delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"),
    primary = "curve"
  )
  fam <- epidist::epidist_family(data, delays_family(delays))
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1, perror ~ site))
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  object <- list(data = agg, formula = form)
  expect_identical(.edt_strata_vars(object), "site")
  nd <- .edt_default_newdata(object)
  expect_identical(nrow(nd), 2L)
  expect_identical(names(nd)[1], "site")
  expect_setequal(nd$site, c("a", "b"))
  expect_true(all(nd$n > 0))
  # An intercept-only model has a single stratum.
  form1 <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1))
  agg1 <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form1)
  )
  one <- list(data = agg1, formula = form1)
  expect_identical(.edt_strata_vars(one), character(0))
  expect_identical(nrow(.edt_default_newdata(one)), 1L)
})

test_that("the draws functions take `object` first, as epidist does", {
  expect_named(
    formals(epidisttree_delay_parameter_draws),
    names(formals(epidist::delay_parameter_draws))
  )
  expect_named(
    formals(epidisttree_delay_summary_draws),
    names(formals(epidist::delay_summary_draws))
  )
  expect_identical(names(formals(epidisttree_prob_draws))[1], "object")
})

test_that(".edt_delay_draws() gives parameters alone without summaries", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 3))
  out <- .edt_delay_draws(
    prep, data, toy_index(3),
    rows = 1:2, summarise = FALSE
  )
  expect_s3_class(out, c("epidisttree_delay_draws", "tbl_df"))
  expect_true(all(c("mu", "sigma", "shape") %in% names(out)))
  expect_false(any(c("mean", "sd") %in% names(out)))
})

test_that(".edt_delay_draws() passes the summary method to epidist", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 2))
  first <- function(out) {
    return(out$mean[out$delay == "onset to report"])
  }
  analytic <- .edt_delay_draws(
    prep, data, toy_index(2),
    rows = 1, method = "analytic"
  )
  withr::local_seed(1)
  sampled <- .edt_delay_draws(
    prep, data, toy_index(2),
    rows = 1, method = "sample", nsim = 50
  )
  expect_equal(first(analytic), rep(exp(0.8 + 0.5^2 / 2), 2), tolerance = 1e-12)
  # Fifty simulated delays give a mean near the analytic one, but not equal.
  expect_false(isTRUE(all.equal(first(sampled), first(analytic))))
  expect_equal(first(sampled), first(analytic), tolerance = 0.5)
})

test_that("delay draws keep their class through dplyr verbs", {
  skip_if_not_installed("dplyr")
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 2))
  out <- .edt_delay_draws(prep, data, toy_index(2), rows = 1:2)
  keeps <- function(x) {
    return(expect_s3_class(x, c("epidisttree_delay_draws", "tbl_df")))
  }
  keeps(dplyr::filter(out, delay == "onset to report"))
  keeps(dplyr::mutate(out, ratio = sd / mean))
  keeps(dplyr::select(out, -sd))
  keeps(dplyr::arrange(out, mean))
  keeps(dplyr::ungroup(dplyr::group_by(out, delay)))
  expect_s3_class(dplyr::group_by(out, delay), "epidisttree_delay_draws")
  keeps(out[out$.row == 1, ])
  renamed <- out
  names(renamed)[names(renamed) == "sd"] <- "sd2"
  keeps(renamed)
})

test_that("the default newdata takes the strata variables asked for", {
  ll <- rbind(toy_linelist(), toy_linelist())
  ll$site <- rep(c("a", "b"), each = 3)
  ll$ward <- rep(c("x", "y", "z"), 2)
  delays <- toy_structure()$delays
  data <- as_epidist_tree_model(
    ll, delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  fam <- epidist::epidist_family(data, delays_family(delays))
  form <- epidist::epidist_formula(
    data, fam, brms::bf(mu ~ site, perror ~ ward)
  )
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  object <- list(data = agg, formula = form)
  nd <- .edt_default_newdata(object, vars = "site")
  expect_identical(names(nd)[1], "site")
  expect_identical(nrow(nd), 2L)
})

test_that(".edt_delay_draws() adds quantiles through epidist", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 2))
  idx <- toy_index(2)
  out <- .edt_delay_draws(prep, data, idx, rows = 1, probs = 0.5)
  ln <- out[out$delay == "onset to report", ]
  expect_equal(ln$q50, rep(exp(0.8), 2), tolerance = 1e-12)
})

test_that(".edt_prob_draws() returns long draws of perror and pmiss", {
  data <- pp_data()
  dp <- toy_dpars(n = 3)
  prep <- mock_prep(data, dp)
  idx <- toy_index(3)
  out <- .edt_prob_draws(prep, data, idx, rows = 1:2)
  events <- attr(data, "structure")$events
  # One row per event even with no offsets, so the shape does not depend
  # on the formula. Shared values repeat on each event's row.
  expect_named(
    out,
    c(".row", ".chain", ".iteration", ".draw", "event", "perror", "pmiss")
  )
  expect_identical(nrow(out), 6L * length(events))
  expect_identical(unique(out$event), events)
  expect_equal(
    out$perror, rep(rep(dp$perror, 2), length(events)),
    tolerance = 1e-12
  )
  expect_equal(
    out$pmiss, rep(rep(dp$pmiss, 2), length(events)),
    tolerance = 1e-12
  )
})

test_that(".edt_prob_draws() returns the error family's parameters", {
  data <- pp_data()
  attr(data, "error") <- c("uniform", "laplace", "normal")
  dp <- toy_dpars(n = 3)
  dp$errorscale <- c(2, 3, 4)
  dp$errorsd <- c(1, 1.5, 2)
  dp$errorthetalaplace <- c(0, 1, -1)
  dp$errorthetanormal <- c(0.5, -0.5, 0)
  prep <- mock_prep(data, dp)
  idx <- toy_index(3)
  out <- .edt_prob_draws(prep, data, idx, rows = 1:2)
  expect_s3_class(out, "tbl_df")
  expect_named(out, c(
    ".row", ".chain", ".iteration", ".draw", "event", "perror", "pmiss",
    "errorscale", "errorsd", "errorthetauniform", "errorthetalaplace",
    "errorthetanormal"
  ))
  # Check the first event's rows. The values repeat on every event.
  out <- out[out$event == out$event[1], ]
  expect_equal(out$errorscale, rep(dp$errorscale, 2), tolerance = 1e-12)
  expect_equal(out$errorsd, rep(dp$errorsd, 2), tolerance = 1e-12)
  # The mixing weights are probabilities, from a softmax with the first
  # family as reference.
  eta <- cbind(0, dp$errorthetalaplace, dp$errorthetanormal)
  theta <- exp(eta) / rowSums(exp(eta))
  expect_equal(out$errorthetauniform, rep(theta[, 1], 2), tolerance = 1e-12)
  expect_equal(out$errorthetalaplace, rep(theta[, 2], 2), tolerance = 1e-12)
  expect_equal(out$errorthetanormal, rep(theta[, 3], 2), tolerance = 1e-12)
  # A single kernel has its scale and no mixing weights.
  attr(data, "error") <- "laplace"
  one <- .edt_prob_draws(
    mock_prep(data, dp[setdiff(names(dp), c(
      "errorsd", "errorthetalaplace",
      "errorthetanormal"
    ))]), data, idx,
    rows = 1:2
  )
  expect_named(one, c(
    ".row", ".chain", ".iteration", ".draw", "event", "perror", "pmiss",
    "errorscale"
  ))
})

test_that(".edt_row_draws() gives long draws of every date of every row", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 4))
  idx <- toy_index(4, nchains = 2)
  withr::local_seed(1)
  out <- .edt_date_rows(prep, data, function(s) {
    return(.edt_row_draws(s, idx))
  })
  expect_true(all(c(
    ".row", "id", "pathway", "event", ".chain", ".iteration", ".draw",
    "recorded", "date", "error"
  ) %in% names(out)))
  n_ev <- sum(attr(data, "structure")$active[data$edt_pathway, ])
  expect_identical(nrow(out), 4L * n_ev)
  expect_s3_class(out$date, "Date")
  expect_type(out$error, "logical")
  expect_true(all(is.na(out$error[is.na(out$recorded)])))
  expect_false(anyNA(out$error[!is.na(out$recorded)]))
  expect_identical(sort(unique(out$.chain)), 1:2)
})

exp_gg_data <- function() {
  delays <- with_families(
    epidisttree_delays(
      from = c("onset", "onset", "hosp"),
      to = c("report", "hosp", "death"),
      name = c("a", "oh", "hd")
    ),
    epidisttree_family("lognormal", oh = "exponential", hd = "gengamma")
  )
  return(as_epidist_tree_model(
    toy_linelist(), delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  ))
}

test_that(".edt_delay_draws() summarises exponential and gengamma delays", {
  skip_if_not_installed("flexsurv")
  data <- exp_gg_data()
  dp <- list(
    mu = rep(0.8, 2), sigma = rep(0.5, 2), muoh = rep(3, 2),
    muhd = rep(1.5, 2), sigmahd = rep(0.4, 2), Qhd = rep(0.8, 2),
    perror = rep(0.1, 2), pmiss = rep(0.2, 2)
  )
  prep <- mock_prep(data, dp)
  idx <- toy_index(2)
  out <- .edt_delay_draws(prep, data, idx, rows = 1, probs = 0.5)
  ex <- out[out$delay == "onset to hosp", ]
  expect_equal(ex$mean, c(3, 3), tolerance = 1e-12)
  expect_equal(ex$sd, c(3, 3), tolerance = 1e-12)
  expect_equal(ex$q50, rep(3 * log(2), 2), tolerance = 1e-10)
  expect_false("shape" %in% names(out))
  gg <- out[out$delay == "hosp to death", ]
  dens <- function(x) {
    return(flexsurv::dgengamma(x, mu = 1.5, sigma = 0.4, Q = 0.8))
  }
  m1 <- stats::integrate(function(x) x * dens(x), 0, Inf)$value
  m2 <- stats::integrate(function(x) x^2 * dens(x), 0, Inf)$value
  expect_equal(gg$mean, rep(m1, 2), tolerance = 1e-6)
  expect_equal(gg$sd, rep(sqrt(m2 - m1^2), 2), tolerance = 1e-6)
  expect_equal(gg$Q, c(0.8, 0.8), tolerance = 1e-12)
})

mock_date_draws <- function(data, n, seed) {
  local_mocked_bindings(
    .edt_prepare = function(object, newdata, ndraws) {
      prep <- mock_prep(data, toy_dpars(n = n))
      return(list(prep = prep, index = toy_index(n)))
    }
  )
  withr::local_seed(seed)
  fit <- list(data = data, formula = brms::bf(y ~ 1))
  return(epidisttree_date_draws(fit, data, ndraws = n))
}

test_that("the date draws are a tibble", {
  out <- mock_date_draws(pp_data(), n = 5, seed = 1)
  expect_s3_class(out, "tbl_df")
})

test_that("each draw holds one date per event of every person", {
  data <- pp_data()
  out <- mock_date_draws(data, n = 20, seed = 4)
  per <- table(out$.draw, out$id)
  expect_identical(dim(per), c(20L, nrow(data)))
  expect_true(all(per == per[1, 1]))
  # The draws of a person differ, so each draw is a different line list.
  by_draw <- split(out$date, out$.draw)
  expect_gt(length(unique(by_draw)), 1L)
})

test_that("each draw pivots to an imputed line list", {
  data <- pp_data()
  out <- mock_date_draws(data, n = 10, seed = 5)
  wide <- tidyr::pivot_wider(
    out[c(".draw", "id", "event", "date")],
    names_from = "event", values_from = "date"
  )
  expect_identical(nrow(wide), 10L * nrow(data))
  expect_true(all(c("onset", "report", "hosp", "death") %in% names(wide)))
})

test_that("unrecorded events can fall after obs_date in the draws", {
  out <- mock_date_draws(pp_data(), n = 50, seed = 6)
  later <- is.na(out$recorded) & out$date > as.Date("2025-01-10")
  expect_true(any(later))
  # Recorded events are never after the observation time.
  expect_true(all(
    out$recorded[!is.na(out$recorded)] <= as.Date("2025-01-10")
  ))
})

test_that("the probability and root curve draws are tibbles", {
  data <- pp_data()
  local_mocked_bindings(
    .edt_fit_data = function(object) {
      attr(data, "primary") <- "curve"
      return(data)
    },
    .edt_prepare = function(object, newdata, ndraws) {
      prep <- mock_prep(data, toy_dpars(n = 5))
      return(list(prep = prep, index = toy_index(5)))
    },
    .edt_strata_cols = function(object, newdata) {
      return(NULL)
    },
    .edt_row_pars = function(prep, i, cache) {
      return(list(lroot = matrix(0, 5, 3)))
    }
  )
  expect_s3_class(
    epidisttree_prob_draws(NULL, newdata = data[1:2, ]), "tbl_df"
  )
  root <- epidisttree_root_draws(list(data = data))
  expect_s3_class(root, "tbl_df")
  expect_identical(nrow(root), 5L * 3L)
})

test_that("epidist reads the first delay's family from a fit's family", {
  data <- exp_gg_data()
  fam <- epidist::epidist_family(data, delays_family(attr(data, "delays")))
  expect_s3_class(fam, "epidisttree_family")
  expect_identical(
    epidist::epidist_delay_family(fam),
    list(name = "lognormal", dpars = c("mu", "sigma"))
  )
})

test_that("the post-processing functions share epidist's signature", {
  fns <- list(
    epidisttree_prob_draws, epidisttree_predicted_draws,
    epidisttree_date_draws
  )
  for (f in fns) {
    args <- formals(f)
    expect_identical(names(args)[1:3], c("object", "newdata", "ndraws"))
    expect_null(args$newdata)
    expect_null(args$ndraws)
    expect_true("..." %in% names(args))
  }
  expect_true("..." %in% names(formals(epidisttree_root_draws)))
})

test_that("add_epidisttree_delay_parameter_draws() takes newdata first", {
  expect_named(
    formals(add_epidisttree_delay_parameter_draws),
    names(formals(epidist::add_delay_parameter_draws))
  )
  local_mocked_bindings(
    epidisttree_delay_parameter_draws = function(object, newdata = NULL, ...) {
      return(list(object = object, newdata = newdata, dots = list(...)))
    }
  )
  out <- add_epidisttree_delay_parameter_draws("rows", "fit", ndraws = 2)
  expect_identical(
    out, list(object = "fit", newdata = "rows", dots = list(ndraws = 2))
  )
})

test_that("date draws put the draw index after .row, then the individual", {
  s <- list(
    row = 1L, id = 7L, pathway = "all", events = c("a", "b"),
    recorded = as.Date(c("2025-01-02", NA)),
    true = cbind(c(5, 12), c(11, 11)) + 20000,
    error = cbind(c(FALSE, TRUE), c(NA, NA)), tobs = 20010
  )
  out <- .edt_row_draws(s, toy_index(2))
  expect_named(out, c(
    ".row", ".chain", ".iteration", ".draw", "id", "pathway", "event",
    "recorded", "date", "error"
  ))
  expect_identical(unique(out$id), 7L)
})

test_that("the date functions default to the fitted rows, one per person", {
  data <- pp_data()
  data$n <- c(1, 2, 1)
  local_mocked_bindings(
    .edt_fit_data = function(object) {
      return(data)
    },
    .edt_prepare = function(object, newdata, ndraws = NULL, ...) {
      return(list(
        prep = mock_prep(newdata, toy_dpars(n = 3)), index = toy_index(3)
      ))
    }
  )
  withr::local_seed(3)
  out <- epidisttree_date_draws(
    list(data = data, formula = brms::bf(y ~ 1))
  )
  expect_length(unique(out$id), 4L)
  expect_setequal(unique(out$.row), 1:4)
})

test_that("post-processing warns when the posterior outgrows the reach", {
  data <- pp_data()
  attr(data, "error") <- c("uniform", "laplace")
  dp <- toy_dpars(n = 3)
  dp$errorthetalaplace <- c(0, 0, 0)
  # The default prior gives a reach of 27 days, which covers a scale of 3
  # days but not one of 20.
  dp$errorscale <- c(2, 3, 3)
  expect_no_warning(.edt_check_reach(mock_prep(data, dp)))
  dp$errorscale <- c(3, 20, 20)
  expect_warning(.edt_check_reach(mock_prep(data, dp)), "reach")
})

test_that("post-processing warns when a normal kernel outgrows the reach", {
  data <- pp_data()
  attr(data, "error") <- c("uniform", "normal")
  dp <- toy_dpars(n = 3)
  dp$errorthetanormal <- c(0, 0, 0)
  # The default prior gives a reach of 18 days, which covers a standard
  # deviation of 3 days but not one of 20.
  dp$errorsd <- c(2, 3, 3)
  expect_no_warning(.edt_check_reach(mock_prep(data, dp)))
  dp$errorsd <- c(3, 20, 20)
  expect_warning(.edt_check_reach(mock_prep(data, dp)), "errorsd")
})

test_that("post-processing warns when a delay has mass beyond its maximum", {
  data <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = c(a = 6L, oh = 60L, hd = 60L),
    obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  dp <- toy_dpars(n = 3)
  # The first delay is cut at 6 days. A lognormal with a mean log of 0 and
  # a standard deviation of 0.5 has 0.02% of its mass beyond it, one with a
  # mean log of 2 has most.
  dp$mu <- rep(0, 3)
  expect_no_warning(.edt_check_delay_tail(mock_prep(data, dp)))
  dp$mu <- c(0, 2, 2)
  expect_warning(
    .edt_check_delay_tail(mock_prep(data, dp)), "\"a\" delay.*max_delay.*in row"
  )
})
