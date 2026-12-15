test_that(".edt_true_summary() keeps imputed dates by tobs", {
  # The unrecorded event happens by tobs = 10 in 60% of draws, but its
  # most common draw (day 11) is after tobs.
  true_ev <- cbind(
    recorded = rep(5, 10),
    unrecorded = c(rep(11, 4), 8, 8, 9, 9, 10, 10)
  )
  rt <- .edt_true_summary(true_ev, c(FALSE, TRUE), tobs = 10)
  expect_true(all(rt$estimate[2] <= 10, rt$upper[2] <= 10))
  expect_identical(rt$estimate[1], 5)
  retro <- .edt_true_summary(true_ev, c(FALSE, TRUE), tobs = Inf)
  expect_identical(retro$estimate[2], 10)
})

test_that(".edt_true_summary() estimates each date by its median", {
  # Skewed draws: the mode (8) sits away from the median (9).
  true_ev <- cbind(c(8, 8, 8, 9, 9, 10, 12, 14, 15))
  out <- .edt_true_summary(true_ev, FALSE, tobs = 20)
  expect_identical(out$estimate, 9)
  expect_identical(out$lower, 8)
  expect_identical(out$upper, 15)
})

test_that(".edt_true_summary() gives NA when an event never happens", {
  true_ev <- cbind(rep(12, 5))
  out <- .edt_true_summary(true_ev, TRUE, tobs = 10)
  expect_true(is.na(out$estimate))
  expect_true(is.na(out$lower))
})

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

test_that(".edt_row_summary() summarises the same samples as the draws", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 50))
  idx <- toy_index(50)
  tobs <- as.numeric(data$.obs_date)[1]
  expect_length(unique(data$.obs_date), 1L)
  withr::local_seed(3)
  summ <- .edt_date_rows(prep, data, function(s) {
    return(.edt_row_summary(s))
  })
  withr::local_seed(3)
  draws <- .edt_date_rows(prep, data, function(s) {
    return(.edt_row_draws(s, idx))
  })
  key <- paste(draws$.row, draws$event)
  key <- factor(key, levels = unique(key))
  expect_identical(levels(key), paste(summ$.row, summ$event))
  expect_equal(
    as.vector(tapply(draws$error, key, mean)), summ$p_error,
    tolerance = 1e-12
  )
  expect_equal(
    as.vector(tapply(as.numeric(draws$date) <= tobs, key, mean)),
    summ$p_happened,
    tolerance = 1e-12
  )
})

test_that("summarising the draws matches the streamed summary", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 50))
  idx <- toy_index(50)
  withr::local_seed(3)
  summ <- .edt_date_rows(prep, data, .edt_row_summary)
  withr::local_seed(3)
  draws <- .edt_date_rows(prep, data, function(s) {
    return(.edt_row_draws(s, idx))
  })
  out <- .edt_summarise_draws(draws, obs_date = as.Date(data$.obs_date[1]))
  expect_identical(out$.row, summ$.row)
  expect_identical(out$event, summ$event)
  expect_equal(out$p_error, summ$p_error, tolerance = 1e-12)
  expect_equal(out$p_happened, summ$p_happened, tolerance = 1e-12)
  expect_identical(out$estimate, summ$estimate)
  expect_identical(out$lower, summ$lower)
  expect_identical(out$upper, summ$upper)
})

test_that(".edt_row_summary() summarises one row's samples", {
  s <- list(
    row = 1L, id = 1L, pathway = "all", events = c("a", "b"),
    recorded = as.Date(c("2025-01-02", NA)),
    true = cbind(
      rep(as.numeric(as.Date("2025-01-02")), 4),
      as.numeric(as.Date("2025-01-02")) + c(1, 2, 2, 9)
    ),
    error = cbind(rep(FALSE, 4), rep(NA, 4)),
    tobs = as.numeric(as.Date("2025-01-05"))
  )
  out <- .edt_row_summary(s)
  expect_identical(out$p_error, c(0, NA))
  expect_identical(out$p_happened, c(1, 0.75))
  expect_identical(out$estimate, as.Date(c("2025-01-02", "2025-01-04")))
  expect_lte(as.numeric(out$upper[2]), as.numeric(as.Date("2025-01-05")))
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
  expect_true(all(is.na(ex$shape)))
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

test_that("every event has happened without an observation time", {
  s <- list(
    row = 1L, id = 1L, pathway = "all", events = c("a", "b"),
    recorded = as.Date(c("2025-01-02", NA)),
    true = cbind(c(5, 12, 12, 8), c(11, 11, 9, 9)) + 20000,
    error = cbind(rep(FALSE, 4), rep(NA, 4)), tobs = 20010
  )
  expect_identical(.edt_row_summary(s)$p_happened, c(0.5, 0.5))
  s$tobs <- Inf
  expect_identical(.edt_row_summary(s)$p_happened, c(1, 1))
})

mock_linelist <- function(data, n, seed) {
  idx <- toy_index(n)
  local_mocked_bindings(
    .edt_prepare = function(object, newdata, ndraws) {
      return(list(prep = mock_prep(data, toy_dpars(n = n)), index = idx))
    }
  )
  withr::local_seed(seed)
  imp <- epidisttree_linelist(NULL, data, m = n)
  withr::local_seed(seed)
  draws <- epidisttree_date_draws(NULL, data, ndraws = n)
  return(list(imp = imp, draws = draws))
}

test_that("the corrected dates and line lists are tibbles, as in epidist", {
  data <- pp_data()
  res <- mock_linelist(data, n = 5, seed = 1)
  expect_s3_class(res$imp, "tbl_df")
  expect_s3_class(res$draws, "tbl_df")
  local_mocked_bindings(
    .edt_prepare = function(object, newdata, ndraws) {
      prep <- mock_prep(data, toy_dpars(n = 5))
      return(list(prep = prep, index = toy_index(5)))
    }
  )
  expect_s3_class(
    epidisttree_linelist(NULL, data, m = 5, summary = "median"), "tbl_df"
  )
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

test_that("epidisttree_linelist() returns imputations that differ", {
  data <- pp_data()
  out <- mock_linelist(data, n = 20, seed = 4)$imp
  expect_identical(
    names(out)[1:6],
    c(".imputation", ".chain", ".iteration", ".draw", "id", "pathway")
  )
  expect_identical(out$.imputation, rep(1:20, each = nrow(data)))
  by_imp <- split(out[c("onset", "report", "hosp", "death")], out$.imputation)
  expect_gt(length(unique(by_imp)), 1L)
})

test_that("epidisttree_linelist() keeps each person's dates from one draw", {
  data <- pp_data()
  res <- mock_linelist(data, n = 20, seed = 5)
  long <- stats::reshape(
    res$imp[c(".draw", "id", "onset", "report", "hosp", "death")],
    direction = "long", idvar = c(".draw", "id"),
    varying = c("onset", "report", "hosp", "death"), v.names = "imputed",
    timevar = "event", times = c("onset", "report", "hosp", "death")
  )
  both <- merge(res$draws, long, by = c(".draw", "id", "event"))
  expect_identical(nrow(both), nrow(res$draws))
  happened <- !is.na(both$imputed)
  # The pivot may store the dates as doubles.
  expect_identical(
    as.numeric(both$imputed[happened]), as.numeric(both$date[happened])
  )
})

test_that("epidisttree_linelist() leaves events after obs_date as NA", {
  data <- pp_data()
  res <- mock_linelist(data, n = 50, seed = 6)
  later <- is.na(res$draws$recorded) &
    res$draws$date > as.Date("2025-01-10")
  expect_true(any(later))
  key <- paste(res$draws$.draw, res$draws$id)
  imp_key <- paste(res$imp$.draw, res$imp$id)
  for (e in unique(res$draws$event)) {
    sel <- res$draws$event == e
    imputed <- res$imp[[e]][match(key[sel], imp_key)]
    expect_identical(is.na(imputed), later[sel])
  }
})

test_that("epidisttree_linelist() warns when m exceeds the draws", {
  data <- pp_data()
  local_mocked_bindings(
    .edt_prepare = function(object, newdata, ndraws) {
      idx <- toy_index(5)
      return(list(prep = mock_prep(data, toy_dpars(n = 5)), index = idx))
    }
  )
  expect_warning(
    epidisttree_linelist(NULL, data, m = 8), "only 5 posterior draws"
  )
  out <- suppressWarnings(epidisttree_linelist(NULL, data, m = 8))
  expect_identical(max(out$.imputation), 5L)
})

test_that("epidisttree_linelist() warns on a single best guess", {
  data <- pp_data()
  local_mocked_bindings(
    .edt_prepare = function(object, newdata, ndraws) {
      idx <- toy_index(10)
      return(list(prep = mock_prep(data, toy_dpars(n = 10)), index = idx))
    }
  )
  expect_warning(
    epidisttree_linelist(NULL, data, summary = "median"),
    "understates the uncertainty"
  )
  out <- suppressWarnings(epidisttree_linelist(NULL, data, summary = "median"))
  expect_identical(nrow(out), nrow(data))
  # Each event's date, then its status.
  cols <- setdiff(names(out), c("id", "pathway"))
  events <- cols[c(TRUE, FALSE)]
  expect_setequal(events, c("onset", "report", "hosp", "death"))
  expect_identical(cols[c(FALSE, TRUE)], paste0(events, "_status"))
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
  expect_identical(
    names(formals(epidisttree_linelist))[1:2], c("object", "newdata")
  )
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
  out <- epidisttree_date_draws(list(data = data))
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
