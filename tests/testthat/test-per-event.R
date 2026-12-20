# Per-event error and missingness: each event's offset to the shared
# probability on the logit scale, fixed at 0 unless the formula names it.

per_event_data <- function(...) {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", NA)),
    report = as.Date(c("2025-01-03", "2025-01-06", "2025-01-05")),
    hosp = as.Date(c(NA, "2025-01-05", "2025-01-07"))
  )
  return(suppressMessages(as_epidist_tree_model(
    ll, delays,
    primary = "uniform", max_delay = 6, ...
  )))
}

per_event_prep <- function(data, formula) {
  fam <- epidist::epidist_family(data, brms::lognormal())
  f <- epidist::epidist_formula(data, fam, formula)
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, f)
  )
  return(list(
    formula = f, data = agg,
    prior = epidist::epidist_prior(agg, fam, f, NULL)
  ))
}

test_that("offsets are fixed at zero unless the formula names them", {
  data <- per_event_data()
  events <- attr(data, "structure")$events
  offsets <- unlist(.edt_offset_dpars(events), use.names = FALSE)
  off <- per_event_prep(data, mu ~ 1)
  expect_identical(
    off$formula$pfix[offsets], stats::setNames(as.list(rep(0, 6)), offsets)
  )
  expect_false(any(offsets %in% off$prior$dpar))
  expect_true(all(c("perror", "pmiss") %in% off$prior$dpar))
  expect_identical(
    attr(off$data, "edt_fixed")[offsets], off$formula$pfix[offsets]
  )

  on <- per_event_prep(
    data, brms::bf(mu ~ 1, perrorhosp ~ 1, pmissonset ~ 1)
  )
  expect_null(on$formula$pfix$perrorhosp)
  expect_null(on$formula$pfix$pmissonset)
  expect_identical(on$formula$pfix$perroronset, 0)
  pick <- function(dp) {
    return(on$prior$prior[
      on$prior$dpar == dp & on$prior$class == "Intercept"
    ])
  }
  expect_identical(pick("perrorhosp"), "normal(0, 1)")
  expect_identical(pick("pmissonset"), "normal(0, 1)")
  expect_false("perroronset" %in% on$prior$dpar)
  # A value given in the formula is kept.
  set <- per_event_prep(data, brms::bf(mu ~ 1, perrorhosp = 0.5))
  expect_identical(set$formula$pfix$perrorhosp, 0.5)
})

test_that("parameters are fixed unless a formula frees them", {
  fixed <- list(
    a = list(value = 0, freed_by = "a"),
    b = list(value = 3, freed_by = c("a", "b"))
  )
  pfix <- function(...) {
    return(.edt_fix_dpars(brms::bf(mu ~ 1, ...), fixed)$pfix)
  }
  expect_identical(pfix(), list(a = 0, b = 3))
  expect_identical(pfix(a = 0), list(a = 0, b = 3))
  expect_identical(pfix(a = 0.2), list(a = 0.2))
  expect_length(pfix(a ~ 1), 0)
  expect_identical(pfix(b ~ 1), list(a = 0))
  expect_identical(pfix(a = 0.2, b = 2), list(a = 0.2, b = 2))
})

test_that("the R likelihood matches brute force with per-event errors", {
  toy <- toy_structure()
  ev <- c("onset", "report", "hosp", "death")
  D <- 4L
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D)
    pars$perror <- cbind(c(0.02, 0.05), c(0.3, 0.2), c(0.1, 0.15), 0.4)[
      , match(toy$st$events, ev)
    ]
    if (rt) pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      tobs <- if (rt) x$tobs else Inf
      tref <- x$tobs - 2L
      up <- .edt_upward(dates, 1L, tobs, tref, 3L, pars, toy$st, D)
      cf <- .edt_closed(dates, 1L, tobs, tref, 3L, pars, toy$st, D)
      for (s in 1:2) {
        bf <- brute_loglik(dates, 1L, tobs, tref, 3L, pars, toy$st, D, s = s)
        expect_equal(up$loglik[s], bf,
          tolerance = 1e-8, label = paste(case, rt, s)
        )
        expect_equal(cf[s], bf,
          tolerance = 1e-8, label = paste("closed", case, rt, s)
        )
      }
    }
  }
})

test_that("the closed form matches the grid with per-event errors", {
  toy <- toy_structure()
  st <- toy$st
  withr::local_seed(11)
  for (i in 1:100) {
    D <- sample(3:6, 1)
    pars <- random_pars(D, stats::runif(1) < 0.5, TRUE, 4, TRUE)
    x <- random_case(st, D)
    win <- sample(c(1L, 9L), 1)
    tref <- x$tobs - sample(0:3, 1)
    up <- .edt_upward(x$dates, 1L, x$tobs, tref, win, pars, st, D)
    cf <- .edt_closed(x$dates, 1L, x$tobs, tref, win, pars, st, D)
    expect_equal(cf, up$loglik, tolerance = 1e-10, label = paste("case", i))
  }
})

test_that("the Stan likelihood matches R with per-event errors", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )
  fns <- compile_edt_functions(data)
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D, n = 1)
  pars$pmiss <- toy_pmiss_event(1)[, match(toy$st$events, ev), drop = FALSE]
  pars$perror <- matrix(c(0.02, 0.3, 0.1, 0.4), 1)[
    , match(toy$st$events, ev),
    drop = FALSE
  ]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    up <- .edt_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    ll_stan <- fns$epidisttree_ll(
      sd, sd, 1L, x$tobs, 0L, 1L, 1L,
      lapply(pars$pmf, function(m) m[1, ]),
      lapply(pars$pmf, function(m) cumsum(m[1, ])),
      pars$perror[1, ], 1, matrix(0, 0, 0), numeric(0), pars$pmiss[1, ], 0,
      0L, numeric(1),
      rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
      rows(toy$st$order), toy$st$depth, toy$st$depth * (D - 1L), D, 0L,
      x$tobs
    )
    expect_equal(ll_stan, up$loglik + up$lnorm,
      tolerance = 1e-10, label = case
    )
  }
})

test_that("a fit's Stan code fixes and frees parameters by formula", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  data <- per_event_data()
  # A fixed delay parameter and a fixed shared probability, beside offsets
  # fixed by default and one freed.
  f <- brms::bf(mu ~ 1, sigma = 0.5, perror = 0.05, pmissonset ~ 1)
  code <- suppressMessages(epidist::epidist(
    data,
    formula = f, fn = brms::make_stancode
  ))
  # The freed offset takes its prior, and a fixed one has none.
  expect_match(code, "normal_lpdf(Intercept_pmissonset | 0, 1)", fixed = TRUE)
  expect_no_match(code, "Intercept_pmisshosp", fixed = TRUE)
  expect_true(stan_syntax_ok(cmdstanr::write_stan_file(code)))
})

test_that("simulate_epidisttree() takes an error probability per event", {
  withr::local_seed(3)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    4000, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0, perror = c(report = 0.3, onset = 0, hosp = 0.1)
  )
  rate <- colMeans(as.matrix(sim$error[c("onset", "report", "hosp")]))
  expect_equal(unname(rate), c(0, 0.3, 0.1), tolerance = 0.1)
  expect_identical(rate[["onset"]], 0)
  expect_error(
    simulate_epidisttree(
      10, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      perror = c(0.1, 0.2)
    ),
    "perror"
  )
  # A single value is shared by every event.
  withr::local_seed(4)
  one <- simulate_epidisttree(
    50, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    perror = 0.2
  )
  withr::local_seed(4)
  each <- simulate_epidisttree(
    50, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    perror = c(onset = 0.2, report = 0.2, hosp = 0.2)
  )
  expect_identical(one, each)
})

test_that("probability draws report each event from shared and offset", {
  data <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  events <- attr(data, "structure")$events
  dp <- toy_dpars(n = 3)
  idx <- toy_index(3)
  shared <- .edt_prob_draws(mock_prep(data, dp), data, idx, rows = 1:2)
  expect_named(
    shared,
    c(".row", ".chain", ".iteration", ".draw", "event", "perror", "pmiss")
  )
  expect_identical(nrow(shared), 6L * length(events))
  dp$perrorhosp <- rep(1, 3)
  out <- .edt_prob_draws(mock_prep(data, dp), data, idx, rows = 1:2)
  expect_named(
    out,
    c(".row", ".chain", ".iteration", ".draw", "event", "perror", "pmiss")
  )
  expect_identical(nrow(out), 6L * length(events))
  hosp <- out$event == "hosp"
  expect_equal(
    out$perror[hosp], rep(stats::plogis(stats::qlogis(dp$perror) + 1), 2),
    tolerance = 1e-12
  )
  expect_equal(
    out$perror[out$event == "onset"], rep(dp$perror, 2),
    tolerance = 1e-12
  )
  expect_equal(out$pmiss[hosp], rep(dp$pmiss, 2), tolerance = 1e-12)
  # The error family's parameters are shared, so repeat on every event.
  attr(data, "error") <- c("uniform", "laplace")
  dp$errorscale <- c(2, 3, 4)
  dp$errorthetalaplace <- c(0, 1, -1)
  err <- .edt_prob_draws(mock_prep(data, dp), data, idx, rows = 1:2)
  expect_true("event" %in% names(err))
  expect_equal(
    err$errorscale, rep(rep(dp$errorscale, 2), length(events)),
    tolerance = 1e-12
  )
  expect_equal(
    err$errorthetalaplace,
    rep(rep(stats::plogis(dp$errorthetalaplace), 2), length(events)),
    tolerance = 1e-12
  )

  # Plots show a probability by event only where it varies by event.
  long <- .edt_prob_long(out, c("perror", "pmiss"))
  expect_setequal(
    unique(as.character(long$.variable)),
    c(paste0("Error (", events, ")"), "Missing")
  )
  labels <- .edt_prob_label(c("perror", "perror:hosp", "pmiss", "pmiss:onset"))
  expect_identical(
    labels, c("Error", "Error (hosp)", "Missing", "Missing (onset)")
  )
})

test_that("a fit recovers different error rates for three events", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  withr::local_seed(7)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  truth <- c(onset = 0.02, report = 0.25, hosp = 0.02)
  sim <- simulate_epidisttree(
    600, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    pmiss = 0.1, perror = truth, max_delay = 20
  )
  # Wrong dates are uniform from the simulation's start, as in the model.
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    max_delay = 20, primary = "uniform", date_min = as.Date("2025-01-01")
  ))
  realised <- colMeans(sim$error[names(truth)], na.rm = TRUE)
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, perrorreport ~ 1, perrorhosp ~ 1),
    family = brms::lognormal(), backend = "cmdstanr", chains = 2,
    iter = 600, refresh = 0, seed = 1, cores = 2
  ))
  # The simulation cuts delays at 20 days, so the fitted tail sits just
  # above the tail check's limit.
  draws <- quiet_tail(epidisttree_prob_draws(fit))
  expect_setequal(unique(draws$event), names(truth))
  qi <- function(x) stats::quantile(x, c(0.025, 0.975))
  at <- function(e) {
    return(qi(draws$perror[draws$event == e]))
  }
  report <- at("report")
  expect_lt(report[[1]], realised[["report"]])
  expect_gt(report[[2]], realised[["report"]])
  for (e in c("onset", "hosp")) {
    expect_lt(at(e)[[1]], 0.1)
    expect_lt(at(e)[[2]], report[[1]])
  }
})
