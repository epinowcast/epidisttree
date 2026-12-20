skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("the fast path of far and near rows matches the full path", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(53)
  n_far <- 0L
  n_near <- 0L
  for (i in 1:150) {
    D <- sample(3:6, 1)
    prior <- sample(c("uniform", "expgrowth", "curve"), 1)
    pars <- random_pars(
      D, prior == "expgrowth", stats::runif(1) < 0.5, 4
    )
    x <- random_case(st, D)
    tobs <- max(x$dates, na.rm = TRUE) + sample(0:20, 1)
    # The root window ends at the observation time, as the data build it.
    win <- sample(c(1L, 9L, 20L, 40L), 1)
    tref <- tobs - win + 1L
    if (prior == "curve") pars$lroot <- toy_lroot(win)
    entry <- sample(c(0L, seq_along(st$events)), 1)
    sd <- ifelse(is.na(x$dates), .edt_missing_date, x$dates)
    far <- .edt_row_far(matrix(sd, 1), 1L, tobs, st, D) > 0L
    n_far <- n_far + far
    # A near row with a record before its observation time has late roots.
    n_near <- n_near + (!far && max(x$dates, na.rm = TRUE) < tobs)
    args <- list(
      fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry
    )
    full <- do.call(stan_closed, args)
    fast <- do.call(stan_closed, c(args, list(fast = TRUE)))
    expect_equal(fast, full, tolerance = 1e-8, label = paste("case", i))
  }
  expect_gt(n_far, 50L)
  expect_gt(n_near, 30L)
})

test_that("the closed-form Stan likelihood matches R on random cases", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(26)
  for (i in 1:150) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    growth <- stats::runif(1) < 0.5
    pars <- random_pars(D, growth, stats::runif(1) < 0.5, 4)
    x <- random_case(st, D)
    win <- sample(c(1L, 9L, 20L), 1)
    entry <- if (rt) sample(c(0L, seq_along(st$events)), 1) else 0L
    tref <- x$tobs - sample(0:3, 1)
    tobs <- if (rt) x$tobs else Inf
    up <- .edt_upward(
      x$dates, 1L, tobs, tref, win, pars, st, D,
      entry = entry
    )
    expected <- up$loglik[1] + up$lnorm[1]
    ll_stan <- stan_closed(
      fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry
    )
    # A window that starts after every day the root can take leaves no
    # mass, so the row is impossible.
    if (expected == -Inf) {
      expect_identical(ll_stan, -Inf, label = paste(D, i))
      next
    }
    expect_equal(ll_stan, expected, tolerance = 1e-10, label = paste(D, i))
  }
})

test_that("messages looked up from a row's runs match those day by day", {
  # Days before, on, between and after the runs, under a flat, a growing and
  # a curve root prior, where a run holds the product times the growth
  # weight.
  st <- toy_structure()$st
  fns <- toy_fns()
  kids <- .edt_kids(st)
  pp <- .edt_pairs(st)
  withr::local_seed(346)
  for (i in 1:40) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    pars <- random_pars(D, FALSE, FALSE, 4)
    x <- random_case(st, D)
    pmf <- lapply(pars$pmf, function(m) m[1, ])
    conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
      return(as.vector(.edt_conv_pmf(
        pars$pmf[[pp$pairs[p, 1]]][1, , drop = FALSE],
        pars$pmf[[pp$pairs[p, 2]]][1, , drop = FALSE]
      )))
    })
    dates <- x$dates
    dates[is.na(dates)] <- .edt_missing_date
    tlim <- if (rt) x$tobs else .edt_inf_time
    ix <- stan_index(.edt_row_index(
      matrix(dates, 1), 1L, tlim, st, D, length(pmf), pp,
      far = as.integer(!rt)
    ))
    cf <- fns$epidisttree_cf_kinds(
      rep(pars$perror[1], 4), 1, rep(pars$pmiss[1], 4), 20L, 0L
    )
    reach <- st$depth[1] * (D - 1L)
    span <- fns$epidisttree_kid_span(dates, ix[[1]], 1L, st$order[1, 1])
    iv <- fns$epidisttree_msg_runs(span[1], span[2], tlim, reach, rt, tlim)
    args <- list(
      1L, rows(kids$kids), rows(kids$below), rows(pp$index),
      rows(st$pdelay), dates, ix[[1]], 1L, cf, pmf, lapply(pmf, cumsum),
      conv, lapply(conv, cumsum), D, tlim
    )
    no_ks <- list(rep(list(numeric(0)), 4), rep(list(numeric(0)), 4), 0L)
    lo <- min(unlist(iv)) - 4L
    hi <- if (rt) x$tobs else max(unlist(iv)) + 4L
    by_day <- vapply(lo:hi, function(u) {
      return(do.call(
        fns$epidisttree_root_msg, c(list(u), args, no_ks, list(rep(1L, 4)))
      ))
    }, numeric(1))
    for (prior in 0:2) {
      rho <- if (prior == 1L) stats::runif(1, -0.2, 0.2) else 0
      msgs <- do.call(
        fns$epidisttree_closed_msgs,
        c(
          list(iv), args, list(list(), rho, prior), no_ks,
          list(numeric(0), rep(list(c(0L, 0L, 0L)), 4))
        )
      )
      # Padded on both sides, as the lpmf's store holds other patterns.
      off <- 3L
      padded <- c(rep(NA_real_, off), msgs, NA_real_)
      looked <- vapply(
        lo:hi, fns$epidisttree_msg_at, numeric(1),
        iv = iv, msgs = padded, off = off, rho = rho, root_prior = prior
      )
      expect_equal(pmax(looked, 0), by_day,
        tolerance = 1e-12, label = paste(i, prior)
      )
    }
  }
})

test_that("root messages on a run of days match those day by day", {
  # Runs before, across and after the recorded dates and the observation
  # time, so CDF and pmf terms are constant on some and vary on others.
  st <- toy_structure()$st
  fns <- toy_fns()
  kids <- .edt_kids(st)
  pp <- .edt_pairs(st)
  withr::local_seed(3)
  for (i in 1:40) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    pars <- random_pars(D, FALSE, FALSE, 4)
    x <- random_case(st, D)
    pmf <- lapply(pars$pmf, function(m) m[1, ])
    conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
      return(as.vector(.edt_conv_pmf(
        pars$pmf[[pp$pairs[p, 1]]][1, , drop = FALSE],
        pars$pmf[[pp$pairs[p, 2]]][1, , drop = FALSE]
      )))
    })
    dates <- x$dates
    dates[is.na(dates)] <- .edt_missing_date
    tlim <- if (rt) x$tobs else .edt_inf_time
    ix <- stan_index(.edt_row_index(
      matrix(dates, 1), 1L, tlim, st, D, length(pmf), pp,
      far = as.integer(!rt)
    ))
    cf <- fns$epidisttree_cf_kinds(
      rep(pars$perror[1], 4), 1, rep(pars$pmiss[1], 4), 20L, 0L
    )
    args <- list(
      1L, rows(kids$kids), rows(kids$below), rows(pp$index),
      rows(st$pdelay), dates, ix[[1]], 1L, cf, pmf, lapply(pmf, cumsum),
      conv, lapply(conv, cumsum), D, tlim
    )
    a <- x$tobs - sample(-3:(3 * D), 1)
    no_ks <- list(rep(list(numeric(0)), 4), rep(list(numeric(0)), 4), 0L)
    n <- sample.int(2 * D, 1)
    vec <- do.call(
      fns$epidisttree_root_msg_vec, c(list(a, n), args, no_ks)
    )
    by_day <- vapply(a + seq_len(n) - 1L, function(s) {
      return(do.call(
        fns$epidisttree_root_msg, c(list(s), args, no_ks, list(rep(1L, 4)))
      ))
    }, numeric(1))
    expect_equal(pmax(vec, 0), by_day, tolerance = 1e-12, label = i)
    # The terms that pin no recorded date, looked up by days before the
    # observation time, give the same product.
    kfree <- lapply(kids$kids[1, kids$kids[1, ] > 0L], function(e) {
      return(fns$epidisttree_kid_free(
        e, kids$below[1, e], 1L, rows(pp$index), rows(st$pdelay), ix[[1]],
        1L, cf, lapply(pmf, cumsum), lapply(conv, cumsum), D
      ))
    })
    cached <- do.call(
      fns$epidisttree_root_msg_cached,
      c(list(a, n), args, list(kfree), no_ks, list(rep(1L, 4)))
    )
    expect_equal(cached, vec, tolerance = 1e-12, label = i)
  }
})

test_that("the closed-form Stan likelihood matches brute force with a curve", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(125)
  for (i in 1:150) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    pars <- random_pars(D, FALSE, stats::runif(1) < 0.5, 4)
    x <- random_case(st, D)
    entry <- if (rt) sample(c(0L, seq_along(st$events)), 1) else 0L
    # The window starts on `tref`, before or after the earliest day the
    # root can take, and may end after `tobs`.
    tref <- -sample(0:(3L * D), 1)
    win <- x$tobs - tref + 1L
    pars$lroot <- toy_lroot(win + sample(0:3, 1))
    tobs <- if (rt) x$tobs else Inf
    up <- .edt_upward(
      x$dates, 1L, tobs, tref, win, pars, st, D,
      entry = entry
    )
    expected <- up$loglik[1] + up$lnorm[1]
    # Brute force on the smaller cases, as it enumerates every date.
    if (i <= 15L && D == 4L) {
      bf <- brute_loglik(
        x$dates, 1L, tobs, tref, win, pars, st, D,
        entry = entry
      ) + brute_cond_lnorm(1L, entry, pars, st, D, win, tobs = tobs)
      expect_equal(expected, bf, tolerance = 1e-10, label = paste(D, i))
    }
    ll_stan <- stan_closed(
      fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry
    )
    if (expected == -Inf) {
      expect_identical(ll_stan, -Inf, label = paste(D, i))
      next
    }
    expect_equal(ll_stan, expected, tolerance = 1e-10, label = paste(D, i))
  }
})

test_that("the R row indices match the Stan grid and recorded dates", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(31)
  for (i in 1:200) {
    D <- sample(3:7, 1)
    rt <- stats::runif(1) < 0.6
    x <- random_case(st, D)
    dates <- x$dates
    dates[is.na(dates)] <- .edt_missing_date
    tobs <- if (rt) x$tobs else .edt_inf_time
    ix <- .edt_row_index(matrix(dates, 1), 1L, tobs, st, D, 3L)
    obs <- fns$epidisttree_recorded(dates, st$active[1, ])
    grid <- fns$epidisttree_grid(
      dates, obs, st$depth[1] * D, tobs, -1000000L, 1000000L, 0L
    )
    lab <- paste("case", i)
    expect_identical(
      as.integer(ix$cfcol[1, ] > length(dates)), as.integer(obs),
      label = lab
    )
    # The grid starts the reach plus the depth before the earliest record.
    expect_identical(
      ix$root[1, ], as.integer(grid[1:2] + c(st$depth[1] * D, 0L)),
      label = lab
    )
  }
})

test_that("closed-form indices hold across pathways and numbers of children", {
  # Pathway a has one child of the root, b two (one with a leaf below it)
  # and c three, which the tables skip.
  st <- .edt_delay_structure(epidisttree_delays(
    from = c("onset", "onset", "hosp", "onset"),
    to = c("report", "hosp", "death", "test"),
    pathway = list(c("a", "b", "c"), c("b", "c"), c("b", "c"), "c")
  ))
  fns <- toy_fns()
  D <- 3L
  kids <- .edt_kids(st)
  expect_identical(rowSums(kids$kids > 0), c(1, 2, 3))
  withr::local_seed(41)
  for (i in 1:30) {
    g <- sample.int(3, 1)
    rt <- stats::runif(1) < 0.5
    pars <- list(
      pmf = lapply(1:4, function(k) {
        return(.edt_pmf("lognormal", list(0.2 * k, 0.6), D))
      }),
      perror = 0.1, pmiss = 0.2
    )
    on <- st$active[g, ] == 1L
    dates <- ifelse(on & stats::runif(5) < 0.7, sample(0:4, 5, TRUE), NA)
    if (all(is.na(dates))) dates[which(on)[1]] <- 0L
    dates <- as.integer(dates - min(dates, na.rm = TRUE))
    tobs <- if (rt) max(dates, na.rm = TRUE) + sample(0:3, 1) else Inf
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    ix <- .edt_row_index(
      matrix(sd, 1), g, min(tobs, .edt_inf_time), st, D, 4L
    )
    lab <- paste("case", i, "pathway", g)
    if (g == 3L) {
      expect_true(all(ix$basis == -1L), label = lab)
    }
    bf <- brute_loglik(dates, g, tobs, 0L, 1L, pars, st, D) +
      brute_cond_lnorm(g, 0L, pars, st, D, 1L, tobs = tobs)
    ll <- stan_closed(fns, dates, g, tobs, 0L, 1L, pars, st, D)
    expect_equal(ll, bf, tolerance = 1e-10, label = lab)
  }
})

test_that("the closed-form Stan likelihood resolves the grid mismatch", {
  # Only death recorded, with late observation times and with none, far
  # past the recorded date.
  st <- toy_structure()$st
  D <- 6L
  fns <- toy_fns()
  dates <- c(NA, NA, NA, 0L)[
    match(st$events, c("onset", "report", "hosp", "death"))
  ]
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, n = 1)
    for (tobs in if (rt) c(8L, 13L, 16L) else Inf) {
      bf <- brute_loglik(dates, 1L, tobs, 0L, 1L, pars, st, D) +
        brute_cond_lnorm(1L, 0L, pars, st, D, 1L, tobs = tobs)
      ll_stan <- stan_closed(fns, dates, 1L, tobs, 0L, 1L, pars, st, D)
      expect_equal(ll_stan, bf, tolerance = 1e-10, label = paste(rt, tobs))
    }
  }
})

test_that("the closed-form Stan likelihood covers one and three children", {
  fns <- toy_fns()
  D <- 5L
  withr::local_seed(12)
  pmf <- function(m, s) {
    return(.edt_pmf("lognormal", list(c(m, m + 0.2), c(s, s)), D))
  }
  # one child of the root, with a leaf below it
  one <- .edt_delay_structure(epidisttree_delays(
    from = c("onset", "hosp"), to = c("hosp", "death")
  ))
  # three children of the root, summed day by day; events are in the
  # order onset, hosp, report, death, test
  three <- .edt_delay_structure(epidisttree_delays(
    from = c("onset", "onset", "hosp", "onset"),
    to = c("report", "hosp", "death", "test")
  ))
  cases <- list(
    list(st = one, dates = list(c(0L, 2L, 5L), c(NA, 1L, 4L), c(0L, NA, NA))),
    list(st = three, dates = list(
      c(0L, 3L, 1L, 6L, 2L), c(NA, NA, 1L, 6L, 0L), c(0L, 9L, NA, NA, NA)
    ))
  )
  for (case in cases) {
    st <- case$st
    n_k <- max(st$pdelay)
    for (rt in c(TRUE, FALSE)) {
      # A flat prior, growth and a root curve.
      for (prior in 0:2) {
        growth <- prior == 1L
        pars <- list(
          pmf = lapply(seq_len(n_k), function(k) {
            return(pmf(0.5 + 0.2 * k, 0.5))
          }),
          perror = c(0.05, 0.1), pmiss = c(0.2, 0.3),
          pgrowth = if (growth) c(0.05, -0.1)
        )
        # A curve over the window and two days past it.
        if (prior == 2L) pars$lroot <- toy_lroot(11L)
        for (dates in case$dates) {
          for (end in c(10L, 30L)) {
            # A window of 9 days up to `end`: `tref` is its first day.
            tref <- end - 8L
            tobs <- if (rt) end else Inf
            up <- .edt_upward(dates, 1L, tobs, tref, 9L, pars, st, D)
            ll_stan <- stan_closed(
              fns, dates, 1L, tobs, tref, 9L, pars, st, D
            )
            # A window after every day the root can take is impossible.
            if (up$loglik[1] == -Inf) {
              expect_identical(end, 30L)
              expect_identical(ll_stan, -Inf)
              next
            }
            expect_equal(ll_stan, up$loglik[1] + up$lnorm[1],
              tolerance = 1e-10,
              label = paste(toString(dates), rt, prior, tobs)
            )
          }
        }
      }
    }
  }
})

test_that("the Stan normaliser matches R", {
  fns <- toy_fns()
  withr::local_seed(20)
  deep <- .edt_delay_structure(epidisttree_delays(
    from = c("onset", "onset", "hosp", "icu"),
    to = c("report", "hosp", "icu", "death")
  ))
  for (st in list(toy_structure()$st, deep)) {
    n_e <- length(st$events)
    for (i in 1:30) {
      D <- sample(c(3L, 5L), 1)
      growth <- stats::runif(1) < 0.5
      pars <- random_pars(D, growth, stats::runif(1) < 0.5, n_e)
      pars$pmf <- c(pars$pmf, pars$pmf)[seq_len(max(st$pdelay))]
      win <- sample(c(1L, 4L, 9L, 30L), 1)
      entry <- sample(c(0L, seq_len(n_e)), 1)
      pm <- if (is.matrix(pars$pmiss)) {
        pars$pmiss[1, ]
      } else {
        rep(pars$pmiss[1], n_e)
      }
      lnorm <- fns$epidisttree_cond_lnorm(
        lapply(pars$pmf, function(m) m[1, ]), st$parent[1, ],
        st$pdelay[1, ], st$order[1, ], entry, st$depth[1] * (D - 1L), win,
        if (growth) pars$pgrowth[1] else 0, as.integer(growth), numeric(1),
        pm, D
      )
      expect_equal(
        lnorm, .edt_cond_lnorm(pars, 1L, entry, st, D, win, win - 1L)[1],
        tolerance = 1e-10, label = paste(n_e, i)
      )
    }
  }
})

test_that("the closed-form Stan likelihood of an impossible row is -Inf", {
  # A report before onset with no chance of error has zero likelihood.
  st <- toy_structure()$st
  D <- 6L
  pars <- toy_pars(D, n = 1)
  pars$perror <- 0
  dates <- toy_dates(st, c(5L, 0L, NA, NA))
  ll <- stan_closed(toy_fns(), dates, 1L, 12L, 0L, 1L, pars, st, D)
  expect_identical(ll, -Inf)
})

test_that("impossible rows are -Inf in R, the grid and the closed form", {
  # A report before onset with no chance of error, and a report that falls
  # after the observation time.
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  fns <- toy_fns()
  pars <- toy_pars(D, n = 1)
  pars$perror <- 0
  cases <- list(
    before = list(dates = c(5L, 0L, NA, NA), tobs = 12L),
    leaf_after_tobs = list(dates = c(0L, 9L, NA, NA), tobs = 5L),
    inner_before = list(dates = c(5L, NA, 1L, NA), tobs = 12L)
  )
  for (case in names(cases)) {
    dates <- toy_dates(st, cases[[case]]$dates)
    tobs <- cases[[case]]$tobs
    up <- .edt_upward(dates, 1L, tobs, 0L, 1L, pars, st, D)
    expect_identical(up$loglik[1], -Inf, label = case)
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    grid <- stan_ll(
      fns, sd, 1L, tobs, 0L, 1L, lapply(pars$pmf, function(m) m[1, ]),
      pars$perror, 1, no_kernel(), numeric(0), rep(pars$pmiss, 4), 0, 0L,
      numeric(1), rows(st$active), rows(st$parent), rows(st$pdelay),
      rows(st$order), st$depth, st$depth * (D - 1L), D, 0L
    )
    expect_identical(grid, -Inf, label = paste(case, "grid"))
    expect_identical(
      stan_closed(fns, dates, 1L, tobs, 0L, 1L, pars, st, D), -Inf,
      label = paste(case, "closed")
    )
  }
})

test_that("closed-form messages are not negative when a CDF rounds above 1", {
  fns <- toy_fns()
  # Two unrecorded events, h above leaf x, each certain to be recorded had
  # it happened. Their CDFs round just above 1, so the terms
  # `B F + C (1 - F)` and `F_h - F_hx` cancel to slightly below zero.
  up <- 1 + 4 * .Machine$double.eps
  # Coefficients by kind of record. Both are unrecorded, so they use the
  # first two columns.
  cf <- cbind(rbind(c(0, 0), c(0, 0), c(1, 1)), matrix(0, 3, 4))
  cfcol <- list(c(1L, 2L))
  cdf <- c(0.5, up, up)
  msg <- fns$epidisttree_leaf_at(
    0L, 1L, rep(.edt_missing_date, 2), cfcol, 1L, cf, c(0.5, 0.5, 0),
    cdf, 3L, 1L, numeric(0), 0L
  )
  expect_gte(msg, 0)
  cf[2, 1] <- 0.2
  msg <- fns$epidisttree_path_at(
    0L, 1L, 2L, rep(.edt_missing_date, 2), cfcol, 1L, cf,
    c(0.5, 0.5, 0),
    c(0.5, 1, 1), c(0.25, 0.5, 0.25, 0, 0), c(0.25, 0.75, up, up, up), 0,
    3L, 2L, numeric(0), numeric(0), 0L
  )
  expect_gte(msg, 0)
  # In a whole likelihood the negative message gave NaN.
  st <- toy_structure()$st
  D <- 6L
  pars <- toy_pars(D, n = 1)
  # A sum that exceeds 1 even with R's extended-precision `cumsum()`.
  pars$pmf[[1]] <- matrix(
    c(0.5, 0.5, 4 * .Machine$double.eps, 0, 0, 0),
    1
  )
  expect_gt(cumsum(pars$pmf[[1]][1, ])[3], 1)
  pars$perror <- 0
  pars$pmiss <- matrix(toy_dates(st, c(0.1, 0, 0.2, 0.3)), 1)
  dates <- toy_dates(st, c(0L, NA, NA, NA))
  ll <- stan_closed(fns, dates, 1L, 3L, 0L, 1L, pars, st, D)
  expect_false(is.nan(ll))
  expect_identical(ll, -Inf)
  # The clamps must not hide a broken pmf.
  pars$pmf[[1]][1, 2] <- NaN
  ll <- stan_closed(fns, dates, 1L, 3L, 0L, 1L, pars, st, D)
  expect_true(is.nan(ll))
})

test_that("the growth root prior does not overflow on long runs", {
  fns <- toy_fns()
  # log(sum(exp(-r k))) for k from 0 to win - 1, computed stably.
  lse <- function(r, win) {
    lw <- -r * seq(0, win - 1)
    return(max(lw) + log(sum(exp(lw - max(lw)))))
  }
  for (r in c(-0.5, -0.1, -1e-9, 1e-9, 0.05, 0.5)) {
    for (win in c(2L, 80L, 2000L)) {
      expect_equal(
        fns$epidisttree_root_lnorm(r, win), lse(r, win),
        tolerance = 1e-12, label = paste(r, win)
      )
      expect_equal(.edt_root_lnorm(r, win), lse(r, win),
        tolerance = 1e-12, label = paste("R", r, win)
      )
    }
  }
  # At moderate rates the naive sum does not overflow and is the reference.
  for (r in c(-0.1, 0.05)) {
    for (win in c(2L, 80L)) {
      naive <- log(sum(exp(-r * (0:(win - 1)))))
      expect_equal(fns$epidisttree_root_lnorm(r, win), naive,
        tolerance = 1e-12, label = paste("naive", r, win)
      )
      expect_equal(.edt_root_lnorm(r, win), naive,
        tolerance = 1e-12, label = paste("naive R", r, win)
      )
    }
  }
  # Fast decline over a long window: the root falls about 1500 days before
  # the observation time, where exp(-rho * u) alone overflows.
  st <- toy_structure()$st
  D <- 6L
  dates <- toy_dates(st, c(0L, 1L, NA, NA))
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, growth = TRUE, n = 1)
    pars$pgrowth <- -0.5
    tobs <- if (rt) 1500L else Inf
    up <- .edt_upward(dates, 1L, tobs, 1500L, 2000L, pars, st, D)
    expected <- up$loglik + up$lnorm
    expect_true(is.finite(expected))
    ll <- stan_closed(fns, dates, 1L, tobs, 1500L, 2000L, pars, st, D)
    expect_equal(ll, expected, tolerance = 1e-10, label = rt)
  }
})

test_that("the Stan likelihoods give no weight before date_min", {
  st <- toy_structure()$st
  fns <- toy_fns()
  D <- 6L
  win <- 8L
  ev <- c("onset", "report", "hosp", "death")
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth, n = 1)
    for (y in list(c(0L, 2L, 1L, 4L), c(NA, 1L, NA, NA), c(NA, NA, 0L, 2L))) {
      y <- y[match(st$events, ev)]
      anchor <- min(y, na.rm = TRUE)
      tobs <- win - 1L - anchor
      tref <- -anchor
      dates <- y - anchor
      bf <- brute_loglik(dates, 1L, tobs, tref, win, pars, st, D) +
        brute_cond_lnorm(1L, 0L, pars, st, D, win)
      sd <- dates
      sd[is.na(sd)] <- .edt_missing_date
      ll_stan <- stan_ll(
        fns,
        sd, 1L, tobs, tref, win, lapply(pars$pmf, function(m) m[1, ]),
        pars$perror, 1, no_kernel(), numeric(0),
        rep(pars$pmiss, 4), if (growth) pars$pgrowth else 0,
        as.integer(growth), numeric(1), rows(st$active), rows(st$parent),
        rows(st$pdelay), rows(st$order), st$depth,
        st$depth * (D - 1L), D, 0L
      )
      cf <- stan_closed(fns, dates, 1L, tobs, tref, win, pars, st, D)
      label <- paste(growth, toString(y))
      expect_equal(ll_stan, bf, tolerance = 1e-10, label = label)
      expect_equal(cf, bf, tolerance = 1e-10, label = label)
    }
  }
})

test_that("an uncut kernel is the stratum's kernel times its probability", {
  fns <- toy_fns()
  pars <- toy_errors(list(perror = 0.2), c("laplace", "normal"),
    n = 1, theta = c(0.4, 0.6)
  )
  pars$errorscale <- 1.5
  pars$errorsd <- 2
  pars$error_reach <- 3L
  err <- stan_errors(fns, pars)
  k0 <- fns$epidisttree_kernel_k0(err$kwt, err$kth)
  kw <- 3L
  c <- 0.2
  # Each boundary of the cut condition, then one day across it.
  cases <- list(
    list(y = 16L, tref = 10L, tend = 30L, tobs = 30L, uncut = TRUE),
    list(y = 15L, tref = 10L, tend = 30L, tobs = 30L, uncut = FALSE),
    list(y = 24L, tref = 10L, tend = 30L, tobs = 30L, uncut = TRUE),
    list(y = 25L, tref = 10L, tend = 30L, tobs = 30L, uncut = FALSE),
    list(y = 24L, tref = 10L, tend = 40L, tobs = 27L, uncut = TRUE),
    list(y = 25L, tref = 10L, tend = 40L, tobs = 27L, uncut = FALSE)
  )
  for (case in cases) {
    label <- paste(unlist(case), collapse = " ")
    expect_identical(
      fns$epidisttree_kernel_uncut(case$y, kw, case$tref, case$tend, case$tobs),
      as.integer(case$uncut),
      label = label
    )
    ev <- fns$epidisttree_kernel_ev(
      case$y, c, err$kwt, err$kth, case$tref, case$tend, case$tobs
    )
    if (case$uncut) {
      expect_equal(ev, c * k0, tolerance = 1e-15, label = label)
    } else {
      expect_false(isTRUE(all.equal(ev, c * k0)), label = label)
    }
  }
})

test_that("smoothing gives the full convolution with trailing zeros left out", {
  fns <- toy_fns()
  withr::local_seed(305)
  kap <- stats::runif(7)
  full <- function(kap, f) {
    a <- rev(kap)
    n <- length(f) + length(kap) - 1L
    return(vapply(seq_len(n) - 1L, function(x) {
      d <- max(0L, x - length(a) + 1L):min(x, length(f) - 1L)
      return(sum(a[x - d + 1L] * f[d + 1L]))
    }, numeric(1)))
  }
  fs <- list(
    trailing = c(stats::runif(4), 0, 0, 0),
    none = stats::runif(6),
    zero = rep(0, 5)
  )
  for (nm in names(fs)) {
    expect_equal(
      fns$epidisttree_smooth(kap, fs[[nm]]), full(kap, fs[[nm]]),
      tolerance = 1e-15, label = nm
    )
  }
})

test_that("the closed form gives the same value with the kernel tables", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(337)
  n_uncut <- 0L
  for (i in 1:60) {
    D <- sample(c(4L, 7L), 1)
    pars <- random_pars(D, stats::runif(1) < 0.5, FALSE, 4)
    pars <- toy_errors(pars, c("uniform", "laplace"), theta = c(0.3, 0.7))
    pars$errorscale <- stats::runif(2, 0.5, 5)
    pars$error_reach <- sample.int(6L, 1)
    x <- random_case(st, D)
    x$dates <- x$dates - 2L * pars$error_reach - D
    tref <- min(x$dates, na.rm = TRUE) - 2L * pars$error_reach - 1L
    win <- x$tobs - tref + 1L
    uncut <- vapply(
      x$dates[!is.na(x$dates)], fns$epidisttree_kernel_uncut, integer(1),
      kw = pars$error_reach, tref = tref, tend = tref + win - 1L,
      tobs = x$tobs
    )
    n_uncut <- n_uncut + sum(uncut)
    args <- list(fns, x$dates, 1L, x$tobs, tref, win, pars, st, D,
      fast = TRUE
    )
    expect_equal(
      do.call(stan_closed, c(args, list(tables = TRUE))),
      do.call(stan_closed, c(args, list(tables = FALSE))),
      tolerance = 1e-12, label = paste(D, i)
    )
  }
  # Most records are uncut, so the tables are used.
  expect_gt(n_uncut, 60L)
})

test_that("the Stan likelihoods match R with error kernels", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(226)
  kinds <- list(
    "laplace", "normal", c("uniform", "laplace"),
    c("normal", "uniform", "laplace")
  )
  for (i in 1:120) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    growth <- stats::runif(1) < 0.5
    pars <- random_pars(D, growth, stats::runif(1) < 0.5, 4)
    kind <- kinds[[sample.int(length(kinds), 1)]]
    theta <- stats::runif(length(kind))
    pars <- toy_errors(pars, kind, theta = theta / sum(theta))
    pars$errorscale <- stats::runif(2, 0.5, 5)
    pars$errorsd <- stats::runif(2, 0.5, 4)
    pars$error_reach <- sample.int(12L, 1)
    # Each event may have its own error probability.
    pars$perror <- if (stats::runif(1) < 0.5) {
      stats::runif(2, 0.05, 0.5)
    } else {
      matrix(stats::runif(8, 0.05, 0.5), 2, 4)
    }
    x <- random_case(st, D)
    # Records well inside the window, whose kernels the window and the
    # observation time do not cut, which the fast path takes from the
    # stratum's tables.
    if (stats::runif(1) < 0.4) {
      x$dates <- x$dates - 2L * pars$error_reach - D
    }
    entry <- if (rt) sample(c(0L, seq_along(st$events)), 1) else 0L
    # The root window ends at the observation time and starts on or before
    # the earliest record, as the data build it.
    tref <- min(x$dates, na.rm = TRUE) - sample(c(0L, 3L, 30L), 1)
    win <- x$tobs - tref + 1L
    tobs <- if (rt) x$tobs else Inf
    up <- .edt_upward(
      x$dates, 1L, tobs, tref, win, pars, st, D,
      entry = entry
    )
    expected <- up$loglik[1] + up$lnorm[1]
    label <- paste(toString(kind), is.matrix(pars$perror), D, i)
    args <- list(fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry)
    if (expected == -Inf) {
      expect_identical(do.call(stan_closed, args), -Inf, label = label)
      next
    }
    expect_equal(do.call(stan_closed, args), expected,
      tolerance = 1e-10, label = label
    )
    expect_equal(do.call(stan_closed, c(args, list(fast = TRUE))), expected,
      tolerance = 1e-10, label = label
    )
    err <- stan_errors(fns, pars)
    sd <- ifelse(is.na(x$dates), .edt_missing_date, x$dates)
    pm <- if (is.matrix(pars$pmiss)) pars$pmiss[1, ] else rep(pars$pmiss[1], 4)
    grid <- stan_ll(
      fns, sd, 1L, if (rt) x$tobs else .edt_inf_time, tref, win,
      lapply(pars$pmf, function(m) m[1, ]),
      .edt_event_matrix(pars$perror, 2L, 4L)[1, ], err$pu,
      err$kwt, err$kth, pm, if (growth) pars$pgrowth[1] else 0,
      as.integer(growth), numeric(1), rows(st$active), rows(st$parent),
      rows(st$pdelay), rows(st$order), st$depth, st$depth * (D - 1L), D,
      entry
    )
    expect_equal(grid, expected, tolerance = 1e-10, label = label)
  }
})

test_that("the Stan likelihoods match R with a short root window", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(328)
  for (i in 1:80) {
    D <- sample(c(4L, 7L), 1)
    growth <- stats::runif(1) < 0.5
    pars <- random_pars(D, growth, stats::runif(1) < 0.5, 4)
    if (stats::runif(1) < 0.5) {
      pars <- toy_errors(pars, c("uniform", "laplace"), theta = c(0.4, 0.6))
      pars$error_reach <- sample.int(8L, 1)
    }
    x <- random_case(st, D)
    first <- min(x$dates, na.rm = TRUE)
    tref <- first - sample(c(0L, 3L, 30L), 1)
    # Without censoring the root window ends after the first record, and
    # wrong dates can fall later.
    win <- first - tref + 1L + sample(0:3, 1)
    ewin <- max(x$dates, na.rm = TRUE) - tref + 1L + sample(0:10, 1)
    up <- .edt_upward(x$dates, 1L, Inf, tref, win, pars, st, D, ewin = ewin)
    expected <- up$loglik[1] + up$lnorm[1]
    label <- paste(D, i)
    args <- list(fns, x$dates, 1L, Inf, tref, win, pars, st, D)
    expect_equal(do.call(stan_closed, c(args, list(ewin = ewin))), expected,
      tolerance = 1e-10, label = label
    )
    err <- stan_errors(fns, pars)
    sd <- ifelse(is.na(x$dates), .edt_missing_date, x$dates)
    pm <- if (is.matrix(pars$pmiss)) pars$pmiss[1, ] else rep(pars$pmiss[1], 4)
    grid <- stan_ll(
      fns, sd, 1L, .edt_inf_time, tref, win,
      lapply(pars$pmf, function(m) m[1, ]),
      .edt_event_matrix(pars$perror, 2L, 4L)[1, ], err$pu, err$kwt, err$kth,
      pm, if (growth) pars$pgrowth[1] else 0, as.integer(growth),
      numeric(1), rows(st$active), rows(st$parent), rows(st$pdelay),
      rows(st$order), st$depth, st$depth * (D - 1L), D, 0L,
      ewin = ewin
    )
    expect_equal(grid, expected, tolerance = 1e-10, label = label)
  }
})

test_that("the closed form with a last contact matches R on random cases", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(601)
  n_checked <- 0L
  for (i in 1:200) {
    D <- sample(c(4L, 7L), 1)
    growth <- stats::runif(1) < 0.4
    pars <- random_pars(D, growth, stats::runif(1) < 0.5, 4)
    x <- random_case(st, D)
    latest <- max(x$dates, na.rm = TRUE)
    # The last contact is on or after every record and before the
    # observation time, which falls up to twice the longest delay later.
    tcens <- latest + sample(0:6, 1)
    tobs <- tcens + sample(1:(2 * D + 4), 1)
    win <- sample(c(1L, 9L, 20L, 40L), 1)
    # The root window ends at the observation time, as the data build it.
    tref <- tobs - win + 1L
    entry <- sample(c(0L, seq_along(st$events)), 1)
    up <- .edt_upward(
      x$dates, 1L, tobs, tref, win, pars, st, D,
      entry = entry, tcens = tcens
    )
    expected <- up$loglik[1] + up$lnorm[1]
    got <- stan_cens(
      fns, x$dates, 1L, tobs, tcens, tref, win, pars, st, D, entry
    )
    if (expected == -Inf) {
      expect_identical(got, -Inf, label = paste(D, i))
      next
    }
    n_checked <- n_checked + 1L
    expect_equal(got, expected, tolerance = 1e-10, label = paste(D, i))
  }
  expect_gt(n_checked, 100L)
})
