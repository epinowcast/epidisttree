skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("the fast path of all-occurred and pending rows is exact", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(53)
  n_all_occurred <- 0L
  n_pending <- 0L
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
    all_occurred_key <- .edt_all_occurred_key(
      matrix(sd, 1), 1L, tobs, st, D
    ) > 0L
    n_all_occurred <- n_all_occurred + all_occurred_key
    # A pending row with a record before its observation time has all-wrong
    # roots.
    n_pending <- n_pending + (!all_occurred_key && max(
      x$dates,
      na.rm = TRUE
    ) < tobs)
    args <- list(
      fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry
    )
    full <- do.call(stan_closed, args)
    fast <- do.call(stan_closed, c(args, list(fast = TRUE)))
    expect_equal(fast, full, tolerance = 1e-8, label = paste("case", i))
  }
  expect_gt(n_all_occurred, 50L)
  expect_gt(n_pending, 30L)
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
    up <- upward_of(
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
  below_root <- .edt_root_children(st)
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
    ix <- stan_index(row_index(
      matrix(dates, 1), 1L, tlim, st, D, length(pmf),
      all_occurred_key = as.integer(!rt)
    ))
    cf <- fns$epidisttree_cf_kinds(
      rep(pars$perror[1], 4), 1, rep(pars$pmiss[1], 4), 20L, 0L
    )
    reach <- st$depth[1] * (D - 1L)
    span <- fns$epidisttree_below_root_span(
      dates, dates, ix[[1]], 1L, st$order[1, 1]
    )
    iv <- fns$epidisttree_msg_runs(span[1], span[2], tlim, reach, rt, tlim)
    args <- list(
      1L, rows(below_root$root_children), rows(below_root$below),
      rows(pp$index), rows(st$pdelay), dates, dates, ix[[1]], 1L, cf, pmf,
      lapply(pmf, cumsum), conv, lapply(conv, cumsum), D, tlim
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
      n <- hi - lo + 1L
      lnorm <- fns$epidisttree_root_lnorm(rho, n)
      wq <- seq_len(n) / sum(seq_len(n))
      looked <- vapply(
        lo:hi, fns$epidisttree_weighted_msg, numeric(1),
        iv = iv, msgs = padded, off = off, tref = lo, win = n, rho = rho,
        root_prior = prior, lnorm = lnorm, lq = log(wq), wq = wq
      )
      w <- if (prior == 2L) wq else exp(rho * (seq_len(n) - n) - lnorm)
      expect_equal(looked / w, by_day,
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
  below_root <- .edt_root_children(st)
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
    ix <- stan_index(row_index(
      matrix(dates, 1), 1L, tlim, st, D, length(pmf),
      all_occurred_key = as.integer(!rt)
    ))
    cf <- fns$epidisttree_cf_kinds(
      rep(pars$perror[1], 4), 1, rep(pars$pmiss[1], 4), 20L, 0L
    )
    args <- list(
      1L, rows(below_root$root_children), rows(below_root$below),
      rows(pp$index), rows(st$pdelay), dates, dates, ix[[1]], 1L, cf, pmf,
      lapply(pmf, cumsum), conv, lapply(conv, cumsum), D, tlim
    )
    a <- x$tobs - sample(-3:(3 * D), 1)
    no_ks <- list(rep(list(numeric(0)), 4), rep(list(numeric(0)), 4), 0L)
    n <- sample.int(2 * D, 1)
    vec <- do.call(
      fns$epidisttree_root_msg_cached,
      c(list(a, n), args, list(list()), no_ks, list(rep(1L, 4)))
    )
    by_day <- vapply(a + seq_len(n) - 1L, function(s) {
      return(do.call(
        fns$epidisttree_root_msg, c(list(s), args, no_ks, list(rep(1L, 4)))
      ))
    }, numeric(1))
    expect_equal(pmax(vec, 0), by_day, tolerance = 1e-12, label = i)
    # The terms that are not at a record, looked up by days before the
    # observation time, give the same product.
    root_children <- below_root$root_children[1, ]
    kfree <- lapply(root_children[root_children > 0L], function(e) {
      return(fns$epidisttree_root_child_free(
        e, below_root$below[1, e], 1L, rows(pp$index), rows(st$pdelay), ix[[1]],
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
    up <- upward_of(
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
    ix <- row_index(matrix(dates, 1), 1L, tobs, st, D, 3L)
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
  below_root <- .edt_root_children(st)
  expect_identical(rowSums(below_root$root_children > 0), c(1, 2, 3))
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
    ix <- row_index(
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
            up <- upward_of(dates, 1L, tobs, tref, 9L, pars, st, D)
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
