skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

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

test_that("the kernel evidence matches the direct sum over the window", {
  fns <- toy_fns()
  # The evidence of a record on each true date, summing every run of shifts
  # that keep a wrong date in the window directly.
  direct <- function(y, c, kwt, kth, tref, tend, tobs) {
    kw <- nrow(kwt)
    out <- numeric(2 * kw + 1L)
    if (y < tref || y > tend) {
      return(out)
    }
    for (j in setdiff(-kw:kw, 0L)) {
      u <- y + j
      if (u > tobs) next
      a1 <- max(1L, u - tend)
      b1 <- min(kw, u - tref)
      a2 <- max(1L, tref - u)
      b2 <- min(kw, tend - u)
      for (m in seq_len(ncol(kwt))) {
        z <- (if (b1 >= a1) sum(kwt[a1:b1, m]) else 0) +
          (if (b2 >= a2) sum(kwt[a2:b2, m]) else 0)
        out[j + kw + 1L] <- out[j + kw + 1L] +
          c * kth[m] * kwt[abs(j), m] / z
      }
    }
    return(out)
  }
  # A long Laplace tail, with weights down to 1e-9, and a normal kernel.
  shifts <- seq_len(60)
  kwt <- cbind(exp(-shifts / 3), exp(-shifts^2 / (2 * 6^2)))
  kth <- c(0.6, 0.4)
  cases <- list(
    list(y = 30L, tref = 1L, tend = 60L, tobs = 60L),
    list(y = 3L, tref = 1L, tend = 60L, tobs = 60L),
    list(y = 58L, tref = 1L, tend = 60L, tobs = 60L),
    list(y = 30L, tref = 1L, tend = 60L, tobs = 35L),
    list(y = 10L, tref = 5L, tend = 20L, tobs = 20L),
    list(y = 12L, tref = 5L, tend = 20L, tobs = 14L),
    list(y = 70L, tref = 1L, tend = 60L, tobs = 60L)
  )
  for (case in cases) {
    label <- paste(unlist(case), collapse = " ")
    expect_equal(
      fns$epidisttree_kernel_ev(
        case$y, 0.2, kwt, kth, case$tref, case$tend, case$tobs
      ),
      direct(case$y, 0.2, kwt, kth, case$tref, case$tend, case$tobs),
      tolerance = 1e-12, label = label
    )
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

test_that("shared cut kernels match the per-row kernels of the closed form", {
  st <- toy_structure()$st
  fns <- toy_fns()
  pp <- .edt_pairs(st)
  kids <- .edt_kids(st)
  withr::local_seed(611)
  n_shared <- 0L
  for (i in 1:60) {
    D <- sample(c(4L, 7L), 1)
    pars <- random_pars(D, FALSE, FALSE, 4)
    kind <- list(
      "laplace", "normal", c("uniform", "laplace"),
      c("normal", "uniform", "laplace")
    )[[sample.int(4, 1)]]
    theta <- stats::runif(length(kind))
    pars <- toy_errors(pars, kind, theta = theta / sum(theta))
    pars$errorscale <- stats::runif(2, 0.5, 5)
    pars$errorsd <- stats::runif(2, 0.5, 4)
    pars$error_reach <- sample.int(12L, 1)
    pars$perror <- stats::runif(2, 0.05, 0.5)
    x <- random_case(st, D)
    # A window that cuts the kernel at its start, its end, both or neither,
    # and an observation time that cuts it too.
    tref <- min(x$dates, na.rm = TRUE) - sample(0:4, 1)
    win <- max(x$dates, na.rm = TRUE) - tref + 1L + sample(0:4, 1)
    tobs <- x$tobs
    dates <- x$dates
    dates[is.na(dates)] <- .edt_missing_date
    err <- stan_errors(fns, pars)
    pmf <- lapply(pars$pmf, function(m) m[1, ])
    conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
      return(as.vector(.edt_conv_pmf(
        pars$pmf[[pp$pairs[p, 1]]][1, , drop = FALSE],
        pars$pmf[[pp$pairs[p, 2]]][1, , drop = FALSE]
      )))
    })
    rix <- .edt_row_index(
      matrix(dates, 1), 1L, tobs, st, D, length(pmf), pp,
      far = 0L, split = FALSE, kw = pars$error_reach,
      tref = tref, ewin = win
    )
    ix <- stan_index(rix)
    pe <- .edt_event_matrix(pars$perror, NROW(pars$perror), length(dates))[1, ]
    cf <- fns$epidisttree_cf_kinds(
      pe, err$pu, rep(pars$pmiss[1], length(dates)), win, 0L
    )
    kw <- min(pars$error_reach, win - 1L)
    kc <- as.integer(rix$kcut[1, ])
    tend <- tref + win - 1L
    # Each cut's kernel smoothed by every pmf and every pair, as Stan builds
    # them on first use.
    cut_tables <- function(fs) {
      return(lapply(seq_len(max(c(kc, 1L))), function(id) {
        y <- dates[which(kc == id)[1]]
        return(lapply(fs, function(f) {
          if (is.na(y) || y == .edt_missing_date) {
            return(numeric(0))
          }
          return(fns$epidisttree_cut_smooth(
            y, tref, tend, tobs, kw, err$kwt, err$kth, f
          ))
        }))
      }))
    }
    call <- function(kc, skc, sk2c) {
      return(fns$epidisttree_closed_kernel(
        1L, sum(kids$kids[1, ] > 0L), rows(kids$kids), rows(kids$below),
        rows(pp$index), rows(st$pdelay), dates, ix[[1]], 1L, cf, pmf,
        lapply(pmf, cumsum), conv, D, tref, tend, tobs, kw,
        err$kwt[seq_len(kw), , drop = FALSE], err$kth, numeric(0), list(),
        list(), kc, skc, sk2c
      ))
    }
    per_row <- call(rep(0L, length(dates)), list(), list())
    shared <- call(kc, cut_tables(pmf), cut_tables(conv))
    n_shared <- n_shared + sum(kc > 0L)
    for (j in seq_along(per_row)) {
      expect_equal(shared[[j]], per_row[[j]], tolerance = 1e-12,
        label = paste(i, j))
    }
  }
  expect_gt(n_shared, 60L)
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
    tobs <- tcens + sample.int(2 * D + 4, 1)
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
