test_that("rows share a pattern only when their messages are the same", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  # Rows 1 and 2 share relative dates and are far from their observation
  # times, so they share a pattern though those differ. Row 3 is the same
  # but near its observation time. Row 4 differs in its dates.
  dates <- rbind(
    c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L),
    c(0L, 2L, 4L, 6L)
  )
  tobs <- c(40L, 60L, 8L, 40L)
  far <- .edt_row_far(dates, rep(1L, 4), tobs, st, D)
  m <- edt_test_patterns(dates, rep(1L, 4), tobs, far, st, D)
  expect_identical(m[1, ], m[2, ])
  expect_length(unique(m[, 1]), 3L)
  # Another stratum is another pattern.
  m2 <- edt_test_patterns(dates, rep(1L, 4), tobs, far, st, D,
    stratum = c(1L, 2L, 1L, 1L)
  )
  expect_false(m2[1, 1] == m2[2, 1])
  # Each pattern has its own room in the store.
  first <- m2[match(unique(m2[, 1]), m2[, 1]), , drop = FALSE]
  expect_true(all(first[, 3] > first[, 2]))
  expect_true(all(first[-1, 2] >= first[-nrow(first), 3]))
  # The root's own date does not enter the messages to it, so rows that
  # differ only in it, or in when their later dates fall, share a pattern.
  day <- function(x) {
    return(as.Date("2025-01-01") + x)
  }
  ll <- data.frame(
    onset = day(c(0, NA, 1, 0)), report = day(c(2, 5, 4, 2)),
    hosp = day(c(3, 6, 5, 4)), death = day(c(6, 9, 8, 6))
  )
  # Rows with an unrecorded root are scoped under nodes and share by
  # their own patterns, so these rows use the day-level likelihood.
  ix <- .edt_data_index(suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = Inf, max_delay = D,
    quad_nodes = 1L
  )))
  expect_identical(ix$mpat[1:3, 1], rep(ix$mpat[1, 1], 3))
  expect_false(ix$mpat[4, 1] == ix$mpat[1, 1])
  # Grid rows ignore an observation time past their grid and every delay.
  deep <- .edt_delay_structure(deep_delays())
  dd <- rbind(c(0L, 2L, 3L, 5L, 9L), c(0L, 2L, 3L, 5L, 9L))
  far_deep <- .edt_row_far(dd, c(1L, 1L), c(200L, 300L), deep, D)
  md <- edt_test_patterns(dd, c(1L, 1L), c(200L, 300L), far_deep, deep, D)
  expect_identical(md[1, ], md[2, ])
  md <- edt_test_patterns(dd, c(1L, 1L), c(12L, 13L), far_deep, deep, D)
  expect_false(md[1, 1] == md[2, 1])
  # Grid rows also leave the root's own date out, as the root adds its
  # evidence row by row.
  dr <- rbind(
    c(0L, 2L, 3L, 5L, 9L), c(1L, 2L, 3L, 5L, 9L), c(NA, 2L, 3L, 5L, 9L),
    c(0L, 2L, 4L, 5L, 9L)
  )
  far_r <- .edt_row_far(dr, rep(1L, 4), rep(300L, 4), deep, D)
  mr <- edt_test_patterns(dr, rep(1L, 4), rep(300L, 4), far_r, deep, D)
  expect_identical(mr[1:3, 1], rep(mr[1, 1], 3))
  expect_false(mr[4, 1] == mr[1, 1])
  # Their observation time counts, relative to the earliest date below the
  # root, until it passes the grid and every delay from it.
  cap <- 9L + (.edt_reach(deep, D) + deep$depth)[1] + D - 1L
  dc <- dr[c(1L, 2L, 1L, 2L), ]
  check_cap <- function(tobs) {
    far_c <- .edt_row_far(dc, rep(1L, 4), tobs, deep, D)
    return(edt_test_patterns(dc, rep(1L, 4), tobs, far_c, deep, D)[, 1])
  }
  mc <- check_cap(c(cap - 1L, cap - 1L, cap - 2L, cap - 2L))
  expect_identical(mc[1], mc[2])
  expect_false(mc[1] == mc[3])
  mc <- check_cap(c(cap, cap + 1L, cap + 5L, cap))
  expect_identical(mc, rep(mc[1], 4))
})

test_that("shared closed-form messages leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ev <- c("onset", "report", "hosp", "death")
  ll <- shifted_linelist(ev, toy_shift_base())
  dp <- c(toy_dpars(n = 1), pgrowth = 0.05)
  for (primary in c("uniform", "expgrowth", "curve")) {
    for (obs in list(as.Date("2025-01-25"), Inf)) {
      # The daily R reference has no nodes for the time within the day.
      data <- suppressMessages(as_epidist_tree_model(
        ll, toy$delays,
        obs_date = obs, max_delay = D, primary = primary,
        quad_nodes = 1L
      ))
      # Uncensored data with a uniform primary keeps pmiss fixed, so this
      # test still compiles that scalar form.
      if (!(primary == "uniform" && is.infinite(obs))) {
        data <- free_pmiss(data)
      }
      fns <- compile_edt_functions(data)
      pars <- dp[c(names(toy_dpars(n = 1)), if (primary == "expgrowth") {
        "pgrowth"
      })]
      lq <- NULL
      if (primary == "curve") {
        withr::local_seed(11)
        lq <- as.vector(toy_lroot(attr(data, "edt_W"), n = 1))
      }
      ix <- .edt_data_index(data)
      expect_lt(max(ix$mpat[, 1]), nrow(data))
      out <- shared_lpmfs(data, pars, fns, lq)
      label <- paste(primary, format(obs))
      # R builds a growing primary's pmfs its own way, which differs from
      # primarycensored in Stan by about 1e-8.
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = if (primary == "expgrowth") 1e-7 else 1e-8, label = label
      )
      expect_equal(out[["shared"]], out[["alone"]],
        tolerance = 1e-12, label = label
      )
      expect_equal(out[["sliced"]], out[["shared"]],
        tolerance = 1e-12, label = label
      )
    }
  }
})

test_that("shared grid messages leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  delays <- deep_delays()
  D <- 8L
  ev <- c("onset", "report", "hosp", "icu", "death")
  ll <- shifted_linelist(ev, deep_shift_base(), shifts = c(0, 0, 4, 30, 45))
  for (primary in c("expgrowth", "curve")) {
    for (obs in list(as.Date("2025-03-01"), Inf)) {
      # The daily R reference has no nodes for the time within the day.
      data <- suppressMessages(as_epidist_tree_model(
        ll, delays,
        obs_date = obs, max_delay = D, primary = primary,
        quad_nodes = 1L
      ))
      data <- free_pmiss(data)
      expect_false(any(.edt_pairs(attr(data, "structure"))$closed == 1L))
      fns <- compile_edt_functions(data)
      dp <- deep_dpars(data)
      if (primary == "expgrowth") dp$pgrowth <- -0.03
      lq <- NULL
      if (primary == "curve") {
        withr::local_seed(12)
        lq <- as.vector(toy_lroot(attr(data, "edt_W"), n = 1))
      }
      ix <- .edt_data_index(data)
      expect_lt(max(ix$mpat[, 1]), nrow(data))
      out <- shared_lpmfs(data, dp, fns, lq)
      label <- paste(primary, format(obs))
      # R builds a growing primary's pmfs its own way, which differs from
      # primarycensored in Stan by about 1e-8.
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = if (primary == "expgrowth") 1e-7 else 1e-8, label = label
      )
      expect_equal(out[["shared"]], out[["alone"]],
        tolerance = 1e-12, label = label
      )
      expect_equal(out[["sliced"]], out[["shared"]],
        tolerance = 1e-12, label = label
      )
    }
  }
})

test_that("shared grid messages condition on the entry event", {
  skip_if_no_cmdstan()
  delays <- deep_delays()
  D <- 8L
  ev <- c("onset", "report", "hosp", "icu", "death")
  # Everyone in the line list has had the entry event, here hosp.
  base <- Filter(function(x) !is.na(x[3]), deep_shift_base())
  ll <- shifted_linelist(ev, base, shifts = c(0, 0, 4, 30, 45))
  for (obs in list(as.Date("2025-03-01"), Inf)) {
    data <- suppressMessages(as_epidist_tree_model(
      ll, delays,
      obs_date = obs, max_delay = D, primary = "expgrowth", entry = "hosp",
      quad_nodes = 1L
    ))
    data <- free_pmiss(data)
    fns <- compile_edt_functions(data)
    dp <- deep_dpars(data)
    dp$pgrowth <- -0.03
    ix <- .edt_data_index(data)
    expect_lt(max(ix$mpat[, 1]), nrow(data))
    out <- shared_lpmfs(data, dp, fns)
    label <- format(obs)
    expect_equal(out[["shared"]], out[["expected"]],
      tolerance = 1e-7, label = label
    )
    expect_equal(out[["shared"]], out[["alone"]],
      tolerance = 1e-12, label = label
    )
  }
})

test_that("shared grid messages match brute force at depth three", {
  skip_if_no_cmdstan()
  delays <- deep_delays()
  D <- 6L
  ev <- c("onset", "report", "hosp", "icu", "death")
  ll <- shifted_linelist(ev, deep_shift_base(), shifts = c(0, 0, 4, 30))
  for (obs in list(as.Date("2025-02-20"), Inf)) {
    data <- suppressMessages(as_epidist_tree_model(
      ll, delays,
      obs_date = obs, max_delay = D, primary = "uniform", quad_nodes = 1L
    ))
    data <- free_pmiss(data)
    st <- attr(data, "structure")
    fns <- compile_edt_functions(data)
    dp <- deep_dpars(data)
    dp <- dp[setdiff(names(dp), names(.edt_fixed(data)))]
    prep <- mock_prep(data, dp)
    cache <- .edt_cache_of(prep)
    brute <- sum(vapply(seq_len(nrow(data)), function(i) {
      rw <- .edt_prep_row(i, prep, cache)
      tobs <- if (.edt_is_inf(rw$tobs)) Inf else rw$tobs
      return(rw$n * brute_loglik(
        rw$dates, rw$g, tobs, rw$tref, rw$win, rw$pars, st, D,
        entry = rw$entry, ewin = rw$ewin
      ))
    }, numeric(1)))
    ix <- .edt_data_index(data)
    expect_lt(max(ix$mpat[, 1]), nrow(data))
    lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
    expect_equal(lp, brute, tolerance = 1e-8, label = format(obs))
  }
})

test_that("shared tables of scoped rows leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  delays <- deep_delays()
  D <- 8L
  ev <- c("onset", "report", "hosp", "icu", "death")
  ll <- shifted_linelist(ev, deep_shift_base(), shifts = c(0, 0, 4, 30, 45))
  for (primary in c("expgrowth", "uniform")) {
    for (obs in list(as.Date("2025-03-01"), Inf)) {
      data <- suppressMessages(as_epidist_tree_model(
        ll, delays,
        obs_date = obs, max_delay = D, primary = primary, quad_nodes = 3L
      ))
      data <- free_pmiss(data)
      fns <- compile_edt_functions(data)
      dp <- deep_dpars(data)
      if (primary == "expgrowth") dp$pgrowth <- -0.03
      ix <- .edt_data_index(data)
      expect_gt(sum(ix$scoped), 0)
      # Scoped rows share the root message of wrong records by pattern,
      # whatever their observation time.
      late <- ix$late[ix$scoped > 0]
      expect_true(all(late > 0))
      expect_lt(length(unique(late)), length(late))
      # Scoped rows share patterns and tables.
      expect_lt(max(ix$mpat[ix$scoped > 0, 1]), nrow(data))
      expect_gt(sum(ix$kmsg[ix$scoped > 0, c(1, 4)] > 0), 0)
      out <- shared_lpmfs(data, dp, fns)
      # The R reference has no nodes, so shared rows are checked against
      # unshared ones.
      label <- paste(primary, format(obs))
      expect_equal(out[["shared"]], out[["alone"]],
        tolerance = 1e-12, label = label
      )
      expect_equal(out[["sliced"]], out[["shared"]],
        tolerance = 1e-12, label = label
      )
    }
  }
})

test_that("rows differing in whether the root is recorded share no pattern", {
  deep <- .edt_delay_structure(deep_delays())
  D <- 6L
  ev <- deep$events
  # A hosp that is unrecorded with icu recorded below it is integrated over
  # its time within the day only when something outside its subtree is
  # recorded, here the root.
  dates <- rbind(
    c(0L, NA, 3L, NA, NA), c(NA, NA, 3L, NA, NA)
  )
  colnames(dates) <- ev
  dates <- dates[, ev]
  dates[is.na(dates)] <- .edt_missing_date
  g <- rep(1L, 2)
  tobs <- rep(Inf, 2)
  far <- .edt_row_far(dates, g, tobs, deep, D)
  scoped <- .edt_row_scope(dates, g, deep, 3L)
  expect_identical(scoped, c(1L, 0L))
  m <- edt_test_patterns(dates, g, tobs, far, deep, D, scoped = scoped)
  expect_false(m[1, 1] == m[2, 1])
})

test_that("rows with different offsets never share messages", {
  skip_if_no_cmdstan()
  cases <- list(
    closed = list(
      delays = toy_structure()$delays, D = 6L,
      ev = c("onset", "report", "hosp", "death"),
      base = toy_shift_base(), shifts = c(0, 0, 3, 7, 12),
      obs = as.Date("2025-01-25"), perror_ev = "hosp"
    ),
    grid = list(
      delays = deep_delays(), D = 8L,
      ev = c("onset", "report", "hosp", "icu", "death"),
      base = deep_shift_base(), shifts = c(0, 0, 4, 30, 45),
      obs = as.Date("2025-03-01"), perror_ev = "icu"
    )
  )
  # The daily R reference has no nodes, so it checks only the day-level
  # fit. Sharing must not change the result with nodes either.
  for (qn in c(1L, 5L)) {
    for (case in names(cases)) {
      cs <- cases[[case]]
      ll <- shifted_linelist(cs$ev, cs$base, shifts = cs$shifts)
      # Copies of a row at different shifts share a relative pattern, and
      # half of them have a different covariate.
      n_base <- length(cs$base)
      ll$x <- rep(c(0, 1, 0, 1, 0), each = n_base)
      raw <- suppressMessages(as_epidist_tree_model(
        ll, cs$delays,
        obs_date = cs$obs, max_delay = cs$D, primary = "uniform",
        quad_nodes = qn
      ))
      perror_off <- paste0("perror", cs$perror_ev)
      f <- brms::bf(mu ~ 1, pmissdeath ~ x) +
        brms::lf(stats::as.formula(paste(perror_off, "~ x")))
      fam <- epidist::epidist_family(raw, brms::lognormal())
      agg <- suppressMessages(epidist::epidist_transform_data_model(
        raw, fam, epidist::epidist_formula(raw, fam, f)
      ))
      ix <- .edt_data_index(agg)
      # Messages are still shared, but never between rows whose offsets
      # differ.
      shared <- ix$mpat[, 1] > 0
      expect_lt(length(unique(ix$mpat[shared, 1])), sum(shared), label = case)
      by_pattern <- tapply(agg$x[shared], ix$mpat[shared, 1], function(v) {
        return(length(unique(v)))
      })
      expect_true(all(by_pattern == 1), label = case)

      dp <- deep_dpars(agg)
      by_row <- list(-1 + 1.5 * agg$x, 0.8 * agg$x)
      names(by_row) <- c("pmissdeath", perror_off)
      fns <- compile_edt_functions(agg)
      args <- edt_lpmf_args(agg, c(dp, by_row))
      alone <- args
      # No row shares its messages: every pattern is 0.
      alone$cix <- lapply(alone$cix, function(x) {
        x[1:3] <- 0L
        return(x)
      })
      prep <- mock_prep(agg, c(dp, lapply(by_row, function(v) v[1])))
      for (dpar in names(by_row)) {
        prep$dpars[[dpar]] <- matrix(by_row[[dpar]], nrow = 1)
      }
      expected <- sum(vapply(
        seq_len(nrow(agg)), .edt_log_lik, numeric(1),
        prep = prep
      ))
      lp <- do.call(fns$tree_lpmf, args)
      if (qn == 1L) {
        expect_equal(lp, expected, tolerance = 1e-8, label = case)
      }
      expect_equal(lp, do.call(fns$tree_lpmf, alone),
        tolerance = 1e-12, label = case
      )
    }
  }
})
