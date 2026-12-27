test_that("rows share a pattern only when their messages are the same", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  # Rows 1 and 2 share relative dates and their events have all occurred, so
  # they share a pattern though their observation times differ. Row 3 is the
  # same but pending. Row 4 differs in its dates.
  dates <- rbind(
    c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L),
    c(0L, 2L, 4L, 6L)
  )
  tobs <- c(40L, 60L, 8L, 40L)
  all_occurred_key <- .edt_all_occurred_key(dates, rep(1L, 4), tobs, st, D)
  m <- edt_test_patterns(dates, rep(1L, 4), tobs, all_occurred_key, st, D)
  expect_identical(m[1, ], m[2, ])
  expect_length(unique(m[, 1]), 3L)
  # Another stratum is another pattern.
  m2 <- edt_test_patterns(dates, rep(1L, 4), tobs, all_occurred_key, st, D,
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
  # Rows with an unrecorded root are within-day rows under nodes and share by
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
  key_deep <- .edt_all_occurred_key(dd, c(1L, 1L), c(200L, 300L), deep, D)
  md <- edt_test_patterns(dd, c(1L, 1L), c(200L, 300L), key_deep, deep, D)
  expect_identical(md[1, ], md[2, ])
  md <- edt_test_patterns(dd, c(1L, 1L), c(12L, 13L), key_deep, deep, D)
  expect_false(md[1, 1] == md[2, 1])
  # Grid rows also leave the root's own date out, as the root adds its
  # evidence row by row.
  dr <- rbind(
    c(0L, 2L, 3L, 5L, 9L), c(1L, 2L, 3L, 5L, 9L), c(NA, 2L, 3L, 5L, 9L),
    c(0L, 2L, 4L, 5L, 9L)
  )
  key_r <- .edt_all_occurred_key(dr, rep(1L, 4), rep(300L, 4), deep, D)
  mr <- edt_test_patterns(dr, rep(1L, 4), rep(300L, 4), key_r, deep, D)
  expect_identical(mr[1:3, 1], rep(mr[1, 1], 3))
  expect_false(mr[4, 1] == mr[1, 1])
  # Their observation time counts, relative to the earliest date below the
  # root, until it passes the grid and every delay from it.
  cap <- 9L + (.edt_reach(deep, D) + deep$depth)[1] + D - 1L
  dc <- dr[c(1L, 2L, 1L, 2L), ]
  check_cap <- function(tobs) {
    key_c <- .edt_all_occurred_key(dc, rep(1L, 4), tobs, deep, D)
    return(edt_test_patterns(dc, rep(1L, 4), tobs, key_c, deep, D)[, 1])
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
      # One node is the day-level likelihood.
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
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = 1e-8, label = label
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
      # One node is the day-level likelihood.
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
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = 1e-8, label = label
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
      tolerance = 1e-8, label = label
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

test_that("shared tables of within-day rows leave the lpmf unchanged", {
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
      expect_gt(sum(ix$within_day), 0)
      # Scoped rows share the root message of wrong records by pattern,
      # whatever their observation time.
      all_wrong_key <- ix$all_wrong_key[ix$within_day > 0]
      expect_true(all(all_wrong_key > 0))
      expect_lt(length(unique(all_wrong_key)), length(all_wrong_key))
      # Scoped rows share patterns and tables.
      expect_lt(max(ix$mpat[ix$within_day > 0, 1]), nrow(data))
      expect_gt(sum(ix$kmsg[ix$within_day > 0, c(1, 4)] > 0), 0)
      out <- shared_lpmfs(data, dp, fns)
      label <- paste(primary, format(obs))
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = 1e-8, label = label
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
  all_occurred_key <- .edt_all_occurred_key(dates, g, tobs, deep, D)
  within_day <- .edt_row_within_day(dates, g, deep, 3L)
  expect_identical(within_day, c(1L, 0L))
  m <- edt_test_patterns(
    dates, g, tobs, all_occurred_key, deep, D,
    within_day = within_day
  )
  expect_false(m[1, 1] == m[2, 1])
})

test_that("shared tables of the root children leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ev <- c("onset", "report", "hosp", "death")
  ll <- shifted_linelist(ev, tabled_base(), shifts = c(0, 0, 3, 9, 25))
  dp <- c(toy_dpars(n = 1), pgrowth = 0.05)
  for (primary in c("curve", "expgrowth")) {
    for (obs in list(as.Date("2025-02-20"), Inf)) {
      # One node is the day-level likelihood.
      data <- suppressMessages(as_epidist_tree_model(
        ll, toy$delays,
        obs_date = obs, max_delay = D, primary = primary,
        quad_nodes = 1L
      ))
      data <- free_pmiss(data)
      fns <- compile_edt_functions(data)
      pars <- dp[c(names(toy_dpars(n = 1)), if (primary == "expgrowth") {
        "pgrowth"
      })]
      lq <- NULL
      if (primary == "curve") {
        withr::local_seed(13)
        lq <- as.vector(toy_lroot(attr(data, "edt_W"), n = 1))
      }
      ix <- .edt_data_index(data)
      expect_gt(sum(ix$kmsg[, c(1, 4)] > 0), 0)
      out <- shared_lpmfs(data, pars, fns, lq)
      label <- paste(primary, format(obs))
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = 1e-8, label = label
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

test_that("shared grid tables match unshared on random rows", {
  skip_if_no_cmdstan()
  expect_shared_random("uniform")
})
