# Rows that differ only in where they fall in calendar time share their
# messages below the root. These tests check that sharing them leaves the
# likelihood unchanged.

# Toy line list rows with the same dates relative to their earliest, placed
# at several calendar positions and some repeated, in onset, report, hosp
# and death order.
# The data with `pmiss` a parameter rather than fixed. Data with no row
# censored fixes it, which compiles a different model. Leaving it free
# gives every observation time of a model the same Stan code, so the tests
# compile it once.
free_pmiss <- function(data) {
  fixed <- .edt_fixed(data)
  fixed$pmiss <- NULL
  attr(data, "edt_fixed") <- fixed
  return(data)
}

shifted_linelist <- function(events, base, shifts = c(0, 0, 3, 7, 12)) {
  day0 <- as.Date("2025-01-01")
  out <- do.call(rbind, lapply(shifts, function(s) {
    m <- do.call(rbind, base) + s
    d <- as.data.frame(lapply(seq_len(ncol(m)), function(e) day0 + m[, e]))
    names(d) <- events
    return(d)
  }))
  rownames(out) <- NULL
  return(out)
}

toy_shift_base <- function() {
  return(list(
    c(0, 2, 3, 6), c(0, 2, NA, 5), c(NA, 1, 0, 4), c(0, 1, 2, NA),
    c(NA, 0, NA, NA), c(0, 9, 1, 2), c(1, 2, 3, 6), c(0, NA, NA, NA)
  ))
}

# A tree of depth three, which the closed form does not cover.
deep_delays <- function() {
  return(with_families(epidisttree_delays(
    from = c("onset", "onset", "hosp", "icu"),
    to = c("report", "hosp", "icu", "death"),
    name = c("a", "oh", "hi", "id")
  )))
}

deep_shift_base <- function() {
  return(list(
    c(0, 2, 3, 5, 9), c(0, 1, NA, NA, 7), c(NA, 2, 0, 1, NA),
    c(0, 12, 1, 3, NA), c(NA, NA, NA, 0, 4),
    # Rows that differ from the first only in the root's date, including a
    # root long before every other record and one after them all, and a
    # row with only its root recorded.
    c(1, 2, 3, 5, 9), c(NA, 2, 3, 5, 9), c(-30, 0, 1, 3, 7),
    c(12, 0, 1, 2, 5), c(0, NA, NA, NA, NA)
  ))
}

deep_dpars <- function(data) {
  dps <- unlist(.edt_delay_dpars(attr(data, "delays")))
  out <- as.list(ifelse(startsWith(dps, "mu"), 1, 0.6))
  names(out) <- dps
  return(c(out, list(perror = 0.1, pmiss = 0.2)))
}

# The lpmf of `args` summed over row slices, as `reduce_sum` calls it.
# `dpars` names the parameters, which are by row.
sliced_lpmf <- function(fns, args, dpars, slices) {
  n_e <- sum(grepl("^d[0-9]+$", names(args)))
  by_rows <- c(
    "y", "g", "tobs", "tcens", "tref", "win", "ewin",
    paste0("d", seq_len(n_e)), "stratum", "w", dpars
  )
  return(sum(vapply(slices, function(i) {
    sl <- args
    sl[by_rows] <- lapply(args[by_rows], `[`, i)
    sl$start <- min(i)
    return(do.call(fns$tree_lpmf, sl))
  }, numeric(1))))
}

# The Stan lpmf of `data` with shared messages, with every row building its
# own, and the R likelihood summed over rows.
shared_lpmfs <- function(data, dp, fns, lq = NULL) {
  # Parameters the data fixes, such as pmiss without censoring, take their
  # fixed value.
  dp <- dp[setdiff(names(dp), names(.edt_fixed(data)))]
  prep_data <- data
  dpars <- dp
  if (!is.null(lq)) {
    attr(prep_data, "root_lq") <- lq
    dpars <- c(dp, lroot = 0)
  }
  prep <- mock_prep(prep_data, dp)
  expected <- sum(vapply(
    seq_len(nrow(data)), .edt_log_lik, numeric(1),
    prep = prep
  ))
  lpmf_args <- edt_lpmf_args(data, dpars)
  if (!is.null(lq)) lpmf_args$lq <- matrix(lq, ncol = 1L)
  alone <- lpmf_args
  # No row shares its messages: every pattern is 0.
  alone$cix <- lapply(alone$cix, function(x) {
    x[1:3] <- 0L
    return(x)
  })
  n <- nrow(data)
  return(c(
    shared = do.call(fns$tree_lpmf, lpmf_args),
    alone = do.call(fns$tree_lpmf, alone),
    sliced = sliced_lpmf(
      fns, lpmf_args, names(dpars), list(seq_len(n %/% 3), (n %/% 3 + 1):n)
    ),
    expected = expected
  ))
}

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
  m <- .edt_row_patterns(dates, rep(1L, 4), tobs, far, st, D)
  expect_identical(m[1, ], m[2, ])
  expect_length(unique(m[, 1]), 3L)
  # Another stratum is another pattern.
  m2 <- .edt_row_patterns(dates, rep(1L, 4), tobs, far, st, D,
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
  md <- .edt_row_patterns(dd, c(1L, 1L), c(200L, 300L), far_deep, deep, D)
  expect_identical(md[1, ], md[2, ])
  md <- .edt_row_patterns(dd, c(1L, 1L), c(12L, 13L), far_deep, deep, D)
  expect_false(md[1, 1] == md[2, 1])
  # Grid rows also leave the root's own date out, as the root adds its
  # evidence row by row.
  dr <- rbind(
    c(0L, 2L, 3L, 5L, 9L), c(1L, 2L, 3L, 5L, 9L), c(NA, 2L, 3L, 5L, 9L),
    c(0L, 2L, 4L, 5L, 9L)
  )
  far_r <- .edt_row_far(dr, rep(1L, 4), rep(300L, 4), deep, D)
  mr <- .edt_row_patterns(dr, rep(1L, 4), rep(300L, 4), far_r, deep, D)
  expect_identical(mr[1:3, 1], rep(mr[1, 1], 3))
  expect_false(mr[4, 1] == mr[1, 1])
  # Their observation time counts, relative to the earliest date below the
  # root, until it passes the grid and every delay from it.
  cap <- 9L + (.edt_reach(deep, D) + deep$depth)[1] + D - 1L
  dc <- dr[c(1L, 2L, 1L, 2L), ]
  check_cap <- function(tobs) {
    far_c <- .edt_row_far(dc, rep(1L, 4), tobs, deep, D)
    return(.edt_row_patterns(dc, rep(1L, 4), tobs, far_c, deep, D)[, 1])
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
  m <- .edt_row_patterns(dates, g, tobs, far, deep, D, scoped = scoped)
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

# Rows whose children of the root match in some patterns and differ in
# others, in onset, report, hosp and death order. The first two differ only
# in the report, the first and third only in the days from hosp to death.
tabled_base <- function() {
  return(list(
    c(0, 2, 3, 6), c(0, 4, 3, 6), c(0, 2, 3, 7), c(0, 2, 3, NA),
    c(0, 7, 3, NA), c(0, 2, NA, 6), c(0, NA, NA, 6), c(0, 2, NA, NA),
    c(NA, 2, 3, 6), c(NA, 5, 4, 6), c(0, NA, 3, 6), c(NA, NA, NA, 6)
  ))
}

test_that("rows share the table of a child of the root they have in common", {
  st <- toy_structure()$st
  D <- 6L
  dates <- do.call(rbind, tabled_base())
  # Columns in the order of the structure's events.
  dates <- dates[, match(st$events, c("onset", "report", "hosp", "death"))]
  dates[is.na(dates)] <- .edt_missing_date
  n <- nrow(dates)
  g <- rep(1L, n)
  far <- .edt_row_far(dates, g, rep(Inf, n), st, D)
  km <- .edt_row_kid_tables(dates, g, rep(Inf, n), far, st, D, rep(1L, n))
  # A child of the root and its leaf: report, and hosp with death.
  expect_identical(ncol(km), 6L)
  # Rows 1 and 2 differ only in the report's date, which a table does not
  # depend on, so share both children. Rows 1 and 3 differ only in the days
  # from hosp to death, so share the report only.
  expect_identical(km[1, ], km[2, ])
  expect_identical(km[1, 1:3], km[3, 1:3])
  expect_false(km[1, 4] == km[3, 4])
  # Fewer tables than children, and none overlap in the store.
  used <- km[, c(1, 4)] > 0
  tables <- unique(rbind(km[, 1:3], km[, 4:6]))
  tables <- tables[tables[, 1] > 0, , drop = FALSE]
  expect_lt(nrow(tables), sum(used))
  tables <- tables[order(tables[, 2]), ]
  expect_true(all(tables[-1, 2] >= tables[-nrow(tables), 2] +
    tables[-nrow(tables), 3]))
  # A table with nothing recorded is one value, and one with records runs
  # from the delays' reach before them to one day after the last.
  expect_identical(km[8, 6], 1L)
  expect_identical(km[1, 3], 9L)
  expect_identical(km[1, 6], 18L)
  # Another stratum is another table.
  km2 <- .edt_row_kid_tables(
    dates, g, rep(Inf, n), far, st, D, c(1L, 2L, rep(1L, n - 2L))
  )
  expect_false(km2[1, 4] == km2[2, 4])
  # A row near its observation time has a table for each child, which
  # depends on the days from the child's first record to that time too.
  tobs <- rep(8L, n)
  near <- .edt_row_far(dates, g, tobs, st, D)
  expect_true(all(near == 0L))
  kn <- .edt_row_kid_tables(dates, g, tobs, near, st, D, rep(1L, n))
  expect_true(all(kn[, c(1, 4)] > 0L))
  # Rows 1 and 2 differ in the report's date, so in its days to the
  # observation time, but not in those of hosp and death.
  expect_false(kn[1, 1] == kn[2, 1])
  expect_identical(kn[1, 4:6], kn[2, 4:6])
  # Rows 1 and 6 have the same days to the observation time for a report
  # (8 - 2 here), so share it.
  expect_identical(kn[1, 1:3], kn[6, 1:3])
  expect_identical(kn[1, 3], 6L + 6L + 3L)
  # With nothing recorded the table runs from the delay's reach before the
  # observation time to one day after it.
  expect_identical(kn[8, 6], 6L + 6L + 3L)
  # Rows far from the observation time do not depend on it.
  far_t <- .edt_row_far(dates, g, rep(500L, n), st, D)
  expect_identical(
    .edt_row_kid_tables(dates, g, rep(500L, n), far_t, st, D, rep(1L, n)), km
  )
})

test_that("rows share the table of a subtree of any depth", {
  deep <- .edt_delay_structure(deep_delays())
  D <- 6L
  ev <- deep$events
  # onset is the root, with hosp, icu and death below it in a chain and
  # report beside them.
  dates <- rbind(
    c(0L, 2L, 3L, 5L, 9L), c(0L, 2L, 3L, 7L, 9L), c(1L, 3L, 4L, 5L, 10L),
    c(0L, 2L, 4L, 5L, 9L), c(0L, 2L, 3L, 5L, 8L)
  )
  colnames(dates) <- ev
  n <- nrow(dates)
  g <- rep(1L, n)
  tobs <- rep(Inf, n)
  far <- .edt_row_far(dates, g, tobs, deep, D)
  kt <- .edt_row_kid_tables(dates, g, tobs, far, deep, D, rep(1L, n))
  kids <- .edt_kids(deep)$kids[1, ]
  q <- match(match("hosp", ev), kids[kids > 0])
  at <- 3L * (q - 1L) + 1L
  # Rows 1 to 3 differ only in the report date or a shift of everything,
  # so share the table of the chain hosp, icu, death.
  expect_identical(kt[1:3, at], rep(kt[1, at], 3))
  # A change inside the chain is another table.
  expect_false(kt[4, at] == kt[1, at])
  expect_false(kt[5, at] == kt[1, at])
  # The table runs a reach of three delays before the first record.
  expect_identical(kt[1, at + 2L], 9L - 2L + 3L * D + 3L)
  # Without a record below or an observation time it is one value.
  none <- matrix(.edt_missing_date, 1, ncol(dates))
  none[1, 1] <- 0L
  kn <- .edt_row_kid_tables(
    none, 1L, Inf, .edt_row_far(none, 1L, Inf, deep, D), deep, D, 1L
  )
  expect_identical(kn[1, at + 2L], 1L)
})

test_that("kernel errors share tables of rows the window does not cut", {
  st <- toy_structure()$st
  D <- 6L
  kw <- 2L
  dates <- do.call(rbind, tabled_base())
  dates <- dates[, match(st$events, c("onset", "report", "hosp", "death"))]
  dates[is.na(dates)] <- .edt_missing_date
  n <- nrow(dates)
  g <- rep(1L, n)
  tobs <- rep(Inf, n)
  far <- .edt_row_far(dates, g, tobs, st, D, kw)
  tabs <- function(tref, ewin) {
    return(.edt_row_kid_tables(
      dates, g, tobs, far, st, D, rep(1L, n),
      kw = kw, tref = tref,
      ewin = ewin
    ))
  }
  # Far from the ends of the window the tables are those without a
  # kernel, longer by the kernel's shift each way.
  wide <- tabs(rep(-50L, n), rep(200L, n))
  plain <- .edt_row_kid_tables(dates, g, tobs, far, st, D, rep(1L, n))
  expect_identical(wide[, c(1L, 4L)], plain[, c(1L, 4L)])
  # A constant message with no record stays one value.
  len <- plain[, c(3L, 6L)]
  expect_identical(wide[, c(3L, 6L)], len + 2L * kw * (len > 1L))
  # Rows with the same dates and a window end within the reach of a record
  # do not share a table with those whose window does not.
  dup <- c(1L, 1L)
  rows2 <- .edt_row_kid_tables(
    dates[dup, ], g[dup], tobs[dup], far[dup], st, D, rep(1L, 2),
    kw = kw,
    tref = c(-50L, 0L), ewin = rep(200L, 2)
  )
  expect_false(rows2[1, 1] == rows2[2, 1])
  # Windows whose ends are further than twice the shift from every record
  # agree whatever their length.
  other <- tabs(rep(-100L, n), rep(500L, n))
  expect_identical(other[, c(1L, 4L)], wide[, c(1L, 4L)])
  # The distances stop at the kernel's reach.
  off <- .edt_kernel_offsets(c(0L, 3L, 9L, 50L), 0L, 20L, Inf, kw)
  expect_identical(unname(off[, 1]), c(0L, 3L, 4L, 4L))
  expect_identical(unname(off[, 2]), c(4L, 4L, 4L, -1L))
  expect_identical(unname(off[, 3]), rep(2L, 4L))
})

test_that("kernel errors share patterns of rows the window does not cut", {
  st <- toy_structure()$st
  D <- 6L
  kw <- 2L
  dates <- rbind(
    c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L)
  )
  g <- rep(1L, 3)
  tobs <- rep(Inf, 3)
  far <- .edt_row_far(dates, g, tobs, st, D, kw)
  m <- .edt_row_patterns(
    dates, g, tobs, far, st, D,
    kw = kw, tref = c(-50L, -80L, -1L),
    ewin = rep(300L, 3)
  )
  expect_identical(m[1, ], m[2, ])
  expect_false(m[1, 1] == m[3, 1])
  expect_true(all(m[, 1] > 0L))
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
      # The daily R reference has no nodes for the time within the day.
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

test_that("shared tables with kernel errors leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ev <- c("onset", "report", "hosp", "death")
  ll <- shifted_linelist(
    ev, tabled_base(),
    shifts = c(0, 0, 3, 9, 25, 40, 60)
  )
  # The daily R reference has no nodes, so it checks only one node.
  # Sharing must not change the result with nodes either.
  for (qn in c(1L, 5L)) {
    for (error in list("laplace", c("uniform", "normal"))) {
      for (obs in list(as.Date("2025-04-15"), as.Date("2025-05-20"), Inf)) {
        data <- suppressMessages(as_epidist_tree_model(
          ll, toy$delays,
          obs_date = obs, max_delay = D, primary = "uniform",
          quad_nodes = qn
        ))
        data <- free_pmiss(data)
        attr(data, "error") <- error
        attr(data, "error_reach") <- .edt_error_reach(error)
        fns <- compile_edt_functions(data)
        dp <- toy_dpars(n = 1)
        dp$perror <- 0.3
        spec <- .edt_dpar_spec(data)
        extra <- list(errorscale = 2, errorsd = 1.5, errorthetanormal = 0.4)
        dp <- c(dp, extra[intersect(names(extra), spec$dpars)])
        ix <- .edt_data_index(data)
        label <- paste(toString(error), format(obs), qn)
        expect_gt(sum(ix$kmsg[, c(1, 4)] > 0), 0)
        out <- shared_lpmfs(data, dp, fns)
        if (qn == 1L) {
          expect_equal(out[["shared"]], out[["expected"]],
            tolerance = 1e-8, label = label
          )
        }
        expect_equal(out[["shared"]], out[["alone"]],
          tolerance = 1e-12, label = label
        )
        expect_equal(out[["sliced"]], out[["shared"]],
          tolerance = 1e-12, label = label
        )
      }
    }
  }
})

test_that("a covariate on one delay splits tables only where it matters", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ev <- c("onset", "report", "hosp", "death")
  ll <- shifted_linelist(ev, tabled_base(), shifts = c(0, 0, 3, 9, 25))
  ll$x <- rep(c(0, 1, 0, 1, 0), each = length(tabled_base()))
  # The daily R reference has no nodes for the time within the day.
  raw <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-04-15"), max_delay = D, primary = "uniform",
    quad_nodes = 1L
  ))
  fam <- epidist::epidist_family(raw, brms::lognormal())
  f <- brms::bf(mu ~ 1) + brms::lf(muoh ~ x)
  agg <- suppressMessages(epidist::epidist_transform_data_model(
    raw, fam, epidist::epidist_formula(raw, fam, f)
  ))
  ix <- .edt_data_index(agg)
  # Rows with a different covariate never share a table.
  for (col in c(1, 4)) {
    tid <- ix$kmsg[, col]
    by_table <- tapply(agg$x[tid > 0], tid[tid > 0], function(v) {
      return(length(unique(v)))
    })
    expect_true(all(by_table == 1))
    expect_lt(length(by_table), sum(tid > 0))
  }
  dp <- deep_dpars(agg)
  dp <- dp[setdiff(names(dp), names(.edt_fixed(agg)))]
  by_row <- list(muoh = 0.5 + 0.7 * agg$x)
  fns <- compile_edt_functions(agg)
  args <- edt_lpmf_args(agg, c(dp[setdiff(names(dp), "muoh")], by_row))
  alone <- args
  alone$cix <- lapply(alone$cix, function(x) {
    x[1:3] <- 0L
    return(x)
  })
  prep <- mock_prep(agg, dp)
  prep$dpars$muoh <- matrix(by_row$muoh, nrow = 1)
  expected <- sum(vapply(
    seq_len(nrow(agg)), .edt_log_lik, numeric(1),
    prep = prep
  ))
  lp <- do.call(fns$tree_lpmf, args)
  expect_equal(lp, expected, tolerance = 1e-8)
  expect_equal(lp, do.call(fns$tree_lpmf, alone), tolerance = 1e-12)
})

test_that("a pathway with fewer children has no table for the rest", {
  st <- .edt_delay_structure(epidisttree_delays(
    from = c("onset", "onset", "hosp"), to = c("report", "hosp", "death"),
    pathway = list(c("a", "b"), "b", "b"), name = c("a", "oh", "hd")
  ))
  # Pathway 1 has the report only, the others hosp and death too, with a
  # long limit on the report so a wrong size would show.
  g <- c(1L, 2L, 1L)
  by_name <- rbind(
    c(onset = 0L, report = 2L, hosp = NA, death = NA),
    c(onset = 0L, report = 2L, hosp = 3L, death = 6L),
    c(onset = 0L, report = 5L, hosp = NA, death = NA)
  )
  dates <- unname(by_name[, st$events])
  dates[is.na(dates)] <- .edt_missing_date
  D <- c(30L, 6L, 6L)
  far <- .edt_row_far(dates, g, rep(Inf, 3), st, D)
  km <- .edt_row_kid_tables(
    dates, g, rep(Inf, 3), far, st, D, rep(1L, 3)
  )
  n_kids <- ncol(km) / 3
  expect_gte(n_kids, 1L)
  # Row 2's report child is the same table as row 1's, at its own length.
  expect_identical(km[1, 3], 30L + 3L)
  expect_identical(km[1, 1:3], km[3, 1:3])
  if (n_kids > 1L) expect_identical(km[1, 4:6], c(0L, 0L, 0L))
})
