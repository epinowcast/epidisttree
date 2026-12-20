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
  km <- edt_test_kid_tables(dates, g, rep(Inf, n), far, st, D, rep(1L, n))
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
  km2 <- edt_test_kid_tables(
    dates, g, rep(Inf, n), far, st, D, c(1L, 2L, rep(1L, n - 2L))
  )
  expect_false(km2[1, 4] == km2[2, 4])
  # A row near its observation time has a table for each child, which
  # depends on the days from the child's first record to that time too.
  tobs <- rep(8L, n)
  near <- .edt_row_far(dates, g, tobs, st, D)
  expect_true(all(near == 0L))
  kn <- edt_test_kid_tables(dates, g, tobs, near, st, D, rep(1L, n))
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
    edt_test_kid_tables(dates, g, rep(500L, n), far_t, st, D, rep(1L, n)), km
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
  kt <- edt_test_kid_tables(dates, g, tobs, far, deep, D, rep(1L, n))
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
  kn <- edt_test_kid_tables(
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
    return(edt_test_kid_tables(
      dates, g, tobs, far, st, D, rep(1L, n),
      kw = kw, tref = tref,
      ewin = ewin
    ))
  }
  # Far from the ends of the window the tables are those without a
  # kernel, longer by the kernel's shift each way.
  wide <- tabs(rep(-50L, n), rep(200L, n))
  plain <- edt_test_kid_tables(dates, g, tobs, far, st, D, rep(1L, n))
  expect_identical(wide[, c(1L, 4L)], plain[, c(1L, 4L)])
  # A constant message with no record stays one value.
  len <- plain[, c(3L, 6L)]
  expect_identical(wide[, c(3L, 6L)], len + 2L * kw * (len > 1L))
  # Rows with the same dates and a window end within the reach of a record
  # do not share a table with those whose window does not.
  dup <- c(1L, 1L)
  rows2 <- edt_test_kid_tables(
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
  m <- edt_test_patterns(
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
  km <- edt_test_kid_tables(
    dates, g, rep(Inf, 3), far, st, D, rep(1L, 3)
  )
  n_kids <- ncol(km) / 3
  expect_gte(n_kids, 1L)
  # Row 2's report child is the same table as row 1's, at its own length.
  expect_identical(km[1, 3], 30L + 3L)
  expect_identical(km[1, 1:3], km[3, 1:3])
  if (n_kids > 1L) expect_identical(km[1, 4:6], c(0L, 0L, 0L))
})

test_that("shared grid tables with kernel errors leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  delays <- deep_delays()
  D <- 8L
  ev <- c("onset", "report", "hosp", "icu", "death")
  ll <- shifted_linelist(ev, deep_shift_base(), shifts = c(0, 0, 4, 30, 45))
  # Nodes make rows scoped, and the deep tree has no closed form, so both
  # build their tables on the grid.
  for (qn in c(1L, 5L)) {
    for (primary in c("expgrowth", "curve")) {
      for (error in list("laplace", c("uniform", "normal"))) {
        for (obs in list(as.Date("2025-03-01"), Inf)) {
          data <- suppressMessages(as_epidist_tree_model(
            ll, delays,
            obs_date = obs, max_delay = D, primary = primary,
            quad_nodes = qn
          ))
          data <- free_pmiss(data)
          attr(data, "error") <- error
          attr(data, "error_reach") <- .edt_error_reach(error)
          fns <- compile_edt_functions(data)
          dp <- deep_dpars(data)
          dp$perror <- 0.3
          spec <- .edt_dpar_spec(data)
          extra <- list(
            errorscale = 2, errorsd = 1.5, errorthetanormal = 0.4
          )
          dp <- c(dp, extra[intersect(names(extra), spec$dpars)])
          if (primary == "expgrowth") dp$pgrowth <- -0.03
          lq <- NULL
          if (primary == "curve") {
            withr::local_seed(12)
            lq <- as.vector(toy_lroot(attr(data, "edt_W"), n = 1))
          }
          ix <- .edt_data_index(data)
          expect_lt(max(ix$mpat[, 1]), nrow(data))
          out <- shared_lpmfs(data, dp, fns, lq)
          label <- paste(qn, primary, toString(error), format(obs))
          expect_true(is.finite(out[["alone"]]), label = label)
          expect_equal(out[["shared"]], out[["alone"]],
            tolerance = 1e-12, label = label
          )
          expect_equal(out[["sliced"]], out[["shared"]],
            tolerance = 1e-12, label = label
          )
        }
      }
    }
  }
})

test_that("shared grid tables match unshared on random rows and shifts", {
  skip_if_no_cmdstan()
  delays <- deep_delays()
  D <- 8L
  ev <- c("onset", "report", "hosp", "icu", "death")
  withr::local_seed(401)
  # Random rows: a root anywhere before, among or after the other records,
  # events dropped at random, each placed at several calendar days.
  base <- lapply(seq_len(14), function(i) {
    root <- sample(-35:14, 1)
    x <- c(root, root + sample(0:12, 4, replace = TRUE))
    x[sample.int(5, sample(0:3, 1))] <- NA
    return(x)
  })
  ll <- shifted_linelist(ev, base, shifts = sample(0:40, 4))
  for (primary in c("expgrowth", "curve")) {
    for (error in list("laplace", "uniform")) {
      for (obs in list(as.Date("2025-01-20"), as.Date("2025-02-15"), Inf)) {
        # A cut drops the records after the observation date.
        cut <- ll
        if (is.finite(obs)) {
          cut[] <- lapply(cut, function(x) replace(x, !is.na(x) & x > obs, NA))
          expect_gt(sum(is.na(cut)), sum(is.na(ll)))
          cut <- cut[rowSums(!is.na(cut)) > 0, ]
        }
        data <- suppressMessages(as_epidist_tree_model(
          cut, delays,
          obs_date = obs, max_delay = D, primary = primary, quad_nodes = 1L
        ))
        data <- free_pmiss(data)
        attr(data, "error") <- error
        attr(data, "error_reach") <- .edt_error_reach(error)
        fns <- compile_edt_functions(data)
        dp <- deep_dpars(data)
        dp$perror <- 0.3
        spec <- .edt_dpar_spec(data)
        extra <- list(errorscale = 2, errorsd = 1.5, errorthetanormal = 0.4)
        dp <- c(dp, extra[intersect(names(extra), spec$dpars)])
        if (primary == "expgrowth") dp$pgrowth <- -0.03
        lq <- NULL
        if (primary == "curve") {
          lq <- as.vector(toy_lroot(attr(data, "edt_W"), n = 1))
        }
        out <- shared_lpmfs(data, dp, fns, lq)
        label <- paste(primary, toString(error), format(obs))
        expect_equal(out[["shared"]], out[["alone"]],
          tolerance = 1e-12, label = label
        )
      }
    }
  }
})
