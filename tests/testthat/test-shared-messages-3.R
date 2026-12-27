test_that("shared tables with kernel errors leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ev <- c("onset", "report", "hosp", "death")
  ll <- shifted_linelist(
    ev, tabled_base(),
    shifts = c(0, 0, 3, 9, 25, 40, 60)
  )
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
  }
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
      expect_equal(lp, expected, tolerance = 1e-8, label = case)
      expect_equal(lp, do.call(fns$tree_lpmf, alone),
        tolerance = 1e-12, label = case
      )
    }
  }
})
