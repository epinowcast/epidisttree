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
