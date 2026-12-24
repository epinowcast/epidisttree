skip_if_no_cmdstan()

within_day_fns <- function() {
  toy <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  return(compile_edt_functions(toy))
}

test_that("the nodes in Stan are one row per node with the weights", {
  for (Q in c(2L, 3L, 5L)) {
    data <- as_epidist_tree_model(
      toy_linelist(), toy_structure()$delays,
      max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform",
      quad_nodes = Q
    )
    got <- compile_edt_functions(data)$epidisttree_quad_nodes()
    nodes <- .edt_quad_nodes(Q)
    expect_equal(unname(got), cbind(nodes$u, nodes$glw), tolerance = 1e-12)
  }
})

test_that("epidisttree_node_kernel() matches the R kernel", {
  fns <- within_day_fns()
  D <- 7L
  nodes <- .edt_node_weights(3L)
  cases <- list(
    list("lognormal", list(0.3, 0.5), c(0.3, 0.5)),
    list("gamma", list(2, 1.5), c(1.5, 0.75))
  )
  for (cs in cases) {
    id <- primarycensored::pcd_stan_dist_id(cs[[1]])
    for (parent in c(FALSE, TRUE)) {
      for (child in c(FALSE, TRUE)) {
        if (!parent && !child) next
        want <- .edt_qkernel(cs[[1]], cs[[2]], D, nodes, parent, child)
        for (i in seq_len(if (parent) 3L else 1L)) {
          got <- fns$epidisttree_node_kernel(
            D, id, cs[[3]], 1L, numeric(0), if (parent) nodes$u[i] else -1,
            nodes$u, nodes$glw, as.integer(child)
          )
          expect_equal(
            unname(got)[, seq_len(if (child) 3L else 1L), drop = FALSE],
            matrix(want[1, , i, ], nrow = D),
            tolerance = 1e-6, label = paste(cs[[1]], parent, child, i)
          )
        }
      }
    }
  }
})

# toy_pars() with Q nodes for the within-day events of the toy tree.
within_day_pars_toy <- function(D, Q) {
  pars <- toy_pars(D, n = 1)
  pars$nodes <- .edt_node_weights(Q)
  pars$qspec <- list(
    family = c("lognormal", "gamma", "weibull"),
    dpars = list(list(0.8, 0.5), list(2, 2), list(2.5, 1.5)),
    pgrowth = NULL, cache = new.env()
  )
  return(pars)
}

# The kernels of epidisttree_node_kernel() for each delay, as
# epidisttree_quad_msgs() takes them: for a parent that is not at its
# nodes the child's nodes, then each parent node to the child's day, then
# to the child's nodes.
within_day_kernels <- function(fns, D, nodes, specs) {
  Q <- length(nodes$u)
  return(lapply(specs, function(s) {
    id <- primarycensored::pcd_stan_dist_id(s$family)
    one <- function(from, to) {
      return(fns$epidisttree_node_kernel(
        D, id, s$params, 1L, numeric(0), from, nodes$u, nodes$glw, to
      ))
    }
    return(c(
      list(one(-1, 1L)),
      lapply(nodes$u, one, to = 0L),
      lapply(nodes$u, one, to = 1L)
    ))
  }))
}

test_that("the Stan messages with nodes match the R reference", {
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
  specs <- list(
    list(family = "lognormal", params = c(0.8, 0.5)),
    list(family = "gamma", params = c(2, 2 / 2)),
    list(family = "weibull", params = c(1.5, 2.5 / gamma(1 + 1 / 1.5)))
  )
  nok <- matrix(0, 0, 0)
  for (Q in 2:3) {
    nodes <- .edt_node_weights(Q)
    kern <- within_day_kernels(fns, D, nodes, specs)
    # Never censored, or censored this many days after the toy case is.
    for (later in c(Inf, 0, 40)) {
      pars <- within_day_pars_toy(D, Q)
      # A wide root window leaves roots off the grid, whose message when
      # every date is wrong takes the nodes too. It matters most for the
      # roots just before an observation time long after the records, when
      # most dates are wrong.
      if (later == 40) pars$perror <- 0.9
      for (wt in list(c(0L, 1L), c(-20L, 70L))) {
        tref <- wt[1]
        win <- wt[2]
        for (case in c("hosp_missing", "onset_missing", "all_observed")) {
          x <- toy_cases()[[case]]
          dates <- x$dates[match(toy$st$events, ev)]
          tobs <- if (is.finite(later)) {
            x$tobs + as.integer(later)
          } else {
            .edt_inf_time
          }
          for (tc in unique(c(tobs, 2L))) {
            up <- upward_of(
              dates, 1L, tobs, tref, win, pars, toy$st, D,
              tcens = tc
            )
            sd <- dates
            sd[is.na(sd)] <- .edt_missing_date
            pmf <- lapply(pars$pmf, function(m) m[1, ])
            reach <- toy$st$depth * (D - 1L)
            pe <- rep(pars$perror, 4)
            pm <- rep(pars$pmiss, 4)
            msgs <- fns$epidisttree_quad_msgs(
              sd, sd, 1L, tobs, pmf, lapply(pmf, cumsum), kern, nodes$w[1, ],
              pe, 1,
              nok, numeric(0), pm, rows(toy$st$active),
              rows(toy$st$parent), rows(toy$st$pdelay), rows(toy$st$order),
              toy$st$depth, reach, D, 0L, tref, win, tc
            )
            hr <- fns$epidisttree_quad_tail(
              sd, 1L, pmf, kern, nodes$w[1, ], pe, 1, pm, win,
              rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
              rows(toy$st$order), reach[1] + 1L, D, 0L
            )
            got <- fns$epidisttree_grid_ll(
              sd, sd, 1L, tobs, tref, win, win, pmf, lapply(pmf, cumsum), pe, 1,
              nok, numeric(0), pm, 0, 0L, numeric(1),
              c(0, 1), rows(toy$st$active), rows(toy$st$parent),
              rows(toy$st$pdelay), rows(toy$st$order), toy$st$depth, reach, D,
              0L, msgs, 0L, hr, tc
            )
            expect_equal(
              got, up$loglik + up$lnorm,
              tolerance = 1e-8,
              label = paste(Q, later, win, case, tc)
            )
          }
        }
      }
    }
  }
})

test_that("the generated lpmf integrates a within-day event over its time", {
  toy <- toy_structure()
  D <- 6L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  for (Q in c(1L, 3L)) {
    data <- as_epidist_tree_model(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "uniform", quad_nodes = Q
    )
    fns <- compile_edt_functions(data)
    pars <- toy_pars(D, n = 1)
    if (Q > 1L) {
      pars$nodes <- .edt_node_weights(Q)
      pars$qspec <- list(
        family = c("lognormal", "gamma", "weibull"),
        dpars = list(list(0.8, 0.5), list(2, 2), list(2.5, 1.5)),
        pgrowth = NULL, cache = new.env()
      )
    }
    for (case in c("hosp_missing", "all_observed", "onset_missing")) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      up <- upward_of(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
      # Stan reads a missing date as a date far in the past.
      sd <- dates
      sd[is.na(sd)] <- .edt_missing_date
      two <- rbind(sd, sd)
      dp <- list(
        mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
        shapehd = 1.5, perror = pars$perror, pmiss = pars$pmiss
      )
      ix <- row_index(
        two, c(1L, 1L), rep(x$tobs, 2), toy$st, D, 3L,
        split = FALSE,
        nodes = Q
      )
      lpmf_args <- edt_lpmf_args(
        data, dp,
        dates = two,
        strata = list(strata = list(
          c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
        )),
        index = c(stan_index(ix, 1L), stan_root_children(toy$st)),
        y = c(4L, 4L), g = c(1L, 1L), tobs = rep(x$tobs, 2),
        tcens = rep(x$tobs, 2), tref = c(0L, 0L), win = c(1L, 1L),
        ewin = c(1L, 1L),
        stratum = c(1L, 1L), w = c(1, 2), entry = 0L
      )
      lp <- do.call(fns$tree_lpmf, lpmf_args)
      expect_equal(
        lp, 3 * up$loglik,
        tolerance = 1e-6, label = paste(Q, case)
      )
    }
  }
})

test_that("strata that share a delay's parameters keep its node kernels", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  # The hospitalisation is unrecorded between recorded onsets and deaths, so it
  # is a within-day event and its delays use the nodes.
  ll <- data.frame(
    onset = as.Date("2025-01-01") + c(0, 1, 2, 3, 4, 5),
    report = as.Date("2025-01-03") + c(0, 1, NA, 3, 4, NA),
    hosp = as.Date(NA),
    death = as.Date("2025-01-07") + c(0, 1, 2, 4, 3, 5),
    x = c(0, 1, 0, 1, 0, 1)
  )
  raw <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = Inf, max_delay = D, primary = "uniform", quad_nodes = 5L
  ))
  fam <- epidist::epidist_family(raw, brms::lognormal())
  # Only the hospitalisation delay depends on the covariate, so the strata
  # differ in it and share the other delays.
  f <- brms::bf(mu ~ 1) + brms::lf(muoh ~ x)
  agg <- suppressMessages(epidist::epidist_transform_data_model(
    raw, fam, epidist::epidist_formula(raw, fam, f)
  ))
  expect_gt(length(unique(agg$edt_stratum)), 1L)
  expect_true(any(.edt_data_index(agg)$within_day > 0))
  # Each delay parameter at a value, a mean at 1 and a shape at 0.6.
  dps <- unlist(.edt_delay_dpars(attr(agg, "delays")))
  dp <- as.list(ifelse(startsWith(dps, "mu"), 1, 0.6))
  names(dp) <- dps
  dp <- c(dp, list(perror = 0.1, pmiss = 0.2))
  dp <- dp[setdiff(names(dp), names(.edt_fixed(agg)))]
  by_row <- list(muoh = 0.5 + 0.7 * agg$x)
  fns <- compile_edt_functions(agg)
  args <- edt_lpmf_args(agg, c(dp[setdiff(names(dp), "muoh")], by_row))
  prep <- mock_prep(agg, dp)
  prep$dpars$muoh <- matrix(by_row$muoh, nrow = 1)
  expected <- sum(vapply(
    seq_len(nrow(agg)), .edt_log_lik, numeric(1),
    prep = prep
  ))
  lp <- do.call(fns$tree_lpmf, args)
  expect_equal(lp, expected, tolerance = 1e-8)
  # A slice of each stratum builds its own kernels, with nothing to keep.
  by_stratum <- split(seq_len(nrow(agg)), agg$edt_stratum)
  expect_equal(
    sliced_lpmf(
      fns, args, c(setdiff(names(dp), "muoh"), "muoh"), unname(by_stratum)
    ), lp,
    tolerance = 1e-10
  )
})

test_that("epidisttree_convolve_fwd() leaves out the trailing zeros of a pmf", {
  fns <- within_day_fns()
  conv_ref <- function(a, pmf, L) {
    return(vapply(0:(L - 1), function(x) {
      d <- seq_along(pmf) - 1
      ok <- x - d >= 0 & x - d < length(a)
      return(sum(pmf[ok] * a[x - d[ok] + 1]))
    }, numeric(1)))
  }
  a <- c(0.2, 0.5, 0.1, 0.9, 0.3, 0.7)
  short <- c(0.1, 0.4, 0.3, 0.2)
  for (pmf in list(
    short, c(short, rep(0, 9)), c(0, short, rep(0, 4)), rep(0, 5), 1
  )) {
    for (L in c(3L, 6L, 11L)) {
      expect_equal(
        fns$epidisttree_convolve_fwd(a, pmf, L), conv_ref(a, pmf, L),
        tolerance = 1e-12
      )
    }
  }
})
