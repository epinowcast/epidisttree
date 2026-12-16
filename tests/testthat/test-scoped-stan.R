skip_if_no_cmdstan()

scoped_fns <- function() {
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
  fns <- scoped_fns()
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

# toy_pars() with Q nodes for the scoped events of the toy tree.
scoped_pars_toy <- function(D, Q) {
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
scoped_kernels <- function(fns, D, nodes, specs) {
  Q <- length(nodes$u)
  kern <- lapply(specs, function(s) {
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
  })
  # Then, for each delay, the pmf of every delay after it through an event
  # at its nodes.
  K <- length(specs)
  kern <- lapply(kern, function(k) {
    return(c(k, rep(list(matrix(0, D, Q)), K)))
  })
  for (k1 in seq_len(K)) {
    for (k2 in seq_len(K)) {
      kern[[k1]][[1 + 2 * Q + k2]] <- fns$epidisttree_scoped_pair(
        kern, k1, k2, D
      )
    }
  }
  return(kern)
}

test_that("the pmf through a scoped event sums its nodes", {
  toy <- toy_structure()
  D <- 6L
  data <- as_epidist_tree_model(
    toy_linelist(), toy$delays,
    max_delay = D, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  fns <- compile_edt_functions(data)
  specs <- list(
    list(family = "lognormal", params = c(0.8, 0.5)),
    list(family = "gamma", params = c(2, 2 / 2)),
    list(family = "weibull", params = c(1.5, 2.5 / gamma(1 + 1 / 1.5)))
  )
  dp <- list(list(0.8, 0.5), list(2, 2), list(2.5, 1.5))
  for (Q in c(2L, 4L)) {
    nodes <- .edt_node_weights(Q)
    kern <- scoped_kernels(fns, D, nodes, specs)
    for (ks in list(c(2L, 3L), c(1L, 3L))) {
      into <- .edt_qkernel(
        specs[[ks[1]]]$family, dp[[ks[1]]], D, nodes,
        FALSE, TRUE
      )
      out <- .edt_qkernel(
        specs[[ks[2]]]$family, dp[[ks[2]]], D, nodes,
        TRUE, FALSE
      )
      want <- numeric(2 * D - 1)
      for (j in seq_len(Q)) {
        want <- want + stats::convolve(
          into[1, , 1, j], rev(out[1, , j, 1]),
          type = "open"
        )
      }
      got <- fns$epidisttree_scoped_pair_at(kern, ks[1], ks[2], D)
      expect_equal(as.vector(got), want, tolerance = 1e-6)
      expect_equal(sum(got), 1, tolerance = 1e-8)
    }
  }
})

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
    kern <- scoped_kernels(fns, D, nodes, specs)
    for (tobs_inf in c(TRUE, FALSE)) {
      pars <- scoped_pars_toy(D, Q)
      # A wide root window leaves roots off the grid, whose message when
      # every date is wrong takes the nodes too.
      for (wt in list(c(0L, 1L), c(-20L, 40L))) {
        tref <- wt[1]
        win <- wt[2]
        for (case in c("hosp_missing", "onset_missing", "all_observed")) {
          x <- toy_cases()[[case]]
          dates <- x$dates[match(toy$st$events, ev)]
          tobs <- if (tobs_inf) .edt_inf_time else x$tobs
          up <- .edt_upward(dates, 1L, tobs, tref, win, pars, toy$st, D)
          sd <- dates
          sd[is.na(sd)] <- .edt_missing_date
          pmf <- lapply(pars$pmf, function(m) m[1, ])
          reach <- toy$st$depth * (D - 1L)
          pe <- rep(pars$perror, 4)
          pm <- rep(pars$pmiss, 4)
          msgs <- fns$epidisttree_quad_msgs(
            sd, 1L, tobs, pmf, lapply(pmf, cumsum), kern, nodes$w[1, ], pe, 1,
            nok, numeric(0), pm, rows(toy$st$active),
            rows(toy$st$parent), rows(toy$st$pdelay), rows(toy$st$order),
            toy$st$depth, reach, D, 0L, tref, win, numeric(0),
            list()
          )
          hr <- fns$epidisttree_quad_tail(
            sd, 1L, pmf, kern, nodes$w[1, ], pe, 1, pm, win,
            rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
            rows(toy$st$order), reach[1] + 1L, D, 0L
          )
          got <- fns$epidisttree_grid_ll(
            sd, 1L, tobs, tref, win, win, pmf, lapply(pmf, cumsum), pe, 1,
            nok, numeric(0), pm, 0, 0L, numeric(1),
            c(0, 1), rows(toy$st$active), rows(toy$st$parent),
            rows(toy$st$pdelay), rows(toy$st$order), toy$st$depth, reach, D,
            0L, msgs, 0L, hr
          )
          expect_equal(
            got, up$loglik + up$lnorm,
            tolerance = 1e-8,
            label = paste(Q, tobs_inf, win, case)
          )
        }
      }
    }
  }
})

test_that("the generated lpmf integrates a scoped event over its time", {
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
      up <- .edt_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
      # Stan reads a missing date as a date far in the past.
      sd <- dates
      sd[is.na(sd)] <- .edt_missing_date
      two <- rbind(sd, sd)
      dp <- list(
        mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
        shapehd = 1.5, perror = pars$perror, pmiss = pars$pmiss
      )
      ix <- .edt_row_index(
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
        index = c(stan_index(ix, 1L), stan_kids(toy$st)),
        y = c(4L, 4L), g = c(1L, 1L), tobs = rep(x$tobs, 2),
        tref = c(0L, 0L), win = c(1L, 1L), ewin = c(1L, 1L),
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

test_that("the shared smoothed pmfs give the messages of an uncut kernel", {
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
  specs <- list(
    list(family = "lognormal", params = c(0.8, 0.5)),
    list(family = "gamma", params = c(2, 2 / 2)),
    list(family = "weibull", params = c(1.5, 2.5 / gamma(1 + 1 / 1.5)))
  )
  kwt <- matrix(c(0.6, 0.4), 2, 1)
  kth <- 1
  k0 <- as.vector(fns$epidisttree_kernel_k0(kwt, kth))
  tref <- 0L
  win <- 60L
  pe <- rep(0.1, 4)
  pm <- rep(0.2, 4)
  for (Q in c(2L, 3L)) {
    nodes <- .edt_node_weights(Q)
    kern <- scoped_kernels(fns, D, nodes, specs)
    pars <- scoped_pars_toy(D, Q)
    pmf <- lapply(pars$pmf, function(m) m[1, ])
    skn <- lapply(seq_along(kern), function(d) {
      return(c(
        lapply(seq_len(Q), function(j) {
          return(as.vector(
            fns$epidisttree_smooth(k0, kern[[d]][[1 + j]][, 1])
          ))
        }),
        list(as.vector(fns$epidisttree_smooth(k0, pmf[[d]])))
      ))
    })
    reach <- toy$st$depth * (D - 1L)
    # An unrecorded root with the three other events recorded, and with
    # the leaf missing, in the middle of the window and not cut by the
    # observation time. The last has a record the window cuts.
    for (rec in list(
      c(20L, 23L, 28L), c(20L, 23L, NA), c(3L, 23L, 28L), c(20L, 23L, 62L)
    )) {
      sd <- c(.edt_missing_date, rec)
      sd[is.na(sd)] <- .edt_missing_date
      for (tobs in c(.edt_inf_time, 70L)) {
        args <- function(k0, skn) {
          return(fns$epidisttree_quad_msgs(
            sd, 1L, tobs, pmf, lapply(pmf, cumsum), kern, nodes$w[1, ], pe, 0.3,
            kwt, kth, pm, rows(toy$st$active),
            rows(toy$st$parent), rows(toy$st$pdelay), rows(toy$st$order),
            toy$st$depth, reach, D, 0L, tref, win, k0, skn
          ))
        }
        expect_equal(
          args(k0, skn), args(numeric(0), list()),
          tolerance = 1e-12, label = paste(Q, toString(rec), tobs)
        )
      }
    }
  }
})
