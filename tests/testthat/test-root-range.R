# A row whose only recorded range of days is the root's reads the messages
# its pattern stores, as a row with a single root date does.

root_range_events <- function() {
  return(c("onset", "report", "hosp", "death"))
}

# The shifted toy rows, with the root recorded to 1, 3 or 7 days in turn.
root_range_linelist <- function(shifts = c(0, 0, 3, 9, 25)) {
  ll <- shifted_linelist(root_range_events(), tabled_base(), shifts)
  width <- rep_len(c(3L, 1L, 7L, 1L, 3L), nrow(ll))
  ll$onset_upr <- ll$onset + width - 1L
  return(ll)
}

root_range_model <- function(ll, obs = Inf, primary = "uniform",
                             error = NULL, D = 6L) {
  model <- suppressMessages(as_epidist_tree_model(
    ll, toy_structure()$delays,
    obs_date = obs, max_delay = D, primary = primary, quad_nodes = 1L
  ))
  model <- free_pmiss(model)
  if (!is.null(error)) {
    attr(model, "error") <- error
    attr(model, "error_reach") <- .edt_error_reach(error)
  }
  return(model)
}

root_range_dpars <- function(data) {
  dp <- c(
    toy_dpars(n = 1),
    pgrowth = 0.05, errorscale = 2, errorsd = 1.5,
    errorthetanormal = 0.4
  )
  return(dp[intersect(names(dp), .edt_dpar_spec(data)$dpars)])
}

test_that("the root's last day does not enter a row's pattern", {
  st <- toy_structure()$st
  D <- 6L
  dates <- rbind(c(0L, 4L, 5L, 9L), c(0L, 4L, 5L, 9L), c(0L, 4L, 5L, 9L))
  dates <- dates[, match(st$events, root_range_events())]
  root <- st$order[1, 1]
  upper <- dates
  upper[2, root] <- 2L
  upper[3, root] <- 12L
  index <- function(tobs) {
    return(.edt_row_index(
      dates, rep(1L, 3), rep(tobs, 3), st, D, 3L,
      upper = upper
    ))
  }
  far <- index(Inf)
  expect_identical(far$mpat[2, ], far$mpat[1, ])
  expect_identical(far$mpat[3, ], far$mpat[1, ])
  # Near the observation time the roots are summed up to the latest day
  # recorded, so a range that ends after every other record moves the cut.
  near <- index(13)
  expect_identical(near$far, rep(0L, 3))
  expect_identical(near$mpat[2, ], near$mpat[1, ])
  expect_false(near$mpat[3, 1] == near$mpat[1, 1])
  expect_identical(near$root[, 2], c(9L, 9L, 12L))
  # A range's last day decides whether a row is far.
  reach <- .edt_reach(st, D)[1]
  expect_identical(index(9 + reach)$far > 0L, c(TRUE, TRUE, FALSE))
})

test_that("a row with only its root known to a range uses stored messages", {
  skip_if_no_cmdstan()
  # Every row has a range for its root, and nothing else has one.
  ll <- root_range_linelist()
  ll <- ll[!is.na(ll$onset) & ll$onset_upr > ll$onset, ]
  data <- root_range_model(ll)
  fns <- compile_edt_functions(data)
  args <- edt_lpmf_args(data, root_range_dpars(data))
  expect_true(is.finite(do.call(fns$tree_lpmf, args)))
  # A store with no room is refused only by a row that uses it.
  args$cix <- lapply(args$cix, function(x) {
    x[3] <- x[2]
    return(x)
  })
  expect_error(do.call(fns$tree_lpmf, args), "too little room")
})

test_that("rows with a range for the root match R and their own messages", {
  skip_if_no_cmdstan()
  ll <- root_range_linelist()
  for (primary in c("uniform", "expgrowth", "curve")) {
    for (obs in list(as.Date("2025-02-08"), as.Date("2025-04-15"), Inf)) {
      data <- root_range_model(ll, obs, primary)
      fns <- compile_edt_functions(data)
      lq <- NULL
      if (primary == "curve") {
        withr::local_seed(21)
        lq <- as.vector(toy_lroot(attr(data, "edt_W"), n = 1))
      }
      out <- shared_lpmfs(data, root_range_dpars(data), fns, lq)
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

test_that("rows with a range for the root and kernel errors match R", {
  skip_if_no_cmdstan()
  ll <- root_range_linelist()
  for (error in list("laplace", c("uniform", "normal"))) {
    for (obs in list(as.Date("2025-02-08"), as.Date("2025-05-20"), Inf)) {
      data <- root_range_model(ll, obs, error = error)
      fns <- compile_edt_functions(data)
      out <- shared_lpmfs(data, root_range_dpars(data), fns)
      label <- paste(toString(error), format(obs))
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = 1e-8, label = label
      )
      expect_equal(out[["shared"]], out[["alone"]],
        tolerance = 1e-12, label = label
      )
    }
  }
})

test_that("ranges on other events, alone or with the root's, match R", {
  skip_if_no_cmdstan()
  ll <- root_range_linelist()
  n <- nrow(ll)
  ll$report_upr <- ll$report + rep_len(c(0L, 0L, 2L, 0L, 4L, 1L), n)
  ll$death_upr <- ll$death + rep_len(c(0L, 0L, 0L, 3L), n)
  for (obs in list(as.Date("2025-02-08"), Inf)) {
    data <- root_range_model(ll, obs)
    fns <- compile_edt_functions(data)
    out <- shared_lpmfs(data, root_range_dpars(data), fns)
    expect_equal(out[["shared"]], out[["expected"]],
      tolerance = 1e-8, label = format(obs)
    )
    expect_equal(out[["sliced"]], out[["shared"]],
      tolerance = 1e-12, label = format(obs)
    )
  }
})

test_that("a range for the root across a cut or the window's ends matches R", {
  skip_if_no_cmdstan()
  D <- 6L
  st <- toy_structure()$st
  fns <- toy_fns(D)
  root <- st$order[1, 1]
  # The window holds days -40 to 30 or to the observation time, 20. A range
  # starts before it, ends after it, spans every record or misses them all.
  ranges <- list(
    c(-45L, -38L), c(-50L, -42L), c(-30L, -24L), c(-2L, 1L), c(0L, 0L),
    c(1L, 12L), c(9L, 20L), c(-45L, 20L)
  )
  kids <- list(c(NA, 2L, 3L, 6L), c(NA, 2L, NA, NA), c(NA, NA, NA, NA))
  for (growth in c(FALSE, TRUE)) {
    for (error in list("uniform", c("uniform", "laplace"))) {
      pars <- toy_pars(D, growth = growth, n = 1)
      if (length(error) > 1L) {
        pars$error_kinds <- error
        pars$error_reach <- .edt_error_reach(error)
        pars$errorscale <- 2
        pars$errortheta <- matrix(c(0.6, 0.4), 1)
      }
      for (tobs in c(20, Inf)) {
        win <- if (tobs == 20) 61L else 71L
        for (x in kids) {
          for (range in ranges) {
            dates <- x[match(st$events, root_range_events())]
            dates[root] <- range[1]
            upper <- dates
            upper[root] <- range[2]
            want <- .edt_upward(
              dates, 1L, tobs, -40L, win, pars, st, D,
              upper = upper
            )
            for (fast in c(FALSE, TRUE)) {
              got <- stan_closed(
                fns, dates, 1L, tobs, -40L, win, pars, st, D,
                fast = fast, upper = upper
              )
              expect_equal(got, want$loglik + want$lnorm,
                tolerance = 1e-9,
                label = paste(
                  toString(error), growth, tobs, toString(x),
                  toString(range), fast
                )
              )
            }
          }
        }
      }
    }
  }
})
