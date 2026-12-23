# Every line list record of the toy tree on a window of `win` days: each
# event unrecorded or recorded on one of the days, with at least one date
# recorded.
all_records <- function(st, win) {
  recs <- expand.grid(
    rep(list(c(NA, seq_len(win) - 1L)), length(st$events))
  )
  recs <- as.matrix(recs)
  return(recs[rowSums(!is.na(recs)) > 0, , drop = FALSE])
}

test_that("the generative oracle sums to one over every record", {
  toy <- toy_structure()
  D <- 3L
  win <- 4L
  pars <- toy_pars(D, growth = TRUE)
  recs <- as.matrix(expand.grid(
    rep(list(c(NA, seq_len(win) - 1L)), length(toy$st$events))
  ))
  hosp <- match("hosp", toy$st$events)
  total <- sum(exp(apply(
    recs, 1, brute_record_loglik,
    g = 1L, pars = pars, st = toy$st, D = D, win = win, entry = hosp
  )))
  expect_equal(
    total, exp(brute_entry_lnorm(1L, hosp, pars, toy$st, D, win)),
    tolerance = 1e-10
  )
})

test_that("the conditioned likelihood sums to one over line list records", {
  toy <- toy_structure()
  D <- 3L
  win <- 4L
  recs <- all_records(toy$st, win)
  ev <- toy$st$events
  for (per_event in c(FALSE, TRUE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, growth = growth)
      if (per_event) {
        pars$pmiss <- toy_pmiss_event()[
          , match(ev, c("onset", "report", "hosp", "death"))
        ]
      }
      for (entry in c(0L, match(c("hosp", "death"), ev))) {
        lnorm <- .edt_cond_lnorm(pars, 1L, entry, toy$st, D, win, win - 1L)
        for (s in 1:2) {
          total <- sum(exp(apply(
            recs, 1, brute_record_loglik,
            g = 1L, pars = pars, st = toy$st, D = D, win = win,
            s = s, entry = entry
          ) - lnorm[s]))
          expect_equal(total, 1,
            tolerance = 1e-10,
            label = paste(per_event, growth, entry, s)
          )
        }
      }
    }
  }
})

test_that("the normaliser matches brute-force enumeration", {
  withr::local_seed(20)
  toy <- toy_structure()
  D <- 4L
  ev <- toy$st$events
  for (win in c(1L, 3L, 6L, 25L)) {
    for (growth in c(FALSE, TRUE)) {
      for (per_event in c(FALSE, TRUE)) {
        pars <- random_pars(D, growth, per_event, length(ev))
        for (entry in c(0L, match(c("report", "hosp", "death"), ev))) {
          lnorm <- .edt_cond_lnorm(pars, 1L, entry, toy$st, D, win, win - 1L)
          for (s in 1:2) {
            expect_equal(
              lnorm[s],
              brute_cond_lnorm(1L, entry, pars, toy$st, D, win, s),
              tolerance = 1e-10,
              label = paste(win, growth, per_event, entry, s)
            )
          }
        }
      }
    }
  }
})

test_that("obs_date = Inf still conditions on a recorded date", {
  toy <- toy_structure()
  D <- 4L
  pars <- toy_pars(D)
  on <- sum(toy$st$active[1, ])
  expect_equal(
    .edt_cond_lnorm(pars, 1L, 0L, toy$st, D, 10L, Inf),
    log1p(-pars$pmiss^on),
    tolerance = 1e-12
  )
})

test_that("the R likelihood is the conditioned record probability", {
  # Wrong dates let the true dates fall anywhere in the root window, far
  # from the records, so the likelihood must sum over the whole window.
  toy <- toy_structure()
  D <- 3L
  win <- 14L
  ev <- c("onset", "report", "hosp", "death")
  records <- list(
    c(8L, 10L, 9L, 12L), c(NA, 9L, NA, NA), c(7L, NA, 9L, NA),
    c(NA, NA, 11L, 13L), c(2L, NA, NA, NA), c(NA, NA, NA, 13L),
    c(0L, 13L, NA, NA)
  )
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth)
    for (entry in c(0L, match(c("hosp", "death"), toy$st$events))) {
      for (y in records) {
        y <- y[match(toy$st$events, ev)]
        anchor <- min(y, na.rm = TRUE)
        tobs <- win - 1L - anchor
        tref <- -anchor
        args <- list(
          y - anchor, 1L, tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        up <- do.call(.edt_upward, args)
        for (s in 1:2) {
          expected <- brute_record_loglik(
            y, 1L, pars, toy$st, D, win,
            s = s, entry = entry
          ) - brute_cond_lnorm(1L, entry, pars, toy$st, D, win, s)
          label <- paste(growth, entry, toString(y), s)
          expect_equal(up$loglik[s], expected, tolerance = 1e-10, label = label)
        }
      }
    }
  }
})

test_that("conditioning removes the downward bias in pmiss", {
  withr::local_seed(20)
  delays <- epidisttree_delays("onset", "report")
  start <- as.Date("2025-01-01")
  end <- as.Date("2025-02-15")
  sim <- simulate_epidisttree(
    3000, delays,
    mean = 3, sd = 1.5, start = start, end = end,
    pmiss = 0.3, perror = 0, obs_date = end, max_delay = 10
  )
  d <- as_epidist_tree_model(
    sim$observed, delays,
    obs_date = end, date_min = start, max_delay = 10, primary = "uniform"
  )
  st <- attr(d, "structure")
  D <- 10L
  grid <- seq(0.15, 0.4, by = 0.01)
  n_s <- length(grid)
  pmf <- .edt_pmf(
    "lognormal", list(log(3) - log(1.25) / 2, sqrt(log(1.25))), D
  )
  pars <- list(
    pmf = list(pmf[rep(1, n_s), ]), perror = rep(1e-6, n_s), pmiss = grid
  )
  d <- as.data.frame(d)
  keys <- unique(d[c("edt_d1", "edt_d2", "edt_tobs", "edt_win", "edt_ewin")])
  n <- table(do.call(paste, d[names(keys)]))[do.call(paste, keys)]
  cond <- uncond <- 0
  for (i in seq_len(nrow(keys))) {
    dates <- c(keys$edt_d1[i], keys$edt_d2[i])
    dates[dates == .edt_missing_date] <- NA
    up <- .edt_upward(
      dates, 1L, keys$edt_tobs[i], 0L, keys$edt_win[i], pars, st, D,
      ewin = keys$edt_ewin[i]
    )
    cond <- cond + n[[i]] * up$loglik
    uncond <- uncond + n[[i]] * (up$loglik + up$lnorm)
  }
  expect_lt(abs(grid[which.max(cond)] - 0.3), 0.03)
  expect_lt(grid[which.max(uncond)], 0.27)
})

test_that("the root prior gives no weight before date_min", {
  # Records near the start of the window, so the grid of the R likelihood
  # reaches before it. The window starts on `date_min`, so the root cannot
  # fall before it. `tref` is the window's first day.
  toy <- toy_structure()
  D <- 3L
  win <- 8L
  ev <- c("onset", "report", "hosp", "death")
  records <- list(
    c(0L, 2L, 1L, 4L), c(NA, 1L, NA, NA), c(NA, NA, 0L, 2L),
    c(NA, 0L, 1L, NA)
  )
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth)
    for (entry in c(0L, match("hosp", toy$st$events))) {
      for (y in records) {
        y <- y[match(toy$st$events, ev)]
        anchor <- min(y, na.rm = TRUE)
        tobs <- win - 1L - anchor
        tref <- -anchor
        args <- list(
          y - anchor, 1L, tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        up <- do.call(.edt_upward, args)
        for (s in 1:2) {
          expected <- brute_record_loglik(
            y, 1L, pars, toy$st, D, win,
            s = s, entry = entry
          ) - brute_cond_lnorm(1L, entry, pars, toy$st, D, win, s)
          label <- paste(growth, entry, toString(y), s)
          expect_equal(up$loglik[s], expected, tolerance = 1e-10, label = label)
        }
      }
    }
  }
})

test_that("the R likelihood sums to one over line list records", {
  toy <- toy_structure()
  D <- 3L
  win <- 5L
  recs <- all_records(toy$st, win)
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth)
    for (entry in c(0L, match("hosp", toy$st$events))) {
      lik <- vapply(seq_len(nrow(recs)), function(i) {
        y <- recs[i, ]
        anchor <- min(y, na.rm = TRUE)
        tobs <- win - 1L - anchor
        tref <- -anchor
        row_args <- list(
          y - anchor, 1L, tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        return(exp(do.call(.edt_upward, row_args)$loglik))
      }, numeric(2))
      expect_equal(rowSums(lik), rep(1, 2),
        tolerance = 1e-10, label = paste(growth, entry)
      )
    }
  }
})

test_that("with error kernels the R likelihood sums to one over records", {
  skip_on_cran()
  toy <- toy_structure()
  D <- 3L
  win <- 5L
  recs <- all_records(toy$st, win)
  kinds <- list("laplace", "normal", c("uniform", "laplace", "normal"))
  for (growth in c(FALSE, TRUE)) {
    for (kind in kinds) {
      pars <- toy_errors(toy_pars(D, growth = growth), kind)
      for (entry in c(0L, match("hosp", toy$st$events))) {
        lik <- vapply(seq_len(nrow(recs)), function(i) {
          y <- recs[i, ]
          anchor <- min(y, na.rm = TRUE)
          row_args <- list(
            y - anchor, 1L, win - 1L - anchor, -anchor, win, pars, toy$st, D,
            entry = entry
          )
          return(exp(do.call(.edt_upward, row_args)$loglik))
        }, numeric(2))
        expect_equal(rowSums(lik), rep(1, 2),
          tolerance = 1e-10, label = paste(growth, toString(kind), entry)
        )
      }
    }
  }
})
