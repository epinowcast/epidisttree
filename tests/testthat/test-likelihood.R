test_that("the R likelihood matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 5L
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, growth = growth)
      win <- if (growth) 15L else 1L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[
          match(toy$st$events, c("onset", "report", "hosp", "death"))
        ]
        # Without censoring the observation time is infinite.
        tobs <- if (rt) x$tobs else Inf
        # The root window ends at the observation time.
        tref <- x$tobs - win + 1L
        up <- .edt_upward(
          dates, 1L, tobs, tref, win, pars, toy$st, D
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, tobs, tref, win, pars, toy$st, D,
            s = s
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-8,
            label = paste(case, rt, growth, s)
          )
        }
      }
    }
  }
})

test_that("error kernels match brute-force enumeration", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  kinds <- list(
    "laplace", "normal", c("uniform", "laplace"), c("normal", "uniform")
  )
  for (kind in kinds) {
    for (rt in c(TRUE, FALSE)) {
      for (growth in c(FALSE, TRUE)) {
        pars <- toy_errors(
          toy_pars(D, growth = growth), kind,
          theta = seq(0.3, 0.7, length.out = length(kind))
        )
        for (case in names(toy_cases())) {
          x <- toy_cases()[[case]]
          dates <- x$dates[match(toy$st$events, ev)]
          tobs <- if (rt) x$tobs else Inf
          # A window that ends at the observation time and starts just
          # before the records, so the kernel is cut at both of its ends.
          win <- x$tobs + 3L
          tref <- -3L
          up <- .edt_upward(dates, 1L, tobs, tref, win, pars, toy$st, D)
          cl <- .edt_closed(dates, 1L, tobs, tref, win, pars, toy$st, D)
          for (s in 1:2) {
            bf <- brute_loglik(
              dates, 1L, tobs, tref, win, pars, toy$st, D,
              s = s
            )
            label <- paste(toString(kind), case, rt, growth, s)
            expect_equal(up$loglik[s], bf, tolerance = 1e-8, label = label)
            expect_equal(cl[s], bf, tolerance = 1e-8, label = label)
          }
        }
      }
    }
  }
})

test_that("a uniform error family leaves the likelihood unchanged", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D, growth = TRUE)
  uniform <- toy_errors(pars, "uniform")
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    args <- list(dates, 1L, x$tobs, x$tobs - 14L, 15L)
    expect_identical(
      do.call(.edt_upward, c(args, list(uniform, toy$st, D)))$loglik,
      do.call(.edt_upward, c(args, list(pars, toy$st, D)))$loglik,
      label = case
    )
  }
})

test_that("a date near its true date is read as an error under a kernel", {
  toy <- toy_structure()
  D <- 8L
  ev <- c("onset", "report", "hosp", "death")
  # Report on the day before onset: impossible unless a date is wrong.
  dates <- c(4L, 3L, NA, NA)[match(toy$st$events, ev)]
  pars <- toy_pars(D, n = 1)
  pars$perror <- 0.1
  near <- toy_errors(pars, c("uniform", "laplace"), n = 1, theta = c(0.1, 0.9))
  near$errorscale <- 1
  ll <- vapply(list(pars, near), function(p) {
    return(.edt_upward(dates, 1L, 10L, -20L, 31L, p, toy$st, D)$loglik)
  }, numeric(1))
  expect_gt(ll[2], ll[1])
})

test_that("a root window shorter than the error range matches brute force", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  for (kind in list("uniform", c("uniform", "laplace"))) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_errors(toy_pars(D, growth = growth), kind)
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        # Without censoring the root window ends at the latest first
        # record, before the wrong dates' range ends.
        tref <- -3L
        win <- 5L
        ewin <- 14L
        up <- .edt_upward(
          dates, 1L, Inf, tref, win, pars, toy$st, D,
          ewin = ewin
        )
        cl <- .edt_closed(
          dates, 1L, Inf, tref, win, pars, toy$st, D,
          ewin = ewin
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, Inf, tref, win, pars, toy$st, D,
            s = s, ewin = ewin
          )
          label <- paste(toString(kind), case, growth, s)
          expect_equal(up$loglik[s], bf, tolerance = 1e-8, label = label)
          expect_equal(cl[s], bf, tolerance = 1e-8, label = label)
        }
      }
    }
  }
})

test_that("an implausible date is flagged as an error", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D, n = 1)
  pars$perror <- 0.05
  withr::local_seed(1)
  pars <- lapply(pars, function(p) {
    if (is.list(p)) {
      return(lapply(p, function(m) {
        return(m[rep(1, 400), ])
      }))
    }
    return(rep(p, 400))
  })
  x <- toy_cases()$implausible
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- .edt_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
  smp <- .edt_sample(dates, 1L, pars, toy$st, up)
  p_err <- colMeans(smp$error)
  names(p_err) <- toy$st$events
  expect_gt(p_err[["report"]], 0.9)
  expect_lt(p_err[["onset"]], 0.2)
  # sampled true dates respect the delays
  lag <- smp$true[, 3] - smp$true[, 1]
  expect_true(all(lag >= 0 & lag < D))
})

test_that("per-event missingness matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    up <- .edt_upward(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D
    )
    for (s in 1:2) {
      bf <- brute_loglik(
        dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
        s = s
      )
      expect_equal(up$loglik[s], bf,
        tolerance = 1e-8,
        label = paste(case, s)
      )
    }
  }
})

test_that("shared missingness equals equal per-event missingness", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  x <- toy_cases()$hosp_missing
  ev <- c("onset", "report", "hosp", "death")
  dates <- x$dates[match(toy$st$events, ev)]
  up <- .edt_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D
  )
  pars$pmiss <- matrix(pars$pmiss, 2, 4)
  up2 <- .edt_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D
  )
  expect_equal(up2$loglik, up$loglik, tolerance = 1e-12)
})

test_that("the likelihood recovers per-event missingness", {
  withr::local_seed(3)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    300, delays,
    mean = c(3, 4), sd = c(1.5, 2),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-15"),
    pmiss = c(onset = 0.4, report = 0.05, hosp = 0.2),
    perror = 0.02, obs_date = as.Date("2025-02-10")
  )
  d <- as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-10"), max_delay = 12, primary = "uniform"
  )
  st <- attr(d, "structure")
  D <- 12L
  true_pmf <- list(
    .edt_pmf(
      "lognormal", list(log(3) - log(1 + 0.25) / 2, sqrt(log(1 + 0.25))), D
    ),
    .edt_pmf(
      "lognormal", list(log(4) - log(1 + 0.25) / 2, sqrt(log(1 + 0.25))), D
    )
  )
  cols <- paste0("edt_d", seq_along(st$events))
  total_ll <- function(onset_miss) {
    pars <- list(
      pmf = true_pmf, perror = 0.02,
      pmiss = matrix(c(onset_miss, 0.05, 0.2), 1)
    )
    return(sum(vapply(seq_len(nrow(d)), function(i) {
      dates <- unlist(as.data.frame(d)[i, cols], use.names = FALSE)
      dates[dates == .edt_missing_date] <- NA
      return(.edt_upward(
        dates, d$edt_pathway[i], d$edt_tobs[i], 0L, d$edt_win[i], pars, st, D,
        ewin = d$edt_ewin[i]
      )$loglik)
    }, numeric(1))))
  }
  grid <- c(0.1, 0.25, 0.4, 0.55, 0.7)
  ll <- vapply(grid, total_ll, numeric(1))
  expect_identical(grid[which.max(ll)], 0.4)
})

test_that("entry normalisation matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 4L
  ev <- c("onset", "report", "hosp", "death")
  # hosp is an inner node, report a leaf
  for (entry in match(c("hosp", "report"), toy$st$events)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, growth = growth)
      win <- 9L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        tref <- x$tobs - win + 1L
        up <- .edt_upward(
          dates, 1L, x$tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, x$tobs, tref, win, pars, toy$st, D,
            s = s,
            entry = entry
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-8,
            label = paste(case, entry, growth, s)
          )
        }
      }
    }
  }
})

test_that("an entry event at the root changes nothing", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D, growth = TRUE)
  x <- toy_cases()$hosp_missing
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  root <- toy$st$order[1, 1]
  up <- .edt_upward(
    dates, 1L, x$tobs, x$tobs - 8L, 9L, pars, toy$st, D
  )
  up_root <- .edt_upward(
    dates, 1L, x$tobs, x$tobs - 8L, 9L, pars, toy$st, D,
    entry = root
  )
  expect_equal(up_root$loglik, up$loglik, tolerance = 1e-12)
})

test_that("entry normalisation recovers a delay from a hospital line list", {
  withr::local_seed(4)
  delays <- epidisttree_delays("onset", "hosp")
  start <- as.Date("2025-01-01")
  obs_date <- as.Date("2025-02-15")
  sim <- simulate_epidisttree(
    3000, delays,
    mean = 6, sd = 3, start = start,
    end = obs_date, pgrowth = 0.1, pmiss = 0, perror = 0,
    obs_date = obs_date, entry = "hosp"
  )
  obs <- sim$observed[sample.int(nrow(sim$observed), 150), ]
  d <- as_epidist_tree_model(
    obs, delays,
    obs_date = obs_date, date_min = start, max_delay = 20,
    primary = "expgrowth", entry = "hosp"
  )
  st <- attr(d, "structure")
  D <- 20L
  cv2 <- (3 / 6)^2
  total_ll <- function(mean, entry) {
    pmf <- .edt_pmf(
      "lognormal", list(log(mean) - log(1 + cv2) / 2, sqrt(log(1 + cv2))), D,
      pgrowth = 0.1
    )
    pars <- list(pmf = list(pmf), perror = 1e-6, pmiss = 1e-6, pgrowth = 0.1)
    return(sum(vapply(seq_len(nrow(d)), function(i) {
      return(.edt_upward(
        c(d$edt_d1[i], d$edt_d2[i]), 1L, d$edt_tobs[i], d$edt_tref[i],
        d$edt_win[i], pars, st, D,
        entry = entry, ewin = d$edt_ewin[i]
      )$loglik)
    }, numeric(1))))
  }
  grid <- c(4, 5, 6, 7, 8)
  with_entry <- vapply(grid, total_ll, numeric(1), entry = 2L)
  without <- vapply(grid, total_ll, numeric(1), entry = 0L)
  expect_identical(grid[which.max(with_entry)], 6)
  expect_lt(grid[which.max(without)], 6)
})

test_that(".edt_pmf() matches dpcens() called once per draw", {
  D <- 15L
  mu <- c(1.5, 2)
  shape <- c(2, 4)
  pgrowth <- c(0.1, -0.2)
  pmf <- .edt_pmf("gamma", list(mu, shape), D, pgrowth = pgrowth)
  expect_identical(dim(pmf), c(2L, D))
  for (i in 1:2) {
    one <- primarycensored::dpcens(
      0:(D - 1), stats::pgamma,
      pwindow = 1, swindow = 1, L = 0, D = D,
      dprimary = primarycensored::dexpgrowth,
      primary_args = list(r = pgrowth[i]),
      shape = shape[i], rate = shape[i] / mu[i]
    )
    expect_equal(pmf[i, ], one, tolerance = 1e-12)
  }
  flat <- .edt_pmf("gamma", list(mu, shape), D)
  for (i in 1:2) {
    one <- primarycensored::dpcens(
      0:(D - 1), stats::pgamma,
      pwindow = 1, swindow = 1, L = 0, D = D,
      shape = shape[i], rate = shape[i] / mu[i]
    )
    expect_equal(flat[i, ], one, tolerance = 1e-12)
  }
})
