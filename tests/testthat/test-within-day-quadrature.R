within_day_pars <- function(fam, dp, D, Q, pgrowth = NULL, pmiss = 0.2) {
  n <- length(dp[[1]][[1]])
  pars <- list(
    pmf = Map(function(f, d) .edt_pmf(f, d, D, D, pgrowth), fam, dp),
    perror = rep(0, n), pmiss = rep(pmiss, n), pgrowth = pgrowth
  )
  if (Q > 1L) {
    pars$nodes <- .edt_node_weights(Q, pgrowth)
    pars$qspec <- list(
      family = fam, dpars = dp, pgrowth = pgrowth, cache = new.env()
    )
  }
  return(pars)
}

within_day_chain <- function() {
  return(.edt_delay_structure(epidisttree_delays(
    from = c("a", "b"), to = c("b", "c"), name = c("ab", "bc")
  )))
}

within_day_cdfs <- function() {
  return(list(
    F1 = function(x) stats::plnorm(pmax(x, 0), 0.2, 0.5),
    F2 = function(x) stats::pgamma(pmax(x, 0), shape = 1.5, rate = 1.5 / 2)
  ))
}

within_day_fam <- function() {
  return(list(
    fam = c("lognormal", "gamma"), dp = list(list(0.2, 0.5), list(2, 1.5))
  ))
}

test_that("scoping covers an unrecorded shared event with two sides", {
  st <- within_day_chain()
  all <- c(TRUE, TRUE, TRUE)
  expect_identical(.edt_within_day_events(1L, st, all), c(FALSE, FALSE, FALSE))
  within_day <- function(obs) {
    return(.edt_within_day_events(1L, st, obs))
  }
  expect_identical(within_day(c(TRUE, FALSE, TRUE)), c(FALSE, TRUE, FALSE))
  expect_identical(within_day(c(TRUE, FALSE, FALSE)), c(FALSE, FALSE, FALSE))
  expect_identical(within_day(c(FALSE, FALSE, TRUE)), c(FALSE, FALSE, FALSE))
  star <- .edt_delay_structure(epidisttree_delays(
    from = c("a", "a"), to = c("b", "c"), name = c("ab", "ac")
  ))
  expect_identical(
    .edt_within_day_events(1L, star, c(FALSE, TRUE, TRUE)),
    c(TRUE, FALSE, FALSE)
  )
  expect_identical(
    .edt_within_day_events(1L, star, c(FALSE, TRUE, FALSE)),
    c(FALSE, FALSE, FALSE)
  )
  expect_identical(
    .edt_within_day_events(1L, star, c(TRUE, TRUE, TRUE)),
    c(FALSE, FALSE, FALSE)
  )
})

test_that("rows without a within-day event are the daily likelihood", {
  st <- within_day_chain()
  sf <- within_day_fam()
  cases <- list(
    c(0L, 1L, 3L), c(0L, NA, NA), c(NA, 1L, 3L), c(NA, NA, 2L),
    c(0L, 1L, NA)
  )
  for (dates in cases) {
    day <- upward_of(
      dates, 1L, 20L, -2L, 8L, within_day_pars(sf$fam, sf$dp, 12L, 1L), st, 12L
    )$loglik
    node <- upward_of(
      dates, 1L, 20L, -2L, 8L, within_day_pars(sf$fam, sf$dp, 12L, 5L), st, 12L
    )$loglik
    expect_identical(node, day)
  }
})

test_that("a missing middle event matches the integral over its time", {
  st <- within_day_chain()
  sf <- within_day_fam()
  cd <- within_day_cdfs()
  pm <- 0.2
  for (c_day in c(1L, 2L, 4L)) {
    p_days <- vapply(0:13, function(bd) {
      return(stats::integrate(function(u) {
        return((cd$F1(bd + u) - cd$F1(bd + u - 1)) *
          (cd$F2(c_day - bd + 1 - u) - cd$F2(c_day - bd - u)))
      }, 0, 1, rel.tol = 1e-12)$value)
    }, numeric(1))
    exact <- log(sum(p_days)) + log((1 - pm)^2 * pm) - log1p(-pm^3)
    run <- function(Q) {
      return(upward_of(
        c(0L, NA, c_day), 1L, Inf, 0L, 1L,
        within_day_pars(sf$fam, sf$dp, 14L, Q, pmiss = pm), st, 14L
      )$loglik)
    }
    expect_equal(run(5L), exact, tolerance = 1e-3)
    expect_gt(abs(run(1L) - exact), 3 * abs(run(5L) - exact))
  }
})

test_that("a missing middle event matches the continuous-time likelihood", {
  st <- within_day_chain()
  fam <- c("lognormal", "lognormal")
  dp <- list(list(-0.2, 0.5), list(-0.2, 0.5))
  pm <- 0.2
  win <- 8L
  f <- function(x) {
    return(stats::dlnorm(pmax(x, 1e-12), -0.2, 0.5) * (x > 0))
  }
  cdf <- function(x) {
    return(stats::plnorm(pmax(x, 0), -0.2, 0.5))
  }
  # Onset on day 2 and death on day 4 with the hospitalisation unrecorded.
  p <- stats::integrate(Vectorize(function(r) {
    return(stats::integrate(Vectorize(function(h) {
      return(f(h - r) * (cdf(5 - h) - cdf(4 - h)))
    }), r, r + 30, rel.tol = 1e-10)$value / win)
  }), 2, 3, rel.tol = 1e-10)$value
  exact <- log(p) + log((1 - pm)^2 * pm) - log1p(-pm^3)
  run <- function(Q) {
    return(upward_of(
      c(2L, NA, 4L), 1L, Inf, 0L, win,
      within_day_pars(fam, dp, 30L, Q, pmiss = pm), st, 30L
    )$loglik)
  }
  expect_equal(run(5L), exact, tolerance = 1e-3)
  expect_gt(abs(run(1L) - exact), 10 * abs(run(5L) - exact))
})

test_that("a missing root with two recorded children matches the integral", {
  st <- .edt_delay_structure(epidisttree_delays(
    from = c("a", "a"), to = c("b", "c"), name = c("ab", "ac")
  ))
  sf <- within_day_fam()
  cd <- within_day_cdfs()
  pm <- 0.2
  for (rho in list(NULL, 0.3)) {
    dens <- if (is.null(rho)) {
      function(s) {
        return(rep(1, length(s)))
      }
    } else {
      function(s) {
        return(rho * exp(rho * s) / (exp(rho) - 1))
      }
    }
    for (dates in list(c(NA, 1L, 3L), c(NA, 0L, 0L))) {
      p <- stats::integrate(function(s) {
        return(dens(s) * (cd$F1(dates[2] + 1 - s) - cd$F1(dates[2] - s)) *
          (cd$F2(dates[3] + 1 - s) - cd$F2(dates[3] - s)))
      }, 0, 1, rel.tol = 1e-12)$value
      exact <- log(p) + log(pm * (1 - pm)^2) - log1p(-pm^3)
      got <- upward_of(
        dates, 1L, Inf, 0L, 1L,
        within_day_pars(sf$fam, sf$dp, 14L, 5L, pgrowth = rho), st, 14L
      )$loglik
      expect_equal(got, exact, tolerance = 1e-3)
    }
  }
})

test_that("the toy tree converges with a missing hospitalisation", {
  toy <- toy_structure()
  fam <- c("lognormal", "gamma", "weibull")
  dp <- list(
    list(c(0.2, 0.4), c(0.5, 0.4)), list(c(2, 1.5), c(1.5, 2)),
    list(c(2.5, 2), c(1.5, 1.2))
  )
  ev <- c("onset", "report", "hosp", "death")
  for (kinds in list("uniform", c("uniform", "normal"))) {
    pars <- toy_errors(within_day_pars(fam, dp, 8L, 1L, pmiss = 0.2), kinds, 2L)
    pars$perror <- c(0.05, 0.1)
    x <- toy_cases()$hosp_missing
    dates <- x$dates[match(toy$st$events, ev)]
    run <- function(Q) {
      p <- pars
      if (Q > 1L) {
        p$nodes <- .edt_node_weights(Q)
        p$qspec <- list(
          family = fam, dpars = dp, pgrowth = NULL, cache = new.env()
        )
      }
      return(upward_of(dates, 1L, x$tobs, 0L, 6L, p, toy$st, 8L)$loglik)
    }
    ref <- run(10L)
    expect_lt(max(abs(run(6L) - ref)), 0.02)
    expect_lt(max(abs(run(6L) - ref)), max(abs(run(1L) - ref)))
  }
})
