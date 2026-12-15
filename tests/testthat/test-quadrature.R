quad_pars <- function(st, fam, dp, D, Q, pgrowth = NULL, perror = 0,
                      pmiss = 0) {
  n <- length(dp[[1]][[1]])
  pars <- list(
    pmf = Map(function(f, d) .edt_pmf(f, d, D, D, pgrowth), fam, dp),
    perror = rep(perror, n), pmiss = rep(pmiss, n), pgrowth = pgrowth
  )
  if (Q > 1L) {
    pars$nodes <- .edt_nodes(Q, pgrowth)
    pars$qspec <- list(
      family = fam, dpars = dp, pgrowth = pgrowth, cache = new.env()
    )
  }
  return(pars)
}

quad_chain <- function() {
  delays <- epidisttree_delays(
    from = c("a", "b"), to = c("b", "c"), name = c("ab", "bc")
  )
  return(.edt_delay_structure(delays))
}

test_that("nodes integrate polynomials and weights sum to one", {
  for (Q in 1:5) {
    nd <- .edt_nodes(Q)
    expect_equal(sum(nd$glw), 1, tolerance = 1e-12)
    expect_equal(
      sum(nd$glw * nd$u^(2 * Q - 1)), 1 / (2 * Q), tolerance = 1e-12
    )
  }
  nd <- .edt_nodes(3, c(-0.2, 0.3))
  expect_equal(rowSums(nd$w), c(1, 1), tolerance = 1e-12)
  expect_gt(nd$w[2, 3] / nd$w[2, 1], nd$glw[3] / nd$glw[1])
  expect_lt(nd$w[1, 3] / nd$w[1, 1], nd$glw[3] / nd$glw[1])
})

test_that("a node of an event that is not shared is the daily model", {
  st <- quad_chain()
  fam <- c("lognormal", "gamma")
  dp <- list(list(0.2, 0.5), list(2, 1.5))
  pars <- quad_pars(st, fam, dp, 12L, 1L, perror = 0.1, pmiss = 0.1)
  up <- .edt_upward(c(0L, 1L, 3L), 1L, 20L, -2L, 8L, pars, st, 12L)
  pars$nodes <- .edt_nodes(1L)
  pars$qspec <- list(
    family = fam, dpars = dp, pgrowth = NULL, cache = new.env()
  )
  one <- .edt_upward(c(0L, 1L, 3L), 1L, 20L, -2L, 8L, pars, st, 12L)
  expect_identical(one$loglik, up$loglik)
})

test_that("a chain with a shared middle event matches the integral", {
  st <- quad_chain()
  expect_identical(.edt_shared(1L, st), c(FALSE, TRUE, FALSE))
  fam <- c("lognormal", "gamma")
  dp <- list(list(0.2, 0.5), list(2, 1.5))
  F1 <- function(x) stats::plnorm(pmax(x, 0), 0.2, 0.5)
  F2 <- function(x) stats::pgamma(pmax(x, 0), shape = 1.5, rate = 1.5 / 2)
  for (dates in list(c(0L, 1L, 3L), c(0L, 0L, 0L), c(0L, 2L, 2L))) {
    a <- dates[2]
    b <- dates[3]
    exact <- stats::integrate(function(u) {
      return((F1(a + u) - F1(a + u - 1)) * (F2(b - a + 1 - u) - F2(b - a - u)))
    }, 0, 1, rel.tol = 1e-12)$value
    daily <- .edt_upward(
      dates, 1L, Inf, 0L, 1L, quad_pars(st, fam, dp, 14L, 1L), st, 14L
    )$loglik
    last <- NA
    for (Q in 3:5) {
      got <- .edt_upward(
        dates, 1L, Inf, 0L, 1L, quad_pars(st, fam, dp, 14L, Q), st, 14L
      )$loglik
      expect_lt(abs(got - log(exact)), abs(daily - log(exact)) + 1e-4)
      last <- got
    }
    expect_equal(last, log(exact), tolerance = 1e-3)
  }
})

test_that("a shared middle event matches the integral, with growth", {
  st <- quad_chain()
  fam <- c("lognormal", "gamma")
  dp <- list(list(0.2, 0.5), list(2, 1.5))
  F1 <- function(x) stats::plnorm(pmax(x, 0), 0.2, 0.5)
  F2 <- function(x) stats::pgamma(pmax(x, 0), shape = 1.5, rate = 1.5 / 2)
  rho <- 0.2
  dens <- function(s) return(rho * exp(rho * s) / (exp(rho) - 1))
  for (dates in list(c(0L, 1L, 3L), c(0L, 0L, 0L), c(0L, 2L, 2L))) {
    a <- dates[2]
    b <- dates[3]
    exact <- stats::integrate(function(u) {
      inner <- vapply(u, function(x) {
        return(stats::integrate(function(s) {
          return(dens(s) * stats::dlnorm(a + x - s, 0.2, 0.5))
        }, 0, 1, rel.tol = 1e-10)$value)
      }, numeric(1))
      return(inner * (F2(b - a + 1 - u) - F2(b - a - u)))
    }, 0, 1, rel.tol = 1e-8)$value
    got <- .edt_upward(
      dates, 1L, Inf, 0L, 1L,
      quad_pars(st, fam, dp, 14L, 5L, pgrowth = rho), st, 14L
    )$loglik
    expect_equal(got, log(exact), tolerance = 1e-3)
  }
})

test_that("a root with two children matches the integral, with growth", {
  delays <- epidisttree_delays(
    from = c("a", "a"), to = c("b", "c"), name = c("ab", "ac")
  )
  st <- .edt_delay_structure(delays)
  expect_identical(.edt_shared(1L, st), c(TRUE, FALSE, FALSE))
  fam <- c("lognormal", "gamma")
  dp <- list(list(0.2, 0.5), list(2, 1.5))
  F1 <- function(x) stats::plnorm(pmax(x, 0), 0.2, 0.5)
  F2 <- function(x) stats::pgamma(pmax(x, 0), shape = 1.5, rate = 1.5 / 2)
  for (rho in list(NULL, 0.4)) {
    dens <- if (is.null(rho)) {
      function(s) return(rep(1, length(s)))
    } else {
      function(s) return(rho * exp(rho * s) / (exp(rho) - 1))
    }
    for (dates in list(c(0L, 1L, 3L), c(0L, 0L, 0L))) {
      a <- dates[2]
      b <- dates[3]
      exact <- stats::integrate(function(s) {
        return(dens(s) * (F1(a + 1 - s) - F1(a - s)) *
          (F2(b + 1 - s) - F2(b - s)))
      }, 0, 1, rel.tol = 1e-12)$value
      got <- .edt_upward(
        dates, 1L, Inf, 0L, 1L,
        quad_pars(st, fam, dp, 14L, 5L, pgrowth = rho), st, 14L
      )$loglik
      expect_equal(got, log(exact), tolerance = 1e-3)
    }
  }
})

test_that("nodes converge on the toy tree, with every error family", {
  toy <- toy_structure()
  D <- 8L
  fam <- c("lognormal", "gamma", "weibull")
  dp <- list(
    list(c(0.2, 0.4), c(0.5, 0.4)), list(c(2, 1.5), c(1.5, 2)),
    list(c(2.5, 2), c(1.5, 1.2))
  )
  ev <- c("onset", "report", "hosp", "death")
  for (kinds in list("uniform", "laplace", c("uniform", "normal"))) {
    for (rho in list(NULL, c(0.1, -0.05))) {
      pars <- quad_pars(toy$st, fam, dp, D, 6L, pgrowth = rho)
      pars <- toy_errors(pars, kinds, n = 2L)
      pars$pmiss <- c(0.1, 0.2)
      pars$perror <- c(0.05, 0.1)
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        win <- 6L
        tref <- x$tobs - win + 1L
        run <- function(Q) {
          p <- pars
          p$nodes <- .edt_nodes(Q, rho)
          if (Q == 1L) p$nodes <- NULL
          return(.edt_upward(
            dates, 1L, x$tobs, tref, win, p, toy$st, D
          )$loglik)
        }
        ref <- run(10L)
        ok <- is.finite(ref)
        if (!any(ok)) next
        err <- vapply(c(1L, 3L, 6L), function(Q) {
          return(max(abs(run(Q) - ref)[ok]))
        }, numeric(1))
        expect_lt(err[2], err[1] + 0.01)
        expect_lt(err[3], err[2] + 0.01)
        expect_lt(err[3], 0.05)
      }
    }
  }
})
