# The reference likelihood with latent within-day times, checked against
# the day-level likelihood where the two are the same.

latent_two_events <- function() {
  delays <- with_families(
    epidisttree_delays(from = "onset", to = "hosp", name = "oh"),
    epidisttree_family("lognormal")
  )
  return(.edt_delay_structure(delays))
}

test_that("the reference gives the quadrature value for one edge", {
  dens <- list(latent_lognormal(0.8, 0.5, 30))
  # Both events recorded, no error: the density integrated over both times.
  ll <- latent_ref_marginal(
    c(2, 5), c(0L, 1L), dens,
    win = 10, pe = c(0, 0)
  )
  direct <- stats::integrate(function(a) {
    return(vapply(a, function(x) {
      return(stats::integrate(function(b) {
        return(dens[[1]](5 + b - (2 + x)))
      }, 0, 1)$value / 10)
    }, numeric(1)))
  }, 0, 1)$value
  expect_equal(exp(ll), direct, tolerance = 1e-6)
})

test_that("the marginal of the latent times is the day-level likelihood where that is exact", { # nolint: line_length_linter.
  st <- latent_two_events()
  D <- 40L
  win <- 12L
  mu <- 0.8
  sigma <- 0.5
  pars <- list(
    pmf = list(.edt_pmf("lognormal", list(mu, sigma), D, D)),
    perror = 0.1
  )
  dens <- list(latent_lognormal(mu, sigma, D))
  parent <- c(0L, 1L)
  cases <- list(
    both = c(2, 5),
    child_only = c(NA, 5),
    root_only = c(2, NA)
  )
  for (case in names(cases)) {
    dates <- cases[[case]]
    day <- brute_loglik(dates, 1L, Inf, 0L, win, pars, st, D) +
      brute_cond_lnorm(1L, 0L, pars, st, D, win, 1, Inf)
    lat <- latent_ref_marginal(
      dates, parent, dens, win,
      pe = c(0.1, 0.1), ewin = win
    )
    expect_equal(lat, day, tolerance = 1e-5, label = case)
  }
})

# Probability of the recorded days of a tree of lognormal delays, by
# simulating the times and flooring them.
latent_mc_prob <- function(dates, parent, mu, sigma, win, n = 1e7, seed = 1) {
  withr::local_seed(seed)
  hit <- 0
  chunk <- 2.5e6
  for (i in seq_len(n / chunk)) {
    times <- matrix(0, chunk, length(parent))
    times[, 1] <- stats::runif(chunk, 0, win)
    for (e in seq_along(parent)[-1]) {
      times[, e] <- times[, parent[e]] + stats::rlnorm(chunk, mu, sigma)
    }
    ok <- rep(TRUE, chunk)
    for (e in which(!is.na(dates))) {
      ok <- ok & floor(times[, e]) == dates[e]
    }
    hit <- hit + sum(ok)
  }
  return(list(p = hit / n, se = sqrt(hit) / n))
}

test_that("sharing the time of a missing middle event matches simulation, and the day-level likelihood does not", { # nolint: line_length_linter.
  skip_on_cran()
  D <- 30L
  win <- 8L
  mu <- -0.2
  sigma <- 0.5
  dens <- list(
    latent_lognormal(mu, sigma, D), latent_lognormal(mu, sigma, D)
  )
  cases <- list(
    chain = list(parent = c(0L, 1L, 2L), dates = c(2, NA, 4)),
    branch = list(parent = c(0L, 1L, 1L), dates = c(2, NA, 4))
  )
  for (case in names(cases)) {
    x <- cases[[case]]
    p <- exp(latent_ref_marginal(
      x$dates, x$parent, dens, win,
      pe = rep(0, 3), q = 10L
    ))
    mc <- latent_mc_prob(x$dates, x$parent, mu, sigma, win)
    expect_lt(abs(p - mc$p), 4 * mc$se, label = case)
  }
  # The day-level likelihood treats each delay's time within the day
  # as independent, so it is lower for the chain.
  delays <- with_families(
    epidisttree_delays(
      from = c("onset", "hosp"), to = c("hosp", "death"), name = c("oh", "hd")
    ),
    epidisttree_family("lognormal")
  )
  st <- .edt_delay_structure(delays)
  pars <- list(
    pmf = list(
      .edt_pmf("lognormal", list(mu, sigma), D, D),
      .edt_pmf("lognormal", list(mu, sigma), D, D)
    ),
    perror = 0
  )
  day <- exp(
    brute_loglik(c(2, NA, 4), 1L, Inf, 0L, win, pars, st, D) +
      brute_cond_lnorm(1L, 0L, pars, st, D, win, 1, Inf)
  )
  exact <- exp(latent_ref_marginal(
    c(2, NA, 4), c(0L, 1L, 2L), dens, win,
    pe = rep(0, 3), q = 10L
  ))
  expect_lt(day, 0.97 * exact)
})
