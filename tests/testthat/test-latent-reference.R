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

test_that("censoring and growth match the day-level likelihood for one edge", {
  skip_on_cran()
  st <- latent_two_events()
  D <- 40L
  win <- 12L
  mu <- 0.8
  sigma <- 0.5
  parent <- c(0L, 1L)
  dens <- list(latent_lognormal(mu, sigma, D))
  cases <- list(
    both = c(4, 7),
    child_only = c(NA, 9),
    root_only = c(3, NA),
    late = c(8, 11)
  )
  for (growth in c(0, 0.15)) {
    pars <- list(
      pmf = list(.edt_pmf(
        "lognormal", list(mu, sigma), D, D,
        pgrowth = if (growth != 0) growth
      )),
      perror = 0.1, pmiss = 0.25,
      pgrowth = if (growth != 0) growth
    )
    for (case in names(cases)) {
      dates <- cases[[case]]
      day <- brute_loglik(dates, 1L, win - 1L, 0L, win, pars, st, D) +
        brute_cond_lnorm(1L, 0L, pars, st, D, win, 1, win - 1L)
      lat <- latent_ref_marginal(
        dates, parent, dens, win,
        pe = c(0.1, 0.1), pm = c(0.25, 0.25), tend = win, growth = growth
      ) + latent_ref_lnorm(parent, dens, win, c(0.25, 0.25), win, growth)
      label <- paste(case, "growth", growth)
      expect_equal(lat, day, tolerance = 1e-5, label = label)
    }
  }
})

test_that("an unknown pathway is a mixture over the pathways", {
  skip_on_cran()
  delays <- with_families(
    epidisttree_delays(
      from = c("onset", "onset"), to = c("a", "b"),
      pathway = list("p1", "p2"), name = c("oa", "ob")
    ),
    epidisttree_family("lognormal", ob = "gamma")
  )
  st <- .edt_delay_structure(delays)
  D <- 40L
  win <- 10L
  tobs <- win - 1L
  pars <- list(
    list(
      pmf = list(
        .edt_pmf("lognormal", list(0.8, 0.5), D, D),
        .edt_pmf("gamma", list(2, 1), D, D)
      ),
      perror = 0.1, pmiss = 0.2
    )
  )
  pars <- list(pars[[1]], pars[[1]])
  lpp <- log(c(0.6, 0.4))
  # The gamma has mean 2 and shape 1, so rate 0.5.
  # Pathway 1 has event "a" below onset and pathway 2 has "b" below it, so
  # each pathway's tree is one edge, with the events it has.
  dens <- list(latent_lognormal(0.8, 0.5, D), latent_gamma(1, 0.5, D))
  keep <- list(c(1, 2), c(1, 3))
  # A record with an onset and no other date can follow either pathway.
  # One with a date for "a" can only follow the first.
  cases <- list(onset_only = c(3, NA, NA), with_a = c(3, 6, NA))
  ev <- match(st$events, c("onset", "a", "b"))
  for (case in names(cases)) {
    dates <- cases[[case]]
    set <- if (case == "onset_only") 1:2 else 1L
    mix <- .edt_mix_loglik(
      dates[ev], set, lpp, tobs, 0L, win, pars, st, D
    )
    num <- vapply(set, function(k) {
      return(lpp[k] + latent_ref_marginal_log(
        dates[keep[[k]]], c(0L, 1L), dens[k],
        win, c(0.1, 0.1),
        pm = c(0.2, 0.2), tend = win
      ))
    }, numeric(1))
    den <- vapply(1:2, function(k) {
      return(lpp[k] + latent_ref_lnorm(
        c(0L, 1L), dens[k], win, c(0.2, 0.2), win, 0
      ))
    }, numeric(1))
    lse <- function(x) max(x) + log(sum(exp(x - max(x))))
    expect_equal(mix, lse(num) - lse(den), tolerance = 1e-5, label = case)
  }
})

test_that("censoring, missingness and growth match simulation for a missing middle event", { # nolint: line_length_linter.
  skip_on_cran()
  D <- 30L
  win <- 8L
  mu <- -0.2
  sigma <- 0.5
  growth <- 0.12
  pm <- c(0.2, 0.3, 0.25)
  dens <- list(
    latent_lognormal(mu, sigma, D), latent_lognormal(mu, sigma, D)
  )
  parent <- c(0L, 1L, 2L)
  dates <- c(5, NA, 7)
  p <- latent_ref_marginal_p(
    dates, parent, dens, win,
    pe = rep(0, 3), pm = pm, tend = win,
    growth = growth
  )
  p_list <- exp(latent_ref_lnorm(parent, dens, win, pm, win, growth))
  withr::local_seed(1)
  n <- 1e7
  chunk <- 2.5e6
  hit <- 0
  listed <- 0
  for (i in seq_len(n / chunk)) {
    # The root by inverting its cdf on [0, win).
    r <- log(1 + stats::runif(chunk) * (exp(growth * win) - 1)) / growth
    times <- cbind(
      r,
      r + stats::rlnorm(chunk, mu, sigma),
      NA_real_
    )
    times[, 3] <- times[, 2] + stats::rlnorm(chunk, mu, sigma)
    seen <- times < win & matrix(stats::runif(3 * chunk), chunk) > rep(
      pm,
      each = chunk
    )
    listed <- listed + sum(rowSums(seen) > 0)
    hit <- hit + sum(
      seen[, 1] & !seen[, 2] & seen[, 3] &
        floor(times[, 1]) == dates[1] & floor(times[, 3]) == dates[3]
    )
  }
  expect_lt(abs(p - hit / n), 4 * sqrt(hit) / n)
  expect_lt(abs(p_list - listed / n), 4 * sqrt(listed * (1 - listed / n)) / n)
})
