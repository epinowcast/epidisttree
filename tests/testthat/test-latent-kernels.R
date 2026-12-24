# The latent time model with error kernels. A wrong date near its true date
# has a density that is constant within each day, so the integral over the
# time of a wrong date is a sum over days and converges slowly with nodes.
# The integrals use 800 nodes, and the gap to the marginal is under 1e-3.

kernel_delay <- function() {
  return(with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("lognormal")
  ))
}

kernel_gap <- function(dates, dp, ...) {
  out <- latent_vs_marginal(
    kernel_delay(), dates, dp,
    win = 16L, q = 800L, ...
  )
  return(out$latent - out$marginal)
}

test_that("one delay's latent density with a Laplace kernel is the marginal", {
  skip_if_no_cmdstan()
  dp <- list(
    mu = 0.8, sigma = 0.5, perror = 0.2, pmiss = 0.2, errorscale = 3
  )
  dates <- c(0L, 9L, NA, NA)
  laplace <- function(...) {
    return(kernel_gap(dates, dp, error = "laplace", scale = 3, ...))
  }
  expect_equal(laplace(), 0, tolerance = 1e-3)
  # The records are shifted by 3 days, so day 9 is day 12.
  expect_equal(laplace(tcens = 12L), 0, tolerance = 1e-3)
  expect_equal(laplace(tcens = 13L), 0, tolerance = 1e-3)
  expect_equal(
    kernel_gap(c(0L, 4L, NA, NA), dp, error = "laplace", scale = 3, tcens = 9L),
    0,
    tolerance = 1e-3
  )
  expect_equal(laplace(entry = "report"), 0, tolerance = 1e-3)
  expect_equal(laplace(width = c(2L, 0L, 0L, 0L)), 0, tolerance = 1e-3)
  expect_equal(laplace(width = c(0L, 2L, 0L, 0L)), 0, tolerance = 1e-3)
  expect_equal(
    kernel_gap(c(NA, 9L, NA, NA), dp, error = "laplace", scale = 3),
    0,
    tolerance = 1e-3
  )
})

test_that("one delay's latent density with a kernel mixture is the marginal", {
  skip_if_no_cmdstan()
  dp <- list(
    mu = 0.8, sigma = 0.5, perror = 0.2, pmiss = 0.2, errorscale = 3,
    errorsd = 2, errorthetalaplace = 0.4, errorthetanormal = -0.3
  )
  error <- c("uniform", "laplace", "normal")
  for (dates in list(c(0L, 9L, NA, NA), c(NA, 7L, NA, NA))) {
    expect_equal(
      kernel_gap(
        dates, dp,
        error = error, scale = 3, sd = 2, eta = c(0.4, -0.3)
      ),
      0,
      tolerance = 1e-3
    )
  }
})

test_that("a wrong root with a kernel has the density of the root's time", {
  skip_if_no_cmdstan()
  dp <- list(
    mu = 0.8, sigma = 0.5, perror = 0.2, pmiss = 0.2, errorscale = 3
  )
  win <- 16L
  D <- 10L
  reach <- 12L
  dates <- c(onset = 5L, report = 9L)
  days <- seq_len(win) - 1L
  data <- latent_with_error(suppressMessages(as_epidist_tree_latent_model(
    data.frame(onset = as.Date("2025-01-01"), report = as.Date("2025-01-02")),
    kernel_delay(),
    obs_date = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )), "laplace", reach)
  st <- .edt_delay_structure(kernel_delay())
  # The probability of record `y` on each true day, worked out directly.
  own <- function(y) {
    wrong <- vapply(days, function(s) {
      k <- abs(days - s)
      near <- ifelse(k >= 1 & k <= reach, exp(-k / dp$errorscale), 0)
      return(near[y + 1L] / sum(near))
    }, numeric(1))
    return(
      (1 - dp$pmiss) * ((1 - dp$perror) * (days == y) + dp$perror * wrong)
    )
  }
  # The probability that the report is on each day, given the onset's time.
  report <- function(from) {
    cdf <- stats::plnorm(pmin(pmax(c(days, win) - from, 0), D), dp$mu, dp$sigma)
    return(diff(cdf) / stats::plnorm(D, dp$mu, dp$sigma))
  }
  rate <- 0.3
  weights <- exp(rate * days) / sum(exp(rate * days))
  quad <- latent_gauss(20L)
  for (by_day in c(TRUE, FALSE)) {
    root <- function(at) {
      if (by_day) {
        return(weights[floor(at) + 1])
      }
      return(latent_ref_root(at, win, rate))
    }
    given <- vapply(days, function(day) {
      at <- day + quad$x
      later <- vapply(
        at, function(x) sum(report(x) * own(dates[["report"]])), numeric(1)
      )
      return(sum(quad$w * root(at) * later))
    }, numeric(1))
    want <- log(sum(own(dates[["onset"]]) * given))
    got <- latent_integrated(
      data, st, stan_dpars(data, dp), unname(dates[st$events]), win, D, win,
      q = 800L, wq = if (by_day) weights else numeric(0),
      growth = if (by_day) 0 else rate,
      err = latent_error(data, "laplace", scale = dp$errorscale, reach = reach)
    )
    expect_lt(abs(got - want), 2e-3, label = paste("by day", by_day))
  }
})
