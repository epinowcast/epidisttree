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
