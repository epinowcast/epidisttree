# The messages to a parent, summed lag by lag over every day, as the
# likelihood defines them.
lag_messages_by_sum <- function(kern, bel, n_p, D, n_s, n) {
  msg <- lapply(seq_len(n_p), function(i) matrix(0, n_s, n))
  for (i in seq_len(n_p)) {
    for (j in seq_along(bel)) {
      for (d in 0:(min(D, n) - 1)) {
        idx <- seq_len(n - d)
        msg[[i]][, idx] <- msg[[i]][, idx] +
          kern[, d + 1, i, j] * bel[[j]][, idx + d]
      }
    }
  }
  return(msg)
}

lag_messages_case <- function(n_s, n, D, n_p, n_c) {
  kern <- array(stats::runif(n_s * D * n_p * n_c), c(n_s, D, n_p, n_c))
  # The kernels fall to a far tail, as a delay pmf does.
  kern <- kern * rep(exp(-seq_len(D) * 2), each = n_s)
  floor_belief <- function(spikes) {
    b <- matrix(stats::runif(n_s), n_s, n)
    b[, spikes] <- stats::runif(n_s * length(spikes))
    return(b)
  }
  bel <- list(floor_belief(5), floor_belief(integer(0)), floor_belief(c(1, n)))
  bel <- bel[seq_len(n_c)]
  return(list(kern = kern, bel = bel))
}

test_that("messages from a floor and spikes match the sum over lags", {
  withr::local_seed(1)
  for (n in c(8, 40, 120)) {
    x <- lag_messages_case(n_s = 7, n = n, D = 30, n_p = 3, n_c = 3)
    got <- .edt_lag_messages(x$kern, x$bel, 3, 30, 7, n)
    want <- lag_messages_by_sum(x$kern, x$bel, 3, 30, 7, n)
    for (i in 1:3) {
      expect_equal(log(got[[i]]), log(want[[i]]), tolerance = 1e-12)
    }
  }
})

test_that("messages from a belief with no floor match the sum over lags", {
  withr::local_seed(2)
  x <- lag_messages_case(n_s = 5, n = 60, D = 20, n_p = 2, n_c = 2)
  x$bel[[1]] <- matrix(stats::runif(5 * 60), 5, 60)
  got <- .edt_lag_messages(x$kern, x$bel, 2, 20, 5, 60)
  want <- lag_messages_by_sum(x$kern, x$bel, 2, 20, 5, 60)
  expect_equal(got, want, tolerance = 1e-14)
})

test_that("a floor with spikes is found", {
  b <- matrix(1:3 / 10, 3, 50)
  b[2, 7] <- 5
  shape <- .edt_floor_spikes(b, 3, 50)
  expect_identical(shape$days, 7L)
  expect_identical(shape$floor, 1:3 / 10)
  expect_null(.edt_floor_spikes(matrix(stats::runif(150), 3, 50), 3, 50))
})

test_that("a day below the floor takes the sum over the lags", {
  withr::local_seed(3)
  b <- matrix(stats::runif(5), 5, 50)
  b[3, 9] <- 0
  expect_null(.edt_floor_spikes(b, 5, 50))
  x <- lag_messages_case(n_s = 5, n = 50, D = 20, n_p = 1, n_c = 1)
  x$bel <- list(b)
  got <- .edt_lag_messages(x$kern, x$bel, 1, 20, 5, 50)
  want <- lag_messages_by_sum(x$kern, x$bel, 1, 20, 5, 50)
  expect_equal(log(got[[1]]), log(want[[1]]), tolerance = 1e-14)
})
