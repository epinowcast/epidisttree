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

lag_messages_kernel <- function(n_s, D, n_p, n_c) {
  kern <- array(stats::runif(n_s * D * n_p * n_c), c(n_s, D, n_p, n_c))
  # The kernels fall to a far tail, as a delay pmf does.
  return(kern * rep(exp(-seq_len(D) * 2), each = n_s))
}

lag_messages_case <- function(n_s, n, D, n_p, n_c) {
  kern <- lag_messages_kernel(n_s, D, n_p, n_c)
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

# A belief over `n` days that takes a new value on each day of `from`.
belief_from <- function(from, n_s, n) {
  b <- matrix(0, n_s, n)
  for (q in from) {
    b[, q:n] <- stats::runif(n_s)
  }
  return(b)
}

test_that("messages match the sum over lags whatever the runs of days", {
  withr::local_seed(4)
  n_s <- 5
  n <- 40
  D <- 15
  differ <- belief_from(c(1, 20), n_s, n)
  differ[2, 9:12] <- 0.5
  differ[4, 30:n] <- 0
  shapes <- list(
    "every day differs" = belief_from(seq_len(n), n_s, n),
    "all days equal" = belief_from(1, n_s, n),
    "one spike" = belief_from(c(1, 17, 18), n_s, n),
    "a step to zero" = cbind(belief_from(1, n_s, 25), matrix(0, n_s, n - 25)),
    # From day 1 the kernel's last lag is day `D`.
    "a run ending at the last lag" = belief_from(c(1, 5, D + 1), n_s, n),
    "a run starting at the last lag" = belief_from(c(1, D, D + 3), n_s, n),
    "runs that differ by draw" = differ,
    "one day" = belief_from(1, n_s, 1),
    "a pmf longer than the grid" = belief_from(c(1, 4), n_s, 8)
  )
  for (shape in names(shapes)) {
    b <- shapes[[shape]]
    kern <- lag_messages_kernel(n_s, D, n_p = 2, n_c = 1)
    want <- lag_messages_by_sum(kern, list(b), 2, D, n_s, ncol(b))
    # The sum over runs and the sum over lags, and whichever is chosen.
    zero <- list(0 * b, 0 * b)
    k <- kern[, seq_len(min(D, ncol(b))), , 1, drop = FALSE]
    dim(k) <- dim(k)[1:3]
    changed <- vapply(seq_len(ncol(b))[-1], function(q) {
      return(any(b[, q] != b[, q - 1]))
    }, logical(1))
    ways <- list(
      runs = .edt_run_messages(zero, k, b, c(1L, which(changed) + 1L)),
      lags = .edt_day_messages(zero, k, b),
      chosen = .edt_lag_messages(kern, list(b), 2, D, n_s, ncol(b))
    )
    for (way in names(ways)) {
      for (i in 1:2) {
        expect_equal(
          log(ways[[way]][[i]]), log(want[[i]]),
          tolerance = 1e-12, info = paste(shape, way)
        )
      }
    }
  }
})

test_that("a day below the floor takes the sum over the lags", {
  withr::local_seed(3)
  b <- matrix(stats::runif(5), 5, 50)
  b[3, 9] <- 0
  x <- lag_messages_case(n_s = 5, n = 50, D = 20, n_p = 1, n_c = 1)
  x$bel <- list(b)
  got <- .edt_lag_messages(x$kern, x$bel, 1, 20, 5, 50)
  want <- lag_messages_by_sum(x$kern, x$bel, 1, 20, 5, 50)
  expect_equal(log(got[[1]]), log(want[[1]]), tolerance = 1e-14)
})
