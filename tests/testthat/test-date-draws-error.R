# The share of date draws in which a recorded date is wrong, against its exact
# posterior probability by enumeration.

# The likelihood is linear in an event's own `perror`, so setting it to one
# leaves the part of the likelihood in which that event's record is wrong.
exact_error_prob <- function(prep, data, i, e) {
  rw <- .edt_prep_row(i, prep)
  pars <- rw$pars
  n_e <- length(rw$dates)
  loglik <- function(perror) {
    pars$perror <- matrix(perror, 1, n_e)
    return(brute_loglik(
      rw$dates, rw$g, rw$tobs, rw$tref, rw$win, pars, rw$info$structure,
      rw$info$max_delay,
      entry = rw$entry, ewin = rw$ewin, tcens = rw$tcens, upper = rw$upper
    ))
  }
  pe <- rep(pars$perror[1], n_e)
  wrong <- replace(pe, e, 1)
  return(pe[e] * exp(loglik(wrong) - loglik(pe)))
}

sampled_error_prob <- function(prep, data, i) {
  out <- .edt_date_rows(prep, data[i, ], function(s) {
    return(.edt_row_draws(s, toy_index(prep$ndraws)))
  })
  return(tapply(out$error, factor(out$event, unique(out$event)), mean))
}

# One individual with dates early in a window of 40 days.
error_data <- function(..., error = "uniform") {
  delays <- with_families(
    epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  )
  ll <- data.frame(
    onset = as.Date("2025-01-04"), report = as.Date("2025-01-06"),
    hosp = as.Date("2025-01-07"), contact = as.Date("2025-01-09"),
    report_end = as.Date("2025-01-08")
  )
  data <- suppressMessages(as_epidist_tree_model(
    ll, delays,
    max_delay = 6L, primary = "uniform", date_min = as.Date("2025-01-01"),
    obs_date = as.Date("2025-02-09"), ...
  ))
  attr(data, "error") <- error
  return(data)
}

error_prep <- function(data, n = 20000L) {
  dpars <- list(
    mu = 0.9, sigma = 0.5, muonsethosp = 1, sigmaonsethosp = 0.5,
    perror = 0.4, pmiss = 0.2
  )
  if ("laplace" %in% .edt_error(data)) {
    dpars$errorscale <- 2
    dpars$errorthetalaplace <- 1
  }
  return(mock_prep(data, lapply(dpars, rep, n)))
}

expect_exact_errors <- function(data) {
  withr::local_seed(1)
  prep <- error_prep(data)
  sampled <- sampled_error_prob(prep, data, 1L)
  # One draw is enough for the exact probability.
  one <- error_prep(data, 1L)
  events <- attr(data, "structure")$events
  for (e in seq_along(events)) {
    exact <- exact_error_prob(one, data, 1L, e)
    # Four Monte Carlo standard errors.
    expect_lt(
      abs(sampled[[events[e]]] - exact), 4 * sqrt(exact * (1 - exact) / 20000),
      label = events[e]
    )
  }
  return(invisible(NULL))
}

test_that("date draws give the exact probability that a date is wrong", {
  expect_exact_errors(error_data())
})

test_that("a last contact date shortens the window of a sampled wrong date", {
  expect_exact_errors(error_data(last_contact = "contact"))
  expect_exact_errors(error_data(last_contact = "contact", entry = "hosp"))
})

test_that("a kernel can record another day of a sampled range", {
  kinds <- c("uniform", "laplace")
  expect_exact_errors(error_data(error = kinds))
  expect_exact_errors(
    error_data(upper = c(report = "report_end"), error = kinds)
  )
})
