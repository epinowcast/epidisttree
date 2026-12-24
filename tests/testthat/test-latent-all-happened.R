# When the record ends late enough for every event to have happened, a person
# is out of the line list only if every date is missing. The probability is
# then exact, with no sum over the times.

# A chain of events with delays that have most of their density near 0, where
# a sum over nodes within the day is least accurate. Every date is recorded.
chain_rows <- function(obs_date = Inf, max_delay = 6, upper = FALSE, ...) {
  d0 <- as.Date("2025-01-10")
  rows <- data.frame(
    onset = d0 + c(0, 1, 3), report = d0 + c(2, 2, 4), hosp = d0 + c(4, 3, 6),
    contact = d0 + c(4, 5, 7), seen = as.Date(c(Inf, d0 + 7, Inf))
  )
  if (upper) rows$report_upr <- rows$report + c(0, 1, 2)
  model <- suppressMessages(as_epidist_tree_latent_model(
    rows,
    with_families(
      epidisttree_delays(
        c("onset", "report"), c("report", "hosp"),
        name = c("report", "hosp")
      ),
      stats::Gamma(link = "log")
    ),
    obs_date = obs_date, date_min = d0 - 1, max_delay = max_delay, ...
  ))
  # With every date recorded the model would fix `pmiss` at 0.
  return(free_dpars(model, "pmiss"))
}

chain_pars <- list(
  mu = 1, shape = 0.5, muhosp = 0.5, shapehosp = 0.7, perror = 0.1,
  pmiss = 0.4
)

# The log probability that the likelihood of each row uses for being in the
# line list. Each date of a row with none missing gives `1 - pmiss`, and the
# rest of the density does not depend on `pmiss`.
row_log_listed <- function(fns, data, pars, pmiss, ...) {
  data$n <- 1
  ll <- function(pm) {
    pars$pmiss <- rep_len(pm, nrow(data))
    return(vapply(seq_len(nrow(data)), function(i) {
      return(latent_lpmf(fns, data, pars, at = i, ...))
    }, numeric(1)))
  }
  events <- length(attr(data, "structure")$events)
  return(events * log1p(-pmiss) - (ll(pmiss) - ll(0)))
}

test_that("the probability of being listed is exact from the first day it can be", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  data <- chain_rows(obs_date = as.Date("2025-01-20"), primary = "uniform")
  st <- attr(data, "structure")
  # The last day the last event can fall on is the last of the root window
  # and both delays. The rows end a day before it, on it and a day after it.
  data$edt_win <- data$edt_ewin <- 8L
  ends <- 8L + 2L * 6L + c(-1L, 0L, 1L)
  data$edt_tobs <- data$edt_tcens <- ends + data$edt_tref - 1L
  fns <- compile_edt_functions(data)
  pars <- stan_dpars(data, chain_pars)
  got <- row_log_listed(fns, data, pars, 0.4)
  expect_equal(got[2:3], rep(log1p(-0.4^3), 2), tolerance = 1e-12)
  # The last event can still happen after the first row's record.
  summed <- latent_no_record(
    data, st, stan_dpars(data[1, ], chain_pars), 8L, 6L, ends[1],
    pmiss = 0.4
  )
  expect_equal(got[1], log1p(-summed), tolerance = 1e-12)
  expect_gt(abs(got[1] - got[2]), 1e-3)
})

test_that("the sum over the times tends to the exact probability with more nodes", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  gap <- vapply(c(5L, 20L), function(q) {
    model <- chain_rows(primary = "uniform", quad_nodes = q)
    summed <- latent_no_record(
      model, attr(model, "structure"), stan_dpars(model[1, ], chain_pars), 8L,
      6L, 20L,
      pmiss = 0.4
    )
    return(abs(summed / 0.4^3 - 1))
  }, numeric(1))
  expect_lt(gap[2], 0.6 * gap[1])
})

test_that("each row with no observation date has its own chance of being listed", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  pm <- c(0.2, 0.4, 0.7)
  for (args in list(
    list(primary = "uniform"),
    list(primary = "expgrowth"),
    list(primary = "uniform", entry = "hosp"),
    list(primary = "uniform", last_contact = "contact"),
    list(primary = "uniform", upper = TRUE)
  )) {
    data <- do.call(chain_rows, args)
    fns <- compile_edt_functions(data)
    pars <- stan_dpars(data, c(
      chain_pars, if (args$primary == "expgrowth") list(pgrowth = 0.1)
    ))
    expect_equal(
      row_log_listed(fns, data, pars, pm), log1p(-pm^3),
      tolerance = 1e-12, label = toString(args)
    )
  }
})

test_that("an entry event that must have happened does not change a row", {
  skip_if_no_cmdstan()
  ll <- lapply(list(NULL, "hosp"), function(entry) {
    model <- chain_rows(primary = "uniform", entry = entry)
    fns <- compile_edt_functions(model)
    return(latent_lpmf(fns, model, stan_dpars(model, chain_pars)))
  })
  expect_equal(ll[[1]], ll[[2]], tolerance = 1e-12)
})

test_that("rows with and without an observation date keep their own likelihood", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  for (primary in c("uniform", "curve")) {
    data <- chain_rows(obs_date = "seen", primary = primary)
    expect_identical(data$edt_tobs >= .edt_inf_time, c(TRUE, FALSE, TRUE))
    fns <- compile_edt_functions(data)
    pars <- stan_dpars(data, c(
      chain_pars, if (primary == "curve") list(lroot = 0)
    ))
    lq <- if (primary == "curve") {
      withr::local_seed(1)
      t(toy_lroot(attr(data, "edt_W"), n = 1))
    }
    alone <- vapply(1:3, function(i) {
      return(latent_lpmf(fns, data, pars, lq = lq, at = i))
    }, numeric(1))
    expect_true(all(is.finite(alone)))
    # The tables are built part way through the rows, and again when the
    # parameters change.
    for (at in list(1:3, 3:1, c(2L, 1L, 3L))) {
      expect_equal(
        latent_lpmf(fns, data, pars, lq = lq, at = at), sum(alone),
        tolerance = 1e-12, label = toString(at)
      )
    }
  }
})

test_that("rows with no observation date and a root curve have the exact chance of being listed", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  data <- chain_rows(primary = "curve")
  fns <- compile_edt_functions(data)
  pars <- stan_dpars(data, c(chain_pars, list(lroot = 0)))
  withr::local_seed(1)
  lq <- t(toy_lroot(attr(data, "edt_W"), n = 1))
  lq <- lq - log(sum(exp(lq)))
  expect_equal(
    row_log_listed(fns, data, pars, 0.4, lq = lq), rep(log1p(-0.4^3), 3),
    tolerance = 1e-12
  )
})
