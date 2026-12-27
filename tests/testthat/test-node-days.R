# The nodes of an event's day share the delay's exact probability of that day.

# Delays with much of their density near 0, where the nodes alone are least
# accurate, and an ordinary one. Each has its R parameters, those of
# primarycensored, and its distribution function.
near_zero_delays <- list(
  steep = list(
    family = "gamma", dpars = list(6, 0.5), params = c(0.5, 0.5 / 6),
    cdf = function(x) stats::pgamma(pmax(x, 0), 0.5, 0.5 / 6)
  ),
  weibull = list(
    family = "weibull", dpars = list(4, 0.7),
    params = c(0.7, 4 / gamma(1 + 1 / 0.7)),
    cdf = function(x) stats::pweibull(pmax(x, 0), 0.7, 4 / gamma(1 + 1 / 0.7))
  ),
  ordinary = list(
    family = "lognormal", dpars = list(1.3, 0.5), params = c(1.3, 0.5),
    cdf = function(x) stats::plnorm(pmax(x, 0), 1.3, 0.5)
  )
)

# The probability of each day from a parent at the time `from` in its day, or
# at any time in it if `from` is negative, within `days` days.
day_probs <- function(delay, from, days) {
  lags <- seq_len(days) - 1L
  if (from < 0) {
    times <- latent_gauss(400)
  } else {
    times <- list(x = from, w = 1)
  }
  out <- vapply(lags, function(lag) {
    return(sum(times$w * (
      delay$cdf(lag + 1 - times$x) - delay$cdf(lag - times$x)
    )))
  }, numeric(1))
  return(out / sum(out))
}

test_that("child nodes add up to the exact probability of each day in R", {
  nodes <- .edt_node_weights(5L)
  for (name in names(near_zero_delays)) {
    delay <- near_zero_delays[[name]]
    for (parent in c(FALSE, TRUE)) {
      kern <- .edt_qkernel(
        delay$family, delay$dpars, 30L, nodes, parent, TRUE
      )
      for (i in seq_len(dim(kern)[3])) {
        expect_equal(
          rowSums(kern[1, , i, ]),
          day_probs(delay, if (parent) nodes$u[i] else -1, 30L),
          tolerance = if (parent) 1e-10 else 1e-5,
          label = paste(name, "parent", parent, i)
        )
      }
    }
  }
})

test_that("an unrecorded event has the exact daily probabilities in Stan", {
  skip_if_no_cmdstan()
  day <- as.Date("2025-01-10")
  # `b` and `c` are not recorded, and share the times of their days.
  data <- suppressWarnings(suppressMessages(as_epidist_tree_model(
    data.frame(a = day, b = as.Date(NA), c = as.Date(NA), d = day + 1:3),
    with_families(
      epidisttree_delays(c("a", "b", "c"), c("b", "c", "d")),
      stats::Gamma(link = "log")
    ),
    obs_date = day + 40, date_min = day - 2, max_delay = 30,
    primary = "uniform", quad_nodes = 5
  )))
  dpars <- .edt_dpar_spec(data)$dpars
  pars <- list(perror = 0.01, pmiss = 0.1)
  pars[grep("^mu", dpars, value = TRUE)] <- 4
  pars[grep("^shape", dpars, value = TRUE)] <- 0.5
  fns <- compile_edt_functions(data)
  prep <- mock_prep(data, pars)
  in_r <- vapply(1:3, function(i) {
    paths <- .edt_node_pathways(.edt_prep_row(i, prep), prep)
    return(.edt_upward(paths$rows[[paths$set]])$loglik)
  }, numeric(1))
  stan <- do.call(fns$tree_lpmf, edt_lpmf_args(data, pars))
  expect_equal(stan, sum(in_r), tolerance = 1e-7)
})

test_that("the Stan nodes share out each day as the R ones do", {
  skip_if_no_cmdstan()
  fns <- compile_edt_functions(as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  ))
  nodes <- .edt_node_weights(5L)
  for (name in names(near_zero_delays)) {
    delay <- near_zero_delays[[name]]
    id <- primarycensored::pcd_stan_dist_id(delay$family)
    want <- .edt_qkernel(delay$family, delay$dpars, 30L, nodes, TRUE, TRUE)
    for (i in 1:5) {
      got <- stan_node_kernel(
        fns, 30L, id, delay$params, nodes$u[i], nodes, 1L
      )
      expect_equal(
        got, unname(want[1, , i, ]),
        tolerance = 1e-7, label = paste(name, i)
      )
    }
  }
  # Noise below 0 is dropped, and a day with no probability stays at 0.
  expect_equal(
    unname(fns$epidisttree_share_days(
      rbind(c(3, 1), c(2, -1), c(0, 0)), c(0.8, 0.2, 0)
    )),
    rbind(c(0.6, 0.2), c(0.2, 0), c(0, 0)),
    tolerance = 1e-12
  )
})

test_that("two unrecorded events in a row have the exact density", {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  day <- as.Date("2025-01-10")
  none <- as.Date(NA)
  gaps <- c(1, 2, 6)
  data <- suppressWarnings(suppressMessages(as_epidist_tree_model(
    data.frame(a = day, b = none, c = none, d = day + gaps),
    with_families(
      epidisttree_delays(c("a", "b", "c"), c("b", "c", "d")),
      stats::Gamma(link = "log")
    ),
    obs_date = Inf, date_min = day, max_delay = 40, primary = "uniform",
    quad_nodes = 5
  )))
  data <- free_dpars(data, c("pmiss", "perror"))
  dpars <- .edt_dpar_spec(data)$dpars
  pars <- list(perror = 0, pmiss = 0.2)
  pars[grep("^mu", dpars, value = TRUE)] <- 1.5
  pars[grep("^shape", dpars, value = TRUE)] <- 0.5
  # Gamma delays with the same rate add up to a gamma delay.
  between <- primarycensored::dprimarycensored(
    gaps, stats::pgamma,
    shape = 1.5, rate = 0.5 / 1.5
  )
  expect_equal(
    marginal_row_ll(data, pars),
    log(between) + 2 * log(0.2 * 0.8) - log1p(-0.2^4),
    tolerance = 5e-3
  )
})
