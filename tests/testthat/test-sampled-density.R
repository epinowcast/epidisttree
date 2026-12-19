skip_if_no_cmdstan()

sampled_delays <- function(shape = c("star", "chain")) {
  shape <- match.arg(shape)
  if (shape == "star") {
    return(with_families(
      epidisttree_delays(
        c("onset", "onset"), c("report", "hosp"),
        name = c("a", "oh")
      ),
      epidisttree_family("lognormal", oh = "gamma")
    ))
  }
  return(with_families(
    epidisttree_delays(
      c("onset", "report"), c("report", "hosp"),
      name = c("a", "rh")
    ),
    epidisttree_family("lognormal", rh = "gamma")
  ))
}

sampled_data <- function(delays, obs_date, max_delay) {
  rows <- data.frame(onset = as.Date("2025-01-03"))
  for (e in setdiff(unique(c(delays$from, delays$to)), "onset")) {
    rows[[e]] <- as.Date(NA)
  }
  return(suppressMessages(as_epidist_tree_sampled_model(
    rows, delays,
    obs_date = obs_date, date_min = as.Date("2025-01-01"),
    max_delay = max_delay, primary = "uniform", quad_nodes = 5L
  )))
}

test_that("the sampled time density integrated over its times is the marginal", { # nolint: line_length_linter.
  toy <- toy_structure()
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- suppressMessages(as_epidist_tree_sampled_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-02"), max_delay = 20L,
    primary = "uniform", quad_nodes = 5L
  ))
  win <- 12L
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)] + 3L
    got <- sampled_integrated(
      data, toy$st, stan_dpars(data, latent_vs_marginal_pars()), dates,
      win, 20L, win + 60L,
      q = 16L
    )
    # Without an observation date the two are the same model. The marginal
    # model is within about 0.01 of exact for a row.
    want <- latent_vs_marginal(
      toy$delays, x$dates, latent_vs_marginal_pars(),
      inf = TRUE
    )$marginal
    expect_equal(got, want, tolerance = 2e-3, label = case)
  }
})

test_that("the sampled time densities of every record add to one", {
  dp <- list(
    mu = 0.3, sigma = 0.5, muoh = 1, shapeoh = 2, perror = 0.1, pmiss = 0.2
  )
  star <- sampled_delays("star")
  data <- sampled_data(star, as.Date("2025-01-04"), 5L)
  total <- sampled_total(
    data, .edt_delay_structure(star), stan_dpars(data, dp),
    win = 4L, D = 5L, tend = 4L, q = 10L
  )
  # The probability of being in the line list given the root time is exact
  # for a root with leaf children, so the records are a distribution.
  expect_equal(total, 1, tolerance = 1e-2)
  chain <- sampled_delays("chain")
  data <- sampled_data(chain, as.Date("2025-01-04"), 5L)
  dp <- list(
    mu = 0.3, sigma = 0.5, murh = 1, shaperh = 2, perror = 0.1, pmiss = 0.2
  )
  total <- sampled_total(
    data, .edt_delay_structure(chain), stan_dpars(data, dp),
    win = 4L, D = 5L, tend = 4L, q = 10L
  )
  # An event below a child of the root that has children is taken as having
  # happened, so the probability is approximate for a chain.
  expect_equal(total, 1, tolerance = 0.15)
})

test_that("the sampled time model stops for what it does not take", {
  delays <- sampled_delays("star")
  rows <- data.frame(
    onset = as.Date("2025-01-03"), report = as.Date("2025-01-05"),
    hosp = as.Date(NA)
  )
  expect_error(
    suppressMessages(as_epidist_tree_sampled_model(
      rows, delays,
      obs_date = as.Date("2025-01-10"), entry = "report", max_delay = 5
    )),
    "entry"
  )
})
