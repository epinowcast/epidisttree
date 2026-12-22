# The latent likelihood of a set of rows is the sum over its rows, whatever
# the rows share. The probability of being in the line list is stored and
# read by later rows, so a row that reads the wrong one shows here.

one_delay_pars <- list(mu = 1, sigma = 0.5, perror = 0.1, pmiss = 0.2)

# Four individuals with one delay. The second has no report date and the third
# no onset date. `max_delay` is past any likely delay in these tests, as the
# latent model limits the delay and the marginal model the difference in days.
one_delay_data <- function(f, primary = "uniform") {
  d0 <- as.Date("2025-01-10")
  return(suppressMessages(f(
    data.frame(
      onset = d0 + c(0, 1, NA, 2), report = d0 + c(3, NA, 4, 4)
    ),
    with_families(
      epidisttree_delays("onset", "report"), epidisttree_family("lognormal")
    ),
    obs_date = d0 + 5, date_min = d0 - 4, max_delay = 30, primary = primary
  )))
}

# Individuals who recover or die, one delay after onset, with the outcome of
# the last two not known.
two_pathway_data <- function(f) {
  d0 <- as.Date("2025-01-10")
  rows <- data.frame(
    onset = d0 + c(0, 1, 2, 0), recovery = d0 + c(3, NA, NA, NA),
    death = d0 + c(NA, 5, NA, NA)
  )
  rows$pathway <- list(
    "alive", "dead", c("alive", "dead"), c("alive", "dead")
  )
  return(suppressMessages(f(
    rows,
    with_families(
      epidisttree_delays(
        c("onset", "onset"), c("recovery", "death"),
        pathway = list("alive", "dead"), name = c("recovery", "death")
      ),
      epidisttree_family("lognormal")
    ),
    pathway = "pathway", obs_date = d0 + 6, date_min = d0 - 2, max_delay = 30,
    primary = "uniform"
  )))
}

test_that("rows on different root curves keep their own likelihood", {
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  linelist <- data.frame(
    onset = d0 + c(0, 0, 2, 2), report = d0 + c(3, 3, 4, 4),
    site = c("a", "b", "b", "a"), stringsAsFactors = FALSE
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    linelist, epidisttree_delays("onset", "report"),
    obs_date = d0 + 5, date_min = d0 - 4, max_delay = 8, primary = "curve"
  ))
  # Curves that differ only after the first day of the window. The rows of
  # individuals are on that day, so their parameters are the same.
  formula <- brms::bf(mu ~ 1, lroot ~ root_day:site)
  sdata <- suppressMessages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), fn = brms::make_standata
  ))
  expect_length(unique(rows(unname(sdata$X_lroot[1:4, ]))), 1L)
  tdata <- transform_with(data, formula)
  expect_identical(tdata$edt_curve[1:4], c(1L, 2L, 2L, 1L))

  tdata <- tdata[1:4, ]
  tdata$n <- c(1, 3, 2, 1)
  fns <- compile_edt_functions(tdata)
  pars <- stan_dpars(tdata, list(
    mu = 1, sigma = 0.5, perror = 0.1, pmiss = 0.2, lroot = 0
  ))
  withr::local_seed(1)
  lq <- t(toy_lroot(attr(tdata, "edt_W"), n = 2))
  lpmf <- function(at) {
    return(latent_lpmf(fns, tdata, pars, lq = lq, at = at))
  }
  alone <- vapply(1:4, lpmf, numeric(1))
  expect_true(all(is.finite(alone)))
  expect_equal(lpmf(1:4), sum(alone), tolerance = 1e-12)
  expect_equal(lpmf(4:1), sum(alone), tolerance = 1e-12)
})

test_that("rows with no root curve keep their own likelihood", {
  skip_if_no_cmdstan()
  data <- one_delay_data(as_epidist_tree_latent_model)
  expect_identical(unique(data$edt_curve), 1L)
  # The second and third rows are observed for two days longer.
  for (col in c("edt_tobs", "edt_tcens", "edt_win", "edt_ewin")) {
    data[[col]] <- data[[col]] + c(0L, 2L, 2L, 0L)
  }
  data$n <- c(1, 3, 2, 1)
  fns <- compile_edt_functions(data)
  pars <- stan_dpars(data, one_delay_pars)
  lpmf <- function(at) {
    return(latent_lpmf(fns, data, pars, at = at))
  }
  alone <- vapply(1:4, lpmf, numeric(1))
  expect_true(all(is.finite(alone)))
  expect_equal(lpmf(1:4), sum(alone), tolerance = 1e-12)
  expect_equal(lpmf(4:1), sum(alone), tolerance = 1e-12)
  # A row counts once for each of its individuals.
  once <- data
  once$n <- 1
  single <- vapply(1:4, function(i) {
    return(latent_lpmf(fns, once, pars, at = i))
  }, numeric(1))
  expect_equal(alone, data$n * single, tolerance = 1e-12)
})

# With one delay in each pathway, no two delays share an event, so the model
# with the times summed out is exact.
test_that("the latent lpmf integrated over its times is the marginal", {
  skip_if_no_cmdstan()
  dp <- c(one_delay_pars, list(pgrowth = 0.15, perrorreport = 0.8))
  make <- function(f) {
    return(free_dpars(
      one_delay_data(f, primary = "expgrowth"), "perrorreport"
    ))
  }
  latent <- make(as_epidist_tree_latent_model)
  fns <- compile_edt_functions(latent)
  got <- latent_lpmf_integrated(fns, latent, stan_dpars(latent, dp))
  want <- marginal_row_ll(make(as_epidist_tree_model), dp)
  expect_equal(got, want, tolerance = 1e-3)
})

test_that("the latent lpmf of an open row is the marginal mixture", {
  skip_if_no_cmdstan()
  dp <- list(
    mu = 1, sigma = 0.5, mudeath = 1.4, sigmadeath = 0.4, perror = 0.1,
    pmiss = 0.2, ppathdead = 0.7
  )
  latent <- two_pathway_data(as_epidist_tree_latent_model)
  expect_gt(max(lengths(possible(latent))), 1L)
  fns <- compile_edt_functions(latent)
  got <- latent_lpmf_integrated(fns, latent, stan_dpars(latent, dp))
  want <- marginal_row_ll(two_pathway_data(as_epidist_tree_model), dp)
  expect_equal(got, want, tolerance = 1e-3)
})

test_that("the latent lpmf with an entry event, last contact and range is the marginal", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  make <- function(f) {
    return(suppressMessages(f(
      data.frame(
        onset = d0 + c(0, NA, 0), onset_upr = d0 + c(2, NA, 1),
        report = d0 + c(4, 3, 3), contact = d0 + c(5, 4, 3)
      ),
      with_families(
        epidisttree_delays("onset", "report"), epidisttree_family("lognormal")
      ),
      obs_date = d0 + 7, date_min = d0 - 2, max_delay = 30,
      primary = "uniform", entry = "report", last_contact = "contact"
    )))
  }
  latent <- make(as_epidist_tree_latent_model)
  expect_true(all(latent$edt_tcens < latent$edt_tobs))
  expect_true(any(latent$edt_u1 > latent$edt_d1))
  fns <- compile_edt_functions(latent)
  got <- latent_lpmf_integrated(fns, latent, stan_dpars(latent, one_delay_pars))
  want <- marginal_row_ll(make(as_epidist_tree_model), one_delay_pars)
  expect_equal(got, want, tolerance = 1e-3)
})
