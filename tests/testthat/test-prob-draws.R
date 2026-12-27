# Draws of the error, missingness and pathway probabilities through the
# exported functions, with the values of the parameters set by hand.

quiet_empty <- function(data, formula) {
  return(suppressWarnings(suppressMessages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), empty = TRUE
  ))))
}

# Two delays with `obs_date` after every date, or `Inf` for no censoring.
two_delays <- function(obs_date = Inf) {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- withr::with_seed(1, simulate_epidisttree(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10")
  ))
  return(suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = obs_date, max_delay = 30, primary = "uniform"
  )))
}

local_known_draws <- function(values, ndraws = 3L, .env = parent.frame()) {
  local_mocked_bindings(
    prepare_predictions = function(object, newdata, ...) {
      return(newdata_prep(object, newdata, ndraws, values))
    },
    ndraws = function(x) ndraws,
    .package = "brms", .env = .env
  )
  local_mocked_bindings(
    epidist_draw_index = function(object, ndraws = NULL) toy_index(ndraws),
    .package = "epidist", .env = .env
  )
  return(invisible(NULL))
}

test_that("probability and pathway draws take vars as epidist does", {
  fit <- quiet_empty(
    open_sim(40, 3), brms::bf(mu ~ age, perror ~ grp, ppathdead ~ grp)
  )
  local_known_draws(function(dpar, rows) {
    if (dpar == "perror") {
      return(ifelse(rows$grp == "a", 0.1, 0.2))
    }
    if (dpar == "ppathdead") {
      return(as.numeric(rows$grp != "a"))
    }
    return(default_dpar_values(dpar, rows))
  })
  n_strata <- nrow(unique(fit$data[c("age", "grp")]))
  for (draws in list(epidisttree_prob_draws, epidisttree_pathway_draws)) {
    expect_identical(max(draws(fit)$.row), n_strata)
    by_grp <- draws(fit, vars = "grp")
    expect_identical(nrow(unique(by_grp[c("grp", ".row")])), 2L)
    expect_error(draws(fit, vars = "nothing"), "nothing")
    # Only used without newdata.
    one <- draws(fit, newdata = fit$data[1, ], vars = "grp")
    expect_identical(unique(one$.row), 1L)
  }
  probs <- epidisttree_prob_draws(fit, vars = "grp")
  expect_s3_class(probs, "tbl_df")
  expect_equal(
    probs$perror, ifelse(probs$grp == "a", 0.1, 0.2),
    tolerance = 1e-12
  )
  paths <- epidisttree_pathway_draws(fit, vars = "grp")
  dead <- paths[paths$pathway == "dead", ]
  expect_equal(
    dead$prob, stats::plogis(as.numeric(dead$grp == "b")),
    tolerance = 1e-12
  )
  # The arguments before `vars` keep their places.
  expect_named(
    formals(epidisttree_prob_draws),
    c("object", "newdata", "ndraws", "vars", "...")
  )
})

test_that("a pmiss that is not estimated is left out", {
  skip_on_cran()
  local_known_draws(default_dpar_values)
  names_of <- function(data, ...) {
    return(names(epidisttree_prob_draws(quiet_empty(data, brms::bf(...)))))
  }
  probs <- epidisttree_prob_draws(quiet_empty(two_delays(), brms::bf(mu ~ 1)))
  expect_named(
    probs, c(".row", ".chain", ".iteration", ".draw", "event", "perror")
  )
  expect_true("pmiss" %in% names_of(two_delays(), mu ~ 1, pmiss ~ 1))
  expect_true("pmiss" %in% names_of(two_delays(), mu ~ 1, pmisshosp ~ 1))
  expect_true("pmiss" %in% names_of(two_delays(as.Date("2025-06-01")), mu ~ 1))
  skip_if_not_installed("ggdist")
  expect_no_warning(
    ggplot2::ggplot_build(plot_epidisttree_probs(probs))
  )
})

test_that("a pmiss the user fixes is shown, whatever its value", {
  local_known_draws(default_dpar_values)
  # The model fixes pmiss at 0.5 too when nothing is censored.
  for (value in c(0.3, 0.5)) {
    formula <- brms::bf(mu ~ 1)
    formula$pfix$pmiss <- value
    probs <- epidisttree_prob_draws(quiet_empty(two_delays(), formula))
    expect_identical(unique(probs$pmiss), value)
  }
})
