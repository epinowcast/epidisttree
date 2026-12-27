# The strata columns of draws for individuals, through the exported functions
# with the values of the parameters set by hand.

local_date_draws <- function(ndraws = 4L, .env = parent.frame()) {
  local_mocked_bindings(
    prepare_predictions = function(object, newdata, ...) {
      return(newdata_prep(object, newdata, ndraws))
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

strata_fit <- function(formula) {
  return(suppressWarnings(suppressMessages(epidist::epidist(
    open_sim(30, 3),
    formula = formula, family = brms::lognormal(), empty = TRUE
  ))))
}

individual_draws <- list(
  epidisttree_date_draws, epidisttree_projected_draws,
  epidisttree_predicted_draws
)

test_that("date and projected draws have the strata of each individual", {
  withr::local_seed(1)
  skip_on_cran()
  fit <- strata_fit(brms::bf(mu ~ age, perror ~ grp))
  local_date_draws()
  rows <- .edt_individual_rows(fit)
  for (draws in individual_draws[1:2]) {
    out <- draws(fit)
    expect_identical(names(out)[1:3], c("age", "grp", ".row"))
    expect_identical(out$age, rows$age[out$.row])
    expect_identical(out$grp, rows$grp[out$.row])
  }
})

test_that("a covariate that follows the pathway is not a strata column", {
  withr::local_seed(1)
  fit <- strata_fit(brms::bf(mu ~ outcome + grp))
  local_date_draws()
  for (draws in individual_draws) {
    out <- draws(fit)
    expect_identical(names(out)[1:2], c("grp", ".row"))
    expect_false("outcome" %in% names(out))
  }
})

test_that("draws have no strata columns without covariates", {
  withr::local_seed(1)
  fit <- strata_fit(brms::bf(mu ~ 1))
  local_date_draws()
  for (draws in individual_draws) {
    expect_identical(names(draws(fit))[1], ".row")
  }
})

test_that("the date summary and plot keep the strata of each person", {
  fit <- strata_fit(brms::bf(mu ~ age, perror ~ grp))
  local_date_draws()
  withr::local_seed(1)
  draws <- epidisttree_date_draws(fit)
  dates <- epidisttree_summarise_dates(draws)
  expect_identical(nrow(dates), nrow(unique(draws[c(".row", "event")])))
  expect_false(anyDuplicated(dates[c(".row", "event")]) > 0)
  expect_identical(names(dates)[1:3], c("age", "grp", ".row"))
  rows <- .edt_individual_rows(fit)
  expect_identical(dates$age, rows$age[dates$.row])
  expect_identical(dates$grp, rows$grp[dates$.row])
  # The strata change nothing else.
  bare <- epidisttree_summarise_dates(draws[setdiff(
    names(draws), c("age", "grp")
  )])
  expect_identical(dates[names(bare)], bare)
  # A person drawn with several events has one row per event in the plot.
  p <- plot_epidisttree_dates(draws, ids = 1:3)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_false(anyDuplicated(p$data[c("id", "event")]) > 0)
})
