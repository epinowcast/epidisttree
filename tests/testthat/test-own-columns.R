# A covariate can share its name with a column the draws return. The draws
# keep their own column and a message names the covariate left out.

# A line list with known pathways, whose covariates are named by `covs`.
own_fit <- function(covs) {
  ll <- data.frame(onset = as.Date("2025-01-01") + 0:11)
  ll$report <- ll$onset + 2
  ll$death <- ll$onset + 6
  ll$death[1:6] <- NA
  ll$path <- rep(c("alive", "dead"), each = 6)
  ll[covs] <- list(ll$path, rep(c("a", "b"), 6))[seq_along(covs)]
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("alive", "dead"), "dead")
  )
  data <- as_epidist_tree_model(
    ll, delays,
    pathway = "path", obs_date = Inf, max_delay = 40
  )
  mu <- stats::reformulate(covs, "mu")
  return(suppressWarnings(suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu), family = brms::lognormal(), empty = TRUE
  ))))
}

local_own_draws <- function(ndraws = 3L, .env = parent.frame()) {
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

seeded <- function(draws, fit) {
  withr::local_seed(1)
  return(draws(fit))
}

test_that("draws for individuals keep their own columns", {
  skip_on_cran()
  local_own_draws()
  clash <- own_fit(c("pathway", "event"))
  plain <- own_fit(c("route", "kind"))
  all_draws <- list(
    epidisttree_date_draws, epidisttree_projected_draws,
    epidisttree_predicted_draws
  )
  for (draws in all_draws) {
    expect_no_message(expected <- seeded(draws, plain))
    expect_message(out <- seeded(draws, clash), "pathway.*event")
    expect_identical(names(expected)[1:2], c("route", "kind"))
    expect_identical(out, expected[-(1:2)])
  }
})

test_that("only the covariate that clashes is left out", {
  skip_on_cran()
  local_own_draws()
  fit <- own_fit(c("pathway", "kind"))
  suppressMessages(out <- seeded(epidisttree_date_draws, fit))
  expect_identical(names(out)[1:2], c("kind", ".row"))
  rows <- .edt_individual_rows(fit)
  expect_identical(out$kind, rows$kind[out$.row])
  expect_identical(sort(unique(out$pathway)), c("alive", "dead"))
})

test_that("delay draws keep their own columns", {
  skip_on_cran()
  local_own_draws()
  clash <- own_fit(c("pathway", "mean"))
  plain <- own_fit(c("route", "kind"))
  expected <- seeded(epidisttree_delay_summary_draws, plain)
  expect_message(
    out <- seeded(epidisttree_delay_summary_draws, clash), "mean"
  )
  # Delay draws have no `pathway` column of their own, so it is kept.
  expect_identical(names(out)[1:2], c("pathway", ".row"))
  expect_identical(out$pathway, expected$route)
  same <- setdiff(names(expected), c("route", "kind"))
  expect_identical(as.data.frame(out[same]), as.data.frame(expected[same]))
  # The parameters alone have no mean, so nothing clashes.
  expect_no_message(
    pars <- seeded(epidisttree_delay_parameter_draws, clash)
  )
  expect_identical(names(pars)[1:3], c("pathway", "mean", ".row"))
  expect_message(
    out <- seeded(epidisttree_delay_summary_draws, own_fit("delay")),
    "delay"
  )
  expect_identical(
    sort(unique(out$delay)), c("onset to death", "onset to report")
  )
  expect_false("delay.1" %in% names(out))
})

test_that("probability draws keep their own columns", {
  skip_on_cran()
  local_own_draws()
  expect_message(
    out <- seeded(epidisttree_prob_draws, own_fit("event")), "event"
  )
  expect_named(
    out, c(".row", ".chain", ".iteration", ".draw", "event", "perror")
  )
  expect_setequal(out$event, c("onset", "report", "death"))
})

test_that("the date summary keeps its own columns", {
  draws <- data.frame(
    site = "x", status = "case", .row = 1, .draw = 1:4, id = "a",
    pathway = "all", event = "onset", recorded = as.Date("2025-01-20"),
    date = as.Date("2025-01-01") + c(1, 2, 2, 19),
    error = c(TRUE, TRUE, TRUE, FALSE)
  )
  expect_message(out <- epidisttree_summarise_dates(draws), "status")
  expect_no_message(
    expected <- epidisttree_summarise_dates(draws[names(draws) != "status"])
  )
  expect_identical(out, expected)
  expect_identical(names(out)[1:2], c("site", ".row"))
})
