# A covariate can share its name with a column the draws return. The draws
# keep their own column and a message names the covariate left out.

# A line list with known pathways, whose covariates are named by `covs`.
own_fit <- function(covs, ..., primary = "uniform") {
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
  model_data <- as_epidist_tree_model(
    ll, delays,
    pathway = "path", obs_date = Inf, max_delay = 40,
    primary = primary
  )
  mu <- stats::reformulate(covs, "mu")
  return(suppressWarnings(suppressMessages(epidist::epidist(
    model_data,
    formula = brms::bf(mu, ...), family = brms::lognormal(), empty = TRUE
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

# The value of `draws(x)` and the messages it gives, from one seed.
draw_own <- function(draws, x) {
  withr::local_seed(1)
  got <- evaluate_promise(draws(x))
  return(list(out = got$result, said = got$messages))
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
    expected <- draw_own(draws, plain)
    got <- draw_own(draws, clash)
    expect_length(expected$said, 0)
    expect_length(got$said, 1)
    expect_match(got$said, "pathway.*event")
    expect_identical(names(expected$out)[1:2], c("route", "kind"))
    expect_identical(got$out, expected$out[-(1:2)])
  }
})

test_that("only the covariate that clashes is left out", {
  skip_on_cran()
  local_own_draws()
  fit <- own_fit(c("pathway", "kind"))
  got <- draw_own(epidisttree_date_draws, fit)
  expect_match(got$said, "pathway")
  expect_no_match(got$said, "kind")
  expect_identical(names(got$out)[1:2], c("kind", ".row"))
  rows <- .edt_individual_rows(fit)
  expect_identical(got$out$kind, rows$kind[got$out$.row])
  expect_setequal(got$out$pathway, c("alive", "dead"))
})

test_that("delay draws keep their own columns", {
  skip_on_cran()
  local_own_draws()
  clash <- own_fit(c("pathway", "mean"))
  expected <- draw_own(
    epidisttree_delay_summary_draws, own_fit(c("route", "kind"))
  )$out
  got <- draw_own(epidisttree_delay_summary_draws, clash)
  expect_length(got$said, 1)
  expect_match(got$said, "mean")
  # Delay draws have no `pathway` column of their own, so it is kept.
  expect_no_match(got$said, "pathway")
  expect_identical(names(got$out)[1:2], c("pathway", ".row"))
  expect_identical(got$out$pathway, expected$route)
  same <- setdiff(names(expected), c("route", "kind"))
  expect_identical(
    as.data.frame(got$out[same]), as.data.frame(expected[same])
  )
  # The parameters alone have no mean, so nothing clashes.
  pars <- draw_own(epidisttree_delay_parameter_draws, clash)
  expect_length(pars$said, 0)
  expect_identical(names(pars$out)[1:3], c("pathway", "mean", ".row"))
  fit <- own_fit("delay")
  got <- draw_own(epidisttree_delay_summary_draws, fit)
  expect_match(got$said, "delay")
  expect_setequal(got$out$delay, c("onset to report", "onset to death"))
  expect_false("delay.1" %in% names(got$out))
})

test_that("probability draws keep their own columns", {
  skip_on_cran()
  local_own_draws()
  fit <- own_fit("event")
  got <- draw_own(epidisttree_prob_draws, fit)
  expect_match(got$said, "event")
  expect_named(
    got$out, c(".row", ".chain", ".iteration", ".draw", "event", "perror")
  )
  expect_setequal(got$out$event, c("onset", "report", "death"))
})

test_that("pathway draws keep their own columns", {
  skip_on_cran()
  local_own_draws()
  fit <- own_fit(c("pathway", "kind"), ppathdead ~ 1)
  got <- draw_own(epidisttree_pathway_draws, fit)
  expect_match(got$said, "pathway")
  expect_named(
    got$out,
    c("kind", ".row", ".chain", ".iteration", ".draw", "pathway", "prob")
  )
  sums <- tapply(got$out$prob, paste(got$out$.row, got$out$.draw), sum)
  expect_equal(as.vector(sums), rep(1, length(sums)), tolerance = 1e-12)
})

test_that("root draws keep their own columns", {
  skip_on_cran()
  local_own_draws()
  curve <- function(covs) {
    lroot <- stats::reformulate(c("root_day", covs), "lroot")
    return(own_fit(covs, lroot, primary = "curve"))
  }
  fit <- curve(c("date", "kind"))
  got <- draw_own(epidisttree_root_draws, fit)
  expected <- draw_own(epidisttree_root_draws, curve(c("route", "kind")))
  expect_length(got$said, 1)
  expect_match(got$said, "date")
  expect_no_match(got$said, "kind")
  expect_named(
    got$out, c("kind", ".row", ".chain", ".iteration", ".draw", "date", "prior")
  )
  expect_s3_class(got$out$date, "Date")
  expect_identical(got$out, expected$out[names(got$out)])
})

test_that("the date summary keeps its own columns", {
  draws <- tibble::tibble(
    site = "x", status = "case", .row = 1, .draw = 1:4, id = "a",
    pathway = "all", event = "onset", recorded = as.Date("2025-01-20"),
    date = as.Date("2025-01-01") + c(1, 2, 2, 19),
    error = c(TRUE, TRUE, TRUE, FALSE)
  )
  got <- draw_own(epidisttree_summarise_dates, draws)
  expected <- draw_own(epidisttree_summarise_dates, draws[-2])
  expect_match(got$said, "status")
  expect_length(expected$said, 0)
  expect_identical(got$out, expected$out)
  expect_identical(names(got$out)[1:2], c("site", ".row"))
})
