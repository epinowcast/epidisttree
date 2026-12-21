fit_paths_data <- function() {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  return(as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  ))
}

test_that("the data of a fit keep each open row's possible pathways", {
  data <- fit_paths_data()
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, ppathdead ~ 1), family = brms::lognormal(),
    fn = brms::brm, empty = TRUE
  ))
  fit_data <- .edt_fit_data(fit)
  expect_true("edt_paths" %in% names(fit_data))
  expect_setequal(fit_data$edt_paths, data$edt_paths)
  sets <- lapply(seq_len(nrow(fit_data)), function(i) {
    return(.edt_paths_set(fit_data, i))
  })
  # The two open rows have both pathways.
  expect_identical(sum(lengths(sets) > 1L), 2L)
})

test_that("the data of a fit with a pathway covariate keep each unit", {
  data <- covariate_data()
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 0 + outcome, ppathdead ~ 1),
    family = brms::lognormal(), fn = brms::brm, empty = TRUE
  ))
  fit_data <- .edt_fit_data(fit)
  expect_true("edt_unit" %in% names(fit_data))
  # Each individual has a row for each pathway of the fit.
  expect_true(.edt_has_pathway_rows(fit_data))
  expect_identical(nrow(fit_data), 8L)
})
