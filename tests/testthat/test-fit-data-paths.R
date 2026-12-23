# The indices of a row's possible pathways, a bit of `edt_paths` for each.
paths_set <- function(data, i) {
  n_g <- length(attr(data, "structure")$pathways)
  return(which(bitwAnd(data$edt_paths[i], 2L^(seq_len(n_g) - 1L)) > 0L))
}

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
    return(paths_set(fit_data, i))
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

test_that("an open row finds each pathway's own row in the data of a fit", {
  fit <- suppressMessages(epidist::epidist(
    covariate_data(),
    formula = brms::bf(mu ~ 0 + outcome, ppathdead ~ 1),
    family = brms::lognormal(), fn = brms::brm, empty = TRUE
  ))
  fd <- .edt_fit_data(fit)
  open <- which(fd$n > 0 & lengths(lapply(
    seq_len(nrow(fd)), function(i) paths_set(fd, i)
  )) > 1L)
  expect_length(open, 2L)
  for (i in open) {
    own <- vapply(paths_set(fd, i), function(k) {
      at <- which(fd$edt_unit == fd$edt_unit[i] & fd$edt_pathway == k)[1]
      return(as.character(fd$outcome[at]))
    }, character(1))
    # Each possible pathway reads its own covariate, not the row's.
    expect_identical(sort(own), c("died", "lived"))
  }
})

test_that("rows with no pathway covariate are still aggregated", {
  ll <- rbind(open_linelist(), open_linelist())
  ll$pathway <- rep(list("dead", "alive", c("alive", "dead"), NA), 2)
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  )
  tdata <- transform_with(data, brms::bf(mu ~ 1))
  expect_lt(sum(tdata$n > 0), nrow(data))
})
