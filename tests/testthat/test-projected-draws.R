proj_draws <- function(data, dpars, obs_date) {
  n <- length(dpars[[1]])
  prep <- mock_prep(data, dpars)
  idx <- toy_index(n)
  date_min <- attr(data, "date_min")
  return(tibble::as_tibble(.edt_date_rows(prep, data, function(s) {
    return(.edt_row_projection(s, idx, obs_date, date_min))
  })))
}

proj_data <- function(obs_date = as.Date("2025-01-07")) {
  return(as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = obs_date, primary = "uniform"
  ))
}

test_that("projected draws keep recorded dates and add later ones", {
  data <- proj_data()
  withr::local_seed(1)
  out <- proj_draws(data, toy_dpars(n = 300), as.Date("2025-01-25"))
  expect_named(out, c(
    ".row", ".chain", ".iteration", ".draw", "id", "pathway", "event",
    "recorded", "date", "projected", "new"
  ))
  kept <- out[!is.na(out$recorded), ]
  expect_identical(kept$projected, kept$recorded)
  expect_false(any(kept$new))
  new <- out[out$new, ]
  expect_gt(nrow(new), 0L)
  expect_true(all(is.na(new$recorded)))
  expect_lte(max(out$projected, na.rm = TRUE), as.Date("2025-01-25"))
})

test_that("nothing is added at the current observation date", {
  data <- proj_data()
  withr::local_seed(2)
  out <- proj_draws(data, toy_dpars(n = 50), as.Date("2025-01-07"))
  expect_false(any(out$new))
})

test_that("unrecorded events that happened already stay unrecorded", {
  data <- proj_data()
  withr::local_seed(3)
  out <- proj_draws(data, toy_dpars(n = 200), Inf)
  past <- out[is.na(out$recorded) & out$date <= as.Date("2025-01-07"), ]
  expect_true(all(is.na(past$projected)))
})

test_that("newly recorded events follow 1 - pmiss and perror", {
  data <- proj_data()
  dp <- toy_dpars(n = 4000)
  dp$pmiss <- rep(0.4, 4000)
  dp$perror <- rep(0, 4000)
  withr::local_seed(4)
  out <- proj_draws(data, dp, Inf)
  later <- out[
    is.na(out$recorded) & !is.na(out$date) &
      out$date > as.Date("2025-01-07"),
  ]
  expect_equal(mean(later$new), 0.6, tolerance = 0.03)
  dp$pmiss <- rep(0, 4000)
  dp$perror <- rep(0.5, 4000)
  out <- proj_draws(data, dp, Inf)
  later <- out[
    is.na(out$recorded) & !is.na(out$date) &
      out$date > as.Date("2025-01-07"),
  ]
  added <- later[later$new, ]
  # A wrong date can fall on the true date by chance.
  expect_gt(mean(added$projected != added$date), 0.42)
  expect_lt(mean(added$projected != added$date), 0.5)
})

test_that("projected counts cover the fully reported line list", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  events <- c("onset", "report", "hosp")
  cut <- as.Date("2025-02-10")
  final <- as.Date("2025-03-20")
  withr::local_seed(5)
  sim <- simulate_epidisttree(
    1500, delays,
    dpars = list(
      onsetreport = list(mu = 1, sigma = 0.5),
      onsethosp = list(mu = 1.5, sigma = 0.5)
    ),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0.2, perror = 0, obs_date = final, pgrowth = 0.02
  )
  # The line list at the cut holds the recorded dates of events that had
  # happened by then.
  early <- sim$observed
  for (e in events) {
    gone <- is.na(early[[e]]) | sim$true[[e]] > cut | early[[e]] > cut
    early[[e]][gone] <- NA
  }
  early <- early[rowSums(!is.na(early[events])) > 0, ]
  data <- suppressMessages(as_epidist_tree_model(
    early, delays,
    obs_date = cut, id = "id", max_delay = 30L, primary = "uniform"
  ))
  nd <- 200
  dp <- list(
    mu = rep(1, nd), sigma = rep(0.5, nd),
    muonsethosp = rep(1.5, nd), sigmaonsethosp = rep(0.5, nd),
    perror = rep(0, nd), pmiss = rep(0.2, nd)
  )
  out <- proj_draws(data, dp, final)
  counts <- out |>
    dplyr::filter(!is.na(projected)) |>
    dplyr::count(.draw, event)
  truth <- sim$observed[sim$observed$id %in% early$id, events] |>
    lapply(function(x) {
      return(sum(!is.na(x)))
    })
  for (e in events) {
    n_e <- counts$n[counts$event == e]
    expect_equal(mean(n_e), truth[[e]], tolerance = 0.03)
    qs <- stats::quantile(n_e, c(0.005, 0.995))
    expect_gte(truth[[e]], qs[[1]])
    expect_lte(truth[[e]], qs[[2]])
  }
})

test_that("events after the last contact date can be projected", {
  linelist <- toy_linelist()
  linelist$contact <- as.Date(c("2025-01-03", "2025-01-04", "2025-01-04"))
  data <- suppressMessages(as_epidist_tree_model(
    linelist, toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-07"),
    last_contact = "contact", primary = "uniform"
  ))
  withr::local_seed(6)
  out <- proj_draws(data, toy_dpars(n = 300), as.Date("2025-01-07"))
  added <- out[out$new, ]
  expect_gt(nrow(added), 0L)
  expect_true(all(is.na(added$recorded)))
  expect_lte(max(added$projected), as.Date("2025-01-07"))
})
