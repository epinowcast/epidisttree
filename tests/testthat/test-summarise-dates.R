# One row per person and event from draws of the true dates.

day0 <- as.Date("2025-01-01")

# Draws of one person's event, one for each element of `date`.
event_draws <- function(date, error, recorded = as.Date(NA), row = 1L,
                        event = "onset", pathway = "all") {
  return(data.frame(
    .row = row, .chain = 1L, .iteration = seq_along(date),
    .draw = seq_along(date), id = paste0("p", row), pathway = pathway,
    event = event, recorded = recorded, date = date, error = error,
    stringsAsFactors = FALSE
  ))
}

test_that("a recorded date is summarised over every draw", {
  draws <- event_draws(
    day0 + c(1:9, 19), rep(c(TRUE, FALSE), c(9, 1)),
    recorded = day0 + 30
  )
  out <- epidisttree_summarise_dates(draws, obs_date = day0 + 40)
  expect_s3_class(out, "tbl_df")
  expect_named(out, c(
    ".row", "id", "pathway", "event", "recorded", "p_error", "p_happened",
    "median", "mean", "q2.5", "q97.5", "status"
  ))
  expect_identical(nrow(out), 1L)
  expect_identical(out$recorded, day0 + 30)
  expect_equal(out$p_error, 0.9)
  expect_identical(out$p_happened, 1)
  # The median and quantiles are dates in the draws. The mean is not rounded.
  expect_identical(out$median, day0 + 5)
  expect_identical(out$q2.5, day0 + 1)
  expect_identical(out$q97.5, day0 + 19)
  expect_s3_class(out$mean, "Date")
  expect_equal(as.numeric(out$mean - day0), 6.4)
})

test_that("an unrecorded event uses the draws where it has happened", {
  # It happens by day 10 in five draws, later in three and never in two.
  draws <- event_draws(day0 + c(1:5, 20, 21, 22, NA, NA), NA)
  out <- epidisttree_summarise_dates(draws, obs_date = day0 + 10)
  expect_identical(out$p_error, NA_real_)
  expect_equal(out$p_happened, 0.5)
  expect_identical(out$median, day0 + 3)
  expect_identical(out$mean, day0 + 3)
  expect_identical(out$q97.5, day0 + 5)

  # Without an observation date it is the chance that it ever happens.
  out <- epidisttree_summarise_dates(draws)
  expect_equal(out$p_happened, 0.8)
  expect_identical(out$median, day0 + 4)
  expect_identical(out$q97.5, day0 + 22)
  expect_identical(epidisttree_summarise_dates(draws, obs_date = Inf), out)

  # It has no dates when it has happened in no draw.
  out <- epidisttree_summarise_dates(draws, obs_date = day0)
  expect_identical(out$p_happened, 0)
  dates <- unlist(out[c("median", "mean", "q2.5", "q97.5")])
  expect_true(all(is.na(dates)))
  expect_s3_class(out$median, "Date")
})

test_that("a person whose pathway is unknown has no pathway", {
  pathway <- rep(c("died", "recovered"), c(6, 4))
  # As in epidisttree_date_draws(), a draw has only its pathway's events.
  draws <- rbind(
    event_draws(rep(day0, 10), FALSE, recorded = day0, pathway = pathway),
    event_draws(day0 + 4:9, NA, event = "death", pathway = "died"),
    event_draws(day0 + 7:10, NA, event = "recovery", pathway = "recovered")
  )
  draws$.draw[draws$event == "recovery"] <- 7:10
  known <- event_draws(rep(day0, 10), FALSE, day0, row = 2L, pathway = "died")
  out <- epidisttree_summarise_dates(rbind(draws, known), obs_date = day0 + 8)
  expect_identical(out$event, c("onset", "death", "recovery", "onset"))
  expect_identical(out$pathway, c(NA, NA, NA, "died"))
  # The probabilities are over all ten draws.
  expect_equal(out$p_happened, c(1, 0.5, 0.2, 1))
  expect_identical(out$median[2:3], day0 + c(6, 7))
})

test_that("the observation date can differ between people", {
  draws <- rbind(
    event_draws(day0 + 1:10, NA), event_draws(day0 + 1:10, NA, row = 2L)
  )
  draws$seen <- rep(day0 + c(4, 8), each = 10)
  out <- epidisttree_summarise_dates(draws, obs_date = "seen")
  expect_equal(out$p_happened, c(0.4, 0.8))
  expect_error(
    epidisttree_summarise_dates(draws, obs_date = "absent"), "absent"
  )
})

test_that("quantiles follow `probs` and are named as posterior names them", {
  skip_if_not_installed("posterior")
  draws <- event_draws(day0 + 1:40, NA)
  probs <- c(0.05, 0.125, 0.5, 0.975)
  out <- epidisttree_summarise_dates(draws, probs = probs)
  quantiles <- posterior::quantile2(1:40, probs = probs)
  expect_identical(names(out)[10:13], names(quantiles))
  expect_identical(out$q12.5, day0 + 5)
  expect_error(epidisttree_summarise_dates(draws, probs = 2), "probs")
})

test_that("columns with one value for each person are carried through first", {
  skip_if_not_installed("dplyr")
  draws <- rbind(
    event_draws(day0 + 1:4, NA), event_draws(day0 + 1:4, NA, row = 2L)
  )
  draws <- cbind(site = rep(c("a", NA), each = 4), draws)
  draws$lag <- as.numeric(draws$date - day0)
  out <- epidisttree_summarise_dates(dplyr::group_by(draws, id))
  expect_identical(names(out)[1:3], c("site", ".row", "id"))
  expect_identical(out$site, c("a", NA))
  expect_false("lag" %in% names(out))
  expect_false(dplyr::is_grouped_df(out))
})

test_that("draws can be filtered first, and need the columns of draws", {
  draws <- event_draws(day0 + 1:4, NA)
  none <- epidisttree_summarise_dates(draws[0, ])
  expect_identical(nrow(none), 0L)
  expect_named(none, names(epidisttree_summarise_dates(draws)))
  expect_error(
    epidisttree_summarise_dates(draws[c("id", "date")]), "must include"
  )
})

test_that("`thresholds` set the status, and a value at one reaches it", {
  # The recorded date is wrong in 5 of 10 draws.
  draws <- event_draws(day0 + 1:10, rep(c(TRUE, FALSE), 5), recorded = day0)
  status <- function(...) {
    out <- epidisttree_summarise_dates(draws, ...)
    expect_identical(out$p_error, 0.5)
    return(out$status)
  }
  expect_identical(status(), "Likely error")
  expect_identical(status(thresholds = c(0.05, 0.51, 0.95)), "Possible error")
  expect_identical(status(thresholds = c(0.5, 0.6, 0.95)), "Possible error")
  expect_identical(status(thresholds = c(0.51, 0.6, 0.95)), "Correct")
  expect_identical(
    status(thresholds = c(0.05, 0.1, 0.5)), "Highly likely error"
  )
  expect_error(status(thresholds = 0.5), "thresholds")
  expect_error(status(thresholds = c(0.9, 0.5, 0.95)), "thresholds")
})

test_that("an unrecorded event is imputed or not yet happened", {
  draws <- event_draws(day0 + 1:10, NA)
  status <- function(obs_date) {
    return(epidisttree_summarise_dates(draws, obs_date = obs_date)$status)
  }
  expect_identical(status(day0 + 5), "Imputed missing")
  expect_identical(status(day0 + 4), "Not yet happened")
})
