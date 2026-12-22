# The message that counts the recorded delays over their maximum.

over_message <- function(expr) {
  said <- character(0)
  withCallingHandlers(
    suppressWarnings(expr),
    message = function(m) {
      if (inherits(m, "epidisttree_over_max_delay")) {
        said <<- c(said, gsub("\\s+", " ", cli::ansi_strip(conditionMessage(m))))
      }
      invokeRestart("muffleMessage")
    }
  )
  return(said)
}

# Delays from onset to report of the days given.
report_after <- function(days) {
  onset <- as.Date("2025-01-01") + seq_along(days)
  return(data.frame(onset = onset, report = onset + days))
}
onset_report <- epidisttree_delays("onset", "report")

test_that("recorded delays over a given max_delay are counted", {
  # A delay of `max_delay` days is out, and one of a day less is not.
  ll <- report_after(c(2, 9, 10, 25, -4, NA))
  said <- over_message(as_epidist_tree_model(ll, onset_report, max_delay = 10))
  expect_length(said, 1L)
  expect_match(said, "\"onsetreport\": 2 of 5 recorded", fixed = TRUE)
  expect_match(said, "longest 25 days", fixed = TRUE)
  expect_match(said, "`max_delay` 10", fixed = TRUE)
  expect_length(
    over_message(as_epidist_tree_model(ll, onset_report, max_delay = 26)), 0L
  )
})

test_that("recorded delays over the default max_delay are counted", {
  ll <- report_after(c(rep(2:5, 10), 40))
  data <- NULL
  said <- over_message(data <- as_epidist_tree_model(ll, onset_report))
  limit <- attr(data, "max_delay")[["onsetreport"]]
  expect_lt(limit, 40)
  expect_length(said, 1L)
  expect_match(said, "1 of 41 recorded, longest 40 days", fixed = TRUE)
  expect_match(said, paste("`max_delay`", limit), fixed = TRUE)
  expect_length(
    over_message(as_epidist_tree_model(ll[1:40, ], onset_report)), 0L
  )
})

test_that("rows over the maximum are those only a wrong date explains", {
  ll <- report_after(c(2, 9, 10, 25))
  data <- suppressMessages(as_epidist_tree_model(
    ll, onset_report,
    max_delay = 10, primary = "uniform"
  ))
  prep <- mock_prep(data, list(mu = 1.5, sigma = 1, perror = 0, pmiss = 0.2))
  ll <- vapply(1:4, function(i) prep$family$log_lik(i, prep), numeric(1))
  expect_identical(is.finite(ll), c(TRUE, TRUE, FALSE, FALSE))
})

test_that("each delay over its maximum has its own count", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- report_after(c(2, 12, 30))
  ll$hosp <- ll$onset + c(20, 3, 4)
  said <- over_message(as_epidist_tree_model(
    ll, delays,
    max_delay = c(onsetreport = 10, onsethosp = 15)
  ))
  expect_length(said, 1L)
  expect_match(said, "\"onsetreport\": 2 of 3 recorded", fixed = TRUE)
  expect_match(said, "\"onsethosp\": 1 of 3 recorded", fixed = TRUE)
  # A delay with none over is not listed.
  said <- over_message(as_epidist_tree_model(
    ll, delays,
    max_delay = c(onsetreport = 10, onsethosp = 30)
  ))
  expect_no_match(said, "onsethosp")
})

test_that("a range counts only if its shortest delay is over", {
  # Reports of 8 to 12, 10 to 12 and 14 to 20 days after onset.
  ll <- report_after(c(8, 10, 14))
  ll$last <- ll$onset + c(12, 12, 20)
  count <- function(...) {
    return(over_message(as_epidist_tree_model(
      ll, onset_report,
      max_delay = 10, obs_date = as.Date("2025-03-01"), ...
    )))
  }
  expect_match(count(upper = c(report = "last")), "2 of 3 recorded, longest 14")
  # A range of the first date shortens the delay from its last day.
  ll$onset_last <- ll$onset + 3
  expect_match(
    count(upper = c(report = "last", onset = "onset_last")),
    "1 of 3 recorded, longest 11"
  )
})

test_that("a last contact date does not change the count", {
  ll <- report_after(c(2, 12, 30))
  ll$contact <- ll$report + 1
  said <- over_message(as_epidist_tree_model(
    ll, onset_report,
    max_delay = 10, obs_date = as.Date("2025-03-01"), last_contact = "contact"
  ))
  expect_match(said, "2 of 3 recorded, longest 30 days")
})

test_that("a row counts only if the delay is in each of its pathways", {
  delays <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("hosp", "death", "death"),
    pathway = list("ward", "home", "ward"), name = c("oh", "od", "hd")
  )
  onset <- as.Date("2025-01-01") + 1:3
  ll <- data.frame(
    onset = onset, hosp = as.Date(NA), death = onset + 20,
    pathway = c("home", NA, "ward")
  )
  said <- over_message(as_epidist_tree_model(
    ll, delays,
    pathway = "pathway", max_delay = c(oh = 30, od = 10, hd = 30),
    obs_date = as.Date("2025-03-01")
  ))
  expect_match(said, "\"od\": 1 of 1 recorded", fixed = TRUE)
})

test_that("the latent model counts delays longer than its maximum", {
  # It cuts the time between two events, so dates `max_delay` days apart can
  # both be right.
  ll <- report_after(c(2, 10, 11, 25))
  said <- over_message(as_epidist_tree_latent_model(
    ll, onset_report,
    max_delay = 10
  ))
  expect_length(said, 1L)
  expect_match(said, "2 of 4 recorded, longest 25 days")
  expect_length(over_message(as_epidist_tree_latent_model(
    ll[1:2, ], onset_report,
    max_delay = 10
  )), 0L)
})
