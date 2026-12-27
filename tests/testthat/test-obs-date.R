# Every function that takes `obs_date` reads it in the same way.

obs_day <- as.Date("2025-02-01")

obs_line_list <- function() {
  return(data.frame(
    onset = obs_day - c(20, 15, 10), report = obs_day - c(18, NA, 7),
    seen = obs_day + c(0, 5, 9), text = c("a", "b", "c"),
    gap = obs_day + c(0, NA, 9), stringsAsFactors = FALSE
  ))
}

obs_model <- function(obs_date) {
  return(suppressMessages(as_epidist_tree_model(
    obs_line_list(), epidisttree_delays("onset", "report"),
    obs_date = obs_date, max_delay = 30, primary = "uniform"
  )))
}

# Draws of the true dates of the same people, all alike.
obs_draws <- function() {
  ll <- obs_line_list()
  one <- data.frame(
    .row = rep(1:3, 2), id = rep(1:3, 2), pathway = "all",
    event = rep(c("onset", "report"), each = 3),
    recorded = c(ll$onset, ll$report), ll[c("seen", "text", "gap")],
    stringsAsFactors = FALSE
  )
  one$date <- c(ll$onset, obs_day + c(-18, 7, -7))
  one$error <- c(FALSE, FALSE, FALSE, FALSE, NA, FALSE)
  out <- one[rep(1:6, each = 4), ]
  out$.draw <- rep(1:4, 6)
  return(out)
}

obs_simulate <- function(obs_date) {
  return(simulate_epidisttree(
    5, epidisttree_delays("onset", "report"),
    mean = 3, sd = 2, start = obs_day - 30, end = obs_day,
    obs_date = obs_date
  ))
}

test_that("a value that is no date is refused by name, saying what is taken", {
  takes_column <- list(
    obs_model,
    function(x) epidisttree_summarise_dates(obs_draws(), obs_date = x),
    function(x) plot_epidisttree_dates(obs_draws(), ids = 1:3, obs_date = x),
    function(x) plot_epidisttree_events(obs_model(NULL), obs_date = x)
  )
  takes_date <- list(
    obs_simulate,
    function(x) epidisttree_projected_draws(NULL, obs_date = x)
  )
  bad <- list(
    "absent", obs_day + 0:1, as.Date(NA), NA, TRUE, -Inf, character(0),
    list(1)
  )
  for (x in bad) {
    for (f in takes_column) {
      expect_error(
        f(x), "obs_date.*must be one date, .*Inf.* or the name of a column"
      )
    }
    for (f in takes_date) {
      expect_error(f(x), "obs_date.*must be one date or .*Inf")
    }
  }
  for (f in takes_column) {
    expect_error(f("text"), "\"text\".*obs_date.*dates")
    expect_error(f("gap"), "\"gap\".*obs_date.*missing")
  }
})

test_that("a date is read the same as text, as a `Date` and as a time", {
  same <- function(f) {
    expect_identical(f("2025-02-01"), f(obs_day))
    expect_identical(f(as.POSIXct("2025-02-01", tz = "UTC")), f(obs_day))
    return(invisible(NULL))
  }
  same(obs_model)
  same(function(x) epidisttree_summarise_dates(obs_draws(), obs_date = x))
  same(function(x) withr::with_seed(1, obs_simulate(x)))
  same(.edt_obs_days)
})

test_that("the plots mark each person's own observation date", {
  skip_if_not_installed("ggplot2")
  last <- function(p) {
    layers <- ggplot2::ggplot_build(p)$data
    return(layers[[length(layers)]])
  }
  seen <- as.numeric(obs_line_list()$seen)
  p <- plot_epidisttree_events(obs_model("seen"), obs_date = "seen")
  expect_identical(last(p)$x, seen)
  expect_identical(as.integer(last(p)$y), 1:3)

  p <- plot_epidisttree_dates(obs_draws(), ids = 1:3, obs_date = "seen")
  marks <- last(p)
  expect_identical(sort(marks$x), seen)
  # An event that has not happened is drawn at the person's own date.
  late <- p$data[p$data$status == "Not yet happened", ]
  expect_identical(as.character(late$id), "2")
  expect_identical(late$shown, obs_day + 5)
})

test_that("the plots have no line without an observation date", {
  skip_if_not_installed("ggplot2")
  layers <- function(f, x) length(f(x)$layers)
  events <- function(x) {
    return(plot_epidisttree_events(obs_model(NULL), obs_date = x))
  }
  dates <- function(x) {
    return(plot_epidisttree_dates(obs_draws(), ids = 1:3, obs_date = x))
  }
  for (f in list(events, dates)) {
    expect_identical(layers(f, Inf), layers(f, NULL))
    expect_identical(layers(f, obs_day + 20), layers(f, NULL) + 1L)
  }
})
