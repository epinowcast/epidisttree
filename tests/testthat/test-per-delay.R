# A limit for each delay of the toy tree: onset to report (`a`), onset to
# hosp (`oh`) and hosp to death (`hd`).
toy_limits <- c(a = 4L, oh = 6L, hd = 3L)

test_that("each delay's pmf is truncated and normalised at its own limit", {
  pmf <- .edt_pmf("gamma", list(2, 2), 4L, 6L)
  expect_identical(dim(pmf), c(1L, 6L))
  expect_equal(sum(pmf), 1, tolerance = 1e-12)
  expect_identical(pmf[1, 5:6], c(0, 0))
  expect_identical(pmf[1, 1:4], .edt_pmf("gamma", list(2, 2), 4L)[1, ])
})

test_that("the R likelihood matches brute force with a limit per delay", {
  toy <- toy_structure()
  D <- toy_limits
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, growth = growth)
      win <- if (growth) 15L else 1L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[
          match(toy$st$events, c("onset", "report", "hosp", "death"))
        ]
        tobs <- if (rt) x$tobs else Inf
        tref <- x$tobs - win + 1L
        up <- .edt_upward(dates, 1L, tobs, tref, win, pars, toy$st, D)
        for (s in 1:2) {
          expect_equal(
            up$loglik[s],
            brute_loglik(dates, 1L, tobs, tref, win, pars, toy$st, D, s = s),
            tolerance = 1e-8, label = paste(case, rt, growth, s)
          )
        }
      }
    }
  }
})

test_that("a single max_delay gives the same results as one per delay", {
  toy <- toy_structure()
  pars <- toy_pars(5L)
  x <- toy_cases()$hosp_missing
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  one <- .edt_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, 5L)
  each <- .edt_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, c(a = 5L, oh = 5L, hd = 5L)
  )
  expect_identical(one$loglik, each$loglik)
  ll <- toy_linelist()
  single <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  )
  named <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = c(a = 5, oh = 5, hd = 5),
    primary = "uniform"
  )
  expect_identical(single, named)
  expect_identical(attr(single, "max_delay"), c(a = 5L, oh = 5L, hd = 5L))
})

test_that("max_delay can be given for each delay by name", {
  toy <- toy_structure()
  ll <- toy_linelist()
  d <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = c(hd = 3, a = 4, oh = 6),
    primary = "uniform"
  )
  expect_identical(attr(d, "max_delay"), toy_limits)
  expect_error(
    as_epidist_tree_model(
      ll, toy$delays,
      max_delay = c(a = 4, oh = 6), primary = "uniform"
    ),
    "max_delay"
  )
  expect_error(
    as_epidist_tree_model(
      ll, toy$delays,
      max_delay = c(a = 4, oh = 6, hd = 3, xx = 2), primary = "uniform"
    ),
    "max_delay"
  )
})

test_that("the default max_delay is set for each delay", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "death"))
  onset <- as.Date("2025-01-01") + 0:39
  ll <- data.frame(
    onset = onset,
    report = onset + rep(1:2, 20),
    death = onset + rep(10:13, 10)
  )
  d <- suppressMessages(as_epidist_tree_model(ll, delays))
  q <- function(x) stats::quantile(x, 0.95, names = FALSE)
  expect_identical(attr(d, "max_delay"), c(
    onsetreport = as.integer(ceiling(2 * q(rep(1:2, 20))) + 1),
    onsetdeath = as.integer(ceiling(2 * q(rep(10:13, 10))) + 1)
  ))
  expect_message(
    as_epidist_tree_model(ll, delays),
    "onsetdeath"
  )
})

test_that("a delay with no recorded pair takes the longest default", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "death"))
  onset <- as.Date("2025-01-01") + 0:9
  ll <- data.frame(
    onset = onset, report = onset + 2, death = as.Date(NA)
  )
  expect_warning(
    suppressMessages(as_epidist_tree_model(ll, delays)),
    class = "epidisttree_few_delays"
  )
  d <- suppressWarnings(suppressMessages(as_epidist_tree_model(ll, delays)))
  expect_identical(attr(d, "max_delay"), c(onsetreport = 5L, onsetdeath = 5L))
  expect_message(
    expect_warning(
      as_epidist_tree_model(ll, delays),
      class = "epidisttree_few_delays"
    ),
    "No pair of dates is recorded for .*onsetdeath"
  )
})

test_that("the default date_min uses the longest sum of limits along a path", {
  toy <- toy_structure()
  ll <- toy_linelist()
  d <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = toy_limits,
    primary = "uniform"
  ))
  # Onset to report is 4 days. Onset to hosp to death is 6 + 3. The second
  # row has no onset, so its root is on or after each recorded date less
  # the path to it, the latest of which is the report on 4 January less 4
  # days. The other rows record their onsets.
  expect_identical(
    as.integer(attr(d, "date_min")), as.integer(as.Date("2024-12-31"))
  )
  expect_identical(.edt_path_limit(toy$st, toy_limits), 9L)
  expect_identical(.edt_path_limit(toy$st, toy_limits - 1L), 7L)
})

test_that("simulate_epidisttree() takes Inf for some delays only", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  set.seed(3)
  sim <- simulate_epidisttree(
    2000, delays,
    mean = c(3, 20), sd = c(2, 10),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-02"),
    pmiss = 0, perror = 0,
    max_delay = c(onsetreport = 5, onsethosp = Inf)
  )
  d <- sim$true
  expect_lte(max(d$report - d$onset), 4)
  expect_gt(max(d$hosp - d$onset), 4)
})
