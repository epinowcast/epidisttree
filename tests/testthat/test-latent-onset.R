skip_if_no_cmdstan()

# The onset is the root, with a delay to the report and one to the admission.
onset_delays <- function() {
  return(with_families(
    epidisttree_delays(
      c("onset", "onset"), c("report", "hosp"),
      name = c("a", "oh")
    ),
    epidisttree_family("lognormal", oh = "gamma")
  ))
}

onset_pars <- list(
  mu = 0.8, sigma = 0.5, muoh = 1.2, shapeoh = 2, perror = 0.1, pmiss = 0.2
)
onset_win <- 30L
onset_D <- 12L

onset_data <- function() {
  rows <- data.frame(
    onset = as.Date("2025-01-03"), report = as.Date(NA), hosp = as.Date(NA)
  )
  return(suppressMessages(as_epidist_tree_latent_model(
    rows, onset_delays(),
    obs_date = as.Date("2025-01-30"), date_min = as.Date("2025-01-01"),
    max_delay = onset_D, primary = "uniform", quad_nodes = 5L
  )))
}

# Weights by day of a curve that changes by `rate` a day.
onset_curve <- function(rate) {
  w <- exp(rate * (seq_len(onset_win) - 1) - max(0, rate * (onset_win - 1)))
  return(w / sum(w))
}

# Days are from the start of the window, with the last day of the onset.
onset_cases <- list(
  likely = list(dates = c(onset = 9L, report = 11L, hosp = 13L)),
  # The report is days before the recorded onset, so the onset is wrong or
  # the report is, and the range of a wrong onset ends early.
  cut_short = list(dates = c(onset = 22L, report = 5L, hosp = 6L)),
  cut_to_a_day = list(dates = c(onset = 22L, report = 0L, hosp = 4L)),
  range = list(dates = c(onset = 6L, report = 11L, hosp = NA), last = 10L),
  range_overlaps = list(
    dates = c(onset = 3L, report = 6L, hosp = 9L), last = 8L
  ),
  range_past_window = list(
    dates = c(onset = 26L, report = 31L, hosp = NA), last = 33L
  )
)

# The probability of the dates worked out over the time of the onset, with
# no code of the package. A date is right, or wrong and on any day. `root` is
# the density of the time of the onset.
onset_direct <- function(dates, last, root, tend) {
  p <- onset_pars
  cdf <- list(
    report = function(x) stats::plnorm(x, p$mu, p$sigma),
    hosp = function(x) stats::pgamma(x, p$shapeoh, p$shapeoh / exp(p$muoh))
  )
  child <- function(e, from) {
    before <- function(x) {
      return(cdf[[e]](pmin(pmax(x - from, 0), onset_D)) / cdf[[e]](onset_D))
    }
    if (is.na(dates[[e]])) {
      return(1 - (1 - p$pmiss) * before(tend))
    }
    right <- before(dates[[e]] + 1) - before(dates[[e]])
    wrong <- before(tend) / onset_win
    return((1 - p$pmiss) * ((1 - p$perror) * right + p$perror * wrong))
  }
  quad <- latent_gauss(20L)
  days <- seq_len(onset_win) - 1L
  return(sum(vapply(days, function(day) {
    at <- day + quad$x
    right <- day >= dates[["onset"]] && day <= last
    own <- (1 - p$pmiss) *
      ((1 - p$perror) * right + p$perror / onset_win)
    return(
      own * sum(
        quad$w * root(at) * child("report", at) * child("hosp", at)
      )
    )
  }, numeric(1))))
}

test_that("a recorded onset's density integrates to that of its times", {
  data <- onset_data()
  st <- .edt_delay_structure(onset_delays())
  pars <- stan_dpars(data, onset_pars)
  # A curve that is level in each day, and growth at one rate. The steepest
  # have less than 1e-12 of their weight on the first days.
  roots <- expand.grid(
    rate = c(0, 0.1, -0.6, 0.6, 1.2), by_day = c(TRUE, FALSE)
  )
  for (j in seq_len(nrow(roots))) {
    rate <- roots$rate[j]
    wq <- if (roots$by_day[j]) onset_curve(rate) else numeric(0)
    root <- function(at) {
      if (roots$by_day[j]) {
        return(wq[floor(at) + 1])
      }
      return(latent_ref_root(at, onset_win, rate))
    }
    for (name in names(onset_cases)) {
      case <- onset_cases[[name]]
      dates <- case$dates[st$events]
      last <- dates
      if (!is.null(case$last)) last[["onset"]] <- case$last
      # Seen until every event has happened, and to the end of the window.
      for (tend in c(onset_win + 3L * onset_D, onset_win + 4L)) {
        got <- latent_integrated(
          data, st, pars, unname(dates), onset_win, onset_D, tend,
          q = 30L, wq = wq, last = unname(last),
          growth = if (roots$by_day[j]) 0 else rate
        )
        want <- log(onset_direct(dates, last[["onset"]], root, tend))
        expect_lt(
          abs(got - want), 0.005,
          label = paste(name, toString(roots[j, ]), "seen to", tend)
        )
      }
    }
  }
})

test_that("a recorded onset's density has no jump at midnight", {
  data <- onset_data()
  st <- .edt_delay_structure(onset_delays())
  pars <- stan_dpars(data, onset_pars)
  onset <- match("onset", st$events)
  # The largest change between positions next to each other shrinks with
  # their distance, unless the density jumps.
  largest <- function(n, ...) {
    at <- seq(0.02, 0.98, length.out = n)
    lp <- latent_profile(data, st, pars, ..., grid = at)
    expect_true(all(is.finite(lp)))
    return(max(abs(diff(lp))))
  }
  weights <- rep_len(c(3, 1, 2), onset_win)
  curves <- list(
    rise = onset_curve(0.6), fall = onset_curve(-0.6),
    uneven = weights / sum(weights)
  )
  for (curve in names(curves)) {
    # Later dates are right, and leave the onset a range of several days.
    for (wrong in c(TRUE, FALSE)) {
      dates <- c(onset = if (wrong) 22L else 4L, report = 11L, hosp = 12L)
      last <- dates
      if (!wrong) last[["onset"]] <- 9L
      b <- rep(0L, length(st$events))
      b[onset] <- as.integer(wrong)
      change <- vapply(c(1000L, 16000L), largest, numeric(1),
        dates = unname(dates[st$events]), win = onset_win, D = onset_D,
        tend = onset_win + 3L * onset_D, b = b, ev = onset,
        last = unname(last[st$events]), wq = curves[[curve]]
      )
      expect_lt(
        change[2] / change[1], 0.2,
        label = paste(curve, if (wrong) "wrong" else "range")
      )
    }
  }
})
