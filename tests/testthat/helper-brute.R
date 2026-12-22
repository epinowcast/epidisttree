# Brute-force likelihood: enumerate the root's day in its window, every
# delay below it and every error indicator. The window starts on `tref`
# and the root falls by `tobs`. A wrong date is as in `brute_wrong()`, over
# the `ewin` days from `tref`, which may run past the root window. With
# an `entry` event the individual is in the line list only if that event
# happened by `tobs`, so an unrecorded entry event must have happened. The
# likelihood is divided by the probability of being in the line list: the
# entry event by `tobs` and at least one date recorded. With
# `pars$pmiss = NULL` unrecorded dates are missing at random and nothing is
# censored. Unrecorded events after `tcens`, on or before `tobs`, are right
# censored whether or not they happened, and a wrong record of an event other
# than the entry event comes from an event on or before `tcens`. It defaults
# to `tobs`. `weight` is a function of the true times, a matrix with a column
# for each event, that multiplies each term of the sum, so the ratio to the
# sum without it is its posterior mean.
brute_loglik <- function(dates, g, tobs, tref, win, pars, st, D, s = 1,
                         entry = 0L, ewin = win, tcens = tobs,
                         upper = dates, weight = NULL) {
  real_time <- !is.null(pars$pmiss)
  tlim <- if (real_time) tobs else Inf
  paths <- brute_paths(g, pars, st, D, s)
  pm <- if (real_time) brute_pm(pars, length(dates), s)
  w <- rev(brute_root_weights(pars, win, s))
  pe <- brute_pe(pars, length(dates), s)
  total <- 0
  for (j in seq_len(win)) {
    root <- tref + j - 1L
    if (root > tlim) next
    true <- root + paths$since
    lik <- paths$p
    for (e in paths$nodes) {
      te <- true[, e]
      lik <- lik * if (!is.na(dates[e])) {
        kept <- if (real_time) 1 - pm[e] else 1
        # the error indicator summed out
        # A wrong record of a range is a wrong record of its mean day.
        # A wrong record of an event that is not the entry event comes from
        # an event that happened by the last contact date, and its date is
        # one of the days up to it.
        seen <- if (e == entry || (entry == 0L && e == st$order[g, 1])) {
          tlim
        } else {
          min(tcens, tlim)
        }
        ew <- if (tcens >= tlim || seen == tlim) {
          ewin
        } else {
          max(1L, min(ewin, tcens - tref + 1L))
        }
        wrong <- rowMeans(matrix(
          vapply(
            dates[e]:upper[e], brute_wrong, numeric(length(te)),
            u = te, tref = tref, win = ew, pars = pars, s = s
          ),
          nrow = length(te)
        ))
        (te <= tlim) * kept * (
          (1 - pe[e]) * (te >= dates[e] & te <= upper[e]) +
            pe[e] * wrong * (te <= seen)
        )
      } else if (real_time) {
        # The recording of an unrecorded event after the last contact date is
        # uninformative. The entry event must have happened by `tobs`.
        pm[e] * (te <= tcens) + (te > tcens & te <= tlim) +
          (te > tlim) * as.numeric(e != entry)
      } else {
        1
      }
    }
    if (!is.null(weight)) lik <- lik * weight(true)
    total <- total + w[j] * sum(lik)
  }
  return(
    log(total) - brute_cond_lnorm(g, entry, pars, st, D, win, s, tobs)
  )
}

# Probability of the wrong date `y` given each true date `u`, for draw `s`.
# Each component of `pars$error_kinds` (uniform without it) has weight
# `pars$errortheta[s, c]`. A uniform wrong date has probability `1 / win`. A
# kernel component is `brute_kernel()` with shifts of up to
# `pars$error_reach` days, capped at the window.
brute_wrong <- function(y, u, tref, win, pars, s = 1) {
  kinds <- pars$error_kinds
  if (is.null(kinds)) kinds <- "uniform"
  theta <- if (length(kinds) == 1) 1 else pars$errortheta[s, ]
  out <- rep(0, length(u))
  for (c in seq_along(kinds)) {
    f <- if (kinds[c] == "uniform") {
      rep(1 / win, length(u))
    } else {
      size <- if (kinds[c] == "laplace") pars$errorscale[s] else pars$errorsd[s]
      vapply(u, function(x) {
        return(brute_kernel(
          y, x, tref, win, kinds[c], size, min(pars$error_reach, win - 1L)
        ))
      }, numeric(1))
    }
    out <- out + theta[c] * f
  }
  return(out)
}

# An error kernel by enumeration: the probability of the wrong date `y`
# given the true date `u`, proportional to `exp(-|y - u| / size)` (Laplace)
# or `exp(-(y - u)^2 / (2 size^2))` (normal) over the days of the window `1`
# to `W` days from `u`.
brute_kernel <- function(y, u, tref, win, kind, size, W) {
  v <- tref + seq_len(win) - 1L
  k <- abs(v - u)
  lw <- if (kind == "laplace") -k / size else -k^2 / (2 * size^2)
  w <- exp(lw) * (k >= 1 & k <= W)
  if (!(y %in% v) || sum(w) == 0) {
    return(0)
  }
  return(w[v == y] / sum(w))
}

# Error kernels for each of `n` draws: `kinds` with equal or given mixture
# weights, scales and sds in days, and a reach of 2 days.
toy_errors <- function(pars, kinds, n = length(pars$perror),
                       theta = rep(1 / length(kinds), length(kinds))) {
  pars$error_kinds <- kinds
  pars$errortheta <- matrix(theta, n, length(kinds), byrow = TRUE)
  pars$errorscale <- seq(1.5, 4, length.out = n)
  pars$errorsd <- seq(1, 2.5, length.out = n)
  pars$error_reach <- 2L
  return(pars)
}

# Days `0` to `D - 1` of delay `k`, with `D` one number or one per delay.
brute_days <- function(D, k) {
  return(0:(D[min(k, length(D))] - 1))
}

# Every combination of delays below the root of pathway `g`: the delays'
# joint probability and each event's time after the root.
brute_paths <- function(g, pars, st, D, s = 1) {
  nodes <- st$order[g, st$order[g, ] > 0]
  below <- nodes[-1]
  lags <- expand.grid(lapply(below, function(e) {
    return(brute_days(D, st$pdelay[g, e]))
  }))
  p <- rep(1, nrow(lags))
  since <- matrix(0L, nrow(lags), length(st$events))
  for (j in seq_along(below)) {
    e <- below[j]
    p <- p * pars$pmf[[st$pdelay[g, e]]][s, lags[[j]] + 1]
    since[, e] <- since[, st$parent[g, e]] + lags[[j]]
  }
  return(list(p = p, since = since, nodes = nodes))
}

# Root prior weight on the root falling `u` days before `tobs`.
brute_root_weights <- function(pars, win, s = 1) {
  u <- 0:(win - 1)
  if (!is.null(pars$lroot)) {
    return(exp(pars$lroot[s, win - u]))
  }
  if (is.null(pars$pgrowth)) {
    return(rep(1 / win, win))
  }
  return(exp(-pars$pgrowth[s] * u) / sum(exp(-pars$pgrowth[s] * u)))
}

# Missingness probability of each event for draw `s`.
brute_pm <- function(pars, n_e, s = 1) {
  if (is.matrix(pars$pmiss)) {
    return(pars$pmiss[s, ])
  }
  return(rep(pars$pmiss[s], n_e))
}

# Error probability of each event for draw `s`.
brute_pe <- function(pars, n_e, s = 1) {
  if (is.matrix(pars$perror)) {
    return(pars$perror[s, ])
  }
  return(rep(pars$perror[s], n_e))
}

# Log probability of being in the line list, by enumerating the root's
# position in its window and every delay: the entry event has happened by
# `tobs` and at least one date is recorded. An event that has happened is
# unrecorded with probability `pmiss`; one that has not is never recorded.
brute_cond_lnorm <- function(g, entry, pars, st, D, win, s = 1,
                             tobs = win - 1L) {
  real_time <- !is.null(pars$pmiss)
  if (real_time && is.infinite(tobs)) {
    nodes <- st$order[g, st$order[g, ] > 0]
    return(log1p(-prod(brute_pm(pars, length(st$events), s)[nodes])))
  }
  if (!real_time) {
    if (entry == 0L) {
      return(0)
    }
    return(brute_entry_lnorm(g, entry, pars, st, D, win, s))
  }
  paths <- brute_paths(g, pars, st, D, s)
  pm <- brute_pm(pars, length(st$events), s)
  w <- brute_root_weights(pars, win, s)
  total <- 0
  for (u in 0:(win - 1)) {
    happened <- paths$since <= u
    none <- rep(1, length(paths$p))
    for (e in paths$nodes) {
      none <- none * ifelse(happened[, e], pm[e], 1)
    }
    ok <- if (entry > 0L) happened[, entry] else TRUE
    total <- total + w[u + 1] * sum(paths$p * ok * (1 - none))
  }
  return(log(total))
}

# Log probability of one line list record under the generative model, with
# dates on days 0 to `win - 1` and the observation time on the last of them.
# The root falls in that window with the root prior, the delays follow, an
# event that has happened is recorded with probability `1 - pmiss` and a
# recorded date is wrong with probability `perror`, uniform over the window.
# The entry event must have happened by the observation time. Unlike
# `brute_loglik()`, the root cannot fall before the window.
brute_record_loglik <- function(dates, g, pars, st, D, win, s = 1,
                                entry = 0L) {
  paths <- brute_paths(g, pars, st, D, s)
  pm <- brute_pm(pars, length(st$events), s)
  w <- brute_root_weights(pars, win, s)
  pe <- brute_pe(pars, length(dates), s)
  tobs <- win - 1L
  total <- 0
  for (u in 0:(win - 1)) {
    true <- tobs - u + paths$since
    lik <- paths$p
    for (e in paths$nodes) {
      te <- true[, e]
      lik <- lik * if (is.na(dates[e])) {
        ifelse(te <= tobs, pm[e], as.numeric(e != entry))
      } else {
        wrong <- brute_wrong(dates[e], te, 0L, win, pars, s)
        (te <= tobs) * (1 - pm[e]) *
          ((1 - pe[e]) * (te == dates[e]) + pe[e] * wrong)
      }
    }
    total <- total + w[u + 1] * sum(lik)
  }
  return(log(total))
}

# Probability the entry event happens within the root window, by
# enumerating every delay on the path from the root to the entry event.
brute_entry_lnorm <- function(g, entry, pars, st, D, win, s = 1) {
  ks <- integer(0)
  e <- entry
  while (st$parent[g, e] > 0L) {
    ks <- c(ks, st$pdelay[g, e])
    e <- st$parent[g, e]
  }
  w <- brute_root_weights(pars, win, s)
  if (length(ks) == 0) {
    return(log(sum(w)))
  }
  lags <- expand.grid(lapply(ks, function(k) brute_days(D, k)))
  p <- rep(1, nrow(lags))
  for (j in seq_along(ks)) {
    p <- p * pars$pmf[[ks[j]]][s, lags[[j]] + 1]
  }
  total <- rowSums(lags)
  u <- 0:(win - 1)
  return(log(sum(w * vapply(u, function(x) sum(p[total <= x]), numeric(1)))))
}

toy_structure <- function() {
  delays <- with_families(
    epidisttree_delays(
      from = c("onset", "onset", "hosp"),
      to = c("report", "hosp", "death"),
      name = c("a", "oh", "hd")
    ),
    epidisttree_family("lognormal", oh = "gamma", hd = "weibull")
  )
  return(list(delays = delays, st = .edt_delay_structure(delays)))
}

# `D` is one maximum delay or one per delay.
toy_pars <- function(D, growth = FALSE, n = 2) {
  D <- rep_len(D, 3)
  pars <- list(
    pmf = list(
      .edt_pmf("lognormal", list(rep(0.8, n), rep(0.5, n)), D[1], max(D)),
      .edt_pmf("gamma", list(rep(2, n), rep(2, n)), D[2], max(D)),
      .edt_pmf("weibull", list(rep(2.5, n), rep(1.5, n)), D[3], max(D))
    ),
    perror = seq(0.05, 0.2, length.out = n),
    pmiss = seq(0.1, 0.3, length.out = n),
    pgrowth = if (growth) seq(-0.05, 0.1, length.out = n) else NULL
  )
  return(pars)
}

# Individuals: dates of onset, report, hosp, death relative to the anchor.
toy_cases <- function() {
  return(list(
    all_observed = list(dates = c(0L, 2L, 3L, 6L), tobs = 12L),
    hosp_missing = list(dates = c(0L, 2L, NA, 5L), tobs = 12L),
    onset_missing = list(dates = c(NA, 1L, 0L, 4L), tobs = 12L),
    death_censored = list(dates = c(0L, 1L, 2L, NA), tobs = 4L),
    only_report = list(dates = c(NA, 0L, NA, NA), tobs = 2L),
    implausible = list(dates = c(0L, 9L, 1L, 2L), tobs = 12L)
  ))
}

# Per-event missingness: draws by events, in onset, report, hosp, death
# order.
toy_pmiss_event <- function(n = 2) {
  return(cbind(
    seq(0.05, 0.1, length.out = n), seq(0.4, 0.5, length.out = n),
    seq(0.2, 0.3, length.out = n), seq(0.6, 0.7, length.out = n)
  ))
}

# Random individuals on the toy tree: each date recorded with probability
# 0.7, near onset and in delay order, then shuffled a little so some are
# implausible.
random_case <- function(st, D) {
  ev <- c("onset", "report", "hosp", "death")
  onset <- 0L
  hosp <- onset + sample.int(D, 1) - 1L
  true <- c(
    onset, onset + sample.int(D, 1) - 1L, hosp, hosp + sample.int(D, 1) - 1L
  )
  wrong <- stats::runif(4) < 0.2
  true[wrong] <- true[wrong] + sample(-3:3, sum(wrong), replace = TRUE)
  dates <- ifelse(stats::runif(4) < 0.7, true, NA_integer_)
  if (all(is.na(dates))) dates[sample.int(4, 1)] <- true[1]
  dates <- as.integer(dates - min(dates, na.rm = TRUE))
  tobs <- max(dates, na.rm = TRUE) + sample(0:(3 * D), 1)
  return(list(dates = dates[match(st$events, ev)], tobs = tobs))
}

random_pars <- function(D, growth, per_event, n_e, error_by_event = FALSE) {
  pars <- toy_pars(D, growth = growth)
  pars$pmf <- lapply(pars$pmf, function(m) {
    p <- m * matrix(stats::runif(length(m), 0.5, 1.5), nrow(m))
    return(p / rowSums(p))
  })
  if (per_event) {
    pars$pmiss <- matrix(stats::runif(2 * n_e, 0.05, 0.6), 2, n_e)
  }
  if (error_by_event) {
    pars$perror <- matrix(stats::runif(2 * n_e, 0.01, 0.4), 2, n_e)
  }
  return(pars)
}

# A random root curve: log weights over `W` days, normalised per draw.
toy_lroot <- function(W, n = 2) {
  x <- matrix(stats::rnorm(n * W, sd = 0.7), n, W)
  return(x - log(rowSums(exp(x))))
}
