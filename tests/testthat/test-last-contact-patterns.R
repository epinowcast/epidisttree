# Exact probabilities of the patterns a last contact date leaves, for one
# delay from the onset to a hospital admission, with the onset as the entry.
#
# An onset on day `o` of `0` to `tobs` is recorded, correctly or on a uniform
# wrong day. The admission happens a lag after it. It is recorded only if it
# happened on or before the last contact `cc`, with its date correct or
# uniformly wrong on a day up to the contact, and an admission after the
# contact is never recorded, whatever its date. The onset is the entry, so its
# wrong date falls on any day up to `tobs`. Every probability here is summed
# over the true onset day and the lag, with no simulation.
last_contact_setup <- function(tobs = 12L, D = 6L, perror = 0.1,
                               pmiss = 0.2) {
  spread <- 0.6
  pmf <- .edt_pmf("lognormal", list(log(2.5), spread), D, D)
  delays <- epidisttree_delays(from = "onset", to = "hosp")
  return(list(
    tobs = tobs, D = D, perror = perror, pmiss = pmiss, f = pmf[1, ],
    st = .edt_delay_structure(delays),
    pars = list(pmf = list(pmf), perror = perror, pmiss = pmiss)
  ))
}

# Probability of an onset record `o` with the admission pattern `d` (`NA` for
# unrecorded), given the last contact `cc`, up to a factor that does not
# depend on `d`.
last_contact_exact <- function(s, o, d, cc) {
  win <- s$tobs + 1L
  tr <- 0:s$tobs
  p_onset <- (1 - s$pmiss) * ((1 - s$perror) * (tr == o) + s$perror / win)
  out <- 0
  for (t in tr) {
    for (lag in seq_len(s$D) - 1L) {
      h <- t + lag
      if (h > s$tobs || h > cc) {
        # Not yet happened, or after the contact: nothing is recorded.
        p_d <- as.numeric(is.na(d))
      } else if (is.na(d)) {
        p_d <- s$pmiss
      } else {
        # A wrong date falls on a day of the window up to the contact.
        p_d <- (1 - s$pmiss) * (
          (1 - s$perror) * (d == h) + s$perror / (min(cc, s$tobs) + 1L)
        )
      }
      out <- out + p_onset[t + 1L] * s$f[lag + 1L] * p_d / win
    }
  }
  return(out)
}

last_contact_model <- function(s, o, d, cc, ...) {
  up <- .edt_upward(
    c(o, d), 1L, s$tobs, 0L, s$tobs + 1L, s$pars, s$st, s$D,
    entry = 0L, ewin = s$tobs + 1L, tcens = cc, ...
  )
  return(exp(up$loglik))
}

test_that("a last contact leaves the exact pattern probabilities", {
  s <- last_contact_setup()
  for (o in c(2L, 6L, 10L)) {
    for (cc in unique(pmin(s$tobs, o + c(0L, 1L, 3L)))) {
      # No admission is recorded after the contact.
      pats <- c(NA, 0:cc)
      exact <- vapply(
        pats, \(d) last_contact_exact(s, o, d, cc), numeric(1)
      )
      model <- vapply(
        pats, \(d) last_contact_model(s, o, d, cc), numeric(1)
      )
      expect_equal(
        model / sum(model), exact / sum(exact),
        tolerance = 1e-10, label = paste("onset", o, "contact", cc)
      )
    }
  }
})

test_that("without a last contact the exact probabilities are unchanged", {
  s <- last_contact_setup()
  o <- 4L
  pats <- c(NA, 0:s$tobs)
  exact <- vapply(
    pats, \(d) last_contact_exact(s, o, d, s$tobs), numeric(1)
  )
  model <- vapply(
    pats, \(d) last_contact_model(s, o, d, s$tobs), numeric(1)
  )
  expect_equal(model / sum(model), exact / sum(exact), tolerance = 1e-10)
})
