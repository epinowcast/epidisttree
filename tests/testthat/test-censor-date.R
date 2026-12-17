test_that("a censoring date at the observation time changes nothing", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    base <- .edt_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
    cens <- .edt_upward(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
      tcens = x$tobs
    )
    expect_identical(cens$loglik, base$loglik, label = case)
  }
})

test_that("a censoring date before the observation time matches brute force", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    for (tc in unique(pmax(0L, c(0L, 1L, 3L, x$tobs - 2L)))) {
      if (tc > x$tobs) next
      up <- .edt_upward(
        dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
        tcens = tc
      )
      for (s in 1:2) {
        bf <- brute_loglik(
          dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
          s = s, tcens = tc
        )
        expect_equal(up$loglik[s], bf,
          tolerance = 1e-8, label = paste(case, tc, s)
        )
      }
    }
  }
})

test_that("an entry event is not censored by the censoring date", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  entry <- match("report", toy$st$events)
  x <- toy_cases()$hosp_missing
  dates <- x$dates[match(toy$st$events, ev)]
  dates[entry] <- NA
  up <- .edt_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
    entry = entry, tcens = 2L
  )
  for (s in 1:2) {
    bf <- brute_loglik(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D,
      s = s, entry = entry, tcens = 2L
    )
    expect_equal(up$loglik[s], bf, tolerance = 1e-8)
  }
})

test_that("an earlier censoring date makes unrecorded events less informative", {
  toy <- toy_structure()
  D <- 5L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  x <- toy_cases()$only_report
  dates <- x$dates[match(toy$st$events, ev)]
  up <- function(tc) {
    return(.edt_upward(
      dates, 1L, 12L, 0L, 1L, pars, toy$st, D,
      tcens = tc
    )$loglik)
  }
  # With nothing but the report recorded, censoring after it can only make
  # the other events less constrained, so the likelihood does not fall.
  expect_true(all(up(1L) >= up(12L) - 1e-12))
  expect_false(isTRUE(all.equal(up(1L), up(12L))))
})
