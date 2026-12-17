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

test_that("an earlier censoring date leaves unrecorded events uninformative", {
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

test_that("the Stan likelihood censors unrecorded events as R does", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )
  fns <- compile_edt_functions(data)
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D, n = 1)
  for (win in c(1L, 4L)) {
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      sd <- dates
      sd[is.na(sd)] <- .edt_missing_date
      for (tc in unique(c(0L, 2L, x$tobs - 1L, x$tobs))) {
        if (tc < 0L || tc > x$tobs) next
        up <- .edt_upward(
          dates, 1L, x$tobs, 0L, win, pars, toy$st, D,
          tcens = tc
        )
        pmf <- lapply(pars$pmf, function(m) m[1, ])
        ll_stan <- fns$epidisttree_ll(
          sd, 1L, x$tobs, 0L, win, win, pmf, lapply(pmf, cumsum),
          rep(pars$perror, 4), 1, matrix(0, 0, 0), numeric(0),
          rep(pars$pmiss, 4), 0, 0L, numeric(1),
          rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
          rows(toy$st$order), toy$st$depth, toy$st$depth * (D - 1L), D, 0L,
          tc
        )
        expect_equal(ll_stan, up$loglik + up$lnorm,
          tolerance = 1e-10, label = paste(win, case, tc)
        )
      }
    }
  }
})
