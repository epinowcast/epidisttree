skip_if_no_cmdstan()

latent_delays <- function(shape = c("star", "chain")) {
  shape <- match.arg(shape)
  if (shape == "star") {
    return(with_families(
      epidisttree_delays(
        c("onset", "onset"), c("report", "hosp"),
        name = c("a", "oh")
      ),
      epidisttree_family("lognormal", oh = "gamma")
    ))
  }
  return(with_families(
    epidisttree_delays(
      c("onset", "report"), c("report", "hosp"),
      name = c("a", "rh")
    ),
    epidisttree_family("lognormal", rh = "gamma")
  ))
}

latent_data <- function(delays, obs_date, max_delay, entry = NULL) {
  rows <- data.frame(onset = as.Date("2025-01-03"))
  for (e in setdiff(unique(c(delays$from, delays$to)), "onset")) {
    rows[[e]] <- as.Date(NA)
  }
  return(suppressMessages(as_epidist_tree_latent_model(
    rows, delays,
    obs_date = obs_date, date_min = as.Date("2025-01-01"),
    max_delay = max_delay, primary = "uniform", quad_nodes = 5L,
    entry = entry
  )))
}

test_that("the latent time density integrated over its times is the marginal", { # nolint: line_length_linter.
  toy <- toy_structure()
  dp <- latent_vs_marginal_pars()
  # Without an observation date the two are the same model, up to the
  # marginal model's gap of about 0.01 for a row.
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    x <- toy_cases()[[case]]
    got <- latent_vs_marginal(toy$delays, x$dates, dp, inf = TRUE)
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
  # With a record that ends, the density does not change with the nodes the
  # times are integrated on. The marginal model averages each delay over the
  # day on its own, so the delays of a recorded event do not share its time
  # within the day. For `death_censored` that alone is a gap of 0.076.
  most <- c(death_censored = 0.08, only_report = 0.03)
  for (case in c("death_censored", "only_report")) {
    x <- toy_cases()[[case]]
    win <- x$tobs + 4L
    got <- latent_vs_marginal(toy$delays, x$dates, dp, win = win, q = 12L)
    finer <- latent_vs_marginal(
      toy$delays, x$dates, dp,
      win = win, q = 20L
    )$latent
    expect_equal(got$latent, finer, tolerance = 1e-3, label = case)
    expect_lt(abs(got$latent - got$marginal), most[[case]], label = case)
  }
})

test_that("the latent time density does not depend on the order of the delays", { # nolint: line_length_linter.
  # Delays out of the order of their events, so a parent has a later index
  # than its child.
  swapped <- with_families(
    epidisttree_delays(
      from = c("hosp", "onset", "onset"),
      to = c("death", "hosp", "report"),
      name = c("hd", "oh", "a")
    ),
    epidisttree_family("weibull", oh = "gamma", a = "lognormal")
  )
  expect_gt(
    max(.edt_delay_structure(swapped)$parent[1, ] -
      seq_along(.edt_delay_structure(swapped)$parent[1, ])),
    0
  )
  for (case in c("all_observed", "hosp_missing")) {
    dates <- toy_cases()[[case]]$dates
    # The first delay takes the base names of its family's parameters.
    got <- latent_vs_marginal(
      swapped, dates,
      list(
        mu = 2.5, shape = 1.5, muoh = 2, shapeoh = 2, mua = 0.8,
        sigmaa = 0.5, perror = 0.1, pmiss = 0.2
      ),
      inf = TRUE
    )
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
})

test_that("the latent time density with a root curve is the marginal", {
  toy <- toy_structure()
  D <- 20L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  dp <- latent_vs_marginal_pars()
  win <- 12L
  shift <- 3L
  tobs <- win - 1L
  tend <- tobs + 1L
  # Any curve covering the window, as the Stan call is given its weights.
  days <- seq(as.Date("2024-01-01"), as.Date("2025-01-02"), by = 1)
  curve <- data.frame(date = days, incidence = rep(1, length(days)))
  make <- function(f) {
    return(f(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "curve", root_curve = curve, quad_nodes = 5L
    ))
  }
  marginal <- make(as_epidist_tree_model)
  latent <- make(as_epidist_tree_latent_model)
  mfns <- compile_edt_functions(marginal)
  # An irregular curve, so weights a day out change the likelihood.
  withr::local_seed(11)
  lq <- matrix(toy_lroot(win, n = 1), ncol = 1)
  pars <- stan_dpars(latent, dp)
  # With every event recorded, the delays that share onset or hosp do not
  # share its time within the day in the marginal model, which alone is a gap
  # of 0.012. The nodes of the latent integral add up to 0.003 in any case.
  most <- c(all_observed = 0.02, hosp_missing = 0.005, onset_missing = 0.005)
  for (case in names(most)) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)] + shift
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    two <- rbind(sd, sd)
    ix <- row_index(
      two, c(1L, 1L), rep(tobs, 2), toy$st, D, 3L,
      split = FALSE, nodes = 5L
    )
    args <- edt_lpmf_args(
      marginal, dp,
      dates = two,
      strata = list(strata = list(
        c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
      )),
      index = c(stan_index(ix, 1L), stan_root_children(toy$st)),
      y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(tobs, 2),
      tcens = rep(tobs, 2), tref = c(0L, 0L), win = c(win, win),
      ewin = rep(tobs + 1L, 2), stratum = c(1L, 1L), w = c(0.5, 0.5),
      entry = 0L, lq = lq
    )
    want <- do.call(mfns$tree_lpmf, args)
    got <- latent_integrated(
      latent, toy$st, pars, dates, win, D, tend,
      q = 14L, wq = exp(lq[, 1])
    ) - latent_log_listed(
      latent, toy$st, pars, win, D, tend,
      wq = exp(lq[, 1])
    )
    # Weights a day out change the log likelihood by 0.2 or more.
    expect_lt(abs(got - want), most[[case]], label = case)
  }
})

test_that("the latent time densities of every record are a distribution", {
  # They add to the probability of being in the line list, which the density
  # is divided by, for a star and for a chain.
  star <- latent_delays("star")
  chain <- latent_delays("chain")
  star_dp <- list(
    mu = 0.3, sigma = 0.5, muoh = 1, shapeoh = 2, perror = 0.1, pmiss = 0.2
  )
  chain_dp <- list(
    mu = 0.3, sigma = 0.5, murh = 1, shaperh = 2, perror = 0.1, pmiss = 0.2
  )
  for (case in list(list(star, star_dp), list(chain, chain_dp))) {
    data <- latent_data(case[[1]], as.Date("2025-01-04"), 5L)
    st <- .edt_delay_structure(case[[1]])
    pars <- stan_dpars(data, case[[2]])
    total <- latent_total(data, st, pars, win = 4L, D = 5L, tend = 4L, q = 20L)
    listed <- exp(latent_log_listed(data, st, pars, 4L, 5L, 4L))
    # The gap is the quadrature's, 1e-2 on 5 nodes, 8e-4 on 20 and 2e-4 on 40.
    expect_equal(total / listed, 1, tolerance = 1e-3)
  }
})

test_that("the latent time density with an entry event is the marginal", {
  toy <- toy_structure()
  dp <- latent_vs_marginal_pars()
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    x <- toy_cases()[[case]]
    got <- latent_vs_marginal(
      toy$delays, x$dates, dp,
      inf = TRUE, entry = "report"
    )
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
  for (case in c("all_observed", "hosp_missing")) {
    x <- toy_cases()[[case]]
    got <- latent_vs_marginal(
      toy$delays, x$dates, dp,
      win = x$tobs + 4L, q = 12L, entry = "report"
    )
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
})

test_that("the latent time density with a last contact day is the marginal", {
  toy <- toy_structure()
  dp <- latent_vs_marginal_pars()
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    x <- toy_cases()[[case]]
    for (tcens in c(7L, 9L)) {
      got <- latent_vs_marginal(
        toy$delays, x$dates, dp,
        win = x$tobs + 4L, q = 12L, tcens = tcens
      )
      expect_equal(
        got$latent, got$marginal,
        tolerance = 1.5e-3, label = paste(case, tcens)
      )
    }
  }
})

test_that("the latent time density with ranges of days is the marginal", {
  toy <- toy_structure()
  dp <- latent_vs_marginal_pars()
  for (case in c("all_observed", "hosp_missing")) {
    x <- toy_cases()[[case]]
    for (width in list(c(2L, 0L, 0L, 0L), c(0L, 1L, 2L, 0L))) {
      got <- latent_vs_marginal(
        toy$delays, x$dates, dp,
        win = x$tobs + 4L, q = 12L, width = width
      )
      expect_equal(
        got$latent, got$marginal,
        tolerance = 6e-3, label = paste(case, toString(width))
      )
    }
  }
})

test_that("one delay's latent density with ranges is the marginal", {
  # With one delay no recorded event is shared by two delays, so the marginal
  # model has no within-day dependence to approximate and is exact.
  delay <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("lognormal")
  )
  dp <- list(mu = 0.8, sigma = 0.5, perror = 0.1, pmiss = 0.2)
  got <- function(dates, ...) {
    out <- latent_vs_marginal(delay, dates, dp, win = 16L, q = 20L, ...)
    return(out$latent - out$marginal)
  }
  expect_equal(
    got(c(0L, 5L, NA, NA), width = c(2L, 0L, 0L, 0L)), 0,
    tolerance = 1e-3
  )
  expect_equal(
    got(c(0L, 5L, NA, NA), width = c(0L, 2L, 0L, 0L)), 0,
    tolerance = 1e-3
  )
})

test_that("one delay's latent density with last contact is the marginal", {
  # With one delay no recorded event is shared by two delays, so the marginal
  # model has no within-day dependence to approximate and is exact.
  delay <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("lognormal")
  )
  dp <- list(mu = 0.8, sigma = 0.5, perror = 0.1, pmiss = 0.2)
  got <- function(dates, ...) {
    out <- latent_vs_marginal(delay, dates, dp, win = 16L, q = 20L, ...)
    return(out$latent - out$marginal)
  }
  expect_equal(got(c(0L, NA, NA, NA), tcens = 6L), 0, tolerance = 1e-3)
  expect_equal(got(c(0L, NA, NA, NA), tcens = 9L), 0, tolerance = 1e-3)
})

test_that("one delay's latent density with entry is the marginal", {
  # With one delay no recorded event is shared by two delays, so the marginal
  # model has no within-day dependence to approximate and is exact.
  delay <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("lognormal")
  )
  dp <- list(mu = 0.8, sigma = 0.5, perror = 0.1, pmiss = 0.2)
  got <- function(dates, ...) {
    out <- latent_vs_marginal(delay, dates, dp, win = 16L, q = 20L, ...)
    return(out$latent - out$marginal)
  }
  expect_equal(got(c(0L, 2L, NA, NA), entry = "report"), 0, tolerance = 1e-4)
  expect_equal(
    got(c(0L, 2L, NA, NA), entry = "report", inf = TRUE), 0,
    tolerance = 1e-4
  )
  expect_equal(got(c(NA, 2L, NA, NA), entry = "report"), 0, tolerance = 1e-4)
})

test_that("a wrong record is of an event by the last contact day", {
  # A wrong record of an event other than the entry event comes from an event
  # on or before the last contact day. The entry event's record may be after
  # it, and keeps its limit. The records are shifted by 3 days, as is the
  # last contact day of a record.
  delay <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("lognormal")
  )
  dp <- list(mu = 0.8, sigma = 0.5, perror = 0.3, pmiss = 0.2)
  got <- function(dates, tcens, ...) {
    out <- latent_vs_marginal(
      delay, dates, dp,
      win = 16L, q = 20L, tcens = tcens, ...
    )
    return(out$latent - out$marginal)
  }
  expect_equal(got(c(0L, 2L, NA, NA), 5L), 0, tolerance = 1e-4)
  expect_equal(got(c(0L, 2L, NA, NA), 7L), 0, tolerance = 1e-4)
  expect_equal(
    got(c(0L, 9L, NA, NA), 5L, entry = "report"), 0,
    tolerance = 1e-4
  )
  expect_equal(
    got(c(0L, 9L, NA, NA), 7L, entry = "report"), 0,
    tolerance = 1e-4
  )
})

test_that("a wrong record falls on the days up to the last contact day", {
  # The days a wrong date can fall on end at the last contact day for every
  # event but the entry event, so with a record on or before it the density
  # of a wrong date is higher.
  delay <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("lognormal")
  )
  dp <- list(mu = 0.8, sigma = 0.5, perror = 0.3, pmiss = 0.2)
  got <- function(dates, tcens, ...) {
    out <- latent_vs_marginal(
      delay, dates, dp,
      win = 16L, q = 20L, tcens = tcens, ...
    )
    return(out$latent - out$marginal)
  }
  expect_equal(got(c(0L, 4L, NA, NA), 9L), 0, tolerance = 1e-4)
  expect_equal(got(c(0L, 6L, NA, NA), 9L), 0, tolerance = 1e-4)
  expect_equal(
    got(c(0L, 4L, NA, NA), 9L, entry = "report"), 0,
    tolerance = 1e-4
  )
  expect_equal(got(c(NA, 4L, NA, NA), 9L), 0, tolerance = 1e-4)
})

test_that("the latent time densities with an entry event are a distribution", { # nolint: line_length_linter.
  star <- latent_delays("star")
  dp <- list(
    mu = 0.3, sigma = 0.5, muoh = 1, shapeoh = 2, perror = 0.1, pmiss = 0.2
  )
  data <- suppressWarnings(
    latent_data(star, as.Date("2025-01-04"), 5L, entry = "report")
  )
  st <- .edt_delay_structure(star)
  pars <- stan_dpars(data, dp)
  entry <- .edt_entry_index("report", st)
  total <- latent_total(
    data, st, pars,
    win = 4L, D = 5L, tend = 4L, q = 20L, entry = entry
  )
  listed <- exp(latent_log_listed(
    data, st, pars, 4L, 5L, 4L,
    entry = entry
  ))
  expect_equal(total / listed, 1, tolerance = 1e-3)
})

test_that("the latent density with no wrong or missing dates is the marginal", { # nolint: line_length_linter.
  delay <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("lognormal")
  )
  for (dp in list(
    list(mu = 0.8, sigma = 0.5, perror = 0, pmiss = 0.2),
    list(mu = 0.8, sigma = 0.5, perror = 0.1, pmiss = 0),
    list(mu = 0.8, sigma = 0.5, perror = 0, pmiss = 0)
  )) {
    got <- latent_vs_marginal(
      delay, c(0L, 2L, NA, NA), dp,
      win = 16L, q = 20L
    )
    expect_equal(got$latent, got$marginal, tolerance = 1e-4)
  }
  # With every unrecorded event not yet happened the record is in the far
  # tail of the delay, and the density is the integral of the tail of the
  # delay over the day of the onset.
  dp <- list(mu = 0.8, sigma = 0.5, perror = 0, pmiss = 0)
  got <- latent_vs_marginal(
    delay, c(0L, NA, NA, NA), dp,
    win = 16L, q = 20L
  )
  tail <- stats::integrate(function(t) {
    return(
      (stats::plnorm(20, 0.8, 0.5) - stats::plnorm(16 - t, 0.8, 0.5)) /
        stats::plnorm(20, 0.8, 0.5)
    )
  }, 3, 4)$value
  expect_equal(got$latent, log(tail / 16), tolerance = 1e-6)
})

test_that("one delay's latent density with gengamma is the marginal", {
  delay <- with_families(
    epidisttree_delays("onset", "report", name = "a"),
    epidisttree_family("gengamma")
  )
  for (q in c(0.6, 1.3)) {
    dp <- list(mu = 0.8, sigma = 0.5, Q = q, perror = 0.1, pmiss = 0.2)
    for (dates in list(
      c(0L, 2L, NA, NA), c(0L, NA, NA, NA), c(0L, 8L, NA, NA)
    )) {
      got <- latent_vs_marginal(delay, dates, dp, win = 16L, q = 20L)
      expect_equal(got$latent, got$marginal, tolerance = 1e-4)
    }
  }
})

test_that("an unrecorded event is placed before its recorded descendants", {
  # A time after a recorded descendant has no density, so placing the event
  # over the days of its descendant leaves positions that the density does
  # not allow.
  chain <- latent_delays("chain")
  dp <- list(
    mu = 0.3, sigma = 0.5, murh = 1, shaperh = 2, perror = 0.1, pmiss = 0.2
  )
  data <- suppressWarnings(
    latent_data(chain, as.Date("2025-01-15"), 10L)
  )
  st <- .edt_delay_structure(chain)
  # Onset on day 0, the report unrecorded and the hospital admission on day 1.
  dates <- c(0L, NA, 1L)
  share <- latent_finite_share(
    data, st, stan_dpars(data, dp), dates,
    win = 12L, D = 10L, tend = 13L,
    b = c(0L, 0L, 0L), ev = 2L
  )
  expect_identical(share, 1)
})

test_that("an unrecorded root is placed through the root's distribution", {
  # The root's own density is absorbed by placing it with the quantile of the
  # root distribution over the times it is allowed, so its density is not a
  # step function of its position. The log density is the log of the
  # probability of those times.
  delays <- latent_delays("star")
  dp <- list(
    mu = 0.3, sigma = 0.5, muoh = 1, shapeoh = 2, perror = 0.1, pmiss = 0.2
  )
  data <- suppressWarnings(latent_data(delays, as.Date("2025-01-15"), 10L))
  fns <- compile_edt_functions(data)
  win <- 6L
  curves <- list(
    uniform = list(growth = 0, wq = numeric(0)),
    growth = list(growth = 0.3, wq = numeric(0)),
    curve = list(growth = 0, wq = c(0.05, 0.1, 0.4, 0.2, 0.15, 0.1))
  )
  for (name in names(curves)) {
    cv <- curves[[name]]
    cdf <- function(t) {
      if (length(cv$wq) > 0) {
        return(sum(cv$wq * pmin(pmax(t - seq_len(win) + 1, 0), 1)))
      }
      if (cv$growth == 0) {
        return(t / win)
      }
      return(expm1(cv$growth * t) / expm1(cv$growth * win))
    }
    tlo <- 0.7
    thi <- 4.3
    mass <- cdf(thi) - cdf(tlo)
    for (pos in c(0.05, 0.3, 0.5, 0.9)) {
      at <- fns$epidisttree_latent_root_place(
        pos, tlo, thi, win, cv$growth, cv$wq
      )
      expect_gte(at[1], tlo)
      expect_lte(at[1], thi)
      expect_equal(cdf(at[1]), cdf(tlo) + pos * mass, label = name)
      expect_equal(exp(at[2]), mass, label = name)
    }
  }
})

test_that("a root is placed on days that hold little of its distribution", {
  # A range of a recorded root can be where the root is very unlikely. Its
  # probability is under 1e-13 here, and is worked out on the log scale.
  data <- suppressWarnings(
    latent_data(latent_delays("star"), as.Date("2025-01-15"), 10L)
  )
  fns <- compile_edt_functions(data)
  win <- 30L
  day <- seq_len(win)
  tlo <- 0.7
  thi <- 2.3
  # A root that falls is the mirror image of one that grows.
  log_sum <- function(x) max(x) + log(sum(exp(x - max(x))))
  held <- pmin(thi, day) - pmax(tlo, day - 1)
  on <- held > 0
  rate <- 1.2
  want <- list(
    curve = log_sum(rate * day[on] + log(held[on])) - log_sum(rate * day),
    growth = rate * (thi - win) + log1p(-exp(-rate * (thi - tlo))) -
      log1p(-exp(-rate * win))
  )
  for (name in names(want)) {
    expect_lt(want[[name]], log(1e-13), label = name)
    for (falls in c(FALSE, TRUE)) {
      sign <- if (falls) -1 else 1
      wq <- exp(sign * rate * day - max(sign * rate * day))
      ends <- if (falls) win - c(thi, tlo) else c(tlo, thi)
      for (pos in c(0.05, 0.5, 0.95)) {
        at <- fns$epidisttree_latent_root_place(
          pos, ends[1], ends[2], win,
          if (name == "growth") sign * rate else 0,
          if (name == "curve") wq / sum(wq) else numeric(0)
        )
        label <- paste(name, if (falls) "falls" else "grows", pos)
        expect_equal(at[2], want[[name]], tolerance = 1e-10, label = label)
        expect_gt(at[1], ends[1], label = label)
        expect_lt(at[1], ends[2], label = label)
      }
    }
  }
})

test_that("the latent quantile inverts the delay's distribution function", {
  value <- c(
    mu = 1.2, sigma = 0.6, shape = 2.5, muoh = 1.8, sigmaoh = 0.5,
    Qoh = 1.3, shapeoh = 1.7, perror = 0.1, pmiss = 0.2
  )
  families <- list(
    epidisttree_family("lognormal", oh = "gamma"),
    epidisttree_family("weibull", oh = "exponential"),
    epidisttree_family("gamma", oh = "weibull"),
    epidisttree_family("lognormal", oh = "gengamma")
  )
  for (family in families) {
    delays <- with_families(
      epidisttree_delays(
        c("onset", "onset"), c("report", "hosp"),
        name = c("a", "oh")
      ),
      family
    )
    data <- latent_data(delays, Inf, 40L)
    spec <- .edt_dpar_spec(data)
    fixed <- spec$dpars %in% names(.edt_fixed(data))
    dp <- stats::setNames(as.list(rep(0.1, length(spec$dpars))), spec$dpars)
    dp[names(value)[names(value) %in% spec$dpars]] <-
      as.list(value[names(value) %in% spec$dpars])
    code <- paste(
      "real latent_test_quantile(int k, int i, edt_dpars_decl, real p,",
      "real lnorm, int D) {",
      "return epidisttree_latent_quantile(",
      "k, i, edt_dpars_pack, log(p), lnorm, D);",
      "}"
    )
    code <- gsub(
      "edt_dpars_decl",
      toString(paste(ifelse(fixed, "real", "vector"), spec$dpars)),
      code,
      fixed = TRUE
    )
    code <- gsub("edt_dpars_pack", toString(spec$dpars), code, fixed = TRUE)
    fns <- compile_edt_functions(data, extra = code)
    lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
      list(i = 1L), dp, list(Dk = c(40L, 40L))
    ))
    for (k in 1:2) {
      for (p in c(1e-30, 1e-12, 1e-4, 0.01, 0.2, 0.5, 0.9, 0.999)) {
        q <- do.call(fns$latent_test_quantile, c(
          list(k = k, i = 1L), dp, list(p = p, lnorm = lnorm[k], D = 40L)
        ))
        lcdf <- do.call(fns$epidisttree_delay_lcdf_k, c(
          list(k = k, i = 1L), dp, list(x = q)
        )) - lnorm[k]
        # The quantile stops at exp(-20) days.
        if (q > exp(-19.9)) {
          expect_equal(exp(lcdf - log(p)), 1, tolerance = 1e-5)
        }
      }
    }
  }
})

test_that("the latent quantile has a gradient far into the upper tail", {
  # The search for the quantile of a short delay with a small shape can step to
  # a lag where the distribution function rounds to 1.
  delays <- with_families(
    epidisttree_delays(
      c("onset", "onset"), c("report", "hosp"),
      name = c("a", "oh")
    ),
    epidisttree_family("lognormal", oh = "gamma")
  )
  data <- latent_data(delays, Inf, 40L)
  spec <- .edt_dpar_spec(data)
  fixed <- spec$dpars %in% names(.edt_fixed(data))
  dp <- ifelse(fixed, "0.1", "[0.1]'")
  dp[spec$dpars == "muoh"] <- "[exp(log_mean[j])]'"
  dp[spec$dpars == "shapeoh"] <- "[exp(log_shape[j])]'"
  points <- expand.grid(
    mean = c(0.05, 0.1, 0.2), shape = c(0.2, 0.35, 0.4, 2),
    above = c(1e-12, 1e-6, 0.1)
  )
  code <- paste(
    edt_functions_code(data),
    "data { int n; vector[n] above; }",
    "parameters { vector[n] log_mean; vector[n] log_shape; }",
    "model { for (j in 1:n) { target += epidisttree_latent_quantile(",
    "2, 1,", toString(dp), ", log1m(above[j]), 0, 40); } }",
    sep = "\n"
  )
  model <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code))
  # `diagnose()` stops when its own numerical gradient differs by `error`. That
  # one is mostly rounding this far into the tail, so the gradient is checked
  # against the exact one below.
  gradients <- model$diagnose(
    error = 1e6, data = list(n = nrow(points), above = points$above), seed = 1,
    init = list(list(
      log_mean = log(points$mean), log_shape = log(points$shape)
    ))
  )$gradients()
  expect_identical(nrow(gradients), 2L * nrow(points))
  expect_true(all(is.finite(gradients$model)))
  # The mean only scales a gamma delay, so the derivative of the quantile with
  # respect to the log of the mean is the quantile.
  expect_equal(
    gradients$model[seq_len(nrow(points))],
    stats::qgamma(
      points$above, points$shape, points$shape / points$mean,
      lower.tail = FALSE
    ),
    tolerance = 1e-3
  )
})

test_that("a lag near 0 has a gradient where its probability rounds to 0", {
  # Each delay is narrow. The probability of a lag this short is below the
  # smallest number a double can hold for the lognormal and the gamma, and its
  # complement rounds to 1 for the Weibull.
  delays <- with_families(
    epidisttree_delays(
      c("onset", "onset", "onset"), c("report", "hosp", "death"),
      name = c("a", "oh", "od")
    ),
    epidisttree_family("lognormal", oh = "gamma", od = "weibull")
  )
  data <- latent_data(delays, Inf, 60L)
  spec <- .edt_dpar_spec(data)
  fixed <- spec$dpars %in% names(.edt_fixed(data))
  dp <- stats::setNames(ifelse(fixed, "0.1", "[0.1]'"), spec$dpars)
  for (k in 1:3) {
    dp[spec$delay[[k]]] <- c(
      sprintf(if (k == 1) "[loc[%d]]'" else "[exp(loc[%d])]'", k),
      sprintf("[exp(log_width[%d])]'", k)
    )
  }
  at <- toString(dp)
  code <- paste(
    edt_functions_code(data),
    "data { int what; int k; real lag; }",
    "parameters { vector[3] loc; vector[3] log_width; }",
    "model {",
    "  if (what == 1) {",
    "    target += epidisttree_latent_delay_place(",
    "      k, 1,", at, ", 0.5, lag, 60, 60, 0)[1];",
    "  } else if (what == 2) {",
    "    target += log_sum_exp(0, epidisttree_latent_delay_place(",
    "      k, 1,", at, ", 0.5, 0, lag, 60, 0)[2]);",
    "  } else if (what == 3) {",
    "    target += epidisttree_latent_cum(k, 1,", at, ", lag, 60, 0);",
    "  } else {",
    "    target += epidisttree_latent_quantile(k, 1,", at, ", -690, 0, 60);",
    "  }",
    "}",
    sep = "\n"
  )
  # Built with the primarycensored header, as `epidist()` builds a fit.
  model <- compile_cmdstan_model(
    code,
    user_header = primarycensored::pcd_stan_header()
  )
  # The derivatives with respect to the log of the scale and of the width. A
  # start with a gradient that is not finite stops `diagnose()`.
  gradient <- function(what, k, width) {
    fit <- tryCatch(
      model$diagnose(
        data = list(what = what, k = k, lag = 1e-3), seed = 1,
        init = list(list(loc = rep(log(5), 3), log_width = rep(log(width), 3))),
        error = 1e6
      ),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      return(c(NA, NA))
    }
    return(fit$gradients()$model[c(k, k + 3)])
  }
  width <- c(lognormal = 0.15, gamma = 100, weibull = 6)
  # The start of the range has no probability before it, so the lag is the
  # median, whose derivative with respect to the log of the scale is itself.
  median <- c(
    5, stats::qgamma(0.5, width[2], width[2] / 5),
    stats::qweibull(0.5, width[3], 5 / gamma(1 + 1 / width[3]))
  )
  for (k in 1:3) {
    family <- names(width)[k]
    placed <- gradient(1L, k, width[k])
    expect_true(is.finite(placed[2]), label = paste("start,", family))
    expect_equal(
      placed[1], median[k],
      tolerance = 1e-6, label = paste("start,", family)
    )
    # A range that ends there, and the distribution function, add nothing.
    expect_equal(
      gradient(2L, k, width[k]), c(0, 0),
      tolerance = 1e-12, label = paste("end,", family)
    )
    expect_equal(
      gradient(3L, k, width[k]), c(0, 0),
      tolerance = 1e-12, label = paste("distribution function,", family)
    )
  }
  # The search for a lag this far down, which only the gamma needs.
  expect_equal(
    gradient(4L, 2L, 500)[1],
    stats::qgamma(-690, 500, 500 / 5, log.p = TRUE),
    tolerance = 1e-6, label = "search, gamma"
  )
})

test_that("a narrow gamma delay has a gradient at every lag", {
  # `z` is the lag in units of the gamma's scale. The gradient of Stan's
  # `gamma_lcdf()` is not a number where it is above about 708, which a narrow
  # delay reaches at its maximum or, for a shape of 800, at its mean.
  points <- rbind(
    expand.grid(shape = c(12, 60, 100), z = c(650, 720, 2000)),
    expand.grid(shape = c(500, 800, 3000), z = c(690, 720, 850, 2950, 3100)),
    expand.grid(shape = 1e5, z = c(9.9e4, 1.01e5))
  )
  n <- nrow(points)
  delays <- with_families(
    epidisttree_delays(
      c("onset", "onset", "onset"), c("report", "hosp", "death"),
      name = c("a", "oh", "od")
    ),
    epidisttree_family("lognormal", oh = "gamma", od = "gengamma")
  )
  data <- latent_data(delays, Inf, 60L)
  spec <- .edt_dpar_spec(data)
  fixed <- spec$dpars %in% names(.edt_fixed(data))
  dp <- stats::setNames(ifelse(fixed, "0.1", "[0.1]'"), spec$dpars)
  dp[c("muoh", "shapeoh")] <- c("[exp(p[1, j])]'", "[exp(p[2, j])]'")
  dp[c("muod", "sigmaod", "Qod")] <- c(
    "[p[3, j]]'", "[exp(p[4, j])]'", "[exp(p[5, j])]'"
  )
  code <- paste(
    edt_functions_code(data),
    "data { int n; vector[n] lag; int m; vector[m] above; }",
    "parameters { matrix[5, n] p; matrix[5, m] q; }",
    "model {",
    "for (j in 1:n) for (k in 2:3) {",
    "target += epidisttree_delay_lcdf_k(k, 1,", toString(dp), ", lag[j]); }",
    "for (j in 1:m) for (k in 2:3) {",
    "target += epidisttree_latent_quantile(k, 1,",
    gsub("p[", "q[", toString(dp), fixed = TRUE),
    ", log1m(above[j]), 0, 60); }",
    "}",
    sep = "\n"
  )
  model <- compile_cmdstan_model(
    code,
    user_header = primarycensored::pcd_stan_header()
  )
  # Both delays are the same gamma at each point, with a mean of 5 days. The
  # generalised gamma of location `mu`, scale `sigma` and shape `Q` has
  # `1 / Q^2` as its gamma shape.
  lag <- 5 * points$z / points$shape
  pars <- function(shape) {
    return(rbind(log(5), log(shape), log(5), -log(shape) / 2, -log(shape) / 2))
  }
  p <- pars(points$shape)
  # The lags with little of the delay after them.
  tail <- expand.grid(shape = c(800, 1000, 1e5), above = c(0.1, 1e-3, 1e-10))
  gradients <- model$diagnose(
    data = list(n = n, lag = lag, m = nrow(tail), above = tail$above),
    init = list(list(p = p, q = pars(tail$shape))), seed = 1, error = 1e6
  )$gradients()$model
  exact <- function(p) {
    k <- exp(-2 * p[5, ])
    z <- k * exp(exp(p[5, ] - p[4, ]) * (log(lag) - p[3, ]))
    return(
      stats::pgamma(lag, exp(p[2, ]), exp(p[2, ] - p[1, ]), log.p = TRUE) +
        stats::pgamma(z, k, log.p = TRUE)
    )
  }
  slope <- t(vapply(1:5, function(i) {
    at <- function(h) {
      p[i, ] <- p[i, ] + h
      return(exact(p))
    }
    h <- 1e-4
    return((8 * (at(h) - at(-h)) - (at(2 * h) - at(-2 * h))) / (12 * h))
  }, numeric(n)))
  expect_length(gradients, 5L * (n + nrow(tail)))
  expect_true(all(is.finite(gradients)))
  # Each derivative is compared on its own. Those below 1e-6 have a relative
  # error that is only rounding of the numerical derivative.
  found <- gradients[seq_len(5L * n)]
  expect_lt(max(abs(found - slope) / pmax(abs(slope), 1e-6)), 1e-5)
  # The mean only scales the delay, so the derivative of the quantile with
  # respect to the log of the mean is the quantile. The location of the
  # generalised gamma scales it too.
  found <- matrix(gradients[-seq_len(5L * n)], 5)
  exact <- stats::qgamma(
    tail$above, tail$shape, tail$shape / 5,
    lower.tail = FALSE
  )
  expect_lt(max(abs(found[1, ] / exact - 1)), 1e-6)
  expect_lt(max(abs(found[3, ] / exact - 1)), 1e-6)
})
