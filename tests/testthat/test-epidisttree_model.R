test_that("as_epidist_tree_model() stores relative dates", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, NA)),
    report = as.Date(c("2025-01-04", "2025-01-06", NA)),
    hosp = as.Date(c(NA, "2025-01-05", NA)),
    age = c(10, 20, 30)
  )
  expect_message(
    as_epidist_tree_model(
      ll, delays,
      obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
    ),
    "no recorded dates"
  )
  d <- suppressMessages(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  ))
  expect_s3_class(d, "epidist_tree_model")
  expect_identical(nrow(d), 2L)
  expect_identical(d$edt_d1, c(0L, .edt_missing_date))
  expect_identical(d$edt_d2, c(3L, 1L))
  expect_identical(d$edt_d3, c(.edt_missing_date, 0L))
  expect_identical(d$edt_tobs, c(9L, 5L))
  expect_identical(d$age, c(10, 20))
  # Wrong dates start on the earliest day a root can fall on. The first row
  # records its onset on 1 January, and the second row's root is on or after
  # its report less 5 days.
  expect_identical(d$edt_win[1], 10L)
})

test_that("as_epidist_tree_model() keeps distant observation times", {
  # A wrong date lets the root fall anywhere up to the observation time, so
  # it matters however far it is from the records.
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02")
  )
  d <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-06-01"), max_delay = 5, primary = "uniform"
  )
  expect_identical(d$edt_tobs, 151L)
  expect_identical(d$edt_win, 152L)
  expect_error(
    as_epidist_tree_model(
      ll, delays,
      date_min = as.Date("2025-01-02"), primary = "uniform",
      max_delay = 10
    ),
    "earliest recorded date"
  )
})

test_that("as_epidist_tree_model() checks its inputs", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08")
  )
  expect_error(
    as_epidist_tree_model(
      ll, delays,
      obs_date = as.Date("2025-01-06"), primary = "uniform",
      max_delay = 10
    ),
    "on or before"
  )
  grouped <- epidisttree_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("a", "b"), "b")
  )
  ll2 <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08"),
    death = as.Date("2025-01-09"), grp = "a", stringsAsFactors = FALSE
  )
  expect_error(as_epidist_tree_model(
    ll2, grouped,
    primary = "uniform",
    max_delay = 10
  ), "pathway")
  expect_error(
    as_epidist_tree_model(
      ll2, grouped,
      pathway = "grp", primary = "uniform",
      max_delay = 10
    ),
    "not in any of their possible pathways"
  )
})

test_that("transforming the data aggregates identical patterns", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-01")),
    report = as.Date(c("2025-01-03", "2025-01-04", "2025-01-03"))
  )
  d <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-03-01"), date_min = as.Date("2024-12-01"),
    max_delay = 5, primary = "uniform"
  )
  fam <- epidist::epidist_family(d, epidist::lognormal())
  form <- epidist::epidist_formula(d, fam, mu ~ 1)
  expect_message(
    epidist::epidist_transform_data_model(d, fam, form),
    "3 individuals to 2"
  )
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(d, fam, form)
  )
  expect_identical(sum(agg$n), 3)
  expect_s3_class(agg, "epidist_tree_model")
  # The second row has the same relative dates but sits a day later in the
  # root window, so it keeps its own row.
  expect_identical(d$edt_tref, c(-31L, -32L, -31L))
  expect_identical(d$edt_tobs, c(59L, 58L, 59L))
})

test_that("covariates in dpar formulas survive aggregation", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-01", "2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", "2025-01-03", "2025-01-03", "2025-01-04")),
    site = c("b", "a", "b", "a"),
    age = c(1, 1, 1, 2),
    stringsAsFactors = FALSE
  )
  d <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-03-01"), max_delay = 5, primary = "uniform"
  )
  fam <- epidist::epidist_family(d, epidist::lognormal())
  form <- epidist::epidist_formula(
    d, fam, brms::bf(mu ~ 1, sigma ~ age, perror ~ site)
  )
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(d, fam, form)
  )
  expect_true(all(c("site", "age") %in% names(agg)))
  expect_identical(sum(agg$n), 4)
  expect_identical(nrow(agg), 3L)
  # Rows are sorted by stratum, and each stratum's first row is recorded.
  expect_false(is.unsorted(agg$edt_stratum))
  srow <- attr(agg, "edt_srow")
  expect_identical(agg$edt_stratum[srow], seq_along(srow))
  expect_identical(srow, match(seq_along(srow), agg$edt_stratum))
  # The lpmf reads each stratum's block of rows and its pathways.
  strata <- .edt_strata(agg)
  expect_identical(strata$range[, 1], srow)
  expect_identical(
    strata$range[, 2], c(srow[-1] - 1L, nrow(agg))
  )
  expect_identical(strata$paths, matrix(1L, length(srow), 1))
  # Rows without individuals, as in the root window, are left out, and
  # strata must be in blocks.
  agg$n[nrow(agg)] <- 0
  expect_identical(.edt_strata(agg)$range[length(srow), 1:2], c(1L, 0L))
  agg$edt_stratum <- c(1L, 2L, 1L)
  agg$n <- 1
  expect_error(.edt_strata(agg), "contiguous")

  # Covariates on per-event missingness and on growth are kept too.
  cases <- list(
    list(args = list(), dpar = "pmissreport"),
    list(args = list(primary = "expgrowth"), dpar = "pgrowth")
  )
  for (case in cases) {
    d <- do.call(as_epidist_tree_model, c(
      list(ll, delays, obs_date = as.Date("2025-03-01"), max_delay = 5),
      case$args
    ))
    fam <- epidist::epidist_family(d, epidist::lognormal())
    form <- epidist::epidist_formula(
      d, fam, brms::bf(mu ~ 1, stats::as.formula(paste(case$dpar, "~ site")))
    )
    agg <- suppressMessages(
      epidist::epidist_transform_data_model(d, fam, form)
    )
    expect_true("site" %in% names(agg), label = case$dpar)
    expect_identical(max(agg$edt_stratum), 2L, label = case$dpar)
  }
})

test_that("strata share each delay's pmf by that delay's covariates", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date("2025-01-01") + c(0, 0, 0, 1, 2),
    report = as.Date("2025-01-03") + c(0, 1, 2, 3, 4),
    hosp = as.Date("2025-01-04") + c(0, 1, 2, 3, 4),
    site = c("b", "a", "b", "a", "c"),
    age = c(1, 1, 2, 2, 1),
    stringsAsFactors = FALSE
  )
  agg_of <- function(form, ...) {
    d <- as_epidist_tree_model(
      ll, delays,
      obs_date = as.Date("2025-03-01"), max_delay = 5, ...
    )
    fam <- epidist::epidist_family(d, epidist::lognormal())
    form <- epidist::epidist_formula(d, fam, form)
    return(suppressMessages(
      epidist::epidist_transform_data_model(d, fam, form)
    ))
  }
  # Every row is its own stratum, but the first delay varies only by age
  # and the second by nothing.
  agg <- agg_of(
    brms::bf(mu ~ age, perror ~ site + age),
    primary = "uniform"
  )
  pmf <- .edt_strata(agg)$pmf
  expect_identical(dim(pmf), c(5L, 2L))
  srow <- attr(agg, "edt_srow")
  expect_identical(pmf[, 1], match(agg$age[srow], unique(agg$age[srow])))
  expect_identical(pmf[, 2], rep(1L, 5))
  # Strata are ordered so a delay with few pmfs changes least often.
  expect_false(is.unsorted(pmf[, 1]))
  # With growth the pmfs depend on the growth rate too.
  agg <- agg_of(
    brms::bf(mu ~ 1, pgrowth ~ site),
    primary = "expgrowth"
  )
  pmf <- .edt_strata(agg)$pmf
  site <- agg$site[attr(agg, "edt_srow")]
  expect_identical(pmf[, 1], match(site, unique(site)))
  expect_identical(pmf[, 2], pmf[, 1])
  # Without covariates there is one stratum and one pmf per delay.
  expect_identical(
    .edt_strata(agg_of(mu ~ 1, primary = "uniform"))$pmf, matrix(1L, 1, 2)
  )
})

test_that("strata split rows by observation window", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", "2025-01-03", "2025-01-04")),
    obs = as.Date(c("2025-01-10", "2025-01-20", "2025-01-10"))
  )
  agg_of <- function(obs_date) {
    d <- as_epidist_tree_model(
      ll, delays,
      obs_date = obs_date, max_delay = 5, primary = "uniform"
    )
    fam <- epidist::epidist_family(d, epidist::lognormal())
    form <- epidist::epidist_formula(d, fam, mu ~ 1)
    return(suppressMessages(
      epidist::epidist_transform_data_model(d, fam, form)
    ))
  }
  agg <- agg_of("obs")
  expect_identical(max(agg$edt_stratum), 2L)
  expect_length(unique(agg$edt_win[agg$edt_stratum == 1L]), 1L)
  # With one observation time every row shares a window, so strata stay
  # coarse.
  expect_identical(max(agg_of(NULL)$edt_stratum), 1L)
})

test_that("each event has error and missingness offsets", {
  delays <- with_families(
    epidisttree_delays(c("onset", "onset"), c("report", "hosp_date"))
  )
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp_date = as.Date(NA)
  )
  d <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), primary = "uniform",
    max_delay = 10
  )
  spec <- .edt_dpar_spec(d)
  offsets <- c(
    "perroronset", "perrorreport", "perrorhospdate",
    "pmissonset", "pmissreport", "pmisshospdate"
  )
  expect_identical(unlist(spec$offsets, use.names = FALSE), offsets)
  expect_true(all(c("perror", "pmiss", offsets) %in% spec$dpars))
  at <- spec$dpars %in% offsets
  expect_true(all(spec$links[at] == "identity"))
  expect_true(all(is.na(spec$lb[at]) & is.na(spec$ub[at])))
  expect_identical(spec$links[spec$dpars == "pmiss"], "logit")
  expect_identical(spec$lb[spec$dpars == "pmiss"], 0)
  prior <- epidist::epidist_model_prior(d, NULL)
  expect_true(all(c("perror", "pmiss", offsets) %in% prior$dpar))
})

test_that("an entry event sets the root window and is checked", {
  delays <- epidisttree_delays(c("onset", "hosp"), c("hosp", "death"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-03", NA)),
    hosp = as.Date(c("2025-01-05", "2025-01-06")),
    death = as.Date(NA)
  )
  d <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"),
    date_min = as.Date("2025-01-01"), entry = "hosp", primary = "uniform",
    max_delay = 10
  )
  expect_identical(attr(d, "entry"), "hosp")
  expect_identical(d$edt_win, c(10L, 10L))
  plain <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), max_delay = 30, primary = "uniform"
  )
  expect_null(attr(plain, "entry"))
  # The root window spans date_min to obs_date, which defaults to the
  # latest recorded date. By default it starts on the earliest day a root
  # can fall on, which is the second row's hosp on 6 January less 30 days.
  expect_identical(plain$edt_win, c(4L + 30L + 1L, 4L + 30L + 1L))
  retro <- as_epidist_tree_model(
    ll, delays,
    max_delay = 30, primary = "uniform"
  )
  expect_identical(retro$edt_win, c(30L + 1L, 30L + 1L))
  expect_error(
    as_epidist_tree_model(
      ll, delays,
      obs_date = as.Date("2025-01-10"), entry = "admission",
      primary = "uniform",
      max_delay = 10
    ),
    "entry"
  )
  expect_no_error(
    as_epidist_tree_model(
      ll, delays,
      entry = "hosp", primary = "uniform",
      max_delay = 10
    )
  )
  grouped <- epidisttree_delays(
    c("onset", "onset"), c("report", "hosp"),
    pathway = list(c("a", "b"), "b")
  )
  ll2 <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08"),
    hosp = as.Date(NA), grp = "b", stringsAsFactors = FALSE
  )
  expect_error(
    as_epidist_tree_model(
      ll2, grouped,
      pathway = "grp", obs_date = as.Date("2025-01-10"), entry = "hosp",
      primary = "uniform",
      max_delay = 10
    ),
    "every pathway"
  )
})

test_that("every row has an observation time", {
  delays <- with_families(
    epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  )
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", NA)),
    hosp = as.Date(c(NA, "2025-01-04"))
  )
  rt <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  )
  expect_true("pmissonset" %in% .edt_dpar_spec(rt)$dpars)
  expect_identical(rt$edt_tobs, c(9L, 8L))
  expect_null(attr(rt, "type"))
  retro <- as_epidist_tree_model(
    ll, delays,
    max_delay = 5, primary = "uniform"
  )
  # By default the observation time is the latest recorded date.
  expect_true("pmissonset" %in% .edt_dpar_spec(retro)$dpars)
  expect_true(
    "pmissonset" %in% epidist::epidist_model_prior(retro, NULL)$dpar
  )
  expect_identical(retro$edt_win, c(4L, 4L))
  expect_identical(
    as.integer(attr(retro, "obs_date")), as.integer(as.Date("2025-01-04"))
  )
  expect_identical(retro$edt_tobs, c(3L, 2L))
  expect_error(
    as_epidist_tree_model(
      ll, delays,
      type = "retrospective", primary = "uniform",
      max_delay = 10
    ),
    "unused argument"
  )
})

test_that("obs_date can name a column of per-row extraction dates", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", NA)),
    hosp = as.Date(c(NA, "2025-01-04")),
    extracted = as.Date(c("2025-01-05", "2025-01-10"))
  )
  d <- as_epidist_tree_model(
    ll, delays,
    obs_date = "extracted", max_delay = 5, primary = "uniform"
  )
  expect_identical(d$edt_tobs, c(4L, 8L))
  expect_identical(as.integer(d$.obs_date), as.integer(ll$extracted))
  # The root window, and the range of wrong dates, are per row.
  expect_identical(d$edt_win, c(5L, 10L))
  expect_identical(
    as.integer(attr(d, "obs_date")), as.integer(as.Date("2025-01-10"))
  )
  one <- as_epidist_tree_model(
    ll[2, ], delays,
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  )
  expect_identical(d$edt_tobs[2], one$edt_tobs)
  ll$extracted[1] <- as.Date("2025-01-02")
  expect_error(
    as_epidist_tree_model(
      ll, delays,
      obs_date = "extracted", primary = "uniform",
      max_delay = 10
    ),
    "on or before"
  )
  ll$extracted[1] <- NA
  expect_error(
    as_epidist_tree_model(
      ll, delays,
      obs_date = "extracted", primary = "uniform",
      max_delay = 10
    )
  )
})

test_that("each model type has default priors for its parameters", {
  delays <- with_families(
    epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  )
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date(NA)
  )
  rt <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), primary = "expgrowth",
    max_delay = 10
  )
  prior <- epidist::epidist_model_prior(rt, NULL)
  expect_true(all(c("perror", "pmissonset", "pgrowth") %in% prior$dpar))
  # The growth rate prior matches epidist's meta model.
  expect_identical(prior$prior[prior$dpar == "pgrowth"], "normal(0, 0.25)")
  retro <- as_epidist_tree_model(
    ll, delays,
    primary = "uniform", max_delay = 10
  )
  prior <- epidist::epidist_model_prior(retro, NULL)
  expect_true(all(c("perror", "pmissonset") %in% prior$dpar))
})

test_that("rows with no recorded date do not set the observation time", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, NA)),
    report = as.Date(c("2025-01-03", NA, NA)),
    extracted = as.Date(c("2025-01-05", NA, "2025-03-01"))
  )
  d <- suppressMessages(
    as_epidist_tree_model(
      ll, delays,
      obs_date = "extracted", max_delay = 30, primary = "uniform"
    )
  )
  expect_identical(nrow(d), 1L)
  expect_identical(
    as.integer(attr(d, "obs_date")), as.integer(as.Date("2025-01-05"))
  )
  expect_identical(d$edt_win[1], 5L)
})

test_that("the default date_min keeps the full root support", {
  # The only recorded date of the first person is a depth-2 leaf on the
  # earliest day, so their root can fall up to 2 * (max_delay - 1) days
  # before it. The default window must not cut that off.
  toy <- toy_structure()
  D <- 5L
  ll <- data.frame(
    onset = as.Date(c(NA, "2025-01-03")),
    report = as.Date(c(NA, "2025-01-05")),
    hosp = as.Date(c(NA, "2025-01-04")),
    death = as.Date(c("2025-01-01", NA))
  )
  data <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = D, primary = "uniform"
  )
  expect_identical(
    as.numeric(attr(data, "date_min")),
    as.numeric(as.Date("2025-01-01")) - 2 * D
  )
  expect_lte(data$edt_tref[1], -2L * (D - 1L))
  dates <- unlist(as.data.frame(data)[1, paste0("edt_d", 1:4)])
  dates[dates == .edt_missing_date] <- NA
  pars <- toy_pars(D)
  up <- upward_of(
    dates, 1L, data$edt_tobs[1], data$edt_tref[1], data$edt_win[1], pars,
    toy$st, D,
    ewin = data$edt_ewin[1]
  )
  root <- up$bel[[up$order[1]]]
  expect_true(all(root[, up$grid >= -2L * (D - 1L) & up$grid <= 0L] > 0))
  for (s in 1:2) {
    expect_equal(
      up$loglik[s],
      brute_loglik(
        dates, 1L, data$edt_tobs[1], data$edt_tref[1], data$edt_win[1], pars,
        toy$st, D,
        s = s
      ),
      tolerance = 1e-10
    )
  }
})

test_that("the default root prior is a smooth curve", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", "2025-01-05"))
  )
  d <- as_epidist_tree_model(ll, delays, max_delay = 5)
  expect_identical(attr(d, "primary"), "curve")
  expect_true(.edt_smooth_curve(d))
})

test_that("the default priors are pinned", {
  delays <- with_families(
    epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  )
  onset <- as.Date("2025-01-01") + 0:9
  ll <- data.frame(onset = onset, report = onset + 2, hosp = onset + 4)
  prior_of <- function(prior, dpar, class = "Intercept") {
    return(prior$prior[prior$dpar == dpar & prior$class == class])
  }
  curve <- suppressMessages(as_epidist_tree_model(ll, delays, max_delay = 10))
  prior <- epidist::epidist_model_prior(curve, NULL)
  expect_identical(prior_of(prior, "perror"), "normal(-3, 1)")
  expect_identical(prior_of(prior, "pmiss"), "normal(-2, 1.5)")
  # Offsets shrink each event towards the shared probability.
  for (dp in c("pmissonset", "perrorreport", "pmisshosp")) {
    expect_identical(prior_of(prior, dp), "normal(0, 1)")
  }
  expect_length(prior_of(prior, "lroot", "sds"), 0)
  expect_identical(prior_of(prior, "lroot"), "constant(0)")
  flat <- suppressMessages(
    as_epidist_tree_model(ll, delays, primary = "uniform", max_delay = 10)
  )
  prior <- epidist::epidist_model_prior(flat, NULL)
  expect_false(any(prior$dpar == "lroot"))
})

# An error family's model pieces: the family, the formula with its fixed
# parameters, the transformed data and the default priors.
error_model <- function(error) {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  onset <- as.Date("2025-01-01") + 0:9
  ll <- data.frame(onset = onset, report = onset + 2, hosp = onset + 4)
  edt_data <- suppressMessages(
    as_epidist_tree_model(ll, delays, primary = "uniform", max_delay = 10)
  )
  fam <- epidist::epidist_family(edt_data, epidisttree_family(error = error))
  f <- epidist::epidist_formula(edt_data, fam, mu ~ 1)
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(edt_data, fam, f)
  )
  return(list(
    family = fam, data = agg, prior = epidist::epidist_model_prior(agg, f)
  ))
}

test_that("an error family sets its parameters, priors and reach", {
  prior_of <- function(prior, dpar) {
    return(prior$prior[prior$dpar == dpar & prior$class == "Intercept"])
  }
  uni <- error_model("uniform")
  expect_false(any(startsWith(uni$family$dpars, "error")))
  expect_identical(attr(uni$data, "error_reach"), 0L)
  lap <- error_model("laplace")
  expect_true("errorscale" %in% lap$family$dpars)
  spec <- .edt_dpar_spec(lap$data)
  expect_identical(spec$links[spec$dpars == "errorscale"], "log")
  expect_identical(prior_of(lap$prior, "errorscale"), "normal(log(3), 0.5)")
  # Where the kernel at the median of the scale prior falls below 1% of its
  # peak.
  expect_identical(attr(lap$data, "error_reach"), 27L)
  nor <- error_model("normal")
  expect_true("errorsd" %in% nor$family$dpars)
  expect_identical(prior_of(nor$prior, "errorsd"), "normal(log(3), 0.5)")
  expect_identical(attr(nor$data, "error_reach"), 18L)
  mix <- error_model(c("uniform", "laplace", "normal"))
  expect_true(all(
    c("errorscale", "errorsd", "errorthetalaplace", "errorthetanormal") %in%
      mix$family$dpars
  ))
  expect_false("errorthetauniform" %in% mix$family$dpars)
  expect_identical(
    prior_of(mix$prior, "errorthetalaplace"), "logistic(0, 1)"
  )
  expect_identical(attr(mix$data, "error_reach"), 27L)
})

test_that("epidisttree_family() checks the error family", {
  expect_identical(epidisttree_family()$error, "uniform")
  expect_identical(
    epidisttree_family(error = c("uniform", "laplace"))$error,
    c("uniform", "laplace")
  )
  expect_error(epidisttree_family(error = "cauchy"), "error")
  expect_error(epidisttree_family(error = c("laplace", "laplace")), "error")
  expect_error(epidisttree_family(error = character(0)), "error")
})

test_that("the Stan code takes each error family", {
  skip_if_no_cmdstan()
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  onset <- as.Date("2025-01-01") + 0:9
  ll <- data.frame(onset = onset, report = onset + 2, hosp = onset + 4)
  data <- suppressMessages(
    as_epidist_tree_model(ll, delays, primary = "uniform", max_delay = 10)
  )
  for (error in list("laplace", c("uniform", "laplace", "normal"))) {
    # The toy window of wrong dates is shorter than the kernel's prior reach.
    make_code <- function() {
      return(suppressMessages(epidist::epidist(
        data,
        family = epidisttree_family(error = error),
        formula = brms::bf(mu ~ 1, errorscale ~ 1), fn = brms::make_stancode
      )))
    }
    expect_warning(make_code(), "so it is cut to")
    code <- suppressWarnings(make_code())
    expect_true(
      stan_syntax_ok(cmdstanr::write_stan_file(code)),
      label = toString(error)
    )
  }
})

events_data <- function() {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, "2025-01-03")),
    report = as.Date(c("2025-01-04", "2025-01-06", "2025-01-07")),
    hosp = as.Date(c(NA, "2025-01-05", NA)),
    site = c("a", "b", "a"),
    stringsAsFactors = FALSE
  )
  return(suppressMessages(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  )))
}

test_that("new_epidist_tree_model() sets the class", {
  out <- new_epidist_tree_model(data.frame(x = 1))
  expect_true(is_epidist_tree_model(out))
  expect_s3_class(out, c("epidist_tree_model", "epidist_data"))
  expect_s3_class(
    events_data(), c(class(out)[1:2], "tbl_df", "tbl", "data.frame"),
    exact = TRUE
  )
})

test_that("epidist_newdata() builds rows to predict from", {
  data <- events_data()
  one <- epidist::epidist_newdata(data)
  expect_s3_class(one, "tbl_df")
  expect_identical(nrow(one), 1L)
  model_cols <- setdiff(names(data), "site")
  expect_true(all(model_cols %in% names(one)))
  expect_false("site" %in% names(one))
  expect_identical(one$n, 1)
  by_site <- epidist::epidist_newdata(data, site)
  expect_identical(by_site$site, c("a", "b"))
  expect_identical(by_site$edt_tobs, rep(data$edt_tobs[1], 2))
})

test_that("plot_epidisttree_events() draws each recorded date", {
  skip_if_not_installed("ggplot2")
  data <- events_data()
  p <- plot_epidisttree_events(data)
  expect_s3_class(p, "ggplot")
  pts <- ggplot2::layer_data(p, 2)
  expect_identical(nrow(pts), 6L)
  built <- p$data
  expect_setequal(
    as.character(built$event), c("onset", "report", "hosp")
  )
  expect_identical(
    built$date[built$event == "hosp"], as.Date("2025-01-05")
  )
  # Individuals are numbered by their earliest recorded date.
  first <- tapply(built$date, built$case, min)
  expect_false(is.unsorted(first))
  line <- plot_epidisttree_events(data, obs_date = as.Date("2025-01-10"))
  expect_length(line$layers, length(p$layers) + 1L)
  expect_length(unique(plot_epidisttree_events(data, n = 2)$data$case), 2L)
  # A row with no recorded dates is left out, with a message.
  empty <- data
  empty$edt_d1[2] <- .edt_missing_date
  empty$edt_d2[2] <- .edt_missing_date
  empty$edt_d3[2] <- .edt_missing_date
  expect_message(plot_epidisttree_events(empty), "no recorded")
  p_empty <- suppressMessages(plot_epidisttree_events(empty))
  expect_length(unique(p_empty$data$case), 2L)
  by_site <- plot_epidisttree_events(data, by = "site")
  expect_true("site" %in% names(by_site$data))
  expect_error(plot_epidisttree_events(data.frame(x = 1)), "epidist_tree_model")
})

test_that("without censoring the root window ends near the last first date", {
  delays <- epidisttree_delays("onset", "report")
  onset <- as.Date("2025-01-01") + 0:9
  ll <- data.frame(onset = onset, report = onset + 2)
  # One wrong report long after every onset.
  ll$report[3] <- as.Date("2025-06-01")
  data <- suppressMessages(as_epidist_tree_model(
    ll, delays,
    obs_date = Inf, max_delay = 10, primary = "uniform"
  ))
  # Days since the epoch, as the window is held in whole days.
  ends <- function(width) {
    return(as.numeric(unique(data$.anchor + data$edt_tref + width - 1L)))
  }
  day <- function(x) as.numeric(as.Date(x))
  # The root window ends at the latest first record, and wrong dates still
  # run to the latest recorded date.
  expect_identical(ends(data$edt_win), day("2025-01-10"))
  expect_identical(ends(data$edt_ewin), day("2025-06-01"))
  # A finite observation time sets both ends, as before.
  fin <- suppressMessages(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-06-10"), max_delay = 10, primary = "uniform"
  ))
  expect_identical(fin$edt_win, fin$edt_ewin)
  # A wrong late date that is its row's only date does not move the end.
  late <- rbind(ll, data.frame(
    onset = as.Date("2025-05-20"), report = as.Date(NA)
  ))
  many <- do.call(rbind, rep(list(ll), 20))
  many <- rbind(many, late[nrow(late), ])
  data_late <- suppressMessages(as_epidist_tree_model(
    many, delays,
    obs_date = Inf, max_delay = 10, primary = "uniform"
  ))
  expect_identical(
    as.numeric(unique(
      data_late$.anchor + data_late$edt_tref + data_late$edt_win - 1L
    )),
    day("2025-01-10")
  )
})

test_that("without censoring a late case can have the right dates", {
  # An ordinary case 40 days after 125 others, with a report 2 days on.
  onset <- as.Date("2025-01-01") + c(rep(0:24, 5), 64)
  data <- suppressMessages(as_epidist_tree_model(
    data.frame(onset = onset, report = onset + 2),
    with_families(epidisttree_delays("onset", "report")),
    obs_date = Inf, max_delay = 10, primary = "uniform"
  ))
  late <- nrow(data)
  loglik <- function(error, perror) {
    attr(data, "error") <- error
    dpars <- list(mu = 1, sigma = 0.5, perror = perror)
    if (error == "laplace") dpars$errorscale <- 2
    return(.edt_log_lik(late, mock_prep(data, dpars)))
  }
  expect_true(is.finite(loglik("laplace", 0.05)))
  # A case that needs a wrong date is less likely in proportion to `perror`.
  expect_equal(
    loglik("uniform", 1e-6), loglik("uniform", 1e-4),
    tolerance = 1e-3
  )
})

test_that("as_epidist_tree_model() dispatches on data, as epidist does", {
  # covr wraps function bodies to count calls, so the generic no longer
  # reads as a bare UseMethod() call under coverage
  if (!identical(Sys.getenv("R_COVR"), "true")) {
    expect_true(utils::isS3stdGeneric(as_epidist_tree_model))
  }
  expect_type(
    utils::getS3method("as_epidist_tree_model", "data.frame"),
    "closure"
  )
  delays <- epidisttree_delays("onset", "report")
  expect_error(as_epidist_tree_model(1:3, delays, max_delay = 10), "data frame")
})

test_that("new_epidist_tree_model() keeps epidist_data and tbl_df", {
  data <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  expect_true(epidist::is_epidist_data(data))
  expect_s3_class(data, "tbl_df")
  expect_identical(
    class(data)[1:3], c("epidist_tree_model", "epidist_data", "tbl_df")
  )
  out <- new_epidist_tree_model(tibble::as_tibble(data))
  expect_s3_class(out, class(data), exact = TRUE)
  kept <- dplyr::filter(data, n > 0)
  expect_s3_class(kept, "epidist_tree_model")
  expect_identical(attr(kept, "delays"), attr(data, "delays"))
})

# The reach of a fit's error kernel, from the Stan data `epidist()` builds
# with `prior`.
fit_reach <- function(error = "laplace", prior = NULL,
                      formula = brms::bf(mu ~ 1), ll = NULL) {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  if (is.null(ll)) {
    onset <- as.Date("2025-01-01") + 0:59
    ll <- data.frame(onset = onset, report = onset + 2, hosp = onset + 4)
  }
  edt_data <- suppressMessages(
    as_epidist_tree_model(ll, delays, primary = "uniform", max_delay = 10)
  )
  sdata <- suppressMessages(epidist::epidist(
    edt_data,
    formula = formula, family = epidisttree_family(error = error),
    prior = prior, fn = brms::make_standata
  ))
  return(sdata$edt_error_reach)
}

test_that("the error kernel's reach follows the prior in use", {
  skip_on_cran()
  default <- fit_reach()
  # The default prior gives the reach of the family on its own.
  expect_identical(default, .edt_error_reach("laplace"))
  expect_identical(
    fit_reach(prior = brms::prior(
      normal(log(3), 0.5),
      class = "Intercept", dpar = "errorscale"
    )),
    default
  )
  # A wider prior on the scale gives a longer reach.
  wide <- fit_reach(prior = brms::prior(
    normal(log(3), 1),
    class = "Intercept", dpar = "errorscale"
  ))
  expect_gt(wide, default)
  # So does a larger centre for the normal kernel.
  expect_gt(
    fit_reach("normal", prior = brms::prior(
      normal(log(6), 0.5),
      class = "Intercept", dpar = "errorsd"
    )),
    fit_reach("normal")
  )
})

test_that("a scale with predictors bounds the reach over the data", {
  skip_on_cran()
  onset <- as.Date("2025-01-01") + 0:59
  ll <- data.frame(
    onset = onset, report = onset + 2, hosp = onset + 4,
    site = rep(c("a", "b"), 30), stringsAsFactors = FALSE
  )
  f <- brms::bf(mu ~ 1, errorscale ~ site)
  b <- brms::prior(normal(0, 1), class = "b", dpar = "errorscale")
  expect_gt(fit_reach(formula = f, prior = b, ll = ll), fit_reach(ll = ll))
  # A flat prior on a coefficient cannot bound the scale.
  expect_warning(fit_reach(formula = f, ll = ll), "flat")
})

test_that("only the fixed effects of a kernel's scale bound the reach", {
  data <- data.frame(n = 1, x = c(-1, 0, 1, 2), h = 1:4, g = c(1, 1, 2, 2))
  prior <- c(
    brms::set_prior(
      "normal(1, 0.5)",
      class = "Intercept", dpar = "errorscale"
    ),
    brms::set_prior("normal(0, 1)", class = "b", dpar = "errorscale")
  )
  bound <- function(formula) {
    return(.edt_scale_bound("errorscale", prior, data, formula))
  }
  of_x <- bound(brms::bf(mu ~ 1, errorscale ~ x))
  none <- bound(brms::bf(mu ~ 1, errorscale ~ 1))
  expect_gt(of_x, none)
  # An interaction with a monotonic effect is not a fixed effect, whichever
  # comes first.
  for (term in list(
    errorscale ~ x + x:mo(h), errorscale ~ x + mo(h):x,
    errorscale ~ x + (1 | g), errorscale ~ x + s(h), errorscale ~ x + gp(h)
  )) {
    expect_warning(
      expect_identical(bound(brms::bf(mu ~ 1, term)), of_x),
      "Only the fixed effects"
    )
  }
  expect_warning(
    expect_identical(bound(brms::bf(mu ~ 1, errorscale ~ x:mo(h))), none),
    "Only the fixed effects"
  )
  # The parameters of a non-linear formula are not coefficients of the scale.
  expect_warning(
    expect_identical(
      bound(brms::bf(mu ~ 1) + brms::nlf(errorscale ~ a * x) +
        brms::lf(a ~ 1)),
      none
    ),
    "non-linear"
  )
})

test_that("an uncentred intercept of a kernel's scale bounds the reach", {
  # The mean of `x` is 10 and its largest value is 12.
  data <- data.frame(n = 1, x = c(8, 9, 11, 12))
  p_hi <- .edt_reach_quantile()
  slope <- brms::set_prior("normal(0, 0.1)", class = "b", dpar = "errorscale")
  size <- stats::qnorm(p_hi, 0, 0.1)
  for (scale in c("errorscale", "errorsd")) {
    slope$dpar <- scale
    level <- brms::set_prior(
      "normal(2, 0.5)",
      class = "b", coef = "Intercept", dpar = scale
    )
    f <- stats::as.formula(paste(scale, "~ x"))
    bound <- function(prior, ...) {
      form <- brms::bf(mu ~ 1) + brms::lf(f, ...)
      return(.edt_scale_bound(scale, prior, data, form))
    }
    want <- stats::qnorm(p_hi, 2, 0.5) + size * 12
    expect_equal(bound(slope + level, center = FALSE), want, tolerance = 1e-12)
    # brms does not centre a sparse design either.
    expect_equal(bound(slope + level, sparse = TRUE), want, tolerance = 1e-12)
    # Without its own prior, it has that of every coefficient.
    expect_equal(
      bound(slope, center = FALSE), size + size * 12,
      tolerance = 1e-12
    )
    # The bound of a centred scale is from the mean of `x`.
    level <- brms::set_prior(
      "normal(2, 0.5)",
      class = "Intercept", dpar = scale
    )
    expect_equal(
      bound(slope + level), stats::qnorm(p_hi, 2, 0.5) + size * 2,
      tolerance = 1e-12
    )
  }
})

test_that("a fixed or constant kernel scale gives its own reach", {
  want <- as.integer(ceiling(2 * log(100)))
  expect_identical(
    fit_reach(formula = brms::bf(mu ~ 1, errorscale = 2)), want
  )
  expect_identical(
    fit_reach(prior = brms::set_prior(
      "constant(log(2))",
      class = "Intercept", dpar = "errorscale"
    )),
    want
  )
})

test_that("a Student t prior on the scale sets the reach", {
  # Its arguments are the degrees of freedom, location and scale.
  s <- exp(log(3) + 0.5 * stats::qt(.edt_reach_quantile(), 3))
  expect_identical(
    fit_reach(prior = brms::set_prior(
      "student_t(3, log(3), 0.5)",
      class = "Intercept", dpar = "errorscale"
    )),
    as.integer(ceiling(s * log(100)))
  )
})

test_that("the Stan code does not depend on the data through the reach", {
  skip_on_cran()
  onset <- as.Date("2025-01-01") + 0:59
  build <- function(x, fn) {
    ll <- data.frame(onset = onset, report = onset + 2, hosp = onset + 4)
    ll$x <- x
    edt_data <- suppressMessages(as_epidist_tree_model(
      ll, epidisttree_delays(c("onset", "onset"), c("report", "hosp")),
      primary = "uniform",
      max_delay = 10
    ))
    return(suppressMessages(epidist::epidist(
      edt_data,
      formula = brms::bf(mu ~ 1, errorscale ~ x),
      family = epidisttree_family(error = "laplace"),
      prior = brms::prior(normal(0, 1), class = "b", dpar = "errorscale"),
      fn = fn
    )))
  }
  narrow <- rep(c(0, 0.1), 30)
  wide <- rep(c(0, 1), 30)
  # The wider predictor gives a longer reach, through the data only.
  expect_gt(
    build(wide, brms::make_standata)$edt_entry_reach[2],
    build(narrow, brms::make_standata)$edt_entry_reach[2]
  )
  expect_identical(
    build(wide, brms::make_stancode), build(narrow, brms::make_stancode)
  )
})

test_that("a reach longer than the window is capped with a warning", {
  huge <- brms::prior(
    normal(log(50), 1),
    class = "Intercept", dpar = "errorscale"
  )
  expect_warning(fit_reach(prior = huge), "window")
  expect_lt(suppressWarnings(fit_reach(prior = huge)), 200L)
})

test_that(".edt_int_array_stanvar declares arrays by dimension name", {
  sv <- function(x, dims, sizes) {
    return(unclass(
      .edt_int_array_stanvar(x, "a", dims, sizes)
    )$a)
  }
  m <- sv(matrix(1:6, 2), "edt_G, 3", list(edt_G = 2))
  expect_identical(m$scode, "array[edt_G, 3] int a;")
  expect_identical(m$pll_args, "data array[,] int a")
  expect_identical(
    sv(array(1:24, c(2, 3, 4)), "a, 3, 2 + a", list(a = 2))$pll_args,
    "data array[,,] int a"
  )
  v <- sv(1:3, "n", list(n = 3))
  expect_identical(v$pll_args, "data array[] int a")
  one <- sv(5L, "n", list(n = 1))
  expect_identical(dim(one$sdata), 1L)
  expect_type(sv(matrix(c(1, 2), 1), "1, 2", list())$sdata, "integer")
  empty <- sv(integer(0), "n", list(n = 0))
  expect_identical(empty$scode, "array[n] int a;")
  expect_identical(dim(empty$sdata), 0L)
  expect_error(sv(c(1, 2.5), "n", list(n = 2)), "whole numbers")
  expect_error(sv(1:3, "n", list(n = 2)), "has dimensions")
})

test_that("the Stan code does not depend on the data size", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  code <- function(n) {
    onset <- as.Date("2025-01-01") + seq_len(n)
    ll <- data.frame(onset = onset, report = onset + 2, hosp = onset + 4)
    linelist <- suppressMessages(
      as_epidist_tree_model(ll, delays, primary = "uniform", max_delay = 10)
    )
    return(suppressMessages(epidist::epidist(
      linelist,
      family = epidisttree_family(),
      formula = brms::bf(mu ~ 1), fn = brms::make_stancode
    )))
  }
  expect_identical(code(10), code(25))
})

test_that("a main formula that names another delay's parameter errors", {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "hosp"),
    name = c("report", "hosp")
  )
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date("2025-01-05"), x = 1
  )
  d <- suppressMessages(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-03-01"), max_delay = 8, primary = "uniform"
  ))
  fam <- epidist::epidist_family(d, epidist::lognormal())
  expect_error(
    epidist::epidist_formula(d, fam, brms::bf(muhosp ~ x)),
    "lf(muhosp ~ x)",
    fixed = TRUE
  )
  expect_error(
    epidist::epidist_formula(d, fam, brms::bf(sigmahosp ~ x)),
    "lf(sigmahosp ~ x)",
    fixed = TRUE
  )
  # Every family's parameters are known, whichever the model has.
  flexible <- epidist::epidist_family(d, epidist::gengamma())
  expect_error(
    epidist::epidist_formula(d, flexible, brms::bf(Qhosp ~ x)),
    "lf(Qhosp ~ x)",
    fixed = TRUE
  )
  # The first delay's own parameter and the lf() form are fine.
  expect_s3_class(
    epidist::epidist_formula(d, fam, brms::bf(mu ~ x)), "brmsformula"
  )
  expect_s3_class(
    epidist::epidist_formula(
      d, fam, brms::bf(mu ~ 1) + brms::lf(muhosp ~ x)
    ),
    "brmsformula"
  )
})

test_that("a delay name that ends a parameter name does not trip the check", {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "hosp"),
    name = c("report", "u")
  )
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date("2025-01-05"), x = 1
  )
  d <- suppressMessages(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-03-01"), max_delay = 8, primary = "uniform"
  ))
  fam <- epidist::epidist_family(d, epidist::lognormal())
  expect_s3_class(
    epidist::epidist_formula(d, fam, brms::bf(mu ~ x)), "brmsformula"
  )
  expect_error(
    epidist::epidist_formula(d, fam, brms::bf(muu ~ x)),
    "lf(muu ~ x)",
    fixed = TRUE
  )
})

test_that("%||% is imported, as base R has it only from 4.4", {
  imports <- parent.env(asNamespace("epidisttree"))
  expect_true(exists("%||%", envir = imports, inherits = FALSE))
})

# The last day of each row's root window, in days since 2025-01-01.
root_end <- function(ll, delays, obs_date = Inf, max_delay = 10,
                     make = as_epidist_tree_model, ...) {
  day <- as.Date("2025-01-01")
  dates <- setdiff(names(ll), "pathway")
  ll[dates] <- lapply(ll[dates], \(x) day + x)
  model_data <- suppressWarnings(suppressMessages(make(
    ll, delays,
    obs_date = obs_date, max_delay = max_delay, primary = "uniform", ...
  )))
  return(
    as.numeric(model_data$.anchor - day) + model_data$edt_tref +
      model_data$edt_win - 1
  )
}

test_that("a late first date needs a second date within the maximum delay", {
  delays <- epidisttree_delays("onset", "report")
  end <- function(onset, report) {
    ll <- data.frame(onset = c(0:9, onset), report = c(0:9 + 2, report))
    return(unique(root_end(ll, delays)))
  }
  # The longest delay is one day less than the maximum delay.
  expect_identical(end(60, 69), 60)
  expect_identical(end(60, 70), 9)
  # A report before the onset is not a possible delay.
  expect_identical(end(60, 59), 9)
  expect_identical(end(60, NA), 9)
  expect_identical(end(NA, 60), 9)
})

test_that("the root window ends at the latest first date when none agree", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(onset = c(0, 5, 20, NA), report = c(NA, 40, NA, 30))
  expect_identical(unique(root_end(ll, delays)), 30)
})

test_that("a date supports the first through the events between them", {
  # Onset to report is only through hospital admission, so up to 18 days.
  chain <- epidisttree_delays(c("onset", "hosp"), c("hosp", "report"))
  end <- function(report) {
    ll <- data.frame(
      onset = c(0:9, 60), hosp = c(0:9 + 1, NA), report = c(0:9 + 2, report)
    )
    return(unique(root_end(ll, chain)))
  }
  expect_identical(end(78), 60)
  expect_identical(end(79), 9)
  # Two events that both follow onset can come in either order.
  fork <- epidisttree_delays(c("onset", "onset"), c("hosp", "report"))
  ll <- data.frame(
    onset = c(0:9, NA), hosp = c(0:9 + 1, 69), report = c(0:9 + 2, 60)
  )
  expect_identical(unique(root_end(ll, fork)), 60)
  ll$hosp[11] <- 70
  expect_identical(unique(root_end(ll, fork)), 9)
})

test_that("a date supports the first on any possible pathway", {
  # Report follows onset within 4 days, or admission within 39 days.
  delays <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "report"),
    pathway = list("c", "h", "h")
  )
  end <- function(pathway) {
    ll <- data.frame(
      onset = c(0:9, 60), report = c(0:9 + 2, 90), hosp = NA_real_
    )
    ll$pathway <- c(rep("c", 10), pathway)
    return(unique(root_end(
      ll, delays,
      pathway = "pathway",
      max_delay = c(onsetreport = 5, onsethosp = 5, hospreport = 40)
    )))
  }
  expect_identical(end("c"), 9)
  expect_identical(end("h"), 60)
  expect_identical(end(NA), 60)
})

test_that("a range supports, and is supported, on any of its days", {
  delays <- epidisttree_delays("onset", "report")
  end <- function(onset, onset_last, report, report_last = report) {
    ll <- data.frame(
      onset = c(0:9, onset), report = c(0:9 + 2, report),
      onset_last = c(0:9, onset_last), report_last = c(0:9 + 2, report_last)
    )
    return(unique(root_end(
      ll, delays,
      upper = c(onset = "onset_last", report = "report_last")
    )))
  }
  # The root can fall on the last day of the range of the onset.
  expect_identical(end(60, 64, 66), 64)
  # Only the last days of the onset are within reach of the report.
  expect_identical(end(60, 64, 73), 64)
  expect_identical(end(60, 64, 74), 9)
  # The report's range starts within reach of the onset.
  expect_identical(end(60, 60, 69, 80), 60)
  # A report inside the range of the onset is the latest the onset can be.
  expect_identical(end(60, 64, 62), 62)
})

test_that("only rows without an observation date use the supported end", {
  delays <- epidisttree_delays("onset", "report")
  # The last row is supported but has an observation date.
  ll <- data.frame(onset = c(0:9, 30, 60), report = c(0:9 + 2, 32, 62))
  ll$obs <- c(rep(Inf, 11), 65)
  expect_identical(
    root_end(ll, delays, obs_date = "obs"), c(rep(30, 11), 65)
  )
})

test_that("the latent model has the same root window", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(onset = c(0:9, 60, 90), report = c(0:9 + 2, 65, NA))
  expect_identical(
    root_end(ll, delays, make = as_epidist_tree_latent_model),
    root_end(ll, delays)
  )
  expect_identical(unique(root_end(ll, delays)), 60)
})

test_that("the latent model has the rows that share covariates together", {
  ll <- data.frame(onset = as.Date("2025-01-01") + 0:8)
  ll$report <- ll$onset + 1:9
  ll$age <- rep(c("old", "young", "mid"), 3)
  ll$site <- rep(letters[1:3], c(1, 4, 4))
  data <- as_epidist_tree_latent_model(
    ll, epidisttree_delays("onset", "report"),
    obs_date = as.Date("2025-02-01"), max_delay = 15, primary = "uniform"
  )
  rows_for <- function(formula, rows = data) {
    fam <- epidist::epidist_family(rows)
    return(epidist::epidist_transform_data_model(
      rows, fam, epidist::epidist_formula(rows, fam, formula)
    ))
  }
  rows <- rows_for(brms::bf(mu ~ age))
  expect_identical(rows$age, rep(c("old", "young", "mid"), each = 3))
  # Each person's row is the one with their dates.
  delay <- rows$edt_d2 - rows$edt_d1
  expect_identical(as.integer(delay[attr(rows, "edt_people")$row]), 1:9)
  # A refit is given these rows, and keeps their order.
  expect_identical(rows_for(brms::bf(mu ~ age), rows)$edt_d2, rows$edt_d2)
  # Without covariates the rows are in the order of the data.
  expect_identical(rows_for(brms::bf(mu ~ 1))$edt_d2, data$edt_d2)
})

test_that("the latent model has the class functions of an epidist model", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-03")),
    report = as.Date(c("2025-01-04", "2025-01-06"))
  )
  marginal <- suppressMessages(as_epidist_tree_model(ll, delays, max_delay = 9))
  latent <- suppressMessages(
    as_epidist_tree_latent_model(ll, delays, max_delay = 9)
  )
  expect_true(is_epidist_tree_latent_model(latent))
  expect_true(is_epidist_tree_model(latent))
  expect_false(is_epidist_tree_latent_model(marginal))
  expect_false(is_epidist_tree_latent_model(ll))
  # The class can be restored after it is dropped, and is not added twice.
  plain <- as.data.frame(latent)
  class(plain) <- "data.frame"
  expect_identical(class(new_epidist_tree_latent_model(plain))[1:3], c(
    "epidist_tree_latent_model", "epidist_tree_model", "epidist_data"
  ))
  expect_identical(new_epidist_tree_latent_model(latent), latent)
  expect_error(new_epidist_tree_latent_model(1), "data.frame")
  expect_error(as_epidist_tree_latent_model(1), "must be a data frame")
})

test_that("`id` must name a column of the data", {
  day <- as.Date("2025-01-01")
  build <- function(id) {
    return(suppressMessages(as_epidist_tree_model(
      data.frame(
        onset = day, report = day + 3, case = "a", stringsAsFactors = FALSE
      ),
      epidisttree_delays("onset", "report"),
      obs_date = Inf, max_delay = 8, primary = "uniform", id = id
    )))
  }
  expect_identical(build("case")$.id, "a")
  expect_error(build("cases"), "cases", fixed = TRUE)
  expect_error(build(c("case", "onset")), "id", fixed = TRUE)
})
