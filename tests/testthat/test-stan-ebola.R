skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("Stan delay pmfs are finite and match R in the upper tail", {
  fns <- ebola_fns()
  D <- 60L
  id <- primarycensored::pcd_stan_dist_id("gamma")
  for (p in tail_pars) {
    pmf <- fns$epidisttree_delay_pmf(
      D, id, c(p[2], p[2] / p[1]), 1L, numeric(0)
    )
    expect_true(all(is.finite(pmf)), label = toString(p))
    expect_equal(pmf, .edt_pmf("gamma", list(p[1], p[2]), D)[1, ],
      tolerance = 1e-8, label = toString(p)
    )
  }
})

test_that("Stan delay pmfs match primarycensored far into the tail", {
  # Delays whose upper tail gave NaN in primarycensored's sone pmf (#126).
  fns <- ebola_fns()
  D <- 60L
  cases <- list(
    list(
      dist = "gamma", params = c(30, 3), pdist = stats::pgamma,
      args = list(shape = 30, rate = 3)
    ),
    list(
      dist = "weibull", params = c(1.5, 5), pdist = stats::pweibull,
      args = list(shape = 1.5, scale = 5)
    )
  )
  for (x in cases) {
    pmf <- fns$epidisttree_delay_pmf(
      D, primarycensored::pcd_stan_dist_id(x$dist), x$params, 1L, numeric(0)
    )
    expect_true(all(is.finite(pmf)), label = x$dist)
    ref <- do.call(primarycensored::dpcens, c(
      list(x = 0:(D - 1), pdist = x$pdist, pwindow = 1, swindow = 1, D = D),
      x$args
    ))
    expect_equal(pmf, ref, tolerance = 1e-8, label = x$dist)
  }
})

test_that("the Stan lpmf is finite with a pmf tail that rounds badly", {
  # One community case, onset then report, at the first initial values that
  # gave a NaN log density for the Ebola model.
  fns <- ebola_fns()
  delays <- ebola_delays()
  st <- .edt_delay_structure(delays)
  D <- 60L
  dates <- c(
    case_report = 3L, hospitalisation = NA, onset = 0L,
    outcome_report = NA
  )[st$events]
  g <- match("community-alive", st$pathways)
  tobs <- 10L
  mu <- c(1.34, 1.68, 2.11, 2.39)
  shape <- c(5.92, 0.308, 2.94, 7.15)
  pars <- list(
    pmf = lapply(1:4, function(k) {
      return(.edt_pmf("gamma", list(mu[k], shape[k]), D))
    }),
    perror = 0.382, pmiss = 0.752
  )
  up <- upward_of(dates, g, tobs, 0L, 1L, pars, st, D)
  sd <- dates
  sd[is.na(sd)] <- .edt_missing_date
  one <- ebola_one()
  dp <- c(as.list(rbind(mu, shape)), pars$perror, pars$pmiss)
  names(dp) <- .edt_dpar_spec(one)$dpars[seq_along(dp)]
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(
    one, dp,
    dates = matrix(sd, 1), strata = one_stratum(1L, nrow(st$active), 4L),
    index = idx_args(matrix(sd, 1), g, tobs, st, D, 4L),
    y = 2L, g = g, tobs = tobs, tcens = tobs, tref = 0L, win = 1L,
    ewin = 1L, stratum = 1L, w = 1
  ))
  expect_true(is.finite(lp))
  expect_equal(lp, up$loglik, tolerance = 1e-6)
})

test_that("every row of an Ebola-like line list has a finite likelihood", {
  fns <- ebola_fns()
  delays <- ebola_delays()
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  ll <- data.frame(
    stringsAsFactors = FALSE,
    pathway = rep(
      c(
        "community-alive", "community-dead", "hospitalised-alive",
        "hospitalised-dead"
      ),
      each = 4
    ),
    onset = d(c(0, NA, 5, 40, 0, 2, NA, 10, 0, 3, NA, 1, 0, 6, NA, 44)),
    case_report = d(c(4, 3, 2, NA, NA, 5, 8, 10, 3, NA, 0, 2, 2, 9, NA, NA)),
    hospitalisation = d(c(
      NA, NA, NA, NA, NA, NA, NA, NA, 4, 5, NA, 30, 3, NA, 1, 45
    )),
    outcome_report = d(c(
      NA, NA, NA, NA, 9, NA, 70, 12, 20, NA, 6, NA, 11, 40, 2, NA
    ))
  )
  ll$outcome_report[ll$pathway == "community-alive"] <- as.Date(NA)
  D <- 60L
  id <- primarycensored::pcd_stan_dist_id("gamma")
  for (rt in c(TRUE, FALSE)) {
    edt_data <- as_epidist_tree_model(
      ll, delays,
      pathway = "pathway", obs_date = if (rt) d(75) else Inf, max_delay = D,
      primary = "uniform"
    )
    st <- attr(edt_data, "structure")
    for (p in tail_pars) {
      pmf <- lapply(1:4, function(k) {
        return(fns$epidisttree_delay_pmf(
          D, id, c(p[2], p[2] / p[1]), 1L, numeric(0)
        ))
      })
      ll_stan <- vapply(seq_len(nrow(edt_data)), function(i) {
        return(stan_ll(
          fns,
          as.integer(data_dates(edt_data)[i, ]), edt_data$edt_pathway[i],
          edt_data$edt_tobs[i], 0L, 1L, pmf, 0.1, 1, no_kernel(), numeric(0),
          rep(0.2, length(st$events)), 0, 0L, numeric(1),
          rows(st$active), rows(st$parent), rows(st$pdelay),
          rows(st$order), st$depth,
          st$depth * (D - 1L), D, 0L
        ))
      }, numeric(1))
      expect_true(all(is.finite(ll_stan)), label = paste(toString(p), rt))
    }
  }
})

test_that("the lpmf matches R with strata of different pathways", {
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  p <- strata_pars()
  out <- strata_lpmf(
    ebola_fns(), edt_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
  # Delays no row of a stratum uses are not built, so even parameters that
  # are invalid for them leave the lpmf unchanged.
  poisoned <- strata_lpmf(
    ebola_fns(), edt_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss,
    poison = TRUE
  )
  expect_identical(poisoned[["lp"]], out[["lp"]])
})

test_that("the lpmf matches R with a limit per delay", {
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  ll <- strata_linelist()
  # Rows whose events have all occurred, one with no observation time, and
  # pending rows.
  ll$obs <- c(d(200), d(30), Inf, d(300), d(10))
  p <- strata_pars()
  s <- p$stratum
  limits <- c(report = 15L, hosp = 20L, outcome = 60L, death = 40L)
  for (primary in c("uniform", "expgrowth")) {
    edt_data <- as_epidist_tree_model(
      ll, ebola_delays(),
      pathway = "pathway", obs_date = "obs", max_delay = limits,
      primary = primary
    )
    growth <- primary == "expgrowth"
    fns <- if (growth) ebola_growth_fns() else ebola_fns()
    args <- list(
      fns, edt_data, seq_along(s), p$w, p$mu[s, ], p$shape[s, ],
      p$perror[s], p$pmiss[s],
      pgrowth = if (growth) c(0.05, -0.1, 0.02)[s], stan_pmf = growth
    )
    fast <- do.call(strata_lpmf, args)
    full <- do.call(strata_lpmf, c(args, list(pending_only = TRUE)))
    expect_equal(fast[["lp"]], fast[["expected"]], tolerance = 1e-8)
    expect_equal(fast[["lp"]], full[["lp"]], tolerance = 1e-8)
  }
})

test_that("one max_delay for every delay gives the lpmf of one number", {
  edt_one <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  edt_each <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"),
    max_delay = c(report = 60, hosp = 60, outcome = 60, death = 60),
    primary = "uniform"
  )
  p <- strata_pars()
  lp <- function(edt_data) {
    return(strata_lpmf(
      ebola_fns(), edt_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss
    )[["lp"]])
  }
  expect_identical(lp(edt_each), lp(edt_one))
})

test_that("threaded slices of the lpmf sum to the whole", {
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  p <- strata_pars()
  whole <- strata_lpmf(
    ebola_fns(), edt_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss
  )
  # Slices that cut across strata, so each looks up its rows' indices from
  # its own start.
  for (slices in list(list(1:2, 3:5), list(1, 2:3, 4, 5))) {
    sliced <- strata_lpmf(
      ebola_fns(), edt_data, p$stratum, p$w, p$mu, p$shape, p$perror,
      p$pmiss,
      slices = slices
    )
    expect_equal(sliced[["lp"]], whole[["lp"]], tolerance = 1e-12)
  }
})

test_that("strata build each delay pmf only when it changes", {
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  p <- strata_pars()
  # A hospital stratum, a community one with its own onset to report delay
  # and a mixed one that shares that delay with the second and the hospital
  # delays with the first. Stan is given other parameters for every shared
  # pmf, so it must reuse the pmfs, pairs and tables it has already built.
  stratum <- c(1L, 2L, 3L, 3L, 3L)
  spmf <- rbind(c(1L, 1L, 1L, 1L), c(2L, 1L, 1L, 1L), c(2L, 1L, 1L, 2L))
  out <- strata_lpmf(
    ebola_fns(), edt_data, stratum, p$w, p$mu, p$shape, p$perror, p$pmiss,
    spmf = spmf
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
  # Each slice builds its own pmfs, so with the same parameters for each
  # shared pmf, as brms gives, slices sum to the whole.
  owner <- apply(spmf, 2, function(id) match(id, id))
  mu <- shape <- p$mu
  for (k in 1:4) {
    mu[, k] <- p$mu[owner[, k], k]
    shape[, k] <- p$shape[owner[, k], k]
  }
  for (slices in list(list(1:2, 3:5), list(1, 2:3, 4:5))) {
    sliced <- strata_lpmf(
      ebola_fns(), edt_data, stratum, p$w, mu, shape, p$perror, p$pmiss,
      slices = slices, spmf = spmf
    )
    expect_equal(sliced[["lp"]], out[["lp"]], tolerance = 1e-12)
  }
})

test_that("the lpmf matches R with strata and an entry event", {
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    entry = "case_report", primary = "uniform"
  )
  p <- strata_pars()
  out <- strata_lpmf(
    ebola_fns(), edt_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss,
    entry = .edt_entry_index(
      attr(edt_data, "entry"), attr(edt_data, "structure")
    )
  )
  expect_gt(
    .edt_entry_index(attr(edt_data, "entry"), attr(edt_data, "structure")), 0L
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
})

test_that("the lpmf matches R with strata and exponential growth", {
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "expgrowth"
  )
  p <- strata_pars()
  pgrowth <- c(0.05, -0.1, 0.02)
  # With growth primarycensored builds the Stan delay pmfs by solving an
  # ODE at its default tolerances, so they differ from the R pmfs by up to
  # about 1e-5 relative. That alone moves the lpmf by about 2e-9, so the
  # likelihood is compared given the same pmfs.
  out <- strata_lpmf(
    ebola_growth_fns(), edt_data, p$stratum, p$w, p$mu, p$shape, p$perror,
    p$pmiss,
    pgrowth = pgrowth, stan_pmf = TRUE
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
  for (s in seq_along(pgrowth)) {
    for (k in 1:4) {
      expect_equal(
        stan_gamma_pmf(
          ebola_growth_fns(), p$mu[s, k], p$shape[s, k], 60L, pgrowth[s]
        ),
        as.vector(.edt_pmf(
          "gamma", list(p$mu[s, k], p$shape[s, k]), 60L,
          pgrowth = pgrowth[s]
        )),
        tolerance = 1e-4, label = paste(s, k)
      )
    }
  }
  # The strata themselves change nothing: one stratum per row gives the
  # same lpmf.
  s <- p$stratum
  alone <- strata_lpmf(
    ebola_growth_fns(), edt_data, seq_along(s), p$w, p$mu[s, ], p$shape[s, ],
    p$perror[s], p$pmiss[s],
    pgrowth = pgrowth[s]
  )
  expect_equal(out[["lp"]], alone[["lp"]], tolerance = 1e-12)
})

test_that("all-occurred rows take a fast path with the same lpmf", {
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  ll <- strata_linelist()
  # Two rows whose events have all occurred, one with no observation time and
  # two pending.
  ll$obs <- c(d(200), d(30), Inf, d(300), d(10))
  p <- strata_pars()
  s <- p$stratum
  first <- d(0)
  for (primary in c("uniform", "expgrowth", "late start")) {
    edt_data <- as_epidist_tree_model(
      ll, ebola_delays(),
      pathway = "pathway", obs_date = "obs", max_delay = 60,
      primary = if (primary == "late start") "uniform" else primary,
      date_min = if (primary == "late start") as.Date(first)
    )
    ix <- .edt_data_index(edt_data)
    expect_identical(
      ix$all_occurred_key > 0L, c(TRUE, FALSE, TRUE, TRUE, FALSE)
    )
    expect_identical(ix$all_wrong_key > 0L, !.edt_is_inf(edt_data$edt_tobs))
    growth <- primary == "expgrowth"
    fns <- if (growth) ebola_growth_fns() else ebola_fns()
    pgrowth <- if (growth) c(0.05, -0.1, 0.02)[s]
    # One stratum per row, as each row has its own root window.
    args <- list(
      fns, edt_data, seq_along(s), p$w, p$mu[s, ], p$shape[s, ],
      p$perror[s], p$pmiss[s],
      pgrowth = pgrowth, stan_pmf = growth
    )
    fast <- do.call(strata_lpmf, args)
    full <- do.call(strata_lpmf, c(args, list(pending_only = TRUE)))
    expect_equal(fast[["lp"]], full[["lp"]], tolerance = 1e-8)
    expect_equal(fast[["lp"]], fast[["expected"]], tolerance = 1e-8)
  }
})

test_that("tables over each delay's own maximum match those over the largest", {
  fns <- ebola_fns()
  st <- .edt_delay_structure(ebola_delays())
  D <- 60L
  Dk <- c(12L, 21L, 35L, 60L)
  pp <- .edt_pairs(st)
  tb <- .edt_tables(st, 4L, TRUE, pp)
  # Each pmf is zero past its own maximum, as the lpmf builds it.
  pmf <- lapply(1:4, function(k) {
    return(c(
      .edt_pmf("gamma", list(1 + k / 4, 1 + k), Dk[k])[1, ],
      rep(0, D - Dk[k])
    ))
  })
  conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
    return(as.vector(.edt_conv_pmf(
      matrix(pmf[[pp$pairs[p, 1]]], nrow = 1),
      matrix(pmf[[pp$pairs[p, 2]]], nrow = 1)
    )))
  })
  used <- rep(1L, 4)
  for (rho in c(0, 0.04, -0.07)) {
    own <- fresh_tables(fns, pmf, conv, tb, rho, D, used, pp, Dk)
    full <- fresh_tables(fns, pmf, conv, tb, rho, D, used, pp)
    for (l in seq_along(full)) {
      expect_equal(own[[l]], full[[l]],
        tolerance = 1e-12, label = paste(rho, l)
      )
    }
  }
})

test_that("tables of unused delays are zero and the rest are unchanged", {
  fns <- ebola_fns()
  st <- .edt_delay_structure(ebola_delays())
  D <- 60L
  pp <- .edt_pairs(st)
  tb <- .edt_tables(st, 4L, TRUE, pp)
  K <- 4L
  P <- nrow(pp$pairs)
  pmf <- lapply(1:4, function(k) {
    return(.edt_pmf("gamma", list(1 + k / 4, 1 + k), D)[1, ])
  })
  conv <- lapply(seq_len(P), function(p) {
    return(as.vector(.edt_conv_pmf(
      matrix(pmf[[pp$pairs[p, 1]]], nrow = 1),
      matrix(pmf[[pp$pairs[p, 2]]], nrow = 1)
    )))
  })
  tabs <- function(used) {
    return(fresh_tables(fns, pmf, conv, tb, 0.03, D, used, pp))
  }
  basis_used <- function(b, used) {
    if (b == 0) {
      return(TRUE)
    }
    if (b <= 2 * K) {
      return(used[(b - 1) %% K + 1] == 1L)
    }
    p <- (b - 2 * K - 1) %% P + 1
    return(all(used[pp$pairs[p, ]] == 1L))
  }
  full <- tabs(rep(1L, K))
  for (used in list(c(1L, 0L, 0L, 0L), c(1L, 1L, 1L, 0L), c(0L, 1L, 0L, 1L))) {
    part <- tabs(used)
    combos <- rbind(tb$lags, tb$tails)
    for (l in seq_len(nrow(combos))) {
      keep <- basis_used(combos[l, 1], used) && basis_used(combos[l, 2], used)
      expect_equal(
        part[[l]], if (keep) full[[l]] else 0 * full[[l]],
        tolerance = 1e-10, label = paste(toString(used), l)
      )
    }
    mass <- vapply(seq_len(2 * K + 2 * P), basis_used, logical(1), used)
    last <- length(full)
    idx <- seq_len(2 * K + 2 * P)
    expect_equal(
      part[[last]][idx], ifelse(mass, full[[last]][idx], 0),
      tolerance = 1e-10, label = toString(used)
    )
  }
})

test_that("offsets fixed at zero or freed at zero give the shared lpmf", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  offsets <- .edt_offset_dpars(attr(edt_data, "structure")$events)
  shared <- offset_lpmf(character(0))
  # The shared model is the R likelihood with one perror and pmiss.
  p <- strata_pars()
  ref <- strata_lpmf(
    ebola_fns(), edt_data, rep(1L, nrow(edt_data)), edt_data$n,
    p$mu[c(1, 1, 1), ], p$shape[c(1, 1, 1), ], rep(0.1, 3), rep(0.2, 3)
  )
  expect_equal(shared, ref[["expected"]], tolerance = 1e-10)
  # Every offset freed and set to zero changes nothing.
  free <- unlist(offsets, use.names = FALSE)
  zeros <- stats::setNames(as.list(rep(0, length(free))), free)
  expect_equal(offset_lpmf(free, zeros), shared, tolerance = 1e-12)
  # Freed offsets that move each event to the same probability as a
  # different shared value give that shared model.
  shift <- stats::qlogis(0.15) - stats::qlogis(0.1)
  moved <- stats::setNames(
    as.list(rep(shift, length(offsets$perror))), offsets$perror
  )
  ref15 <- strata_lpmf(
    ebola_fns(), edt_data, rep(1L, nrow(edt_data)), edt_data$n,
    p$mu[c(1, 1, 1), ], p$shape[c(1, 1, 1), ], rep(0.15, 3), rep(0.2, 3)
  )
  expect_equal(
    offset_lpmf(offsets$perror, moved), ref15[["expected"]],
    tolerance = 1e-10
  )
})

test_that("the lpmf matches R with different per-event rates", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  st <- attr(edt_data, "structure")
  offsets <- .edt_offset_dpars(attr(edt_data, "structure")$events)
  n_e <- length(st$events)
  pe <- seq(0.02, 0.3, length.out = n_e)
  pm <- seq(0.4, 0.05, length.out = n_e)
  dp <- c(
    stats::setNames(
      as.list(stats::qlogis(pe) - stats::qlogis(0.1)), offsets$perror
    ),
    stats::setNames(
      as.list(stats::qlogis(pm) - stats::qlogis(0.2)), offsets$pmiss
    )
  )
  lp <- offset_lpmf(unlist(offsets, use.names = FALSE), dp)
  p <- strata_pars()
  max_d <- attr(edt_data, "max_delay")
  pars <- list(
    pmf = lapply(1:4, function(k) {
      return(.edt_pmf(
        "gamma", list(p$mu[1, k], p$shape[1, k]), max_d[k], max(max_d)
      ))
    }),
    perror = matrix(pe, 1), pmiss = matrix(pm, 1)
  )
  expected <- sum(vapply(seq_len(nrow(edt_data)), function(i) {
    dates <- as.integer(data_dates(edt_data)[i, ])
    dates[dates == .edt_missing_date] <- NA
    up <- upward_of(
      dates, edt_data$edt_pathway[i], edt_data$edt_tobs[i],
      edt_data$edt_tref[i],
      edt_data$edt_win[i], pars, st, max_d,
      ewin = edt_data$edt_ewin[i]
    )
    return(edt_data$n[i] * up$loglik)
  }, numeric(1)))
  expect_equal(lp, expected, tolerance = 1e-10)
})

test_that("shared terms enter every event and an offset only its own", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  ll <- strata_linelist()
  ll$site <- c("a", "b", "a", "b", "a")
  ll$age <- c(30, 50, 30, 70, 50)
  raw <- as_epidist_tree_model(
    ll, ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  f <- brms::bf(
    mu ~ 1,
    perror ~ site, perroroutcomereport ~ 1,
    pmiss ~ site, pmisshospitalisation ~ age
  )
  build <- function(fn) {
    return(suppressMessages(epidist::epidist(
      raw,
      formula = f, family = stats::Gamma(link = "log"), fn = fn
    )))
  }
  # The shared formulas and each named offset get their own design
  # matrix. Offsets no formula names have none.
  sdata <- build(brms::make_standata)
  expect_identical(colnames(sdata$X_perror), c("Intercept", "siteb"))
  expect_identical(colnames(sdata$X_pmiss), c("Intercept", "siteb"))
  expect_identical(
    colnames(sdata$X_pmisshospitalisation), c("Intercept", "age")
  )
  expect_identical(colnames(sdata$X_perroroutcomereport), "Intercept")
  expect_null(sdata$X_perroronset)
  expect_null(sdata$X_pmissoutcomereport)
  code <- build(brms::make_stancode)
  expect_match(code, "Intercept_perroroutcomereport", fixed = TRUE)
  expect_match(code, "b_pmisshospitalisation", fixed = TRUE)
  expect_no_match(code, "Intercept_perroronset", fixed = TRUE)

  # The likelihood of each row, with its own covariate values, matches R
  # where every event takes the shared terms and only the named events
  # are moved.
  fam <- epidist::epidist_family(raw, stats::Gamma(link = "log"))
  agg <- suppressMessages(epidist::epidist_transform_data_model(
    raw, fam, epidist::epidist_formula(raw, fam, f)
  ))
  st <- attr(agg, "structure")
  offsets <- .edt_offset_dpars(st$events)
  b <- as.numeric(agg$site == "b")
  logit_pe <- -2 + 0.8 * b
  logit_pm <- -1.5 - 0.6 * b
  off_out <- 1.1
  off_hosp <- 0.4 - 0.02 * (agg$age - 50)
  p <- strata_pars()
  dp <- c(
    stats::setNames(
      as.list(c(p$mu[1, ], p$shape[1, ])[as.vector(rbind(1:4, 5:8))]),
      unlist(.edt_delay_dpars(attr(agg, "delays")))
    ),
    list(
      perror = stats::plogis(logit_pe), pmiss = stats::plogis(logit_pm),
      perroroutcomereport = off_out, pmisshospitalisation = off_hosp
    )
  )
  fns <- compile_edt_functions(agg)
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(agg, dp))
  max_d <- attr(agg, "max_delay")
  pmf <- lapply(1:4, function(k) {
    return(.edt_pmf(
      "gamma", list(p$mu[1, k], p$shape[1, k]), max_d[k], max(max_d)
    ))
  })
  n_e <- length(st$events)
  expected <- sum(vapply(seq_len(nrow(agg)), function(i) {
    if (agg$n[i] == 0) {
      return(0)
    }
    move_e <- stats::setNames(rep(0, n_e), offsets$perror)
    move_e["perroroutcomereport"] <- off_out
    move_m <- stats::setNames(rep(0, n_e), offsets$pmiss)
    move_m["pmisshospitalisation"] <- off_hosp[i]
    pars <- list(
      pmf = pmf,
      perror = matrix(stats::plogis(logit_pe[i] + move_e), 1),
      pmiss = matrix(stats::plogis(logit_pm[i] + move_m), 1)
    )
    dates <- as.integer(data_dates(agg)[i, ])
    dates[dates == .edt_missing_date] <- NA
    up <- upward_of(
      dates, agg$edt_pathway[i], agg$edt_tobs[i], agg$edt_tref[i],
      agg$edt_win[i], pars, st, max_d,
      ewin = agg$edt_ewin[i]
    )
    return(agg$n[i] * up$loglik)
  }, numeric(1)))
  expect_equal(lp, expected, tolerance = 1e-10)
})

test_that("without censoring a fixed pmiss moves the lpmf by a constant", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = Inf, max_delay = 60,
    primary = "uniform"
  )
  expect_identical(.edt_fixed(edt_data)$pmiss, 0.5)
  edt_data$edt_stratum <- 1L
  attr(edt_data, "edt_srow") <- 1L
  attr(edt_data, "edt_spmf") <- matrix(1L, 1, nrow(attr(edt_data, "delays")))
  p <- strata_pars()
  delay_dpars <- function(shift) {
    return(stats::setNames(
      as.list(
        c(p$mu[1, ] + shift, p$shape[1, ])[as.vector(rbind(1:4, 5:8))]
      ),
      unlist(.edt_delay_dpars(attr(edt_data, "delays")))
    ))
  }
  fixed_fns <- compile_edt_functions(edt_data)
  free_data <- edt_data
  attr(free_data, "edt_fixed") <- .edt_fixed(edt_data)[
    setdiff(names(.edt_fixed(edt_data)), "pmiss")
  ]
  free_fns <- compile_edt_functions(free_data)
  lp <- function(shift, pmiss) {
    dp <- c(delay_dpars(shift), list(perror = 0.1))
    if (is.null(pmiss)) {
      return(do.call(fixed_fns$tree_lpmf, edt_lpmf_args(edt_data, dp)))
    }
    return(do.call(
      free_fns$tree_lpmf,
      edt_lpmf_args(free_data, c(dp, list(pmiss = pmiss)))
    ))
  }
  gap <- function(shift) {
    return(lp(shift, NULL) - lp(shift, 0.2))
  }
  expect_equal(gap(0), gap(0.3), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(lp(0, NULL), lp(0.3, NULL))))
})
