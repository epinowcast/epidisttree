skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("the Stan likelihood matches the R likelihood", {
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
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, n = 1)
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      tobs <- if (rt) x$tobs else .edt_inf_time
      up <- upward_of(
        dates, 1L, tobs, 0L, 1L, pars, toy$st, D
      )
      sd <- dates
      sd[is.na(sd)] <- .edt_missing_date
      ll_stan <- stan_ll(
        fns,
        sd, 1L, tobs, 0L, 1L,
        lapply(pars$pmf, function(m) m[1, ]),
        pars$perror, 1, no_kernel(), numeric(0),
        rep(pars$pmiss, 4), 0, 0L, numeric(1),
        rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
        rows(toy$st$order),
        toy$st$depth, toy$st$depth * (D - 1L), D, 0L
      )
      expect_equal(ll_stan, up$loglik + up$lnorm,
        tolerance = 1e-10,
        label = paste(case, rt)
      )
    }
  }
})

test_that("the generated lpmf builds the same delay pmfs as R", {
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
  pars <- toy_pars(D, n = 1)
  x <- toy_cases()$all_observed
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- upward_of(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
  two <- rbind(dates, dates)
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = pars$perror, pmiss = pars$pmiss
  )
  lpmf_args <- edt_lpmf_args(
    data, dp,
    dates = two, strata = one_stratum(2L, nrow(toy$st$active), 3L),
    index = idx_args(two, c(1L, 1L), rep(x$tobs, 2), toy$st, D, 3L),
    y = c(4L, 4L), g = c(1L, 1L), tobs = rep(x$tobs, 2), tcens = rep(x$tobs, 2),
    tref = c(0L, 0L), win = c(1L, 1L), ewin = c(1L, 1L),
    stratum = c(1L, 1L), w = c(1, 2),
    entry = 0L
  )
  lp <- do.call(fns$tree_lpmf, lpmf_args)
  # two rows with weights 1 and 2 give three times one individual
  up$loglik <- 3 * up$loglik
  expect_equal(lp, up$loglik, tolerance = 1e-6)
  # with hospital admission as the entry event
  entry <- match("hosp", toy$st$events)
  up <- upward_of(
    dates, 1L, x$tobs, 0L, 10L, pars, toy$st, D,
    entry = entry
  )
  lpmf_args$win <- c(10L, 10L)
  lpmf_args$ewin <- c(10L, 10L)
  lpmf_args$entry_reach[1] <- entry
  lp <- do.call(fns$tree_lpmf, lpmf_args)
  expect_equal(lp, 3 * up$loglik, tolerance = 1e-6)
})

test_that("log_lik sums to the Stan lpmf of the data", {
  toy <- toy_structure()
  D <- 6L
  for (entry in list(NULL, "hosp")) {
    data <- as_epidist_tree_model(
      toy_linelist(), toy$delays,
      max_delay = D, entry = entry, quad_nodes = 5L,
      obs_date = as.Date("2025-01-10"), primary = "uniform"
    )
    data$n <- c(1, 3, 2)
    fns <- compile_edt_functions(data)
    dp <- toy_dpars(n = 1)
    prep <- mock_prep(data, dp)
    ll <- vapply(
      seq_len(nrow(data)), prep$family$log_lik, numeric(1),
      prep = prep
    )
    lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
    expect_equal(sum(ll), lp, tolerance = 1e-6, label = toString(entry))
  }
})

test_that("log_lik sums to the Stan lpmf with error kernels", {
  toy <- toy_structure()
  D <- 6L
  for (error in list("laplace", c("uniform", "normal"))) {
    data <- as_epidist_tree_model(
      toy_linelist(), toy$delays,
      max_delay = D, obs_date = as.Date("2025-01-10"), primary = "uniform",
      quad_nodes = 5L
    )
    attr(data, "error") <- error
    attr(data, "error_reach") <- .edt_error_reach(error)
    data$n <- c(1, 3, 2)
    fns <- compile_edt_functions(data)
    dp <- toy_dpars(n = 1)
    dp$perror <- 0.3
    spec <- .edt_dpar_spec(data)
    extra <- list(errorscale = 2, errorsd = 1.5, errorthetanormal = 0.4)
    dp <- c(dp, extra[intersect(names(extra), spec$dpars)])
    prep <- mock_prep(data, dp)
    ll <- vapply(
      seq_len(nrow(data)), prep$family$log_lik, numeric(1),
      prep = prep
    )
    lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
    expect_equal(sum(ll), lp, tolerance = 1e-6, label = toString(error))
  }
})

test_that("a wider prior on the kernel's scale changes the lpmf", {
  toy <- toy_structure()
  data <- as_epidist_tree_model(
    toy_linelist(), toy$delays,
    max_delay = 6L, obs_date = as.Date("2025-02-20"), primary = "uniform"
  )
  attr(data, "error") <- "laplace"
  data$n <- c(1, 3, 2)
  dp <- c(toy_dpars(n = 1), list(errorscale = 4))
  dp$perror <- 0.3
  # The reach is Stan data, so one compiled model takes either.
  fns <- compile_edt_functions(data)
  lpmf <- function(prior) {
    attr(data, "error_reach") <- .edt_error_reach("laplace", prior, data)
    return(list(
      reach = attr(data, "error_reach"),
      lp = do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
    ))
  }
  default <- lpmf(NULL)
  wide <- lpmf(brms::prior(
    normal(log(3), 1),
    class = "Intercept", dpar = "errorscale"
  ))
  # The same data and parameters, with a longer kernel.
  expect_gt(wide$reach, default$reach)
  expect_false(isTRUE(all.equal(wide$lp, default$lp)))
})

test_that("strata keep per-row observation times apart", {
  # Each row's normaliser depends on its own window, so rows with different
  # observation times must not share a stratum.
  toy <- toy_structure()
  D <- 6L
  ll <- toy_linelist()
  ll$obs <- as.Date(c("2025-01-08", "2025-01-10", "2025-01-12"))
  data <- as_epidist_tree_model(
    ll, toy$delays,
    max_delay = D, obs_date = "obs", primary = "uniform"
  )
  fam <- epidist::epidist_family(data, delays_family(toy$delays))
  form <- epidist::epidist_formula(data, fam, mu ~ 1)
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  fns <- compile_edt_functions(agg)
  dp <- toy_dpars(n = 1)
  prep <- mock_prep(agg, dp)
  ll_r <- vapply(
    seq_len(nrow(agg)), prep$family$log_lik, numeric(1),
    prep = prep
  )
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(agg, dp))
  expect_equal(lp, sum(ll_r), tolerance = 1e-6)
})

test_that("the Stan likelihood matches R on deep trees and wide grids", {
  # A chain of inner nodes and dates far apart, so most of each grid is
  # away from any recorded date and only the message baselines apply there.
  delays <- with_families(
    epidisttree_delays(
      from = c("onset", "onset", "hosp", "icu"),
      to = c("report", "hosp", "icu", "death"),
      name = c("a", "oh", "hi", "id")
    ),
    epidisttree_family("lognormal", oh = "gamma", hi = "weibull")
  )
  st <- .edt_delay_structure(delays)
  D <- 12L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), icu = as.Date(NA), death = as.Date(NA)
  )
  fns <- compile_edt_functions(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  ))
  pmf <- list(
    .edt_pmf("lognormal", list(0.8, 0.5), D),
    .edt_pmf("gamma", list(2, 1), D),
    .edt_pmf("weibull", list(1.5, 4), D),
    .edt_pmf("lognormal", list(1.2, 0.6), D)
  )
  ev <- c("onset", "report", "hosp", "icu", "death")
  cases <- list(
    all = c(0L, 3L, 4L, 8L, 15L),
    icu_inner_only = c(0L, 40L, NA, 10L, 18L),
    no_inner = c(0L, 2L, NA, NA, 30L),
    death_only = c(NA, NA, NA, NA, 0L),
    hosp_only = c(NA, 1L, 0L, NA, NA),
    far_error = c(0L, 60L, 2L, NA, NA)
  )
  # The root window starts well before every record and the observation
  # time is near the records, far past them or infinite, so wrong dates
  # put the root far from the records.
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- list(
        pmf = pmf, perror = 0.1, pmiss = 0.2,
        pgrowth = if (growth) 0.05 else NULL
      )
      for (case in names(cases)) {
        dates <- cases[[case]][match(st$events, ev)]
        for (late in c(3L, 50L)) {
          tobs <- max(dates, na.rm = TRUE) + late
          start <- -3L * D
          win <- tobs - start + 1L
          tref <- start
          t_ev <- if (rt) tobs else .edt_inf_time
          up <- upward_of(dates, 1L, t_ev, tref, win, pars, st, D)
          sd <- dates
          sd[is.na(sd)] <- .edt_missing_date
          ll_stan <- stan_ll(
            fns,
            sd, 1L, t_ev, tref, win, lapply(pmf, function(m) m[1, ]),
            pars$perror, 1, no_kernel(), numeric(0),
            rep(pars$pmiss, length(st$events)),
            if (growth) pars$pgrowth else 0,
            as.integer(growth), numeric(1),
            rows(st$active), rows(st$parent), rows(st$pdelay),
            rows(st$order), st$depth,
            st$depth * (D - 1L), D, 0L
          )
          expect_equal(ll_stan, up$loglik + up$lnorm,
            tolerance = 1e-10,
            label = paste(case, rt, growth, late)
          )
        }
      }
    }
  }
})

test_that("the Stan likelihood matches R with per-event missingness", {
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
  pars$pmiss <- toy_pmiss_event(1)[, match(toy$st$events, ev), drop = FALSE]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    up <- upward_of(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D
    )
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    ll_stan <- stan_ll(
      fns,
      sd, 1L, x$tobs, 0L, 1L,
      lapply(pars$pmf, function(m) m[1, ]),
      pars$perror, 1, no_kernel(), numeric(0),
      pars$pmiss[1, ], 0, 0L, numeric(1),
      rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
      rows(toy$st$order),
      toy$st$depth, toy$st$depth * (D - 1L), D, 0L
    )
    expect_equal(ll_stan, up$loglik + up$lnorm,
      tolerance = 1e-10, label = case
    )
  }
})

test_that("the Stan likelihood matches R with an entry event", {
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
  win <- 15L
  ev <- c("onset", "report", "hosp", "death")
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, n = 1, growth = growth)
    pg <- if (growth) pars$pgrowth else 0
    for (entry in match(c("hosp", "report", "death"), toy$st$events)) {
      lnorm <- fns$epidisttree_cond_lnorm(
        lapply(pars$pmf, function(m) m[1, ]), toy$st$parent[1, ],
        toy$st$pdelay[1, ], toy$st$order[1, ], entry,
        toy$st$depth[1] * (D - 1L), win,
        pg, as.integer(growth), numeric(1), rep(pars$pmiss, 4), D
      )
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        up <- upward_of(
          dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D,
          entry = entry
        )
        sd <- dates
        sd[is.na(sd)] <- .edt_missing_date
        ll_stan <- stan_ll(
          fns,
          sd, 1L, x$tobs, x$tobs, win,
          lapply(pars$pmf, function(m) m[1, ]),
          pars$perror, 1, no_kernel(), numeric(0),
          rep(pars$pmiss, 4), pg, as.integer(growth),
          numeric(1), rows(toy$st$active), rows(toy$st$parent),
          rows(toy$st$pdelay),
          rows(toy$st$order),
          toy$st$depth, toy$st$depth * (D - 1L), D, entry
        )
        expect_equal(ll_stan - lnorm, up$loglik,
          tolerance = 1e-10,
          label = paste(case, entry, growth)
        )
      }
    }
  }
})

test_that("the model defines the primarycensored functions it uses", {
  # primarycensored can declare some functions for a C++ header instead.
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03")
  )
  data <- as_epidist_tree_model(
    ll, delays,
    primary = "uniform",
    max_delay = 10
  )
  code <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_stancode
  )
  defs <- c(
    "real primarycensored_uniform_lcdf",
    "vector primarycensored_uniform_lcdf_vectorized"
  )
  for (f in defs) {
    expect_match(code, paste0(f, "\\([^;{]*\\)\\s*\\{"), label = f)
  }
})

test_that("the lpmf has profile blocks only when asked and still parses", {
  toy <- toy_structure()
  data <- as_epidist_tree_model(
    toy_linelist(), toy$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  expect_false(grepl("profile(", .edt_stan_lpmf(data), fixed = TRUE))
  code <- .edt_stan_lpmf(data, profile = TRUE)
  stages <- c("edt_pmf", "edt_pairs", "edt_tables", "edt_lnorm", "edt_rows")
  for (stage in stages) {
    expect_true(
      grepl(sprintf("profile(\"%s\")", stage), code, fixed = TRUE),
      label = stage
    )
  }
  expect_true(stan_syntax_ok(
    cmdstanr::write_stan_file(edt_functions_code(data, profile = TRUE))
  ))
})

test_that("the Stan likelihood matches R with a root curve", {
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
  tref <- -7L
  withr::local_seed(3)
  lq <- toy_lroot(30L, n = 1)
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, n = 1)
    pars$lroot <- lq
    pm <- rep(pars$pmiss, 4)
    for (entry in c(0L, 3L)) {
      if (!rt && entry > 0L) next
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        win <- x$tobs - tref + 1L
        tobs <- if (rt) x$tobs else .edt_inf_time
        up <- upward_of(
          dates, 1L, tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        lnorm <- if (rt) {
          fns$epidisttree_cond_lnorm(
            lapply(pars$pmf, function(m) m[1, ]), toy$st$parent[1, ],
            toy$st$pdelay[1, ], toy$st$order[1, ], entry,
            toy$st$depth[1] * (D - 1L),
            win, 0, 2L, as.vector(lq), pm, D
          )
        } else {
          fns$epidisttree_inf_lnorm(pm, toy$st$active[1, ])
        }
        sd <- dates
        sd[is.na(sd)] <- .edt_missing_date
        ll_stan <- stan_ll(
          fns,
          sd, 1L, tobs, tref, win,
          lapply(pars$pmf, function(m) m[1, ]),
          pars$perror, 1, no_kernel(), numeric(0),
          pm, 0, 2L, as.vector(lq),
          rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
          rows(toy$st$order),
          toy$st$depth, toy$st$depth * (D - 1L), D, entry
        )
        expect_equal(ll_stan - lnorm, up$loglik,
          tolerance = 1e-10,
          label = paste(case, rt, entry)
        )
      }
    }
  }
})

test_that("the lpmf with a root curve matches log_lik", {
  toy <- toy_structure()
  D <- 5L
  data <- suppressMessages(as_epidist_tree_model(
    toy_linelist(), toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = D, primary = "curve"
  ))
  data$n <- c(1, 3, 2)
  fns <- compile_edt_functions(data)
  W <- attr(data, "edt_W")
  withr::local_seed(5)
  lq <- toy_lroot(W, n = 1)
  dp <- toy_dpars(n = 1)
  # log_lik with the curve fixed at `lq`, which the lpmf takes as data.
  attr(data, "root_lq") <- as.vector(lq)
  prep <- mock_prep(data, dp)
  ll <- vapply(seq_len(nrow(data)), .edt_log_lik, numeric(1), prep = prep)
  lpmf_args <- edt_lpmf_args(data, c(dp, lroot = 0))
  lpmf_args$lq <- matrix(lq, ncol = 1L)
  lp <- do.call(fns$tree_lpmf, lpmf_args)
  expect_equal(sum(ll), lp, tolerance = 1e-8)
})

test_that("a parameter fixed at a value gives the lpmf of that value", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  # A non-zero offset, a delay parameter and a shared probability, each
  # fixed, against the same values passed as estimated parameters.
  set <- list(pmissoutcomereport = 1, shape = 3, perror = 0.1)
  fixed <- offset_lpmf(character(0), fixed_values = set)
  free <- offset_lpmf("pmissoutcomereport", list(pmissoutcomereport = 1))
  expect_equal(fixed, free, tolerance = 1e-12)
  # The fixed non-zero offset is read, so it moves the lpmf.
  expect_false(isTRUE(all.equal(free, offset_lpmf(character(0)))))
})

test_that("the lpmf of a six-event chain takes at most 65 arguments", {
  # R's `.Call()` takes at most 65 arguments, which bounds the exposed lpmf.
  ev <- letters[1:6]
  delays <- with_families(
    epidisttree_delays(
      from = ev[-6], to = ev[-1], name = paste0(ev[-6], ev[-1])
    ),
    epidisttree_family()
  )
  ll <- as.data.frame(stats::setNames(
    lapply(0:5, function(i) as.Date("2025-01-01") + i), ev
  ))
  # A root curve adds its parameter and the curves themselves.
  for (primary in c("uniform", "curve")) {
    data <- suppressMessages(
      as_epidist_tree_model(ll, delays, primary = primary, max_delay = 10)
    )
    code <- .edt_stan_lpmf(data)
    sig <- regmatches(
      code, regexpr("real tree_lpmf\\([^{]*\\{", code)
    )
    sig <- gsub("\\[[^]]*\\]", "", sig)
    expect_lte(
      length(strsplit(sig, ",", fixed = TRUE)[[1]]), 65L,
      label = primary
    )
  }
})

test_that("the lpmf of six events with open pathways takes at most 65 arguments", { # nolint: line_length_linter.
  delays <- with_families(
    epidisttree_delays(
      from = c("a", "b", "c", "d", "d"), to = c("b", "c", "d", "e", "f"),
      pathway = list(c("x", "y"), c("x", "y"), c("x", "y"), "x", "y"),
      name = c("ab", "bc", "cd", "de", "df")
    ),
    epidisttree_family()
  )
  ll <- data.frame(
    a = as.Date("2025-01-01"), b = as.Date("2025-01-02"),
    c = as.Date("2025-01-03"), d = as.Date("2025-01-04"),
    e = as.Date(c("2025-01-05", NA)), f = as.Date(NA)
  )
  # The second row could take either pathway.
  ll$pathway <- list("x", c("x", "y"))
  for (primary in c("uniform", "curve")) {
    data <- suppressMessages(as_epidist_tree_model(
      ll, delays,
      pathway = "pathway", primary = primary,
      max_delay = 10
    ))
    expect_true(attr(data, "edt_open"))
    code <- .edt_stan_lpmf(data)
    sig <- regmatches(
      code, regexpr("real tree_lpmf\\([^{]*\\{", code)
    )
    sig <- gsub("\\[[^]]*\\]", "", sig)
    expect_lte(
      length(strsplit(sig, ",", fixed = TRUE)[[1]]), 65L,
      label = primary
    )
  }
})

test_that("the lpmf refuses data built for another root prior", {
  skip_if_not_installed("callr")
  one <- ebola_one()
  growth <- as_epidist_tree_model(
    data.frame(
      stringsAsFactors = FALSE,
      pathway = "community-alive", onset = as.Date("2025-01-01"),
      case_report = as.Date("2025-01-03"), hospitalisation = as.Date(NA),
      outcome_report = as.Date(NA)
    ),
    ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-03"), max_delay = 60,
    primary = "expgrowth"
  )
  p <- strata_pars()
  dp <- c(
    stats::setNames(
      as.list(c(p$mu[1, ], p$shape[1, ])[as.vector(rbind(1:4, 5:8))]),
      unlist(.edt_delay_dpars(attr(growth, "delays")))
    ),
    list(perror = 0.1, pmiss = 0.2, pgrowth = 0.05)
  )
  dp <- dp[setdiff(names(dp), names(.edt_fixed(growth)))]
  fns <- compile_edt_functions(one)
  expect_error(
    do.call(fns$tree_lpmf, edt_lpmf_args(growth, dp)),
    "compiled for primary = \"uniform\""
  )
})

test_that("rows with a count of 0 give the lpmf of data without them", {
  sites <- list(
    plain = list("uniform", brms::bf(mu ~ 1)),
    pathway = list("uniform", brms::bf(mu ~ outcome)),
    curve = list("curve", brms::bf(mu ~ outcome))
  )
  for (name in names(sites)) {
    data <- open_sim(30, 3, sites[[name]][[1]])
    lpmf <- function(rows, counts = rows$n) {
      dpars <- names(.edt_fixed(rows))
      free <- setdiff(.edt_dpar_spec(rows)$dpars, dpars)
      given <- edt_lpmf_args(rows, lapply(
        stats::setNames(nm = free),
        function(par) rep_len(default_dpar_values(par, rows), nrow(rows))
      ))
      given$w <- counts
      if (name == "curve") {
        lq <- sin(seq_len(attr(rows, "edt_W")) / 4)
        given$lq <- matrix(lq - log(sum(exp(lq))), ncol = 1L)
      }
      fns <- compile_edt_functions(rows)
      return(do.call(fns$tree_lpmf, given))
    }
    whole <- suppressWarnings(transform_with(data, sites[[name]][[2]]))
    out <- c(2, 5, 11, 12)
    counts <- whole$n
    people <- attr(whole, "edt_people")$row
    counted <- which(whole$n > 0)
    counts[counted] <- counts[counted] - tabulate(
      people[out], length(counted)
    )
    by_hand <- suppressWarnings(
      transform_with(data[-out, ], sites[[name]][[2]])
    )
    expect_lt(sum(counts), sum(whole$n))
    expect_equal(
      lpmf(whole, counts), lpmf(by_hand),
      tolerance = 1e-10, label = name
    )
  }
})

test_that("an impossible record adds nothing with a count of 0", {
  toy <- toy_structure()
  # The tables of the likelihood follow the dates, so each line list has its
  # own data.
  toy_data <- function(linelist) {
    return(suppressWarnings(suppressMessages(as_epidist_tree_model(
      linelist, toy$delays,
      max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform",
      date_min = as.Date("2024-12-20")
    ))))
  }
  possible <- toy_data(toy_linelist())
  # An admission before the onset, when no date can be wrong.
  linelist <- toy_linelist()
  linelist$hosp[1] <- linelist$onset[1] - 2
  impossible <- toy_data(linelist)
  dpars <- toy_dpars(n = 1)
  dpars$perror <- 0
  fns <- compile_edt_functions(possible)
  lpmf <- function(data, counts) {
    given <- edt_lpmf_args(data, dpars)
    given$w <- counts
    return(do.call(fns$tree_lpmf, given))
  }
  expect_identical(lpmf(impossible, c(1, 1, 1)), -Inf)
  without <- lpmf(possible, c(0, 1, 1))
  expect_true(is.finite(without))
  expect_equal(lpmf(impossible, c(0, 1, 1)), without, tolerance = 1e-12)
})
