# Helpers shared by the test-open-pathways-* files.

open_delays <- function() {
  return(epidisttree_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  ))
}

open_linelist <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03", NA)),
    hosp = as.Date(c("2025-01-04", "2025-01-05", "2025-01-06", "2025-01-07")),
    death = as.Date(c("2025-01-10", NA, NA, NA)),
    discharge = as.Date(c(NA, "2025-01-20", NA, NA))
  ))
}

# Possible pathways of each row, from the bitmask in `edt_paths`.
possible <- function(data) {
  pathways <- attr(data, "structure")$pathways
  return(lapply(data$edt_paths, function(m) {
    return(pathways[bitwAnd(m, 2^(seq_along(pathways) - 1)) > 0])
  }))
}

# Two pathways sharing onset to hosp, then death or discharge
toy_open <- function() {
  delays <- with_families(
    epidisttree_delays(
      from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
      pathway = list(c("alive", "dead"), "dead", "alive"),
      name = c("oh", "hd", "hc")
    ),
    epidisttree_family("lognormal", hd = "gamma", hc = "weibull")
  )
  return(list(delays = delays, st = .edt_delay_structure(delays)))
}

# Parameters for one pathway, so pathways can differ as with a pathway
# covariate
toy_open_pars <- function(D, shift = 0) {
  return(list(
    pmf = list(
      .edt_pmf("lognormal", list(0.8 + shift, 0.5), D, D),
      .edt_pmf("gamma", list(2 + shift, 2), D, D),
      .edt_pmf("weibull", list(2.5, 1.5 + shift), D, D)
    ),
    perror = 0.1, pmiss = 0.2 + shift / 10
  ))
}

open_model <- function(pathway) {
  ll <- open_linelist()
  ll$pathway <- pathway
  return(as_epidist_tree_model(
    ll, with_families(open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = c(hosp = 7L, death = 13L, discharge = 31L)
  ))
}

# The line list of `open_linelist()` with an outcome known only for rows
# whose pathway is known, as model data.
covariate_data <- function() {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  ll$outcome <- c("died", "lived", NA, NA)
  return(as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  ))
}

transform_with <- function(data, formula) {
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  form <- epidist::epidist_formula(data, fam, formula)
  return(suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  ))
}

# `covariate_data()` twice, so each pathway has two rows where it is known.
doubled_data <- function(outcome) {
  ll <- rbind(open_linelist(), open_linelist())
  ll$pathway <- rep(
    list("dead", "alive", c("alive", "dead"), c("alive", "dead")), 2
  )
  ll$outcome <- outcome
  return(as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  ))
}

open_prep_data <- function() {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  return(as_epidist_tree_model(
    ll, with_families(open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  ))
}

open_dpars <- function(data, ndraws, ppath) {
  delay_dpars <- unlist(.edt_delay_dpars(attr(data, "delays")))
  dp <- stats::setNames(
    rep(list(rep(1.2, ndraws), rep(0.5, ndraws)), length(delay_dpars) / 2),
    delay_dpars
  )
  return(c(dp, list(
    perror = rep(0.05, ndraws), pmiss = rep(0.2, ndraws), ppathdead = ppath
  )))
}

# The summed log_lik of a short fit at one draw, and the Stan lpmf at the
# parameters `brms` gives each row for that draw.
loglik_and_lpmf <- function(data, formula) {
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), backend = "cmdstanr",
    chains = 1, iter = 40, warmup = 20, refresh = 0, seed = 1
  )))
  prep <- brms::prepare_predictions(fit, draw_ids = 1)
  ll <- vapply(seq_len(prep$nobs), prep$family$log_lik, numeric(1),
    prep = prep
  )
  tdata <- suppressWarnings(transform_with(data, formula))
  free <- setdiff(.edt_dpar_spec(tdata)$dpars, names(.edt_fixed(tdata)))
  dp <- lapply(stats::setNames(free, free), function(x) {
    return(.edt_get_dpar(prep, x, seq_len(nrow(tdata))))
  })
  lpmf_args <- edt_lpmf_args(tdata, dp)
  if (identical(attr(tdata, "primary"), "curve")) {
    # Each root curve at this draw, from a row that uses it.
    curves <- sort(unique(tdata$edt_curve))
    lpmf_args$lq <- vapply(curves, function(cv) {
      i <- which(tdata$edt_curve == cv & tdata$n > 0)[1]
      return(as.vector(.edt_root_curve(prep, new.env(), i)))
    }, numeric(attr(tdata, "edt_W")))
    lpmf_args$lq <- matrix(lpmf_args$lq, ncol = length(curves))
  }
  fns <- compile_edt_functions(tdata)
  lp <- do.call(fns$tree_lpmf, lpmf_args)
  return(list(ll = sum(ll), lp = lp, tdata = tdata))
}

# Pathways of different lengths: survivors have onset and hospitalisation,
# deaths also a death date. With nothing censored, the line list has
# survivors, deaths, an open row and a row with only an onset, which is
# also open.
uncensored_data <- function(pathway) {
  delays <- epidisttree_delays(
    from = c("onset", "hosp"), to = c("hosp", "death"),
    pathway = list(c("alive", "dead"), "dead"), name = c("hosp", "death")
  )
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03", NA)),
    hosp = as.Date(c("2025-01-04", "2025-01-05", "2025-01-06", "2025-01-04")),
    death = as.Date(c("2025-01-10", NA, NA, NA))
  )
  ll$pathway <- pathway
  return(as_epidist_tree_model(
    ll, delays,
    pathway = "pathway", obs_date = Inf, max_delay = 12, primary = "uniform"
  ))
}

# Row `i`'s log-likelihood under each pathway before normalising, and each
# pathway's log probability of being in the line list, at `pmiss = pm`.
uncensored_pieces <- function(tdata, i, pm) {
  st <- attr(tdata, "structure")
  max_d <- attr(tdata, "max_delay")
  pars <- list(
    pmf = lapply(seq_along(max_d), function(k) {
      return(.edt_pmf("lognormal", list(1.2, 0.5), max_d[k], max(max_d)))
    }),
    perror = 0.05, pmiss = pm
  )
  dates <- data_dates(tdata)
  dates[dates == .edt_missing_date] <- NA
  ups <- lapply(seq_along(st$pathways), function(k) {
    return(.edt_upward(
      dates[i, ], k, tdata$edt_tobs[i], tdata$edt_tref[i], tdata$edt_win[i],
      pars, st, max_d,
      ewin = tdata$edt_ewin[i]
    ))
  })
  lnorm <- vapply(ups, function(u) u$lnorm, numeric(1))
  return(list(
    loglik = vapply(ups, function(u) u$loglik, numeric(1)) + lnorm,
    lnorm = lnorm
  ))
}

# Checks that `log_lik` matches the Stan lpmf for each formula, and that
# each individual has a row per pathway.
expect_loglik_matches <- function(formulas) {
  sim <- open_sim(40, 5)
  expect_true(attr(sim, "edt_open"))
  for (term in names(formulas)) {
    res <- loglik_and_lpmf(sim, formulas[[term]])
    # Each individual has a row for each pathway, and the rest are rows that
    # hold nothing.
    expect_identical(
      sum(res$tdata$edt_unit > 0), 2L * sum(res$tdata$n > 0),
      label = term
    )
    expect_equal(res$ll, res$lp, tolerance = 1e-8, label = term)
  }
  return(invisible(NULL))
}

# Four pathways as in the Ebola line lists. No row is known to be on
# community-alive, whose members have no outcome report to close them.
four_data <- function() {
  all4 <- c(
    "community-alive", "community-dead", "hospital-alive", "hospital-dead"
  )
  delays <- epidisttree_delays(
    from = c("onset", "onset", "hosp", "hosp", "onset"),
    to = c("report", "hosp", "death", "discharge", "death"),
    pathway = list(
      all4, c("hospital-alive", "hospital-dead"), "hospital-dead",
      "hospital-alive", "community-dead"
    ),
    name = c("report", "hosp", "hdeath", "hdischarge", "cdeath")
  )
  d <- as.Date("2025-01-01")
  ll <- data.frame(
    onset = d + c(0, 1, 2, 3, 4, 5, 6, 7),
    report = d + c(2, 3, 4, 5, 6, 7, 8, 9),
    hosp = d + c(3, 4, NA, NA, 7, 8, NA, NA),
    death = d + c(9, NA, 8, NA, NA, NA, NA, NA),
    discharge = d + c(NA, 15, NA, NA, NA, NA, NA, NA)
  )
  ll$pathway <- list(
    "hospital-dead", "hospital-alive", "community-dead", all4,
    c("hospital-alive", "hospital-dead"), c("hospital-alive", "hospital-dead"),
    all4, all4
  )
  ll$outcome <- c("dead", "alive", "dead", NA, NA, NA, NA, NA)
  return(as_epidist_tree_model(
    ll, delays,
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = c(
      report = 7L, hosp = 7L, hdeath = 13L, hdischarge = 31L,
      cdeath = 13L
    ),
    primary = "uniform"
  ))
}

# A line list of `n` individuals with distinct onsets, so each is its own
# pattern, with the pathway known for some of them.
block_data <- function(n = 23, primary = "uniform") {
  ll <- open_linelist()[rep_len(1:4, n), ]
  ll$onset <- ll$onset + rep_len(rep(0:(n %/% 4 + 1), each = 4), n)
  ll$hosp <- ll$hosp + rep_len(rep(0:(n %/% 4 + 1), each = 4), n)
  ll$pathway <- rep_len(
    list("dead", "alive", c("alive", "dead"), c("alive", "dead")), n
  )
  ll$outcome <- rep_len(c("died", "lived", NA, NA), n)
  return(as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-02-25"),
    max_delay = 12, primary = primary
  ))
}
