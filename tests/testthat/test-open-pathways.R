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

test_that("a list-column pathway gives each row its possible pathways", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  expect_identical(
    possible(data),
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
  # The model row takes the first possible pathway
  expect_identical(
    attr(data, "structure")$pathways[data$edt_pathway],
    c("dead", "alive", "alive", "alive")
  )
  expect_identical(data$pathway, c("dead", "alive", "alive", "alive"))
})

test_that("NA in a character pathway means any pathway", {
  ll <- open_linelist()
  ll$pathway <- c("dead", "alive", NA, NA)
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  expect_identical(
    possible(data),
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
})

test_that("recorded events narrow the possible pathways", {
  ll <- open_linelist()
  ll$pathway <- NA_character_
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  # A death date rules out alive, and a discharge date rules out dead
  expect_identical(
    possible(data),
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
})

test_that("a row with no possible pathway errors", {
  ll <- open_linelist()
  ll$pathway <- list("alive", "alive", "alive", "alive")
  expect_error(
    as_epidist_tree_model(
      ll, open_delays(),
      pathway = "pathway", obs_date = as.Date("2025-01-25")
    ),
    "not in any of their possible pathways"
  )
})

test_that("an unknown pathway in a list-column errors", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "lost"), "dead")
  expect_error(
    as_epidist_tree_model(
      ll, open_delays(),
      pathway = "pathway", obs_date = as.Date("2025-01-25")
    ),
    "lost"
  )
})

test_that("rows with one pathway are fitted as before", {
  ll <- open_linelist()
  ll$pathway <- c("dead", "alive", "alive", "dead")
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  expect_identical(lengths(possible(data)), rep(1L, 4))
  expect_false(attr(data, "edt_open"))
})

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

test_that("the R mixture likelihood matches brute-force enumeration", {
  toy <- toy_open()
  D <- 5L
  # alive is pathway 1 and dead pathway 2
  pars <- list(toy_open_pars(D), toy_open_pars(D, shift = 0.3))
  lpp <- log(c(0.7, 0.3))
  cases <- list(
    open = list(dates = c(0L, 2L, NA, NA), set = 1:2),
    dead = list(dates = c(0L, 2L, 4L, NA), set = 2L),
    alive = list(dates = c(NA, 0L, NA, 3L), set = 1L),
    hosp_only = list(dates = c(NA, 0L, NA, NA), set = 1:2)
  )
  ev <- match(toy$st$events, c("onset", "hosp", "death", "discharge"))
  for (case in names(cases)) {
    x <- cases[[case]]
    dates <- x$dates[ev]
    tobs <- 8L
    win <- 6L
    tref <- -3L
    mix <- .edt_mix_loglik(
      dates, x$set, lpp, tobs, tref, win, pars, toy$st, D
    )
    lnum <- vapply(x$set, function(k) {
      return(lpp[k] + brute_loglik(
        dates, k, tobs, tref, win, pars[[k]], toy$st, D
      ) + brute_cond_lnorm(k, 0L, pars[[k]], toy$st, D, win, tobs = tobs))
    }, numeric(1))
    lden <- vapply(1:2, function(k) {
      return(lpp[k] + brute_cond_lnorm(
        k, 0L, pars[[k]], toy$st, D, win,
        tobs = tobs
      ))
    }, numeric(1))
    lse <- function(x) max(x) + log(sum(exp(x - max(x))))
    expect_equal(
      mix, lse(lnum) - lse(lden),
      tolerance = 1e-10, label = case
    )
  }
})

test_that("the R mixture matches brute force with missingness differing by pathway and event", { # nolint: line_length_linter.
  toy <- toy_open()
  D <- 5L
  pars <- list(toy_open_pars(D), toy_open_pars(D, shift = 0.3))
  # Events are onset, hosp, death, discharge. Survivors leave their
  # discharge unrecorded far more often than deaths leave their death.
  pars[[1]]$pmiss <- matrix(c(0.1, 0.1, 0.1, 0.7), nrow = 1)
  pars[[2]]$pmiss <- matrix(c(0.1, 0.1, 0.05, 0.1), nrow = 1)
  lpp <- log(c(0.7, 0.3))
  cases <- list(
    open = list(dates = c(0L, 2L, NA, NA), set = 1:2),
    dead = list(dates = c(0L, 2L, 4L, NA), set = 2L),
    alive = list(dates = c(NA, 0L, NA, 3L), set = 1L),
    hosp_only = list(dates = c(NA, 0L, NA, NA), set = 1:2)
  )
  ev <- match(toy$st$events, c("onset", "hosp", "death", "discharge"))
  lse <- function(x) max(x) + log(sum(exp(x - max(x))))
  for (case in names(cases)) {
    x <- cases[[case]]
    dates <- x$dates[ev]
    tobs <- 8L
    win <- 6L
    tref <- -3L
    mix <- .edt_mix_loglik(
      dates, x$set, lpp, tobs, tref, win, pars, toy$st, D
    )
    lnum <- vapply(x$set, function(k) {
      return(lpp[k] + brute_loglik(
        dates, k, tobs, tref, win, pars[[k]], toy$st, D
      ) + brute_cond_lnorm(k, 0L, pars[[k]], toy$st, D, win, tobs = tobs))
    }, numeric(1))
    lden <- vapply(1:2, function(k) {
      return(lpp[k] + brute_cond_lnorm(
        k, 0L, pars[[k]], toy$st, D, win,
        tobs = tobs
      ))
    }, numeric(1))
    expect_equal(
      mix, lse(lnum) - lse(lden),
      tolerance = 1e-10, label = case
    )
  }
})

open_model <- function(pathway) {
  ll <- open_linelist()
  ll$pathway <- pathway
  return(as_epidist_tree_model(
    ll, with_families(open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  ))
}

test_that("each pathway but the first has a ppath parameter", {
  data <- open_model(c("dead", "alive", NA, NA))
  spec <- .edt_dpar_spec(data)
  # alive is the reference, as pathways are sorted
  expect_identical(spec$ppath, "ppathdead")
  expect_true("ppathdead" %in% spec$dpars)
  expect_identical(spec$links[spec$dpars == "ppathdead"], "identity")
})

test_that("ppath is free when a row is open and fixed otherwise", {
  open <- .edt_fixed_dpars(open_model(c("dead", "alive", NA, NA)))
  expect_false("ppathdead" %in% names(open))
  known <- .edt_fixed_dpars(open_model(c("dead", "alive", "alive", "dead")))
  expect_identical(known$ppathdead$value, 0)
  # A formula for any ppath parameter frees them all
  expect_identical(known$ppathdead$freed_by, "ppathdead")
})

test_that("ppath has a logistic(0, 1) prior", {
  data <- open_model(c("dead", "alive", NA, NA))
  prior <- epidist_model_prior.epidist_tree_model(
    data, brms::bf(mu ~ 1)
  )
  expect_identical(
    prior$prior[prior$dpar == "ppathdead" & prior$class == "Intercept"],
    "logistic(0, 1)"
  )
})

test_that("a single pathway has no ppath parameter", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date("2025-01-04")
  )
  data <- as_epidist_tree_model(ll, with_families(delays))
  expect_length(.edt_dpar_spec(data)$ppath, 0)
})

test_that("the Stan lpmf with open rows matches the R mixture", {
  skip_if_no_cmdstan()
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  data <- as_epidist_tree_model(
    ll, with_families(open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  )
  st <- attr(data, "structure")
  D <- attr(data, "max_delay")
  delay_dpars <- unlist(.edt_delay_dpars(attr(data, "delays")))
  vals <- list(mu = 1.2, sigma = 0.5)
  dpars <- stats::setNames(
    rep(list(1.2, 0.5), length(delay_dpars) / 2), delay_dpars
  )
  dpars <- c(dpars, list(perror = 0.05, pmiss = 0.2, ppathdead = -0.4))
  fns <- compile_edt_functions(data)
  lp <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dpars))
  pars <- list(
    pmf = lapply(seq_along(D), function(k) {
      return(.edt_pmf("lognormal", list(vals$mu, vals$sigma), D[k], max(D)))
    }),
    perror = 0.05, pmiss = 0.2
  )
  lpp <- c(0, -0.4) - log(sum(exp(c(0, -0.4))))
  dates <- data_dates(data)
  dates[dates == .edt_missing_date] <- NA
  expected <- sum(vapply(seq_len(nrow(data)), function(i) {
    set <- which(bitwAnd(data$edt_paths[i], c(1L, 2L)) > 0)
    return(data$n[i] * .edt_mix_loglik(
      dates[i, ], set, lpp, data$edt_tobs[i], data$edt_tref[i],
      data$edt_win[i], list(pars, pars), st, D,
      ewin = data$edt_ewin[i]
    ))
  }, numeric(1)))
  expect_equal(lp, expected, tolerance = 1e-8)
})

test_that("log_lik of an open row is the R mixture times its count", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  data <- as_epidist_tree_model(
    ll, with_families(open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "uniform"
  )
  data$n <- c(1, 2, 1, 3)
  st <- attr(data, "structure")
  D <- attr(data, "max_delay")
  delay_dpars <- unlist(.edt_delay_dpars(attr(data, "delays")))
  ndraws <- 3
  dp <- stats::setNames(
    rep(list(rep(1.2, ndraws), rep(0.5, ndraws)), length(delay_dpars) / 2),
    delay_dpars
  )
  dp <- c(dp, list(
    perror = rep(0.05, ndraws), pmiss = rep(0.2, ndraws),
    ppathdead = c(-0.4, 0, 0.3)
  ))
  prep <- mock_prep(data, dp)
  pars <- list(
    pmf = lapply(seq_along(D), function(k) {
      m <- .edt_pmf("lognormal", list(1.2, 0.5), D[k], max(D))
      return(m[rep(1, ndraws), , drop = FALSE])
    }),
    perror = rep(0.05, ndraws), pmiss = rep(0.2, ndraws)
  )
  eta <- cbind(0, dp$ppathdead)
  lpp <- eta - log(rowSums(exp(eta)))
  dates <- data_dates(data)
  dates[dates == .edt_missing_date] <- NA
  for (i in seq_len(nrow(data))) {
    set <- which(bitwAnd(data$edt_paths[i], c(1L, 2L)) > 0)
    expected <- data$n[i] * .edt_mix_loglik(
      dates[i, ], set, lpp, data$edt_tobs[i], data$edt_tref[i],
      data$edt_win[i], list(pars, pars), st, D,
      ewin = data$edt_ewin[i]
    )
    expect_equal(prep$family$log_lik(i, prep), expected, tolerance = 1e-10)
  }
})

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

test_that("covariates derived from the pathway are found", {
  data <- covariate_data()
  covs <- attr(.edt_pathway_covariates(data, c("outcome", "pathway")), "values")
  expect_identical(covs$outcome, c(alive = "lived", dead = "died"))
  expect_identical(covs$pathway, c(alive = "alive", dead = "dead"))
  expect_length(.edt_pathway_covariates(data, "onset"), 0)
})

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

test_that("a covariate unknown for a known row is still derived", {
  known <- c("died", "lived", NA, NA)
  data <- doubled_data(c(known, known))
  data$outcome[2] <- NA
  derived <- .edt_pathway_covariates(data, "outcome")
  expect_identical(
    attr(derived, "values")$outcome, c(alive = "lived", dead = "died")
  )
  tdata <- transform_with(data, brms::bf(mu ~ outcome))
  # The known row takes the value of its pathway, so no one is dropped.
  expect_false(anyNA(tdata$outcome))
  expect_identical(sum(tdata$n), 8)
  own <- tdata[tdata$n > 0, ]
  expect_true(all(own$outcome[own$edt_pathway == 1] == "lived"))
})

test_that("a covariate with no value recorded for a pathway is not derived", {
  data <- doubled_data(c("died", NA, NA, NA, "died", NA, NA, NA))
  expect_length(.edt_pathway_covariates(data, "outcome"), 0)
})

test_that("missingness by a covariate open rows do not know warns", {
  known <- c("died", "lived", NA, NA)
  data <- doubled_data(c(known, known))
  expect_warning(
    transform_with(data, brms::bf(mu ~ 1, pmisshosp ~ 0 + outcome)),
    "4 open rows"
  )
  expect_no_warning(
    transform_with(data, brms::bf(mu ~ 1, pmisshosp ~ 1))
  )
  # A covariate of a delay, rather than of missingness, is fine.
  expect_no_warning(
    transform_with(data, brms::bf(mu ~ 0 + outcome))
  )
})

test_that("a pathway covariate gives each individual a row per pathway", {
  tdata <- transform_with(covariate_data(), brms::bf(mu ~ outcome))
  # Each individual is counted once, on its own row.
  expect_identical(sum(tdata$n), 4)
  expect_identical(sum(tdata$n > 0), 4L)
  expect_identical(nrow(tdata), 8L)
  # Its other rows hold no one, so log_lik, loo and pp_check leave them out.
  fam <- epidist::epidist_family(covariate_data(), family = brms::lognormal())
  expect_identical(
    epidist::epidist_excluded_rows(fam, tdata), which(tdata$n == 0)
  )
  expect_length(epidist::epidist_excluded_rows(fam, tdata), 4L)
  # Each individual has one row for each pathway, with the pathway's
  # covariates.
  by_unit <- split(seq_len(nrow(tdata)), tdata$edt_unit)
  expect_length(by_unit, 4)
  for (rows in by_unit) {
    expect_setequal(tdata$edt_pathway[rows], 1:2)
    expect_identical(
      as.character(tdata$outcome[rows]),
      unname(c("lived", "died")[tdata$edt_pathway[rows]])
    )
    expect_identical(sum(tdata$n[rows] > 0), 1L)
  }
})

test_that("rows are not copied without a pathway covariate", {
  data <- covariate_data()
  expect_identical(nrow(transform_with(data, brms::bf(mu ~ 1))), 4L)
  # The pathway probabilities do not need copies.
  expect_identical(
    nrow(transform_with(data, brms::bf(mu ~ 1, ppathdead ~ outcome))), 4L
  )
})

test_that("pathway covariates work in any term", {
  data <- open_sim(40, 6)
  for (f in list(
    brms::bf(mu ~ (1 | outcome)), brms::bf(mu ~ s(age, by = outcome, k = 3)),
    brms::bf(mu ~ age * outcome), brms::bf(mu ~ gp(age, by = outcome, k = 3))
  )) {
    expect_no_error(
      epidist::epidist(data, formula = f, fn = brms::make_stancode)
    )
  }
})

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

test_that("epidisttree_pathway_draws() gives each pathway's probability", {
  data <- open_prep_data()
  ndraws <- 3
  ppath <- c(-0.4, 0, 0.3)
  local_mocked_bindings(
    .edt_fit_data = function(object) {
      return(data)
    },
    .edt_prepare = function(object, newdata, ndraws) {
      prep <- mock_prep(data, open_dpars(data, 3, c(-0.4, 0, 0.3)))
      return(list(prep = prep, index = toy_index(3)))
    },
    .edt_strata_cols = function(object, newdata) {
      return(NULL)
    }
  )
  out <- epidisttree_pathway_draws(NULL, newdata = data[1:2, ])
  expect_s3_class(out, "tbl_df")
  expect_named(
    out, c(".row", ".chain", ".iteration", ".draw", "pathway", "prob")
  )
  expect_identical(nrow(out), 12L)
  sums <- tapply(out$prob, paste(out$.row, out$.draw), sum)
  expect_equal(as.vector(sums), rep(1, 2 * ndraws), tolerance = 1e-12)
  dead <- out[out$pathway == "dead" & out$.row == 1, ]
  expect_equal(dead$prob, stats::plogis(ppath), tolerance = 1e-12)
})

test_that("date draws of an open row sample its pathway from its posterior", {
  data <- open_prep_data()
  ndraws <- 4000
  prep <- mock_prep(data, open_dpars(data, ndraws, rep(-0.4, ndraws)))
  st <- attr(data, "structure")
  i <- 3
  dates <- data_dates(data)[i, ]
  dates[dates == .edt_missing_date] <- NA
  pars <- .edt_row_pars(prep, i)
  lpp <- .edt_row_lpp(prep, i)
  lw <- vapply(1:2, function(k) {
    up <- .edt_upward(
      dates, k, data$edt_tobs[i], data$edt_tref[i], data$edt_win[i], pars, st,
      attr(data, "max_delay"),
      ewin = data$edt_ewin[i]
    )
    return(lpp[1, k] + up$loglik[1] + up$lnorm[1])
  }, numeric(1))
  p_dead <- exp(lw[2]) / sum(exp(lw))
  withr::local_seed(1)
  out <- .edt_date_rows(prep, data[i, ], function(s) {
    return(.edt_row_draws(s, toy_index(ndraws)))
  })
  by_draw <- unique(out[c(".draw", "pathway")])
  expect_identical(nrow(by_draw), as.integer(ndraws))
  # Within about four Monte Carlo standard errors
  expect_lt(abs(mean(by_draw$pathway == "dead") - p_dead), 0.03)
  # Each draw has only the events of its pathway
  expect_false(any(out$pathway == "dead" & out$event == "discharge"))
  expect_false(any(out$pathway == "alive" & out$event == "death"))
})

test_that("posterior_predict of an open row replicates each draw's pathway", {
  data <- open_prep_data()
  ndraws <- 2000
  # Discharge dates are almost always missing, so alive replicates record
  # fewer dates than dead ones.
  dp <- open_dpars(data, ndraws, rep(20, ndraws))
  dp$pmissdischarge <- rep(6, ndraws)
  # A large ppathdead makes every open row dead.
  prep <- mock_prep(data, dp)
  withr::local_seed(2)
  y <- prep$family$posterior_predict(3, prep)
  expect_length(y, ndraws)
  known <- function(g) {
    one <- data[3, ]
    one$edt_paths <- bitwShiftL(1L, g - 1L)
    one$edt_pathway <- g
    kprep <- mock_prep(one, dp)
    withr::local_seed(2)
    return(mean(kprep$family$posterior_predict(1, kprep)))
  }
  expect_equal(mean(y), known(2L), tolerance = 0.05)
  expect_gt(known(2L) - known(1L), 0.1)
})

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

test_that("log_lik with pathway covariates in any term matches Stan", {
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(40, 5)
  expect_true(attr(data, "edt_open"))
  formulas <- list(
    smooth = brms::bf(mu ~ s(age, by = outcome, k = 3), ppathdead ~ 1),
    group = brms::bf(mu ~ (1 | outcome), pmisshosp ~ outcome),
    interaction = brms::bf(mu ~ age * outcome, perrordeath ~ pathway),
    gp = brms::bf(mu ~ gp(age, by = outcome, k = 5, c = 5 / 4)),
    slope = brms::bf(mu ~ (age | outcome)),
    crossed = brms::bf(mu ~ (1 | grp:outcome), ppathdead ~ 1),
    delay_group = brms::bf(mu ~ outcome + (1 | grp), sigma ~ (1 | outcome)),
    monotonic = brms::bf(mu ~ mo(as.ordered(grp)) * outcome)
  )
  for (term in names(formulas)) {
    res <- loglik_and_lpmf(data, formulas[[term]])
    # Each individual has a row for each pathway.
    expect_identical(nrow(res$tdata), 2L * sum(res$tdata$n > 0), label = term)
    expect_equal(res$ll, res$lp, tolerance = 1e-8, label = term)
  }
})

test_that("rows per pathway fit without threading, with a message", {
  data <- covariate_data()
  thr <- brms::threading(2)
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  args_for <- function(formula) {
    form <- epidist::epidist_formula(data, fam, formula)
    tdata <- transform_with(data, formula)
    return(epidist::epidist_fit_args(
      tdata, list(threads = thr, init = 0),
      family = fam, formula = form
    ))
  }
  expect_message(args_for(brms::bf(mu ~ outcome)), "without threading")
  args <- suppressMessages(args_for(brms::bf(mu ~ outcome)))
  expect_null(args$threads)
  expect_identical(args$init, 0)
  # Without rows per pathway threading is kept.
  expect_identical(args_for(brms::bf(mu ~ 1))$threads, thr)
})

test_that("predicted draws of an open row sample each draw's pathway", {
  data <- open_prep_data()
  ndraws <- 400
  idx <- data.frame(
    .chain = 1L, .iteration = seq_len(ndraws), .draw = seq_len(ndraws)
  )
  draws_with <- function(ppath) {
    prep <- mock_prep(data, open_dpars(data, ndraws, rep(ppath, ndraws)))
    withr::local_seed(3)
    out <- .edt_predicted_draws(prep, data, idx)
    return(out[out$.row == 3, ])
  }
  dead <- draws_with(20)
  alive <- draws_with(-20)
  # Each replicate takes one pathway, and has every event of the possible
  # pathways, with no date for events not on its pathway.
  expect_setequal(dead$event, c("onset", "hosp", "death", "discharge"))
  expect_true(all(dead$pathway == "dead"))
  expect_true(all(alive$pathway == "alive"))
  expect_true(all(is.na(dead$.prediction[dead$event == "discharge"])))
  expect_true(all(is.na(alive$.prediction[alive$event == "death"])))
  # Even odds give both pathways.
  even <- draws_with(0)
  expect_setequal(unique(even$pathway), c("alive", "dead"))
  per_draw <- tapply(even$pathway, even$.draw, function(x) length(unique(x)))
  expect_true(all(per_draw == 1L))
})

test_that("rows per pathway are not read as days of the root curve", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  ll$outcome <- c("died", "lived", NA, NA)
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "curve"
  )
  sd <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ outcome, lroot ~ s(root_day, k = 3)),
    fn = brms::make_standata
  ))
  expect_length(sd$edt_grid, sd$edt_W)
  # The grid rows are the days of the root window, in order.
  tdata <- transform_with(
    data, brms::bf(mu ~ outcome, lroot ~ s(root_day, k = 3))
  )
  expect_true(all(tdata$n[sd$edt_grid] == 0 & tdata$edt_unit[sd$edt_grid] == 0))
})

test_that("open pathways combine with a root curve per group", {
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(40, 7, primary = "curve")
  data$grp <- factor(data$grp)
  formula <- brms::bf(
    mu ~ outcome, ppathdead ~ 1, lroot ~ s(root_day, by = grp, k = 4)
  )
  res <- loglik_and_lpmf(data, formula)
  # Two curves, and each individual has a row for each pathway.
  expect_length(unique(res$tdata$edt_curve), 2L)
  expect_identical(
    sum(res$tdata$n == 0 & res$tdata$edt_unit > 0), sum(res$tdata$n > 0)
  )
  expect_equal(res$ll, res$lp, tolerance = 1e-8)
})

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

test_that("pmiss is estimated with open rows when nothing is censored", {
  data <- uncensored_data(
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
  tdata <- transform_with(data, brms::bf(mu ~ 1))
  expect_false("pmiss" %in% names(.edt_fixed(tdata)))
  # The open row leaves death unrecorded only if it died, so pmiss moves
  # the weight of each of its pathways.
  i <- which(
    bitwAnd(tdata$edt_paths, tdata$edt_paths - 1L) > 0 &
      tdata$edt_d1 != .edt_missing_date
  )[1]
  weights <- function(pm) {
    lw <- log(c(0.5, 0.5)) + uncensored_pieces(tdata, i, pm)$loglik
    return(exp(lw - max(lw)) / sum(exp(lw - max(lw))))
  }
  expect_gt(max(abs(weights(0.2) - weights(0.6))), 0.05)
})

test_that("naming a pathway probability estimates pmiss when nothing is censored", { # nolint: line_length_linter.
  data <- uncensored_data(list("dead", "alive", "alive", "dead"))
  expect_false(attr(data, "edt_open"))
  named <- transform_with(data, brms::bf(mu ~ 1, ppathdead ~ 1))
  expect_false("pmiss" %in% names(.edt_fixed(named)))
  # A known row is still normalised over every pathway, and the pathways
  # differ in length, so pmiss moves how the data weigh P(dead).
  i <- which(named$edt_pathway == 1L & named$n > 0)[1]
  ratio <- function(pm) {
    pieces <- uncensored_pieces(named, i, pm)
    ll <- function(p) {
      lpp <- log(c(1 - p, p))
      return(lpp[1] + pieces$loglik[1] - log(sum(exp(lpp + pieces$lnorm))))
    }
    return(ll(0.3) - ll(0.6))
  }
  expect_gt(abs(ratio(0.2) - ratio(0.6)), 0.01)
  # Without the pathway probabilities pmiss stays fixed.
  plain <- transform_with(data, brms::bf(mu ~ 1))
  expect_identical(.edt_fixed(plain)$pmiss, 0.5)
})

test_that("date summaries of a fit with pathway covariates take each pathway's covariates", { # nolint: line_length_linter.
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(60, 5)
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 0 + outcome, pmisshosp ~ 0 + pathway),
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 40, warmup = 20, refresh = 0, seed = 1
  )))
  derived <- .edt_fit_pathway_covariates(fit)
  expect_setequal(derived, c("outcome", "pathway"))
  expect_identical(
    attr(derived, "values")$outcome, c(alive = "lived", dead = "died")
  )
  dates <- .edt_summarise_draws(
    epidisttree_date_draws(fit, data, ndraws = 10)
  )
  expect_length(unique(dates$.row), nrow(data))
  expect_true(all(is.finite(dates$p_happened)))
})
