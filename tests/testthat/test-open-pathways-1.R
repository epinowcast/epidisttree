test_that("a list-column pathway gives each row its possible pathways", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"), max_delay = 12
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
    pathway = "pathway", obs_date = as.Date("2025-01-25"), max_delay = 12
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
    pathway = "pathway", obs_date = as.Date("2025-01-25"), max_delay = 12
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
    pathway = "pathway", obs_date = as.Date("2025-01-25"), max_delay = 12
  )
  expect_identical(lengths(possible(data)), rep(1L, 4))
  expect_false(attr(data, "edt_open"))
})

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
    mix <- mix_loglik_of(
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
    mix <- mix_loglik_of(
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
  data <- as_epidist_tree_model(
    ll, with_families(delays),
    max_delay = 12
  )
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
    return(data$n[i] * mix_loglik_of(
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
    expected <- data$n[i] * mix_loglik_of(
      dates[i, ], set, lpp, data$edt_tobs[i], data$edt_tref[i],
      data$edt_win[i], list(pars, pars), st, D,
      ewin = data$edt_ewin[i]
    )
    expect_equal(prep$family$log_lik(i, prep), expected, tolerance = 1e-10)
  }
})

test_that("covariates derived from the pathway are found", {
  data <- covariate_data()
  covs <- attr(.edt_pathway_covariates(data, c("outcome", "pathway")), "values")
  expect_identical(covs$outcome, c(alive = "lived", dead = "died"))
  expect_identical(covs$pathway, c(alive = "alive", dead = "dead"))
  expect_length(.edt_pathway_covariates(data, "onset"), 0)
})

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

test_that("a pathway with no known value takes it from its name", {
  # No row is known to be community-alive. The known values are each the last
  # word of their pathway's name, so the value of the rest is too.
  data <- four_data()
  derived <- .edt_pathway_covariates(data, "outcome")
  expect_identical(
    attr(derived, "values")$outcome,
    c(
      "community-alive" = "alive", "community-dead" = "dead",
      "hospital-alive" = "alive", "hospital-dead" = "dead"
    )
  )
  tdata <- transform_with(data, brms::bf(mu ~ 0 + outcome))
  expect_false(anyNA(tdata$outcome))
  expect_identical(sum(tdata$n), 8)
})

test_that("a covariate still missing aborts rather than dropping rows", {
  data <- doubled_data(c("died", NA, NA, NA, "died", NA, NA, NA))
  expect_error(
    transform_with(data, brms::bf(mu ~ 0 + outcome)),
    "outcome.*missing for 6 individuals"
  )
  # A covariate that is not about the pathway is checked in the same way.
  data$age <- c(1, NA, 3, 4, 5, 6, 7, 8)
  expect_error(
    transform_with(data, brms::bf(mu ~ age)),
    "age.*missing for 1 individual"
  )
})

test_that("missingness by a covariate open rows do not know warns", {
  known <- c("died", "lived", NA, NA)
  data <- doubled_data(c(known, known))
  expect_warning(
    transform_with(data, brms::bf(mu ~ 1, pmisshosp ~ 0 + outcome)),
    "4 open rows"
  )
  expect_warning(
    transform_with(data, brms::bf(mu ~ 1, pmisshosp ~ 0 + outcome)),
    "case fatality ratio, can rest on the priors"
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
  skip_on_cran()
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
    up <- upward_of(
      dates, k, data$edt_tobs[i], data$edt_tref[i], data$edt_win[i], pars, st,
      attr(data, "max_delay"),
      ewin = data$edt_ewin[i]
    )
    return(lpp[1, k] + up$loglik[1] + up$lnorm[1])
  }, numeric(1))
  p_dead <- exp(lw[2]) / sum(exp(lw))
  withr::local_seed(1)
  out <- .edt_date_rows(prep_rows(prep, i), data[i, ], function(s) {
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
