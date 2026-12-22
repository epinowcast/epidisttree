toy_data <- function(censored = TRUE, D = 6L) {
  toy <- toy_structure()
  return(as_epidist_tree_model(
    toy_linelist(), toy$delays,
    max_delay = D, obs_date = if (censored) as.Date("2025-01-10") else Inf,
    primary = "uniform", quad_nodes = 5L
  ))
}

test_that("log_lik is the R likelihood of each row times its count", {
  for (rt in c(TRUE, FALSE)) {
    data <- toy_data(censored = rt)
    data$n <- c(1, 3, 2)
    prep <- mock_prep(data, toy_dpars())
    fam <- prep$family
    st <- attr(data, "structure")
    D <- max(attr(data, "max_delay"))
    for (i in seq_len(nrow(data))) {
      ll <- fam$log_lik(i, prep)
      expect_length(ll, prep$ndraws)
      expect_true(all(is.finite(ll)))
      dp <- toy_dpars()
      pars <- list(
        pmf = list(
          .edt_pmf("lognormal", list(dp$mu, dp$sigma), D),
          .edt_pmf("gamma", list(dp$muoh, dp$shapeoh), D),
          .edt_pmf("weibull", list(dp$muhd, dp$shapehd), D)
        ),
        perror = dp$perror, pmiss = dp$pmiss
      )
      # Scoped rows take the nodes, as log_lik does.
      pars <- .edt_node_pars(
        pars, prep, i, .edt_prep_row(i, prep), data$edt_pathway[i],
        new.env()
      )
      dates <- unlist(
        as.data.frame(data)[i, paste0("edt_d", 1:4)],
        use.names = FALSE
      )
      dates[dates == .edt_missing_date] <- NA
      up <- .edt_upward(
        dates, data$edt_pathway[i], data$edt_tobs[i], data$edt_tref[i],
        data$edt_win[i], pars, st, D,
        ewin = data$edt_ewin[i]
      )
      expect_equal(ll, data$n[i] * up$loglik, tolerance = 1e-10)
    }
  }
})

test_that("posterior_predict replicates the number of recorded dates", {
  data <- toy_data()
  ndraws <- 400
  dp <- toy_dpars(n = ndraws)
  withr::local_seed(2)
  prep <- mock_prep(data, dp)
  fam <- prep$family
  for (i in seq_len(nrow(data))) {
    yrep <- fam$posterior_predict(i, prep)
    expect_length(yrep, ndraws)
    expect_true(all(yrep %in% 1:4))
  }
})

test_that("posterior_epred is the mean number of recorded dates", {
  data <- toy_data()
  ndraws <- 50
  withr::local_seed(4)
  prep <- mock_prep(data, toy_dpars(n = ndraws))
  epred <- prep$family$posterior_epred(prep)
  expect_identical(dim(epred), c(as.integer(ndraws), nrow(data)))
  expect_true(all(epred >= 1 & epred <= 4))
  expect_false(all(epred == round(epred)))
})

test_that("posterior_epred matches the mean of many replicates", {
  mc_epred <- function(prep, i, copies) {
    rw <- .edt_prep_row(i, prep)
    reps <- .edt_replicate(
      rw$dates, rw$g, rw$tobs, rw$tref, rw$win, rw$pars,
      rw$info$structure, rw$info$max_delay,
      entry = rw$entry, copies = copies, ewin = rw$ewin
    )
    return(rowMeans(matrix(rowSums(!is.na(reps)), nrow = prep$ndraws)))
  }
  for (censored in c(TRUE, FALSE)) {
    data <- toy_data(censored = censored, D = 5L)
    withr::local_seed(6)
    prep <- mock_prep(data, toy_dpars(n = 4))
    epred <- prep$family$posterior_epred(prep)
    for (i in seq_len(nrow(data))) {
      expect_equal(
        epred[, i], mc_epred(prep, i, 4000L),
        tolerance = 0.03, info = paste(censored, i)
      )
    }
  }
})

test_that("posterior_epred of an open row averages over its pathways", {
  # A discharge takes longer than a death, so is less often recorded.
  slow_discharge <- function(dpar, rows) {
    if (dpar == "mudischarge") {
      return(3.2)
    }
    return(default_dpar_values(dpar, rows))
  }
  # With and without a covariate that follows the pathway.
  for (formula in list(brms::bf(mu ~ 1), brms::bf(mu ~ outcome))) {
    fit <- suppressWarnings(suppressMessages(epidist::epidist(
      open_sim(60, 3),
      formula = formula, family = brms::lognormal(), empty = TRUE
    )))
    several <- bitwAnd(fit$data$edt_paths, fit$data$edt_paths - 1L) > 0
    open <- which(several & fit$data$n > 0)
    # With time for a death to be recorded but often not a discharge.
    tobs <- fit$data$edt_tobs[open]
    open <- utils::head(open[tobs > 8 & tobs < 30], 3)
    prep <- newdata_prep(fit, dpar_values = slow_discharge)
    epred <- prep$family$posterior_epred(prep)
    n <- 20000L
    copies <- newdata_prep(fit, ndraws = n, dpar_values = slow_discharge)
    withr::local_seed(2)
    for (i in open) {
      reps <- prep$family$posterior_predict(i, copies)
      expect_equal(
        epred[1, i], mean(reps),
        tolerance = 4 * stats::sd(reps) / sqrt(n) / mean(reps),
        info = as.character(i)
      )
    }
  }
})

test_that("posterior_epred with an entry event matches many replicates", {
  toy <- toy_structure()
  # Entry events at, above and beside the events they are paired with.
  for (entry in c("hosp", "death", "report")) {
    data <- as_epidist_tree_model(
      toy_linelist(), toy$delays,
      max_delay = 6L, obs_date = as.Date("2025-01-10"),
      entry = entry, primary = "uniform"
    )
    data <- data[!is.na(toy_linelist()[[entry]]), ]
    withr::local_seed(8)
    prep <- mock_prep(data, toy_dpars(n = 3))
    epred <- prep$family$posterior_epred(prep)
    expect_identical(dim(epred), c(3L, nrow(data)))
    for (i in seq_len(nrow(data))) {
      rw <- .edt_prep_row(i, prep)
      reps <- .edt_replicate(
        rw$dates, rw$g, rw$tobs, rw$tref, rw$win, rw$pars,
        rw$info$structure, rw$info$max_delay,
        entry = rw$entry, copies = 5000L, ewin = rw$ewin
      )
      expect_equal(
        epred[, i], rowMeans(matrix(rowSums(!is.na(reps)), nrow = 3)),
        tolerance = 0.02, info = paste(entry, i)
      )
    }
  }
})

test_that("posterior_epred is the same on repeated calls with an entry event", {
  toy <- toy_structure()
  data <- as_epidist_tree_model(
    toy_linelist(), toy$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"),
    entry = "hosp", primary = "uniform"
  )
  data <- data[!is.na(toy_linelist()$hosp), ]
  prep <- mock_prep(data, toy_dpars(n = 3))
  expect_identical(
    prep$family$posterior_epred(prep), prep$family$posterior_epred(prep)
  )
})

test_that("posterior_predict reflects missingness and censoring", {
  data <- toy_data(D = 5L)
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  # no errors, a fixed missingness probability
  dp$perror <- rep(1e-6, ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  # the first individual is far from the observation time, so every event
  # has happened and each is recorded with probability 0.7
  withr::local_seed(3)
  prep <- mock_prep(data, dp)
  yrep <- prep$family$posterior_predict(1, prep)
  expect_equal(mean(yrep), 4 * 0.7, tolerance = 0.05)
  # with the observation time on the first date, later events have not
  # happened, so fewer dates are recorded
  data$edt_tobs[1] <- 0L
  prep <- mock_prep(data, dp)
  yrep_censored <- prep$family$posterior_predict(1, prep)
  expect_lt(mean(yrep_censored), mean(yrep) - 1)
})

test_that("without censoring every event is replicated as happened", {
  data <- toy_data(censored = FALSE, D = 5L)
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  dp$perror <- rep(1e-6, ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  withr::local_seed(4)
  prep <- mock_prep(data, dp)
  yrep <- prep$family$posterior_predict(1, prep)
  # Each of four events is recorded with probability 0.7, given at least one.
  expect_equal(mean(yrep), 4 * 0.7 / (1 - 0.3^4), tolerance = 0.05)
})

test_that("log_lik and posterior_predict use per-event missingness", {
  toy <- toy_structure()
  D <- 5L
  data <- as_epidist_tree_model(
    toy_linelist(), toy$delays,
    max_delay = D,
    obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  st <- attr(data, "structure")
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  dp$perror <- rep(1e-6, ndraws)
  # Each event's missingness is the shared one moved by its offset.
  pm <- c(0.1, 0.5, 0.2, 0.7)
  names(pm) <- .edt_offset_dpars(st$events)$pmiss
  for (nm in names(pm)) {
    dp[[nm]] <- rep(stats::qlogis(pm[[nm]]) - stats::qlogis(0.3), ndraws)
  }
  prep <- mock_prep(data, dp)
  pars <- .edt_row_pars(prep, 1)
  expect_identical(dim(pars$pmiss), c(as.integer(ndraws), length(st$events)))
  expect_equal(unname(pars$pmiss[1, ]), unname(pm), tolerance = 1e-12)
  # Error offsets that are not given are zero, so perror is shared.
  expect_null(dim(pars$perror))
  dates <- unlist(
    as.data.frame(data)[1, paste0("edt_d", 1:4)],
    use.names = FALSE
  )
  dates[dates == .edt_missing_date] <- NA
  up <- .edt_upward(
    dates, data$edt_pathway[1], data$edt_tobs[1], data$edt_tref[1],
    data$edt_win[1], pars, st, D,
    ewin = data$edt_ewin[1]
  )
  expect_equal(
    prep$family$log_lik(1, prep), data$n[1] * up$loglik,
    tolerance = 1e-10
  )
  # every event of the first individual has happened, so each is recorded
  # with probability one minus its own missingness probability
  withr::local_seed(5)
  yrep <- prep$family$posterior_predict(1, prep)
  expect_equal(mean(yrep), sum(1 - pm), tolerance = 0.05)
})

test_that("replicates have entered the line list by the observation time", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  ndraws <- 1000
  pars <- toy_pars(D, n = ndraws)
  pars$perror <- rep(1e-6, ndraws)
  pars$pmiss <- rep(1e-6, ndraws)
  ev <- c("onset", "report", "hosp", "death")
  dates <- c(0L, NA, NA, NA)[match(st$events, ev)]
  hosp <- match("hosp", st$events)
  withr::local_seed(6)
  free <- .edt_replicate(dates, 1L, 1L, 0L, 1L, pars, st, D)
  entered <- .edt_replicate(
    dates, 1L, 1L, 0L, 1L, pars, st, D,
    entry = hosp
  )
  # without the entry condition admission is often after the observation
  # time, and with it every replicate has been admitted and recorded
  expect_lt(mean(!is.na(free[, hosp])), 0.9)
  expect_false(anyNA(entered[, hosp]))
  expect_true(all(entered[, hosp] <= 1L))
})

test_that("replicates have at least one recorded date", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  ndraws <- 4000
  pars <- toy_pars(D, n = ndraws)
  pars$perror <- rep(1e-6, ndraws)
  pars$pmiss <- rep(0.8, ndraws)
  ev <- c("onset", "report", "hosp", "death")
  dates <- c(0L, NA, NA, NA)[match(st$events, ev)]
  withr::local_seed(7)
  # far from the observation time every event has happened, so the number
  # recorded is binomial given that it is at least one
  rep_dates <- .edt_replicate(dates, 1L, 100L, 0L, 1L, pars, st, D)
  n_rec <- rowSums(!is.na(rep_dates))
  expect_true(all(n_rec >= 1))
  expect_equal(mean(n_rec), 4 * 0.2 / (1 - 0.8^4), tolerance = 0.05)
})

test_that("depth-two replicates are censored at the observation time", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  ndraws <- 500
  pars <- toy_pars(D, n = ndraws)
  pars$perror <- rep(0.9, ndraws)
  pars$pmiss <- rep(1e-6, ndraws)
  ev <- c("onset", "report", "hosp", "death")
  dates <- c(0L, NA, NA, NA)[match(st$events, ev)]
  tobs <- 3L * D + 1L
  withr::local_seed(8)
  rep_dates <- .edt_replicate(dates, 1L, tobs, 0L, 1L, pars, st, D)
  expect_lte(max(rep_dates, na.rm = TRUE), tobs)
})

test_that(".edt_info() reads the settings from data and from the family", {
  data <- toy_data()
  prep <- mock_prep(data, toy_dpars())
  info <- .edt_info(data)
  expect_named(info, intersect(.edt_attrs(), names(attributes(data))))
  same <- setdiff(names(info), "delays")
  expect_identical(.edt_info(prep)[same], info[same])
  # The delays of the family carry the fitted families, so they win.
  attr(data, "delays")$family <- NULL
  expect_identical(.edt_info(data, prep)$delays, .edt_info(prep)$delays)
  expect_identical(prep$family$epidisttree$spec, .edt_dpar_spec(
    .edt_set_attrs(data, .edt_info(data, prep))
  ))
  expect_error(.edt_info(list(family = list())), "no settings")
})

test_that(".edt_set_attrs() keeps existing attributes only when asked", {
  x <- structure(list(), a = 1)
  expect_identical(attr(.edt_set_attrs(x, list(a = 2, b = 3)), "a"), 2)
  kept <- .edt_set_attrs(x, list(a = 2, b = 3), overwrite = FALSE)
  expect_identical(attributes(kept)[c("a", "b")], list(a = 1, b = 3))
})

test_that("the brms row methods keep no state in the namespace", {
  expect_false(exists(".edt_cache_env", asNamespace("epidisttree")))
  expect_false(exists(".edt_brms_cache", asNamespace("epidisttree")))
})

# The row methods with the family's cache removed, so each row builds its
# own pmfs.
uncached <- function(prep) {
  prep$family$edt_cache <- NULL
  return(prep)
}

row_varying_prep <- function(data, n = 4) {
  dp <- toy_dpars(n = n)
  prep <- mock_prep(data, dp)
  # A covariate that moves the first delay's mean between rows.
  prep$dpars$mu <- outer(dp$mu, c(0, 0.4, 0.4))
  return(prep)
}

run_rows <- function(prep, method, seed = 11) {
  withr::local_seed(seed)
  rows <- seq_len(prep$nobs)
  return(lapply(rows, prep$family[[method]], prep = prep))
}

test_that("row methods match the uncached methods, warm or cold", {
  data <- toy_data()
  data$n <- c(1, 3, 2)
  for (prep in list(
    mock_prep(data, toy_dpars(n = 5)), row_varying_prep(data)
  )) {
    for (method in c("log_lik", "posterior_predict")) {
      reference <- run_rows(uncached(prep), method)
      expect_identical(run_rows(prep, method), reference)
      # A second call finds the cache as the first left it.
      expect_identical(run_rows(prep, method), reference)
    }
  }
})

test_that("seeded draws do not depend on the pmfs already built", {
  data <- toy_data()
  data$n <- c(1, 3, 2)
  prep <- mock_prep(data, toy_dpars(n = 5))
  .edt_row_pars(prep, 1)
  warm <- run_rows(prep, "posterior_predict", seed = 3)
  .edt_cache_clear(.edt_cache_of(prep))
  cold <- run_rows(prep, "posterior_predict", seed = 3)
  expect_identical(warm, cold)
})

test_that("rows with the same parameters share a pmf", {
  data <- toy_data()
  prep <- row_varying_prep(data)
  cache <- .edt_cache_of(prep)
  p1 <- .edt_row_pars(prep, 1)$pmf[[1]]
  p2 <- .edt_row_pars(prep, 2)$pmf[[1]]
  p3 <- .edt_row_pars(prep, 3)$pmf[[1]]
  expect_length(cache$strata[[1]]$pmf, 2L)
  expect_identical(p2, p3)
  expect_false(identical(p1, p2))
})

test_that("the cache is emptied after the last row and by a new prep", {
  data <- toy_data()
  data$n <- c(1, 3, 2)
  prep_a <- mock_prep(data, toy_dpars(n = 3))
  dp_b <- toy_dpars(n = 3)
  dp_b$mu <- dp_b$mu + 0.3
  prep_b <- mock_prep(data, dp_b)
  cache <- .edt_cache_of(prep_a)
  first <- run_rows(prep_a, "log_lik")
  expect_length(ls(cache, all.names = TRUE), 0L)
  # Rows of another prep never meet the pmfs of this one.
  prep_a$family$log_lik(1, prep_a)
  other <- run_rows(prep_b, "log_lik")
  expect_false(identical(other, first))
  expect_identical(other, run_rows(uncached(prep_b), "log_lik"))
  expect_identical(run_rows(prep_a, "log_lik"), first)
  prep_a$family$posterior_epred(prep_a)
  expect_length(ls(cache, all.names = TRUE), 0L)
})

test_that("an error part way through a call leaves nothing wrong behind", {
  data <- toy_data()
  data$n <- c(1, 3, 2)
  prep <- mock_prep(data, toy_dpars(n = 3))
  reference <- run_rows(uncached(prep), "log_lik")
  broken <- prep
  broken$data$vint1 <- NULL
  expect_error(prep$family$log_lik(1, broken))
  prep$family$log_lik(1, prep)
  expect_error(prep$family$log_lik(2, broken))
  expect_identical(run_rows(prep, "log_lik"), reference)
})
