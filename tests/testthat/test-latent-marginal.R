skip_if_no_cmdstan()

# The latent likelihood of a record with the times within the day summed out
# by quadrature, over the probability of being in the line list, as the
# generated lpmf of a model with `Q` nodes gives it.
latent_integrated <- function(fns, st, dp, dates, tobs, win, Q, D, q = 6L,
                              err = list(
                                pu = 1, kth = numeric(0),
                                kwt = matrix(0, 0, 0), kw = 0L
                              ),
                              wq = numeric(0), tcens = tobs, entry = 0L,
                              tend = tobs + 1L, ewin = tobs + 1L,
                              order = as.integer(st$order)) {
  quad <- latent_gauss(q)
  rec <- !is.na(dates)
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = rep(D, 3))
  ))
  lags <- do.call(fns$epidisttree_latent_lags, c(
    list(i = 1L), dp, list(Dk = rep(D, 3), lnorm = lnorm)
  ))
  tails <- do.call(fns$epidisttree_latent_tails, c(
    list(i = 1L), dp,
    list(Dk = rep(D, 3), lnorm = lnorm, tend = tend)
  ))
  pe <- rep(dp$perror, 4)
  pm <- rep(dp$pmiss, 4)
  call_ll <- function(day, frac, rec, tc = tcens, pm_use = pm) {
    return(do.call(fns$epidisttree_latent_ll, c(
      list(
        day = as.integer(day), frac = frac, rec = as.integer(rec),
        parent = as.integer(st$parent), pdelay = as.integer(st$pdelay),
        order = order,
        i = 1L
      ),
      dp,
      list(
        Dk = rep(D, 3), lnorm = lnorm, lag = lags, tails = tails, win = win,
        ewin = ewin, growth = 0, pe = pe, pm = pm_use, pu = err$pu,
        kth = err$kth, kwt = err$kwt, kw = err$kw, wq = wq, tcens = tc,
        entry = entry, tend = tend
      )
    )))
  }
  pts <- if (any(rec)) {
    expand.grid(rep(list(seq_len(q)), sum(rec)))
  } else {
    data.frame(row.names = 1L)
  }
  total <- 0
  for (r in seq_len(nrow(pts))) {
    frac <- rep(0, 4)
    weight <- 1
    for (j in seq_len(sum(rec))) {
      frac[which(rec)[j]] <- quad$x[pts[r, j]]
      weight <- weight * quad$w[pts[r, j]]
    }
    total <- total + weight * exp(call_ll(
      ifelse(rec, dates, 0), frac, rec
    ))
  }
  # Being in the line list is not conditioned on the censoring.
  none <- call_ll(rep(0, 4), rep(0, 4), rep(FALSE, 4), tc = tend - 1L)
  if (entry > 0L && st$parent[1, entry] > 0L) {
    # In the line list is the entry event having happened and a date
    # recorded.
    happened <- call_ll(
      rep(0, 4), rep(0, 4), rep(FALSE, 4),
      tc = tend - 1L, pm_use = rep(1, 4)
    )
    return(log(total) - log(exp(happened) - exp(none)))
  }
  return(log(total) - log1p(-exp(none)))
}

test_that("the latent likelihood integrated over its times is the marginal", {
  toy <- toy_structure()
  D <- 20L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.1, pmiss = 0.2
  )
  # The root window ends at the observation time, the last day of the window.
  win <- 12L
  # Dates start a few days into the window, as real data do, since the
  # marginal model is less exact for the first day of a window.
  shift <- 3L
  tobs <- win - 1L
  for (Q in c(5L, 10L)) {
    marginal <- as_epidist_tree_model(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "uniform", quad_nodes = Q
    )
    latent <- as_epidist_tree_latent_model(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "uniform", quad_nodes = Q
    )
    mfns <- compile_edt_functions(marginal)
    lfns <- compile_edt_functions(latent)
    for (case in c("all_observed", "hosp_missing", "onset_missing")) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)] + shift
      # Two half-weight rows, as the Stan arrays need more than one.
      sd <- dates
      sd[is.na(sd)] <- .edt_missing_date
      two <- rbind(sd, sd)
      ix <- .edt_row_index(
        two, c(1L, 1L), rep(tobs, 2), toy$st, D, 3L,
        split = FALSE,
        nodes = Q
      )
      args <- edt_lpmf_args(
        marginal, dp,
        dates = two,
        strata = list(strata = list(
          c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
        )),
        index = c(stan_index(ix, 1L), stan_kids(toy$st)),
        y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(tobs, 2),
        tcens = rep(tobs, 2),
        tref = c(0L, 0L), win = c(win, win), ewin = rep(tobs + 1L, 2),
        stratum = c(1L, 1L), w = c(0.5, 0.5), entry = 0L
      )
      want <- do.call(mfns$tree_lpmf, args)
      got <- latent_integrated(
        lfns, toy$st, stan_dpars(latent, dp), dates, tobs, win, Q, D
      )
      expect_equal(
        got, want,
        tolerance = 2e-3, label = paste(Q, case)
      )
    }
    # The marginal model treats the time within the day of a recorded event
    # between others as independent for its delays in and out, so the latent
    # model is also compared with an independent numerical integral, for
    # no wrong dates.
    dp0 <- dp
    dp0$perror <- 0
    got <- latent_integrated(
      lfns, toy$st, stan_dpars(latent, dp0),
      toy_cases()$onset_missing$dates[match(toy$st$events, ev)] + shift,
      tobs, win, Q, D
    )
    expect_equal(
      got, -8.3400,
      tolerance = if (Q == 5L) 2e-3 else 1e-3,
      label = paste(Q, "onset_missing")
    )
  }
})

test_that("the latent likelihood with an error kernel is the marginal", {
  toy <- toy_structure()
  D <- 20L
  Q <- 5L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.3, pmiss = 0.2, errorscale = 2.5,
    errorthetalaplace = 0.4
  )
  win <- 12L
  shift <- 3L
  tobs <- win - 1L
  reach <- 4L
  make <- function(f) {
    out <- f(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "uniform", quad_nodes = Q
    )
    attr(out, "error") <- c("uniform", "laplace")
    attr(out, "error_reach") <- reach
    return(out)
  }
  marginal <- make(as_epidist_tree_model)
  latent <- make(as_epidist_tree_latent_model)
  mfns <- compile_edt_functions(marginal)
  lfns <- compile_edt_functions(latent)
  kind <- c(1L, 2L)
  eta <- c(0, dp$errorthetalaplace)
  err <- list(
    pu = lfns$epidisttree_error_pu(eta, kind),
    kth = lfns$epidisttree_error_kth(eta, kind),
    kwt = lfns$epidisttree_error_kwt(kind, c(0, dp$errorscale), reach)
  )
  err$kw <- lfns$epidisttree_error_kw(
    rep(dp$perror, 4), err$pu, err$kwt, win
  )
  for (case in c("all_observed", "hosp_missing")) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)] + shift
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    two <- rbind(sd, sd)
    ix <- .edt_row_index(
      two, c(1L, 1L), rep(tobs, 2), toy$st, D, 3L,
      split = FALSE,
      kw = min(reach, tobs), ewin = rep(tobs + 1L, 2), nodes = Q
    )
    args <- edt_lpmf_args(
      marginal, dp,
      dates = two,
      strata = list(strata = list(
        c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
      )),
      index = c(stan_index(ix, 1L), stan_kids(toy$st)),
      y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(tobs, 2),
      tcens = rep(tobs, 2), tref = c(0L, 0L), win = c(win, win),
      ewin = rep(tobs + 1L, 2),
      stratum = c(1L, 1L), w = c(0.5, 0.5), entry = 0L
    )
    want <- do.call(mfns$tree_lpmf, args)
    got <- latent_integrated(
      lfns, toy$st, stan_dpars(latent, dp), dates, tobs, win, Q, D,
      err = err
    )
    expect_equal(got, want, tolerance = 5e-3, label = case)
  }
})

test_that("the latent likelihood with a normal error kernel is the marginal", {
  toy <- toy_structure()
  D <- 20L
  Q <- 5L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.3, pmiss = 0.2, errorsd = 1.5,
    errorthetanormal = 0.4
  )
  win <- 12L
  shift <- 3L
  tobs <- win - 1L
  reach <- 4L
  make <- function(f) {
    out <- f(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "uniform", quad_nodes = Q
    )
    attr(out, "error") <- c("uniform", "normal")
    attr(out, "error_reach") <- reach
    return(out)
  }
  marginal <- make(as_epidist_tree_model)
  latent <- make(as_epidist_tree_latent_model)
  mfns <- compile_edt_functions(marginal)
  lfns <- compile_edt_functions(latent)
  kind <- c(1L, 3L)
  eta <- c(0, dp$errorthetanormal)
  err <- list(
    pu = lfns$epidisttree_error_pu(eta, kind),
    kth = lfns$epidisttree_error_kth(eta, kind),
    kwt = lfns$epidisttree_error_kwt(kind, c(0, dp$errorsd), reach)
  )
  err$kw <- lfns$epidisttree_error_kw(
    rep(dp$perror, 4), err$pu, err$kwt, win
  )
  for (case in c("all_observed", "hosp_missing")) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)] + shift
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    two <- rbind(sd, sd)
    ix <- .edt_row_index(
      two, c(1L, 1L), rep(tobs, 2), toy$st, D, 3L,
      split = FALSE,
      kw = min(reach, tobs), ewin = rep(tobs + 1L, 2), nodes = Q
    )
    args <- edt_lpmf_args(
      marginal, dp,
      dates = two,
      strata = list(strata = list(
        c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
      )),
      index = c(stan_index(ix, 1L), stan_kids(toy$st)),
      y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(tobs, 2),
      tcens = rep(tobs, 2), tref = c(0L, 0L), win = c(win, win),
      ewin = rep(tobs + 1L, 2),
      stratum = c(1L, 1L), w = c(0.5, 0.5), entry = 0L
    )
    want <- do.call(mfns$tree_lpmf, args)
    got <- latent_integrated(
      lfns, toy$st, stan_dpars(latent, dp), dates, tobs, win, Q, D,
      err = err
    )
    expect_equal(got, want, tolerance = 5e-3, label = case)
  }
})

test_that("the latent likelihood with a root curve is the marginal", {
  toy <- toy_structure()
  D <- 20L
  Q <- 5L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.1, pmiss = 0.2
  )
  win <- 12L
  shift <- 3L
  tobs <- win - 1L
  # Any curve covering the window, as the Stan call is given its weights.
  days <- seq(as.Date("2024-01-01"), as.Date("2025-01-02"), by = 1)
  curve <- data.frame(date = days, incidence = rep(1, length(days)))
  make <- function(f) {
    return(f(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "curve", root_curve = curve, quad_nodes = Q
    ))
  }
  marginal <- make(as_epidist_tree_model)
  latent <- make(as_epidist_tree_latent_model)
  mfns <- compile_edt_functions(marginal)
  lfns <- compile_edt_functions(latent)
  log_softmax_days <- function(x) x - log(sum(exp(x)))
  lq <- matrix(log_softmax_days(0.15 * seq_len(win) - 1), ncol = 1)
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)] + shift
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    two <- rbind(sd, sd)
    ix <- .edt_row_index(
      two, c(1L, 1L), rep(tobs, 2), toy$st, D, 3L,
      split = FALSE, nodes = Q
    )
    args <- edt_lpmf_args(
      marginal, dp,
      dates = two,
      strata = list(strata = list(
        c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
      )),
      index = c(stan_index(ix, 1L), stan_kids(toy$st)),
      y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(tobs, 2),
      tcens = rep(tobs, 2), tref = c(0L, 0L), win = c(win, win),
      ewin = rep(tobs + 1L, 2), stratum = c(1L, 1L), w = c(0.5, 0.5),
      entry = 0L, lq = lq
    )
    want <- do.call(mfns$tree_lpmf, args)
    got <- latent_integrated(
      lfns, toy$st, stan_dpars(latent, dp), dates, tobs, win, Q, D,
      wq = exp(lq[, 1])
    )
    expect_equal(got, want, tolerance = 2e-3, label = case)
  }
})

test_that("the latent likelihood with a last contact date is the marginal", {
  toy <- toy_structure()
  D <- 20L
  Q <- 5L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.1, pmiss = 0.2
  )
  win <- 12L
  shift <- 3L
  tobs <- win - 1L
  # Last contact on day 7, before the observation time.
  tcens <- 7L
  make <- function(f) {
    return(f(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "uniform", quad_nodes = Q
    ))
  }
  marginal <- make(as_epidist_tree_model)
  latent <- make(as_epidist_tree_latent_model)
  mfns <- compile_edt_functions(marginal)
  lfns <- compile_edt_functions(latent)
  for (case in c("all_observed", "hosp_missing")) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)] + shift
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    two <- rbind(sd, sd)
    ix <- .edt_row_index(
      two, c(1L, 1L), rep(tobs, 2), toy$st, D, 3L,
      split = FALSE, nodes = Q
    )
    args <- edt_lpmf_args(
      marginal, dp,
      dates = two,
      strata = list(strata = list(
        c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
      )),
      index = c(stan_index(ix, 1L), stan_kids(toy$st)),
      y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(tobs, 2),
      tcens = rep(tcens, 2), tref = c(0L, 0L), win = c(win, win),
      ewin = rep(tobs + 1L, 2), stratum = c(1L, 1L), w = c(0.5, 0.5),
      entry = 0L
    )
    want <- do.call(mfns$tree_lpmf, args)
    got <- latent_integrated(
      lfns, toy$st, stan_dpars(latent, dp), dates, tobs, win, Q, D,
      tcens = tcens
    )
    expect_equal(got, want, tolerance = 5e-3, label = case)
  }
})

test_that("the latent likelihood with an entry event is the marginal", {
  toy <- toy_structure()
  D <- 20L
  Q <- 5L
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.1, pmiss = 0.2
  )
  win <- 12L
  shift <- 3L
  tobs <- win - 1L
  entry <- match("report", toy$st$events)
  make <- function(f) {
    return(f(
      ll, toy$delays,
      obs_date = as.Date("2025-01-02"), max_delay = D,
      primary = "uniform", quad_nodes = Q, entry = "report"
    ))
  }
  marginal <- make(as_epidist_tree_model)
  latent <- make(as_epidist_tree_latent_model)
  mfns <- compile_edt_functions(marginal)
  lfns <- compile_edt_functions(latent)
  for (case in c("all_observed", "hosp_missing")) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)] + shift
    sd <- dates
    sd[is.na(sd)] <- .edt_missing_date
    two <- rbind(sd, sd)
    ix <- .edt_row_index(
      two, c(1L, 1L), rep(tobs, 2), toy$st, D, 3L,
      split = FALSE, nodes = Q
    )
    args <- edt_lpmf_args(
      marginal, dp,
      dates = two,
      strata = list(strata = list(
        c(1L, 2L, 1L, rep(1L, nrow(toy$st$active)), rep(1L, 3L))
      )),
      index = c(stan_index(ix, 1L), stan_kids(toy$st)),
      y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(tobs, 2),
      tcens = rep(tobs, 2), tref = c(0L, 0L), win = c(win, win),
      ewin = rep(tobs + 1L, 2), stratum = c(1L, 1L), w = c(0.5, 0.5),
      entry = entry
    )
    want <- do.call(mfns$tree_lpmf, args)
    got <- latent_integrated(
      lfns, toy$st, stan_dpars(latent, dp), dates, tobs, win, Q, D,
      entry = entry
    )
    expect_equal(got, want, tolerance = 5e-3, label = case)
  }
})

# The latent and marginal log likelihoods of one record, for delays in any
# order and a record seen to `tobs` or, if `inf`, with no observation time.
latent_vs_marginal <- function(delays, dates, dp, Q = 5L, D = 20L,
                               win = 12L, shift = 3L, inf = FALSE) {
  st <- .edt_delay_structure(delays)
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  marginal <- as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-02"), max_delay = D,
    primary = "uniform", quad_nodes = Q
  )
  latent <- as_epidist_tree_latent_model(
    ll, delays,
    obs_date = as.Date("2025-01-02"), max_delay = D,
    primary = "uniform", quad_nodes = Q
  )
  mfns <- compile_edt_functions(marginal)
  lfns <- compile_edt_functions(latent)
  dates <- dates[match(st$events, ev)] + shift
  sd <- dates
  sd[is.na(sd)] <- .edt_missing_date
  two <- rbind(sd, sd)
  tobs <- win - 1L
  t_arg <- if (inf) .edt_inf_time else tobs
  ix <- .edt_row_index(
    two, c(1L, 1L), rep(t_arg, 2), st, D, 3L,
    split = FALSE, nodes = Q
  )
  args <- edt_lpmf_args(
    marginal, dp,
    dates = two,
    strata = list(strata = list(
      c(1L, 2L, 1L, rep(1L, nrow(st$active)), rep(1L, 3L))
    )),
    index = c(stan_index(ix, 1L), stan_kids(st)),
    y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(t_arg, 2),
    tcens = rep(t_arg, 2),
    tref = c(0L, 0L), win = c(win, win), ewin = rep(tobs + 1L, 2),
    stratum = c(1L, 1L), w = c(0.5, 0.5), entry = 0L
  )
  tend <- if (inf) max(tobs + 1L, win + 3L * D) else tobs + 1L
  return(list(
    marginal = do.call(mfns$tree_lpmf, args),
    latent = latent_integrated(
      lfns, st, stan_dpars(latent, dp), dates, tobs, win, Q, D,
      tend = tend, tcens = tend - 1L
    )
  ))
}

latent_vs_marginal_pars <- function() {
  return(list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.1, pmiss = 0.2
  ))
}

test_that("the latent likelihood does not depend on the order of the delays", { # nolint: line_length_linter.
  toy <- toy_structure()
  # Delays out of the order of their events, so a parent has a later index
  # than its child.
  swapped <- toy$delays[c(3, 2, 1), ]
  expect_gt(
    max(.edt_delay_structure(swapped)$parent[1, ] -
      seq_along(.edt_delay_structure(swapped)$parent[1, ])),
    0
  )
  for (case in c("all_observed", "hosp_missing")) {
    dates <- toy_cases()[[case]]$dates
    got <- latent_vs_marginal(
      swapped, dates, latent_vs_marginal_pars()
    )
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
})

test_that("the latent likelihood with no observation time is the marginal", { # nolint: line_length_linter.
  toy <- toy_structure()
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    dates <- toy_cases()[[case]]$dates
    got <- latent_vs_marginal(
      toy$delays, dates, latent_vs_marginal_pars(), inf = TRUE
    )
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
})
