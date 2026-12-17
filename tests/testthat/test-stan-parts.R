skip_if_no_cmdstan()

# Each part of the Stan likelihood on its own, against the R reference, so
# no test needs the full lpmf to check one part.

# The toy model, with an error family and the per-event offsets in `free`
# freed.
parts_data <- function(error = "uniform", free = character(0)) {
  out <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  attr(out, "error") <- error
  attr(out, "error_reach") <- .edt_error_reach(error)
  fixed <- .edt_fixed(out)
  attr(out, "edt_fixed") <- fixed[setdiff(names(fixed), free)]
  return(out)
}

# The distributional parameters as the Stan functions take them, in the
# model's order: a vector over rows each, or one value if fixed.
stan_dpars <- function(data, dpars) {
  out <- lapply(dpars, rep_len, length.out = nrow(data))
  fixed <- .edt_fixed(data)
  out[setdiff(names(fixed), names(dpars))] <- fixed[
    setdiff(names(fixed), names(dpars))
  ]
  return(out[.edt_dpar_spec(data)$dpars])
}

test_that("epidisttree_event_prob() moves each event by its own offset", {
  offsets <- .edt_offset_dpars(attr(parts_data(), "structure")$events)$perror
  data <- parts_data(free = offsets[2])
  spec <- .edt_dpar_spec(data)
  fns <- compile_edt_functions(data)
  dp <- toy_dpars(n = 1)
  dp[[offsets[2]]] <- -1.5
  prep <- mock_prep(data, dp)
  off <- ifelse(offsets == offsets[2], match(offsets, spec$dpars), 0L)
  for (i in seq_len(nrow(data))) {
    stan <- do.call(fns$epidisttree_event_prob, c(
      list(j = match("perror", spec$dpars), off = off, i = i),
      stan_dpars(data, dp)
    ))
    want <- rep_len(.edt_event_prob(prep, "perror", offsets, i), length(off))
    expect_equal(as.numeric(stan), as.numeric(want), tolerance = 1e-10)
  }
  expect_false(isTRUE(all.equal(stan[1], stan[2])))
})

test_that("epidisttree_delay_pmf_k() builds each delay pmf as R does", {
  data <- parts_data()
  spec <- .edt_dpar_spec(data)
  fns <- compile_edt_functions(data)
  dp <- toy_dpars(n = 1)
  delays <- attr(data, "delays")
  D <- max(attr(data, "max_delay"))
  for (k in seq_len(nrow(delays))) {
    stan <- do.call(fns$epidisttree_delay_pmf_k, c(
      list(k = k, i = 1L),
      stan_dpars(data, dp),
      list(D = D, primary_params = numeric(0))
    ))
    want <- .edt_pmf(delays$family[[k]], dp[spec$delay[[k]]], D)
    expect_equal(as.numeric(stan), as.numeric(want), tolerance = 1e-8)
  }
})

test_that("epidisttree_delay_pmf_k() passes gengamma parameters as R does", {
  skip_if_not_installed("flexsurv")
  delays <- with_families(epidisttree_delays("onset", "report"), "gengamma")
  D <- 8L
  data <- as_epidist_tree_model(
    data.frame(onset = as.Date("2025-01-01"), report = as.Date("2025-01-03")),
    delays,
    obs_date = as.Date("2025-01-03"), max_delay = D, primary = "uniform"
  )
  fns <- compile_edt_functions(data)
  dp <- list(1, 0.5, 0.7, 0.1, 0.2)
  names(dp) <- .edt_dpar_spec(data)$dpars[seq_along(dp)]
  stan <- do.call(fns$epidisttree_delay_pmf_k, c(
    list(k = 1L, i = 1L), stan_dpars(data, dp),
    list(D = D, primary_params = numeric(0))
  ))
  want <- .edt_pmf("gengamma", dp[1:3], D)
  expect_equal(as.numeric(stan), as.numeric(want), tolerance = 1e-8)
})

test_that("epidisttree_paths_delays() marks the delays of used pathways", {
  data <- parts_data()
  st <- attr(data, "structure")
  fns <- compile_edt_functions(data)
  K <- nrow(attr(data, "delays"))
  for (h in seq_len(nrow(st$active))) {
    gused <- as.integer(seq_len(nrow(st$active)) == h)
    out <- fns$epidisttree_paths_delays(
      gused, rows(st$active), rows(st$pdelay), K
    )
    want <- as.integer(seq_len(K) %in% st$pdelay[h, st$active[h, ] > 0])
    expect_identical(as.integer(out), want, label = paste("pathway", h))
  }
})

test_that("epidisttree_pair_pmf() convolves two delays", {
  fns <- compile_edt_functions(parts_data())
  p1 <- c(0.2, 0.5, 0.3)
  p2 <- c(0.6, 0.1, 0.2, 0.1)
  out <- fns$epidisttree_pair_pmf(p1, p2, 8L)
  conv <- vapply(0:7, function(t) {
    i <- 0:t
    return(sum(c(p1, 0 * p2)[i + 1] * c(p2, 0 * p1)[t - i + 1], na.rm = TRUE))
  }, numeric(1))
  expect_equal(as.numeric(out[[1]]), conv, tolerance = 1e-12)
  expect_equal(as.numeric(out[[2]]), cumsum(conv), tolerance = 1e-12)
})

test_that("the error family weights match R", {
  data <- parts_data(c("uniform", "laplace", "normal"))
  fns <- compile_edt_functions(data)
  kind <- match(.edt_error(data), .edt_error_kinds())
  eta <- c(0, 0.4, -0.7)
  theta <- as.numeric(.edt_softmax_theta(matrix(eta[-1], 1)))
  expect_equal(fns$epidisttree_error_pu(eta, kind), theta[1], tolerance = 1e-12)
  expect_equal(
    as.numeric(fns$epidisttree_error_kth(eta, kind)), theta[2:3],
    tolerance = 1e-12
  )
  kw <- 9L
  kwt <- fns$epidisttree_error_kwt(kind, c(0, 2.5, 1.5), kw)
  pars <- list(errorscale = 2.5, errorsd = 1.5)
  want <- cbind(
    exp(.edt_kernel_lw(pars, "laplace", 1)(seq_len(kw))[1, ]),
    exp(.edt_kernel_lw(pars, "normal", 1)(seq_len(kw))[1, ])
  )
  expect_equal(unname(kwt), want, tolerance = 1e-12)
})

test_that("epidisttree_path_mix() matches the R pathway mixture", {
  fns <- compile_edt_functions(parts_data())
  # Three pathways from onset: reported only, reported and dead, and
  # reported and hospitalised.
  delays <- with_families(epidisttree_delays(
    from = c("onset", "onset", "onset"), to = c("report", "death", "hosp"),
    pathway = list(c("reported", "died", "admitted"), "died", "admitted"),
    name = c("r", "d", "h")
  ))
  st <- .edt_delay_structure(delays)
  D <- 6L
  pars <- list(
    pmf = lapply(1:3, function(k) .edt_pmf("lognormal", list(0.8, 0.5), D)),
    perror = 0.1, pmiss = 0.2
  )
  n_g <- nrow(st$active)
  lpp <- log(seq_len(n_g) / sum(seq_len(n_g)))
  ev <- c("onset", "report", "death", "hosp")
  dates <- c(0L, 2L, NA, NA)[match(st$events, ev)]
  tobs <- 12L
  set <- c(1L, 3L)
  lpc <- vapply(seq_len(n_g), function(k) {
    up <- .edt_upward(dates, k, tobs, 0L, 1L, pars, st, D)
    return(up$loglik + up$lnorm)
  }, numeric(1))
  lnc <- vapply(seq_len(n_g), function(k) {
    return(.edt_cond_lnorm(pars, k, 0L, st, D, 1L, tobs))
  }, numeric(1))
  stan <- fns$epidisttree_path_mix(
    lpp, seq_len(n_g), as.integer(seq_len(n_g) %in% set), lpc, lnc
  )
  want <- .edt_mix_loglik(
    dates, set, lpp, tobs, 0L, 1L, rep(list(pars), n_g), st, D
  )
  expect_equal(stan, as.numeric(want), tolerance = 1e-8)
})

test_that("epidisttree_leaf_msg() matches its terms worked out in R", {
  fns <- compile_edt_functions(parts_data())
  D <- 6L
  pmf <- as.numeric(.edt_pmf("lognormal", list(0.8, 0.5), D))
  dpmf <- function(x) {
    return(ifelse(x >= 0 & x < D, pmf[pmin(pmax(x, 0), D - 1) + 1], 0))
  }
  dcdf <- function(x) {
    out <- cumsum(pmf)[pmin(pmax(x, 0), D - 1) + 1]
    out[x < 0] <- 0
    out[x >= D] <- 1
    return(out)
  }
  # Parent days up to the leaf's date, which is before the observation
  # time.
  lo <- -10L
  date <- 1L
  tlim <- 3L
  n <- date - lo + 1L
  t <- lo + seq_len(n) - 1L
  perror <- 0.1
  pmiss <- 0.2
  log_kept <- log(0.8)
  log_err <- log(0.05)
  msg <- function(date, obs, late) {
    return(as.numeric(fns$epidisttree_leaf_msg(
      n, lo, date, obs, late, pmf, cumsum(pmf), D, tlim, perror, pmiss,
      log_kept, log_err, numeric(0), 0L, tlim
    )))
  }
  # A recorded leaf: its delay, or a wrong date with it not yet past the
  # observation time.
  expect_equal(
    msg(date, 1L, 0L),
    log_kept + log(
      (1 - perror) * dpmf(date - t) + exp(log_err) * dcdf(tlim - t)
    ),
    tolerance = 1e-10
  )
  # An unrecorded leaf: missing, or not yet happened where it may be late.
  for (late in 0:1) {
    expect_equal(
      msg(0L, 0L, late),
      log(pmiss * dcdf(tlim - t) + late * (1 - dcdf(tlim - t))),
      tolerance = 1e-10, label = paste("late", late)
    )
  }
})

# The grid likelihood of one row of `st` and its parts, as epidisttree_ll()
# takes them.
grid_args <- function(dates, g, tobs, pars, st, D) {
  stan_dates <- dates
  stan_dates[is.na(stan_dates)] <- .edt_missing_date
  n_e <- length(st$events)
  return(list(
    dates = stan_dates, g = g, tobs = tobs, tref = 0L, win = 1L, ewin = 1L,
    pmf = lapply(pars$pmf, function(m) m[1, ]),
    cdf = lapply(pars$pmf, function(m) cumsum(m[1, ])),
    perror = rep(pars$perror, n_e), pu = 1, kwt = matrix(0, 0, 0),
    kth = numeric(0), pmiss = rep(pars$pmiss, n_e), pgrowth = 0,
    root_prior = 0L, lq = numeric(1), active = rows(st$active),
    parent = rows(st$parent), pdelay = rows(st$pdelay),
    order = rows(st$order), depth = st$depth,
    reach = st$depth * (D - 1L), D = D, entry = 0L, tcens = tobs
  ))
}

test_that("the grid likelihood is the same from its stored parts and R", {
  fns <- compile_edt_functions(parts_data())
  st <- toy_structure()$st
  D <- 6L
  pars <- toy_pars(D, n = 1)
  ev <- c("onset", "report", "hosp", "death")
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(st$events, ev)]
    a <- grid_args(dates, 1L, x$tobs, pars, st, D)
    size <- fns$epidisttree_grid_size(
      a$dates, 1L, x$tobs, a$active, a$order, a$depth, a$reach, 0L
    )
    msg_args <- a[c(
      "dates", "g", "tobs", "pmf", "cdf", "perror", "pu", "kwt", "kth",
      "pmiss", "active", "parent", "pdelay", "order", "depth", "reach", "D",
      "entry", "tref", "tcens"
    )]
    msg_args$win <- a$ewin
    msgs <- do.call(fns$epidisttree_grid_msgs, msg_args)
    expect_length(msgs, size)
    L <- a$reach[1] + 1L
    hr <- fns$epidisttree_grid_tail(
      a$dates, 1L, a$pmf, a$perror, a$pu, a$pmiss, a$ewin, a$active,
      a$parent, a$pdelay, a$order, L, D, 0L
    )
    grid <- function(msgs, hr) {
      return(do.call(fns$epidisttree_grid_ll, c(
        a[setdiff(names(a), c("active", "D", "entry"))][c(
          "dates", "g", "tobs", "tref", "win", "ewin", "pmf", "cdf",
          "perror", "pu", "kwt", "kth", "pmiss", "pgrowth", "root_prior", "lq"
        )],
        list(cw = c(0, cumsum(exp(a$lq)))),
        a[c("active", "parent", "pdelay", "order", "depth", "reach", "D")],
        list(entry = 0L, msgs = msgs, moff = 0L, hr = hr, tcens = a$tcens)
      )))
    }
    up <- .edt_upward(dates, 1L, x$tobs, 0L, 1L, pars, st, D)
    built <- grid(numeric(0), numeric(0))
    expect_equal(built, up$loglik + up$lnorm, tolerance = 1e-10, label = case)
    expect_equal(grid(msgs, hr), built, tolerance = 1e-12, label = case)
  }
})

test_that("the parts give the R likelihood of a chain of eight events", {
  # The full lpmf of this model takes more than the 65 arguments R allows,
  # so its rows are built from the parts.
  fns <- compile_edt_functions(parts_data())
  ev <- letters[1:8]
  delays <- with_families(epidisttree_delays(
    from = ev[-8], to = ev[-1], name = paste0(ev[-8], ev[-1])
  ))
  st <- .edt_delay_structure(delays)
  D <- 4L
  pars <- list(
    pmf = lapply(1:7, function(k) {
      return(.edt_pmf("lognormal", list(0.2 + 0.05 * k, 0.5), D))
    }),
    perror = 0.05, pmiss = 0.2
  )
  cases <- list(
    all = 0:7,
    gaps = c(0L, NA, 2L, 4L, NA, NA, 8L, 9L),
    censored = c(0L, 1L, 3L, NA, NA, NA, NA, NA)
  )
  for (case in names(cases)) {
    dates <- cases[[case]]
    tobs <- if (case == "censored") 4L else 20L
    a <- grid_args(dates, 1L, tobs, pars, st, D)
    ll <- do.call(fns$epidisttree_ll, a)
    lnorm <- fns$epidisttree_cond_lnorm(
      a$pmf, st$parent[1, ], st$pdelay[1, ], st$order[1, ], 0L, a$reach[1],
      1L, 0, 0L, numeric(1), a$pmiss, D
    )
    up <- .edt_upward(dates, 1L, tobs, 0L, 1L, pars, st, D)
    want <- up$loglik + up$lnorm -
      .edt_cond_lnorm(pars, 1L, 0L, st, D, 1L, tobs)
    expect_equal(ll - lnorm, as.numeric(want), tolerance = 1e-10, label = case)
    expect_equal(
      lnorm, as.numeric(.edt_cond_lnorm(pars, 1L, 0L, st, D, 1L, tobs)),
      tolerance = 1e-10, label = case
    )
  }
})
