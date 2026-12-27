# Helpers shared by the test-stan-* files.

# No error kernel: the shift weights of the kernels of `epidisttree_ll()`.
no_kernel <- function() {
  return(matrix(0, 0, 0))
}

# The error families of draw `s` of `pars` as the Stan likelihoods take
# them: the uniform family's mixing weight, the weights of each kernel's
# shifts up to `pars$error_reach` days, one column per kernel, and the
# kernels' mixing weights.
stan_errors <- function(fns, pars, s = 1L) {
  kinds <- .edt_error_parts(pars)
  theta <- .edt_error_theta(pars, length(pars$perror))[s, ]
  kern <- which(kinds != "uniform")
  reach <- pars$error_reach
  if (is.null(reach)) reach <- 0L
  kwt <- vapply(kern, function(c) {
    size <- if (kinds[c] == "laplace") pars$errorscale[s] else pars$errorsd[s]
    return(fns$epidisttree_error_w(
      match(kinds[c], .edt_error_kinds()), size, reach
    ))
  }, numeric(reach))
  return(list(
    pu = sum(theta[kinds == "uniform"]),
    kwt = matrix(kwt, reach, length(kern)),
    kth = as.array(theta[kern])
  ))
}

# The stratum's kernel and each pmf and pair pmf smoothed by it, as the
# lpmf builds them for records whose kernel is not cut, or empty tables to
# build every record's kernel in the row.
stan_kernel_tables <- function(fns, err, pmf, conv, use = TRUE) {
  if (!use || err$pu >= 1 || nrow(err$kwt) == 0L) {
    return(list(k0 = numeric(0), sk = list(), sk2 = list()))
  }
  k0 <- fns$epidisttree_kernel_k0(err$kwt, err$kth)
  return(list(
    k0 = k0,
    sk = lapply(pmf, function(f) fns$epidisttree_smooth(k0, f)),
    sk2 = lapply(conv, function(f) fns$epidisttree_smooth(k0, f))
  ))
}

# The grid likelihood, with the CDFs built from the pmfs as the lpmf does.
stan_ll <- function(fns, dates, g, tobs, tref, win, pmf, perror, ...,
                    ewin = win, tcens = tobs, uppers = dates) {
  return(fns$epidisttree_ll(
    dates, uppers, g, tobs, tref, win, ewin, pmf, lapply(pmf, cumsum),
    rep_len(perror, length(dates)), ..., tcens
  ))
}

# The closed-form row and pathway indices the lpmf takes, as its named
# arguments. Rows built by hand need not have a root window that ends at their
# observation time, which looking up the all-wrong roots assumes, so they sum
# every root.
idx_args <- function(dates, g, tobs, st, D, n_k) {
  ix <- row_index(dates, g, tobs, st, D, n_k, split = FALSE)
  return(c(stan_index(ix), stan_root_children(st)))
}

# Rows `1:n` as one stratum using every pathway and building each of `n_k`
# delays, as the lpmf's named arguments.
one_stratum <- function(n, n_g, n_k) {
  return(list(
    strata = list(c(1L, n, 1L, rep(1L, n_g), rep(1L, n_k)))
  ))
}

# The Ebola structure: four gamma delays shared across four pathways.
ebola_delays <- function() {
  hosp <- c("hospitalised-alive", "hospitalised-dead")
  delays <- epidisttree_delays(
    from = c("onset", "onset", "hospitalisation", "onset"),
    to = c(
      "case_report", "hospitalisation", "outcome_report", "outcome_report"
    ),
    pathway = list(
      c("community-alive", "community-dead", hosp), hosp, hosp,
      "community-dead"
    ),
    name = c("report", "hosp", "outcome", "death")
  )
  return(with_families(delays, Gamma(link = "log")))
}

# Gamma (mean, shape) pairs drawn as initial values that put rounding error
# into the upper tail of the primarycensored log CDF at D = 60.
tail_pars <- list(
  c(1.34, 5.92), c(0.391, 0.303), c(0.48, 1.08), c(2.11, 2.94),
  c(0.36, 0.201), c(7, 2)
)

# One community case of the Ebola structure.
ebola_one <- function() {
  ll <- data.frame(
    stringsAsFactors = FALSE,
    pathway = "community-alive", onset = as.Date("2025-01-01"),
    case_report = as.Date("2025-01-03"), hospitalisation = as.Date(NA),
    outcome_report = as.Date(NA)
  )
  return(as_epidist_tree_model(
    ll, ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-03"), max_delay = 60,
    primary = "uniform"
  ))
}

ebola_fns <- function() {
  return(compile_edt_functions(ebola_one()))
}

# Interleaved rows in three strata, each with its own parameters and
# pathways, so each stratum builds only the delays its pathways use.
strata_linelist <- function() {
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  return(data.frame(
    stringsAsFactors = FALSE,
    pathway = c(
      "hospitalised-dead", "community-alive", "hospitalised-dead",
      "community-dead", "community-alive"
    ),
    onset = d(c(0, 0, 3, 1, NA)),
    case_report = d(c(2, 4, NA, 5, 7)),
    hospitalisation = d(c(3, NA, 6, NA, NA)),
    outcome_report = d(c(11, NA, 20, 9, NA))
  ))
}

# The Ebola lpmf compiled with an exponential growth primary.
ebola_growth_fns <- function() {
  return(compile_edt_functions(as_epidist_tree_model(
    strata_linelist()[2, ], ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-08-20"), max_delay = 60,
    primary = "expgrowth"
  )))
}

# The Stan lpmf of `edt_data` in the strata `stratum`, and the weighted sum
# of the R likelihood of each row. Parameters are by stratum (rows) and
# delay (columns). With `poison`, the Stan call gets an invalid shape and an
# extreme mean for every delay a stratum's pathways do not use. With
# `stan_pmf`, the R likelihood uses the delay pmfs Stan builds. `spmf`
# gives the pmf of each delay (columns) in each stratum (rows). Strata with
# the same pmf share it, so the R likelihood takes each delay's parameters
# from the first stratum with its pmf while Stan is given each stratum's.
strata_lpmf <- function(fns, edt_data, stratum, w, mu, shape, perror, pmiss,
                        pgrowth = NULL, entry = 0L, poison = FALSE,
                        stan_pmf = FALSE, slices = NULL, spmf = NULL,
                        pending_only = FALSE) {
  st <- attr(edt_data, "structure")
  max_d <- attr(edt_data, "max_delay")
  # The stratum whose parameters build each stratum's pmf of each delay.
  owner <- matrix(seq_len(nrow(mu)), nrow(mu), 4)
  if (!is.null(spmf)) {
    owner <- apply(spmf, 2, function(id) match(id, id))
  }
  expected <- sum(vapply(seq_len(nrow(edt_data)), function(i) {
    s <- stratum[i]
    pars <- list(
      pmf = lapply(1:4, function(k) {
        s <- owner[s, k]
        if (stan_pmf) {
          pmf <- stan_gamma_pmf(
            fns, mu[s, k], shape[s, k], max_d[k],
            if (is.null(pgrowth)) NULL else pgrowth[s]
          )
          return(matrix(c(pmf, rep(0, max(max_d) - max_d[k])), 1))
        }
        return(.edt_pmf(
          "gamma", list(mu[s, k], shape[s, k]), max_d[k], max(max_d),
          pgrowth = if (is.null(pgrowth)) NULL else pgrowth[s]
        ))
      }),
      perror = perror[s], pmiss = pmiss[s],
      pgrowth = if (is.null(pgrowth)) NULL else pgrowth[s]
    )
    dates <- as.integer(data_dates(edt_data)[i, ])
    dates[dates == .edt_missing_date] <- NA
    up <- upward_of(
      dates, edt_data$edt_pathway[i], edt_data$edt_tobs[i],
      edt_data$edt_tref[i],
      edt_data$edt_win[i], pars, st, max_d,
      entry = entry, ewin = edt_data$edt_ewin[i]
    )
    return(w[i] * up$loglik)
  }, numeric(1)))
  if (poison) {
    for (s in unique(stratum)) {
      g <- unique(edt_data$edt_pathway[stratum == s])
      used <- unique(st$pdelay[g, ][st$pdelay[g, ] > 0])
      unused <- setdiff(1:4, used)
      mu[s, unused] <- 1e6
      shape[s, unused] <- 0
    }
  }
  by_row <- function(x) {
    return(x[stratum])
  }
  dp <- c(
    lapply(as.vector(rbind(1:4, 5:8)), function(j) {
      return(by_row(cbind(mu, shape)[, j]))
    }),
    list(by_row(perror), by_row(pmiss)),
    if (!is.null(pgrowth)) list(by_row(pgrowth))
  )
  # Named from the parameters given, as `fns` need not be compiled for the
  # primary of `edt_data`.
  names(dp) <- c(
    unlist(.edt_delay_dpars(attr(edt_data, "delays"))), "perror", "pmiss",
    if (!is.null(pgrowth)) "pgrowth"
  )
  sdata <- edt_data
  sdata$edt_stratum <- stratum
  srow <- match(sort(unique(stratum)), stratum)
  if (is.null(spmf)) spmf <- matrix(seq_along(srow), length(srow), 4)
  attr(sdata, "edt_srow") <- srow
  attr(sdata, "edt_spmf") <- spmf
  lpmf_args <- edt_lpmf_args(
    sdata, dp,
    index = data_idx_args(edt_data, pending_only), w = w, entry = entry
  )
  # Arguments by row. The rest the lpmf takes whole, as brms passes it with
  # and without threading.
  by_rows <- c(
    "y", names(dp), "g", "tobs", "tcens", "tref", "win", "ewin",
    paste0("d", seq_along(st$events)), "stratum", "w"
  )
  # The rows `i` alone, as a `reduce_sum` slice starting at row `min(i)`.
  slice_lpmf <- function(i) {
    sl <- lpmf_args
    sl[by_rows] <- lapply(lpmf_args[by_rows], `[`, i)
    sl$start <- min(i)
    return(do.call(fns$tree_lpmf, sl))
  }
  if (is.null(slices)) slices <- list(seq_len(nrow(edt_data)))
  lp <- sum(vapply(slices, slice_lpmf, numeric(1)))
  return(c(lp = lp, expected = expected))
}

# The gamma delay pmf the generated lpmf builds, with a uniform primary or
# one growing at rate `pgrowth`.
stan_gamma_pmf <- function(fns, mu, shape, D, pgrowth = NULL) {
  growth <- !is.null(pgrowth)
  return(fns$epidisttree_delay_pmf(
    D, primarycensored::pcd_stan_dist_id("gamma"), c(shape, shape / mu),
    if (growth) 2L else 1L, if (growth) pgrowth else numeric(0)
  ))
}

strata_pars <- function() {
  return(list(
    stratum = c(1L, 1L, 2L, 2L, 3L), w = c(1, 2, 1, 3, 1),
    mu = rbind(c(1.2, 1.5, 2.1, 2.4), c(1.4, 1.6, 2, 2.2), c(1.1, 1.7, 2.3, 2)),
    shape = rbind(c(3, 2, 2.5, 4), c(5, 1.5, 2, 3), c(2, 3, 1.5, 6)),
    perror = c(0.05, 0.1, 0.2), pmiss = c(0.2, 0.3, 0.1)
  ))
}

# The closed-form tables of a stratum built from scratch, as the lpmf builds
# them for the first stratum of a slice.
fresh_tables <- function(fns, pmf, conv, tb, rho, D, used, pp,
                         Dk = rep(D, length(pmf))) {
  n_t <- nrow(tb$lags) + nrow(tb$tails)
  n_out <- max(4 * D - 3, 2 * length(pmf) + 2 * length(conv))
  todo <- fns$epidisttree_tables_todo(
    rows(tb$lags), rows(tb$tails), used, rows(pp$pairs),
    rep(1L, length(pmf)), rep(0L, n_t)
  )
  return(fns$epidisttree_tables(
    rep(list(rep(0, n_out)), n_t + 1), todo, pmf, lapply(pmf, cumsum), conv,
    lapply(conv, cumsum), rows(tb$lags), rows(tb$tails), rho, D, Dk, used,
    rows(pp$pairs)
  ))
}

# The closed-form Stan likelihood of one individual for draw `s` of `pars`, with
# the delay CDFs, pair pmfs and tables built as the lpmf builds them. An
# infinite `tobs` has no censoring. With `fast`, a row whose events have all
# occurred by a finite `tobs` takes the fast path the lpmf gives it. Otherwise
# it takes the full path. `upper` holds the last day of each date.
stan_closed <- function(fns, dates, g, tobs, tref, win, pars, st, D,
                        entry = 0L, s = 1L, fast = FALSE,
                        tables = fast, ewin = win, msgs = numeric(0),
                        upper = dates) {
  inf <- .edt_is_inf(tobs)
  if (inf) tobs <- .edt_inf_time
  growth <- !is.null(pars$pgrowth)
  pp <- .edt_pairs(st)
  tb <- .edt_tables(st, length(pars$pmf), TRUE, pp)
  pmf <- lapply(pars$pmf, function(m) m[s, ])
  conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
    return(as.vector(.edt_conv_pmf(
      pars$pmf[[pp$pairs[p, 1]]][s, , drop = FALSE],
      pars$pmf[[pp$pairs[p, 2]]][s, , drop = FALSE]
    )))
  })
  rho <- if (growth) pars$pgrowth[s] else 0
  tab <- fresh_tables(fns, pmf, conv, tb, rho, D, rep(1L, length(pmf)), pp)
  pm <- if (is.matrix(pars$pmiss)) {
    pars$pmiss[s, ]
  } else {
    rep(pars$pmiss[s], length(dates))
  }
  stan_dates <- dates
  stan_dates[is.na(stan_dates)] <- .edt_missing_date
  last <- upper
  last[is.na(last)] <- .edt_missing_date
  err <- stan_errors(fns, pars, s)
  shift <- if (err$pu < 1) pars$error_reach else 0L
  all_occurred_key <- .edt_all_occurred_key(
    matrix(last, 1), g, tobs, st, D, shift
  )
  if (!fast && !inf) all_occurred_key <- 0L
  rix <- row_index(
    matrix(stan_dates, 1), g, tobs, st, D, length(pmf),
    all_occurred_key = all_occurred_key, split = fast, max_shift = shift,
    upper = matrix(last, 1)
  )
  ix <- stan_index(rix)
  below_root <- .edt_root_children(st)
  pe <- .edt_event_matrix(pars$perror, NROW(pars$perror), length(dates))[s, ]
  err <- stan_errors(fns, pars, s)
  cf <- fns$epidisttree_cf_kinds(pe, err$pu, pm, ewin, entry)
  lnorm <- if (growth) fns$epidisttree_root_lnorm(rho, win) else log(win)
  # A root curve: its weights and their running sums, as the lpmf builds
  # them once per log density.
  on_curve <- !is.null(pars$lroot)
  wq <- if (on_curve) exp(pars$lroot[s, ]) else 1
  lq <- if (on_curve) as.array(pars$lroot[s, ]) else numeric(1)
  prior <- if (on_curve) 2L else as.integer(growth)
  # A row with a finite observation time whose events have all occurred sums its
  # roots up to `depth * (D - 1)` days before it without censoring, and a split
  # pending row sums them up to its latest record. Both look the rest up.
  t_ev <- tobs
  tcut <- tobs
  all_wrong_tail <- 0
  if (all_occurred_key > 0L) {
    t_ev <- .edt_inf_time
    tcut <- tobs - st$depth[g] * (D - 1L)
  } else if (rix$all_wrong_key > 0L) {
    tcut <- min(rix$root[1, 2] + shift, tobs)
  }
  # A split pending row looks up the terms of each child's message that are not
  # at a record.
  kfree <- list()
  if (rix$all_wrong_key > 0L) {
    ks <- below_root$root_children[g, below_root$root_children[g, ] > 0L]
    kfree <- lapply(ks, function(e) {
      return(fns$epidisttree_root_child_free(
        e, below_root$below[g, e], g, rows(pp$index), rows(st$pdelay), ix[[1]],
        1L, cf, lapply(pmf, cumsum), lapply(pmf, fns$epidisttree_tail),
        lapply(conv, cumsum), D
      ))
    })
  }
  if (rix$all_wrong_key > 0L && tobs > tcut) {
    tails <- fns$epidisttree_all_wrong_tail(
      pmf, st$parent[g, ], st$pdelay[g, ], st$order[g, ], st$active[g, ],
      ix[[1]], 1L, cf, entry, st$depth[g] * (D - 1L), win, rho, prior, lq, D
    )
    # The lpmf builds the same tail from the terms that are not at a record.
    r <- st$order[g, 1]
    closed <- fns$epidisttree_all_wrong_tail_closed(
      kfree, cf[2, ix[[1]][[1]][r]], st$depth[g] * (D - 1L), win, rho, prior,
      lq
    )
    expect_equal(closed, tails, tolerance = 1e-12)
    all_wrong_tail <- tails[tobs - tcut]
  }
  if (all_occurred_key > 0L) kfree <- list()
  below <- setdiff(which(!is.na(dates)), st$order[g, 1])
  extra <- as.integer(max(0L, (last - stan_dates)[below]))
  # By default the fast path also takes the kernel of records it does not
  # cut from the stratum's tables.
  kt <- stan_kernel_tables(fns, err, pmf, conv, tables)
  return(fns$epidisttree_closed_ll(
    stan_dates, last, extra, g, t_ev, tcut, tref, win, ewin, ix[[1]], ix[[2]],
    ix[[3]], ix[[4]], 1L, cf, pmf, lapply(pmf, cumsum), conv,
    lapply(conv, cumsum), tab, rho, prior, lnorm, lq, as.array(wq),
    c(0, cumsum(wq)), as.integer(all_occurred_key == 0L), rows(st$order),
    st$depth, st$depth * (D - 1L), rows(below_root$root_children),
    rows(below_root$below), rows(pp$index), rows(st$pdelay), rows(tb$lagid),
    rows(tb$tailid), all_wrong_tail, kfree, err$kwt, err$kth, kt$k0, kt$sk,
    kt$sk2, D, as.array(msgs), 0L
  ))
}

toy_fns <- function(D = 6L) {
  toy <- toy_structure()
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  return(compile_edt_functions(as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )))
}

# Dates of onset, report, hosp and death in the order of the toy tree.
toy_dates <- function(st, x) {
  return(x[match(st$events, c("onset", "report", "hosp", "death"))])
}

# The lpmf of the Ebola strata line list with per-event offsets. `free`
# names the offsets the model frees, and `offsets` gives their values, one
# per row. The rest are fixed at zero.
offset_lpmf <- function(free, offsets = list(), fixed_values = list()) {
  edt_data <- as_epidist_tree_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_date = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  fixed <- .edt_fixed(edt_data)
  fixed <- fixed[setdiff(names(fixed), free)]
  fixed[names(fixed_values)] <- fixed_values
  attr(edt_data, "edt_fixed") <- fixed
  edt_data$edt_stratum <- 1L
  attr(edt_data, "edt_srow") <- 1L
  attr(edt_data, "edt_spmf") <- matrix(1L, 1, nrow(attr(edt_data, "delays")))
  fns <- compile_edt_functions(edt_data)
  p <- strata_pars()
  dp <- c(
    stats::setNames(
      as.list(c(p$mu[1, ], p$shape[1, ])[as.vector(rbind(1:4, 5:8))]),
      unlist(.edt_delay_dpars(attr(edt_data, "delays")))
    ),
    list(perror = 0.1, pmiss = 0.2),
    offsets
  )
  dp <- dp[setdiff(names(dp), names(fixed_values))]
  return(do.call(fns$tree_lpmf, edt_lpmf_args(edt_data, dp)))
}

# The closed-form Stan likelihood of one individual with a last contact
# before the observation time, for draw `s` of `pars`, with the CDFs, pair
# pmfs and partial tables built as the lpmf builds them.
stan_cens <- function(fns, dates, g, tobs, tcens, tref, win, pars, st, D,
                      entry = 0L, s = 1L, ewin = win) {
  growth <- !is.null(pars$pgrowth)
  pp <- .edt_pairs(st)
  pmf <- lapply(pars$pmf, function(m) m[s, ])
  conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
    return(as.vector(.edt_conv_pmf(
      pars$pmf[[pp$pairs[p, 1]]][s, , drop = FALSE],
      pars$pmf[[pp$pairs[p, 2]]][s, , drop = FALSE]
    )))
  })
  rho <- if (growth) pars$pgrowth[s] else 0
  pm <- if (is.matrix(pars$pmiss)) {
    pars$pmiss[s, ]
  } else {
    rep(pars$pmiss[s], length(dates))
  }
  stan_dates <- dates
  stan_dates[is.na(stan_dates)] <- .edt_missing_date
  rix <- row_index(
    matrix(stan_dates, 1), g, tobs, st, D, length(pmf),
    all_occurred_key = 0L, split = FALSE
  )
  ix <- stan_index(rix)
  below_root <- .edt_root_children(st)
  pe <- .edt_event_matrix(pars$perror, NROW(pars$perror), length(dates))[s, ]
  err <- stan_errors(fns, pars, s)
  cf <- fns$epidisttree_cf_cens(
    pe, err$pu, pm, ewin, entry, st$order[g, 1], tref, tobs, tcens
  )
  lnorm <- if (growth) fns$epidisttree_root_lnorm(rho, win) else log(win)
  on_curve <- !is.null(pars$lroot)
  wq <- if (on_curve) exp(pars$lroot[s, ]) else 1
  lq <- if (on_curve) as.array(pars$lroot[s, ]) else numeric(1)
  prior <- if (on_curve) 2L else as.integer(growth)
  cdf <- lapply(pmf, cumsum)
  dcap <- min(tobs - tcens, D - 1L)
  n_ev <- length(dates)
  zero <- matrix(0, 2 * D, 2)
  tab0 <- lapply(seq_len(nrow(st$order)), function(i) {
    return(lapply(seq_len(n_ev), function(j) rep(list(zero), 4L)))
  })
  tabd <- lapply(seq_len(nrow(pp$pairs)), function(p) {
    return(lapply(1:8, function(r) rep(list(zero), D - 1L)))
  })
  cconv <- lapply(conv, cumsum)
  for (j in seq_len(n_ev)) {
    e <- below_root$root_children[g, j]
    if (e == 0L) {
      break
    }
    x <- below_root$below[g, e]
    pj <- pp$index[g, e]
    ck <- fns$epidisttree_cens_key(
      g, j, e, x, pj, ix[[1]], 1L, n_ev, dcap, entry
    )
    tab <- fns$epidisttree_cens_tab(
      e, x, g, pj, rows(st$pdelay), ix[[1]], 1L, cf, pmf, cdf,
      lapply(pmf, fns$epidisttree_tail), cconv, dcap, entry, D
    )
    if (ck[1] == 1L) {
      tabd[[ck[2]]][[ck[3]]][[ck[4]]] <- tab
    } else {
      tab0[[ck[2]]][[ck[3]]][[ck[4]]] <- tab
    }
  }
  return(fns$epidisttree_cens_ll(
    stan_dates, g, tobs, tcens, tref, win, ix[[1]], 1L, cf, pmf, cdf, conv,
    tab0, tabd, dcap, rho, prior, lnorm, lq, as.array(wq),
    rows(st$order), rows(below_root$root_children), rows(below_root$below),
    rows(pp$index), rows(st$pdelay), entry, D
  ))
}
