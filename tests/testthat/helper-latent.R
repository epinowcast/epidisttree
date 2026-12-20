# Reference likelihood of a line list record when the within-day time of
# each recorded event is given. Event times are continuous. A recorded
# date `d` that is correct puts the event at `d + u`, and a wrong date puts
# no constraint on it. Unrecorded events are integrated out numerically.
# The root falls in `win` days from 0, uniformly or with growth rate
# `growth` per day. A delay has the density `dens[[k]]` of the edge into
# event `k + 1`, zero outside `(0, D)`.
#
# `parent[e]` is the parent of event `e`, `0` for the root, `-1` for an
# event the pathway does not have, and events are in topological order.
#
# With `tend` finite the record is seen at time `tend`. An event after it
# has not happened and is never recorded, and one before it is unrecorded
# with probability `pm[e]`. With `tend` infinite and `pm` `NULL`, unrecorded
# events are missing at random and nothing is censored.

# The weight of an event's own record given its time `x` and status, one of
# "fixed" (a correct recorded date), "wrong" or "none" (unrecorded).
latent_ref_weight <- function(x, status, e, pe, pm, tend, ewin) {
  seen <- if (is.null(pm)) 1 else (1 - pm[e]) * (x < tend)
  if (status == "wrong") {
    return(pe[e] / ewin * seen)
  }
  if (status == "fixed") {
    return((1 - pe[e]) * seen)
  }
  if (is.null(pm)) {
    return(rep(1, length(x)))
  }
  return(ifelse(x < tend, pm[e], 1))
}

# Density of the tree with some event times fixed and the rest integrated.
# `status[e]` is "fixed" (time in `fixed[e]`), "wrong" or "none".
latent_ref_tree <- function(fixed, status, parent, dens, win, pe, pm, tend,
                            ewin, growth) {
  kids <- function(e) which(parent == e)
  own <- function(e, x) {
    return(latent_ref_weight(x, status[e], e, pe, pm, tend, ewin))
  }
  # The subtree below event `e` at time `s`, with its own record.
  below <- function(e, s) {
    out <- own(e, s)
    for (cc in kids(e)) {
      out <- out * edge(cc, s)
    }
    return(out)
  }
  edge <- function(cc, s) {
    f <- dens[[cc - 1L]]
    if (status[cc] == "fixed") {
      return(f(fixed[cc] - s) * below(cc, fixed[cc]))
    }
    g <- Vectorize(function(x) f(x - s) * below(cc, x))
    return(latent_ref_integrate(g, s, s + attr(f, "D"), tend))
  }
  root <- function(x) {
    return(latent_ref_root(x, win, growth))
  }
  if (status[1] == "fixed") {
    return(root(fixed[1]) * below(1, fixed[1]))
  }
  g <- Vectorize(function(x) root(x) * below(1, x))
  return(latent_ref_integrate(g, 0, win, tend))
}

# Integrate, splitting at the observation time where the integrand jumps.
latent_ref_integrate <- function(g, lower, upper, tend) {
  cuts <- sort(unique(c(lower, upper, if (tend > lower && tend < upper) tend)))
  total <- 0
  for (i in seq_len(length(cuts) - 1L)) {
    total <- total + stats::integrate(
      g, cuts[i], cuts[i + 1L],
      subdivisions = 400L, rel.tol = 1e-9, abs.tol = 0
    )$value
  }
  return(total)
}

# The root prior density at time `x`.
latent_ref_root <- function(x, win, growth) {
  inside <- x >= 0 & x < win
  if (growth == 0) {
    return(inside / win)
  }
  return(inside * growth * exp(growth * x) / (exp(growth * win) - 1))
}

# Likelihood of the record given every recorded event's within-day time.
# Each recorded date is correct or wrong, and each term is as above.
latent_ref_given_u <- function(dates, u, parent, dens, win, pe,
                               ewin = win, pm = NULL, tend = Inf,
                               growth = 0) {
  rec <- which(!is.na(dates))
  total <- 0
  for (code in 0:(2^length(rec) - 1)) {
    correct <- rec[bitwAnd(code, 2^(seq_along(rec) - 1)) > 0]
    status <- rep("none", length(parent))
    status[setdiff(rec, correct)] <- "wrong"
    status[correct] <- "fixed"
    fixed <- rep(NA_real_, length(parent))
    fixed[correct] <- dates[correct] + u[correct]
    total <- total + latent_ref_tree(
      fixed, status, parent, dens, win, pe, pm, tend, ewin, growth
    )
  }
  return(log(total))
}

# The same with each correct recorded event's time within its day
# integrated out, by Gauss-Legendre with `q` nodes for each.
latent_ref_marginal_p <- function(dates, parent, dens, win, pe, ewin = win,
                                  pm = NULL, tend = Inf, growth = 0,
                                  q = 12L) {
  quad <- latent_gauss(q)
  rec <- which(!is.na(dates))
  total <- 0
  for (code in 0:(2^length(rec) - 1)) {
    correct <- rec[bitwAnd(code, 2^(seq_along(rec) - 1)) > 0]
    status <- rep("none", length(parent))
    status[setdiff(rec, correct)] <- "wrong"
    status[correct] <- "fixed"
    nodes <- if (length(correct) == 0) {
      data.frame(row.names = 1L)
    } else {
      expand.grid(rep(list(seq_len(q)), length(correct)))
    }
    for (i in seq_len(nrow(nodes))) {
      fixed <- rep(NA_real_, length(parent))
      weight <- 1
      for (j in seq_along(correct)) {
        fixed[correct[j]] <- dates[correct[j]] + quad$x[nodes[i, j]]
        weight <- weight * quad$w[nodes[i, j]]
      }
      total <- total + weight * latent_ref_tree(
        fixed, status, parent, dens, win, pe, pm, tend, ewin, growth
      )
    }
  }
  return(total)
}

# Log likelihood of the record given it is in the line list: at least one
# date is recorded. Without `pm` nothing is conditioned on.
latent_ref_marginal <- function(dates, parent, dens, win, pe, ewin = win,
                                pm = NULL, tend = Inf, growth = 0,
                                q = 12L) {
  p <- latent_ref_marginal_p(
    dates, parent, dens, win, pe, ewin, pm, tend, growth, q
  )
  return(log(p) - latent_ref_lnorm(parent, dens, win, pm, tend, growth))
}

# Log probability that at least one date is recorded.
latent_ref_lnorm <- function(parent, dens, win, pm, tend, growth) {
  if (is.null(pm)) {
    return(0)
  }
  none <- latent_ref_tree(
    rep(NA_real_, length(parent)), rep("none", length(parent)), parent,
    dens, win, rep(0, length(parent)), pm, tend, win, growth
  )
  return(log1p(-none))
}

# Gauss-Legendre nodes and weights on [0, 1].
latent_gauss <- function(q) {
  i <- seq_len(q - 1L)
  b <- i / sqrt(4 * i^2 - 1)
  m <- matrix(0, q, q)
  m[cbind(i, i + 1L)] <- b
  m[cbind(i + 1L, i)] <- b
  e <- eigen(m, symmetric = TRUE)
  o <- order(e$values)
  return(list(
    x = (e$values[o] + 1) / 2,
    w = e$vectors[1, o]^2
  ))
}

# A lognormal delay truncated at `D` days, as a density with attribute `D`.
latent_lognormal <- function(mu, sigma, D) {
  z <- stats::plnorm(D, mu, sigma)
  f <- function(x) {
    return(ifelse(x > 0 & x < D, stats::dlnorm(x, mu, sigma) / z, 0))
  }
  attr(f, "D") <- D
  return(f)
}

# A gamma delay truncated at `D` days, with shape and rate.
latent_gamma <- function(shape, rate, D) {
  z <- stats::pgamma(D, shape, rate)
  f <- function(x) {
    return(ifelse(x > 0 & x < D, stats::dgamma(x, shape, rate) / z, 0))
  }
  attr(f, "D") <- D
  return(f)
}

# The unnormalised log probability of the record, with `latent_ref_lnorm()`
# the log probability of being in the line list.
latent_ref_marginal_log <- function(dates, parent, dens, win, pe, pm, tend,
                                    growth = 0, q = 12L) {
  return(log(latent_ref_marginal_p(
    dates, parent, dens, win, pe,
    ewin = win, pm = pm, tend = tend, growth = growth, q = q
  )))
}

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
    list(i = 1L), dp, list(Dk = rep(D, 3), lagmax = rep(D, 3), lnorm = lnorm)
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
  sdates <- dates
  sdates[is.na(sdates)] <- .edt_missing_date
  two <- rbind(sdates, sdates)
  tobs <- win - 1L
  t_arg <- if (inf) .edt_inf_time else tobs
  ix <- .edt_row_index(
    two, c(1L, 1L), rep(t_arg, 2), st, D, 3L,
    split = FALSE, nodes = Q
  )
  largs <- edt_lpmf_args(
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
    marginal = do.call(mfns$tree_lpmf, largs),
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
