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

# The marginal model's log likelihood of one record, for delays in any order
# and a record seen to `tobs` or, if `inf`, with no observation time.
latent_marginal_ll <- function(delays, dates, dp, Q = 5L, D = 20L,
                               win = 12L, shift = 3L, inf = FALSE,
                               entry = NULL, tcens = NULL, width = NULL,
                               error = "uniform", reach = 12L) {
  st <- .edt_delay_structure(delays)
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  marginal <- latent_with_error(suppressWarnings(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-02"), max_delay = D,
    primary = "uniform", quad_nodes = Q, entry = entry
  )), error, if (all(error == "uniform")) 0L else reach)
  mfns <- compile_edt_functions(marginal)
  dates <- dates[match(st$events, ev)] + shift
  sdates <- dates
  sdates[is.na(sdates)] <- .edt_missing_date
  two <- rbind(sdates, sdates)
  supper <- two
  if (!is.null(width)) {
    wide <- width[match(st$events, ev)]
    wide[is.na(wide)] <- 0L
    supper <- two + rep(wide * !is.na(dates), each = 2)
  }
  tobs <- win - 1L
  t_arg <- if (inf) .edt_inf_time else tobs
  ix <- .edt_row_index(
    two, c(1L, 1L), rep(t_arg, 2), st, D, 3L,
    split = FALSE, nodes = Q, kw = if (all(error == "uniform")) 0L else reach,
    ewin = rep(tobs + 1L, 2)
  )
  largs <- edt_lpmf_args(
    marginal, dp,
    dates = two, uppers = supper,
    strata = list(strata = list(
      c(1L, 2L, 1L, rep(1L, nrow(st$active)), rep(1L, 3L))
    )),
    index = c(stan_index(ix, 1L), stan_kids(st)),
    y = rep(sum(!is.na(dates)), 2), g = c(1L, 1L), tobs = rep(t_arg, 2),
    tcens = rep(tcens %||% t_arg, 2),
    tref = c(0L, 0L), win = c(win, win), ewin = rep(tobs + 1L, 2),
    stratum = c(1L, 1L), w = c(0.5, 0.5),
    entry = .edt_entry_index(entry, st)
  )
  return(do.call(mfns$tree_lpmf, largs))
}

latent_vs_marginal_pars <- function() {
  return(list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = 0.1, pmiss = 0.2
  ))
}

# Stan code that adds the densities of the branches of one row over a grid
# of Gauss-Legendre nodes on each time the branches use, which for each
# event is `u` or, on its second branch, `w`.
latent_integrator <- function(data) {
  spec <- .edt_dpar_spec(data)
  fixed <- spec$dpars %in% names(.edt_fixed(data))
  code <- "
real latent_test_finite(array[] int b, vector grid, int ev,
                         array[] int day, array[] int last,
                         array[] int rec, array[] int parent,
                         array[] int pdelay, array[] int order, int i,
                         edt_dpars_decl, array[] int Dk, vector lnorm,
                         int win, int ewin, real growth, vector wq,
                         vector pe, vector pm, int tend, int tcl) {
  int E = size(parent);
  matrix[1, 0] kcs = rep_matrix(0, 1, 0);
  int n_fin = 0;
  for (g in 1:rows(grid)) {
    vector[E] u = rep_vector(0.5, E);
    u[ev] = grid[g];
    vector[E] w = rep_vector(0.5, E);
    real lp = epidisttree_latent_branch(
      b, day, last, rec, u, w, parent, pdelay, order, i, edt_dpars_pack,
      Dk, lnorm, win, ewin, growth, wq, pe, pm, tend, tcl, 0, 1.0,
      rep_vector(0, 0), rep_matrix(0, 0, 0), kcs, 0
    );
    n_fin += !is_inf(lp);
  }
  return n_fin * 1.0 / rows(grid);
}

real latent_test_integral(array[] int b, array[] int act, vector nodes,
                           vector gw, array[] int day, array[] int last,
                           array[] int rec, array[] int parent,
                           array[] int pdelay,
                           array[] int order, int i, edt_dpars_decl,
                           array[] int Dk, vector lnorm, int win, int ewin,
                           real growth, vector wq, vector pe, vector pm,
                           int tend, int tcl, int entry, real pu,
                           vector kth, matrix kwt, int kw) {
  int E = size(parent);
  int na = size(act);
  matrix[kw + 1, cols(kwt)] kcs = rep_matrix(0, kw + 1, cols(kwt));
  for (m in 1:cols(kwt)) {
    for (j in 1:kw) {
      kcs[j + 1, m] = kcs[j, m] + kwt[j, m];
    }
  }
  int q = rows(nodes);
  real total = 0;
  for (g in 0:(to_int(q^na) - 1)) {
    vector[E] u = rep_vector(0.5, E);
    vector[E] w = rep_vector(0.5, E);
    int rest = g;
    real wt = 1;
    for (j in 1:na) {
      int d = rest % q + 1;
      rest = rest %/% q;
      wt *= gw[d];
      if (b[act[j]] == 0) {
        u[act[j]] = nodes[d];
      } else {
        w[act[j]] = nodes[d];
      }
    }
    real lp = epidisttree_latent_branch(
      b, day, last, rec, u, w, parent, pdelay, order, i, edt_dpars_pack,
      Dk, lnorm, win, ewin, growth, wq, pe, pm, tend, tcl, entry, pu, kth,
      kwt, kcs, kw
    );
    if (!is_inf(lp)) {
      total += wt * exp(lp);
    }
  }
  return total;
}

real latent_test_total(vector nodes, vector gw, array[] int parent,
                        array[] int pdelay, array[] int order, int i,
                        edt_dpars_decl, array[] int Dk, vector lnorm, int win,
                        int ewin, real growth, vector wq, vector pe,
                        vector pm, int tend, int tcl, int entry_index,
                        array[] int happened) {
  int E = size(parent);
  array[E] int act = rep_array(0, E);
  int na = 0;
  for (e in 1:E) {
    if (parent[e] >= 0) {
      na += 1;
      act[na] = e;
    }
  }
  real total = 0;
  for (r in 1:(to_int((tend + 1)^E) - 1)) {
    array[E] int day = rep_array(0, E);
    array[E] int rec = rep_array(0, E);
    int rest = r;
    for (e in 1:E) {
      int d = rest % (tend + 1);
      rest = rest %/% (tend + 1);
      rec[e] = d > 0;
      day[e] = d - 1;
    }
    for (s in 0:(to_int(2^na) - 1)) {
      array[E] int b = rep_array(0, E);
      int bits = s;
      int possible = 1;
      for (j in 1:na) {
        b[act[j]] = bits % 2;
        bits = bits %/% 2;
        if (b[act[j]] == 1 && !rec[act[j]] && happened[act[j]]) {
          possible = 0;
        }
      }
      if (!possible) {
        continue;
      }
      total += latent_test_integral(
        b, act[1:na], nodes, gw, day, day, rec, parent, pdelay, order, i,
        edt_dpars_pack, Dk, lnorm, win, ewin, growth, wq, pe, pm, tend, tcl,
        entry_index, 1.0, rep_vector(0, 0), rep_matrix(0, 0, 0), 0
      );
    }
  }
  return total;
}
"
  code <- gsub(
    "edt_dpars_decl",
    toString(paste(ifelse(fixed, "real", "vector"), spec$dpars)), code,
    fixed = TRUE
  )
  return(gsub("edt_dpars_pack", toString(spec$dpars), code, fixed = TRUE))
}

# The events that have happened by the end of the record, the entry event
# and the events before it, as 0 and 1.
latent_happened <- function(st, entry) {
  out <- rep(0L, length(st$events))
  up <- entry
  while (up > 0L) {
    out[up] <- 1L
    up <- st$parent[1, up]
  }
  return(out)
}

# The log density of one row of the latent time model with its times
# integrated out: the branches of the events are added, and each one's times
# are integrated on `q` nodes. A branch that is not possible without an
# observation date is skipped.
# The share of positions of one event's time, the others fixed in the middle
# of their ranges, that the density allows, for a branch `b` of the row.
latent_finite_share <- function(data, st, dp, dates, win, D, tend, b, ev,
                                n = 200L) {
  fns <- compile_edt_functions(data, extra = latent_integrator(data))
  rec <- !is.na(dates)
  E <- length(dates)
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = rep(D, nrow(attr(data, "delays"))))
  ))
  return(do.call(fns$latent_test_finite, c(
    list(
      b = as.integer(b), grid = (seq_len(n) - 0.5) / n, ev = as.integer(ev),
      day = as.integer(ifelse(rec, dates, 0L)),
      last = as.integer(ifelse(rec, dates, 0L)), rec = as.integer(rec),
      parent = as.integer(st$parent[1, ]),
      pdelay = as.integer(st$pdelay[1, ]),
      order = as.integer(st$order[1, ]), i = 1L
    ),
    dp,
    list(
      Dk = rep(D, nrow(attr(data, "delays"))), lnorm = lnorm, win = win,
      ewin = win, growth = 0, wq = numeric(0), pe = rep(dp$perror, E),
      pm = rep(dp$pmiss, E), tend = tend, tcl = tend
    )
  )))
}

# No error kernel, as the integrator takes it.
latent_no_error <- function() {
  return(list(pu = 1, kth = numeric(0), kwt = matrix(0, 0, 0)))
}

# The error families of a row of the latent time model, as the integrator
# takes them, for `error` of `epidisttree_family()` with `scale` for a
# Laplace kernel, `sd` for a normal one and `eta` for the log odds of each
# family after the first. `reach` is the largest shift.
latent_error <- function(data, error, scale = 3, sd = 2, eta = numeric(0),
                         reach = 12L) {
  fns <- compile_edt_functions(data)
  th <- exp(c(0, eta)) / sum(exp(c(0, eta)))
  kern <- which(error != "uniform")
  kwt <- vapply(kern, function(c) {
    return(fns$epidisttree_error_w(
      match(error[c], .edt_error_kinds()),
      if (error[c] == "laplace") scale else sd, reach
    ))
  }, numeric(reach))
  return(list(
    pu = sum(th[error == "uniform"]),
    kth = th[kern],
    kwt = matrix(kwt, reach, length(kern))
  ))
}

# The model data with an error family, as `epidist_family_model()` sets it.
latent_with_error <- function(data, error, reach = 12L) {
  attr(data, "error") <- error
  attr(data, "error_reach") <- reach
  return(data)
}

latent_integrated <- function(data, st, dp, dates, win, D, tend,
                              ewin = win, q = 6L, wq = numeric(0),
                              growth = 0, entry = 0L, tcl = tend,
                              last = dates, err = latent_no_error()) {
  fns <- compile_edt_functions(data, extra = latent_integrator(data))
  quad <- latent_gauss(q)
  rec <- !is.na(dates)
  E <- length(dates)
  act <- which(st$parent[1, ] >= 0L)
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = rep(D, 3))
  ))
  combos <- as.matrix(expand.grid(rep(list(0:1), length(act))))
  total <- 0
  for (r in seq_len(nrow(combos))) {
    b <- rep(0L, E)
    b[act] <- combos[r, ]
    if (any(!rec & b == 1L) && tend >= win + D) next
    if (any(!rec & b == 1L & latent_happened(st, entry) == 1L)) next
    total <- total + do.call(fns$latent_test_integral, c(
      list(
        b = b, act = as.integer(act), nodes = quad$x, gw = quad$w,
        day = as.integer(ifelse(rec, dates, 0L)),
        last = as.integer(ifelse(rec, last, 0L)), rec = as.integer(rec),
        parent = as.integer(st$parent[1, ]),
        pdelay = as.integer(st$pdelay[1, ]),
        order = as.integer(st$order[1, ]), i = 1L
      ),
      dp,
      list(
        Dk = rep(D, 3), lnorm = lnorm, win = win, ewin = ewin,
        growth = growth, wq = wq, pe = rep(dp$perror, E),
        pm = rep(dp$pmiss, E), tend = tend, tcl = as.integer(tcl),
        entry = as.integer(entry),
        pu = err$pu, kth = as.array(err$kth), kwt = err$kwt,
        kw = as.integer(nrow(err$kwt))
      )
    ))
  }
  return(log(total))
}

# The sum over every record that has a date of the integrated density, which
# is 1 if the probability of being in the line list given the root time is
# exact. Dates are days from 0 to `tend - 1`.
latent_total <- function(data, st, dp, win, D, tend, q = 6L, entry = 0L) {
  fns <- compile_edt_functions(data, extra = latent_integrator(data))
  quad <- latent_gauss(q)
  E <- length(st$events)
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = rep(D, 3))
  ))
  return(do.call(fns$latent_test_total, c(
    list(
      nodes = quad$x, gw = quad$w, parent = as.integer(st$parent[1, ]),
      pdelay = as.integer(st$pdelay[1, ]), order = as.integer(st$order[1, ]),
      i = 1L
    ),
    dp,
    list(
      Dk = rep(D, 3), lnorm = lnorm, win = win, ewin = tend, growth = 0,
      wq = numeric(0), pe = rep(dp$perror, E), pm = rep(dp$pmiss, E),
      tend = tend, tcl = tend, entry_index = as.integer(entry),
      happened = latent_happened(st, entry)
    )
  )))
}

# The log probability of being in the line list that the latent model uses,
# from its own Stan function: one minus the probability of a record with no
# dates.
latent_log_listed <- function(data, st, dp, win, D, tobs, tend,
                              wq = numeric(0), entry = 0L) {
  fns <- compile_edt_functions(data)
  E <- length(st$events)
  K <- nrow(attr(data, "delays"))
  Dk <- rep(D, K)
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = Dk)
  ))
  lags <- do.call(fns$epidisttree_latent_lags, c(
    list(i = 1L), dp, list(Dk = Dk, lagmax = Dk, lnorm = lnorm)
  ))
  tails <- do.call(fns$epidisttree_latent_tails, c(
    list(i = 1L), dp, list(Dk = Dk, lnorm = lnorm, tend = tend)
  ))
  none <- do.call(fns$epidisttree_latent_ll, c(
    list(
      day = rep(0L, E), frac = rep(0, E), rec = rep(0L, E),
      parent = as.integer(st$parent[1, ]),
      pdelay = as.integer(st$pdelay[1, ]),
      order = as.integer(st$order[1, ]), i = 1L
    ),
    dp,
    list(
      Dk = Dk, lnorm = lnorm, lag = lags, tails = tails, win = win,
      ewin = tobs + 1L, growth = 0, pe = rep(dp$perror, E),
      pm = rep(dp$pmiss, E), pu = 1, kth = numeric(0),
      kwt = matrix(0, 0, 0), kw = 0L, wq = wq, tcens = tend - 1L,
      entry = entry, tend = tend
    )
  ))
  if (entry > 0L) {
    # In the line list is the entry event having happened and a date
    # recorded.
    happened <- do.call(fns$epidisttree_latent_ll, c(
      list(
        day = rep(0L, E), frac = rep(0, E), rec = rep(0L, E),
        parent = as.integer(st$parent[1, ]),
        pdelay = as.integer(st$pdelay[1, ]),
        order = as.integer(st$order[1, ]), i = 1L
      ),
      dp,
      list(
        Dk = Dk, lnorm = lnorm, lag = lags, tails = tails, win = win,
        ewin = tobs + 1L, growth = 0, pe = rep(dp$perror, E),
        pm = rep(1, E), pu = 1, kth = numeric(0),
        kwt = matrix(0, 0, 0), kw = 0L, wq = wq, tcens = tend - 1L,
        entry = entry, tend = tend
      )
    ))
    return(log(exp(happened) - exp(none)))
  }
  return(log1p(-exp(none)))
}

# The latent time density of a record with its times integrated out, over
# the probability of being in the line list, and the same row's marginal
# likelihood.
latent_vs_marginal <- function(delays, dates, dp, D = 20L, win = 12L,
                               shift = 3L, inf = FALSE, q = 16L,
                               entry = NULL, tcens = NULL, width = NULL,
                               nodes = 5L, error = "uniform", scale = 3,
                               sd = 2, eta = numeric(0), reach = 12L) {
  st <- .edt_delay_structure(delays)
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  fit_data <- suppressWarnings(suppressMessages(as_epidist_tree_latent_model(
    ll, delays,
    obs_date = as.Date("2025-01-02"), max_delay = D,
    primary = "uniform", quad_nodes = nodes, entry = entry
  )))
  kreach <- if (all(error == "uniform")) 0L else reach
  fit_data <- latent_with_error(fit_data, error, kreach)
  err <- if (kreach == 0L) {
    latent_no_error()
  } else {
    latent_error(fit_data, error, scale, sd, eta, reach)
  }
  rel <- dates[match(st$events, ev)] + shift
  wide <- (width %||% rep(0L, length(ev)))[match(st$events, ev)]
  wide[is.na(wide) | is.na(rel)] <- 0L
  tobs <- win - 1L
  tend <- if (inf) max(tobs + 1L, win + 3L * D) else tobs + 1L
  pars <- stan_dpars(fit_data, dp)
  idx <- .edt_entry_index(entry, st)
  return(list(
    marginal = latent_marginal_ll(
      delays, dates, dp,
      Q = nodes, D = D, win = win, shift = shift, inf = inf, entry = entry,
      tcens = tcens, width = width, error = error, reach = reach
    ),
    latent = latent_integrated(
      fit_data, st, pars, rel, win, D, tend,
      q = q, entry = idx, tcl = min(tcens %||% tend, tend - 1L) + 1L,
      last = rel + wide, err = err
    ) - latent_log_listed(
      fit_data, st, pars, win, D, tobs, tend,
      entry = idx
    )
  ))
}

# The latent lpmf of the rows `at` of `data`, with every event at the same
# position in its range. `lq` holds the log root curves, a day by curve
# matrix, for a model with one.
latent_lpmf <- function(fns, data, pars, u = 0.4, w = 0.6, reach = 0L,
                        uppers = .edt_model_dates(data, "edt_u"),
                        lq = NULL, at = seq_len(nrow(data))) {
  st <- attr(data, "structure")
  n_e <- length(st$events)
  days <- lapply(seq_len(n_e), function(e) {
    return(as.integer(data[[paste0("edt_d", e)]][at]))
  })
  names(days) <- paste0("d", seq_len(n_e))
  call_args <- c(
    list(
      y = data$y[at], g = data$edt_pathway[at], tobs = data$edt_tobs[at],
      tcens = data$edt_tcens[at], tref = data$edt_tref[at],
      win = data$edt_win[at], ewin = data$edt_ewin[at]
    ),
    days,
    list(
      curve = data$edt_curve[at], w = data$n[at], paths = data$edt_paths[at],
      tree = Map(
        list, rows(st$active), rows(st$parent), rows(st$pdelay),
        rows(st$order)
      ),
      Dk = as.array(unname(attr(data, "max_delay"))), start = 1L,
      error_reach = reach,
      entry = .edt_entry_index(attr(data, "entry"), st),
      uppers = rows(uppers[at, , drop = FALSE]), primary_params = numeric(0),
      u = matrix(u, length(at), n_e), wt = matrix(w, length(at), n_e)
    ),
    if (!is.null(lq)) list(lq = lq),
    lapply(pars, function(x) {
      return(if (length(x) == nrow(data)) x[at] else x)
    })
  )
  return(do.call(fns$tree_lpmf, call_args))
}

# The likelihood of each row of `data` with its times integrated out of the
# latent lpmf, on `q` nodes for each time. `time` gives the time that each
# event takes, the root's and the one other event's of a pathway by default.
# Events that are never on the same pathway can take the same time. Each branch
# of the lpmf reads a time from `u` or from `wt`, so both hold the same value.
latent_lpmf_integrated <- function(fns, data, pars, q = 12L, time = NULL, ...) {
  quad <- latent_gauss(q)
  n_e <- length(attr(data, "structure")$events)
  one <- data
  one$n <- 1
  if (is.null(time)) time <- c(1L, rep(2L, n_e - 1L))
  nodes <- as.matrix(expand.grid(rep(list(seq_len(q)), max(time))))
  wq <- apply(nodes, 1, function(k) prod(quad$w[k]))
  return(vapply(seq_len(nrow(data)), function(i) {
    dens <- vapply(seq_len(nrow(nodes)), function(j) {
      at <- matrix(quad$x[nodes[j, time]], 1, n_e)
      return(latent_lpmf(fns, one, pars, u = at, w = at, at = i, ...))
    }, numeric(1))
    return(log(sum(wq * exp(dens))))
  }, numeric(1)))
}

# `data` with the distributional parameters `dpars` free rather than fixed.
free_dpars <- function(data, dpars) {
  fixed <- .edt_fixed(data)
  attr(data, "edt_fixed") <- fixed[setdiff(names(fixed), dpars)]
  return(data)
}

# The R log likelihood of one individual of each row.
marginal_row_ll <- function(data, dpars) {
  data$n <- 1
  prep <- mock_prep(data, dpars)
  return(vapply(seq_len(nrow(data)), .edt_log_lik, numeric(1), prep = prep))
}

# The log likelihood of row `i` of `data` in continuous time, worked out from
# the definition of the model in plain R. It shares no code with either model.
# The delays are lognormal, wrong dates are uniform and the root's time is
# uniform over its window. Every event has one time, which the delays into and
# out of it share. `par` has `mu` and `sigma` for each delay, `perror`, `pmiss`
# and `path`, the probability of each pathway. `q` nodes are used on each day.
direct_row_ll <- function(data, i, par, q = 10L) {
  st <- attr(data, "structure")
  most <- unname(attr(data, "max_delay"))
  entry <- .edt_entry_index(attr(data, "entry"), st)
  gauss <- latent_gauss(q)
  events <- seq_along(st$events)
  from <- data$edt_tref[i]
  horizon <- data$edt_tobs[i] - from + 1
  win <- data$edt_win[i]
  first <- vapply(events, function(e) data[[paste0("edt_d", e)]][i], numeric(1))
  last <- vapply(events, function(e) data[[paste0("edt_u", e)]][i], numeric(1))
  first[first == .edt_missing_date] <- NA
  dates <- list(first = first - from, last = last - from)
  nothing <- list(first = NA * first, last = NA * last)

  # The probability of `dates` on pathway `g`, when a time on or after `seen`
  # is not recorded and `pmiss` is the probability that an earlier one is not.
  pathway <- function(g, dates, seen, pmiss) {
    kids <- function(e) which(st$active[g, ] == 1L & st$parent[g, ] == e)
    below <- function(e) c(e, unlist(lapply(kids(e), below)))
    recorded <- !is.na(dates$first)
    root <- which(st$active[g, ] == 1L & st$parent[g, ] == 0L)
    lists <- if (entry > 0L) entry else root
    cdf <- function(x, k) {
      x <- pmin(pmax(x, 0), most[k])
      return(
        stats::plnorm(x, par$mu[k], par$sigma[k]) /
          stats::plnorm(most[k], par$mu[k], par$sigma[k])
      )
    }
    # The probability of the event's own record given its day.
    own <- function(e, day) {
      if (!recorded[e]) {
        return(ifelse(day < seen, pmiss, 1))
      }
      until <- if (e == lists) horizon else min(seen, horizon)
      right <- day >= dates$first[e] & day <= dates$last[e]
      wrong <- (day < until) / max(1, min(data$edt_ewin[i], until))
      return((1 - pmiss) * ((1 - par$perror) * right + par$perror * wrong))
    }
    # The same for the event and all below it, given its time.
    given <- function(e, t) {
      out <- own(e, floor(t))
      for (k in kids(e)) out <- out * vapply(t, function(x) after(k, x), 1)
      return(out)
    }
    # The same given the time of its parent, over the days it can fall on.
    after <- function(e, t) {
      k <- st$pdelay[g, e]
      late <- if (any(recorded[below(e)]) || lists %in% below(e)) 0 else 1
      out <- late * (1 - cdf(horizon - t, k))
      for (day in seq_len(horizon - floor(t)) + floor(t) - 1) {
        lo <- max(t, day)
        if (length(kids(e)) == 0L) {
          out <- out + own(e, day) * (cdf(day + 1 - t, k) - cdf(lo - t, k))
          next
        }
        s <- lo + (day + 1 - lo) * gauss$x
        dens <- stats::dlnorm(s - t, par$mu[k], par$sigma[k]) *
          (s - t < most[k]) / stats::plnorm(most[k], par$mu[k], par$sigma[k])
        out <- out + (day + 1 - lo) * sum(gauss$w * dens * given(e, s))
      }
      return(out)
    }
    days <- seq_len(min(win, horizon)) - 1
    return(sum(vapply(days, function(day) {
      return(sum(gauss$w * given(root, day + gauss$x)) / win)
    }, numeric(1))))
  }

  known <- bitwAnd(data$edt_paths[i], 2L^(seq_len(nrow(st$active)) - 1L)) > 0
  on <- known & rowSums(
    st$active[, !is.na(first), drop = FALSE] == 0L
  ) == 0
  paths <- seq_len(nrow(st$active))
  record <- vapply(paths, function(g) {
    seen <- min(data$edt_tcens[i] - from + 1, horizon)
    return(if (on[g]) pathway(g, dates, seen, par$pmiss) else 0)
  }, numeric(1))
  # In the line list is the entry event having happened, less nothing being
  # recorded. It does not depend on the last contact.
  listed <- vapply(paths, function(g) {
    entered <- pathway(g, nothing, horizon, 1)
    return(entered - pathway(g, nothing, horizon, par$pmiss))
  }, numeric(1))
  return(log(sum(par$path * record)) - log(sum(par$path * listed)))
}
