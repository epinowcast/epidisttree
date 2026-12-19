# Stan code that adds the densities of the branches of one row over a grid
# of Gauss-Legendre nodes on each time the branches use, which for each
# event is `u` or, on its second branch, `w`.
sampled_integrator <- function(data) {
  spec <- .edt_dpar_spec(data)
  fixed <- spec$dpars %in% names(.edt_fixed(data))
  code <- "
real sampled_test_integral(array[] int b, array[] int act, vector nodes,
                           vector gw, array[] int day, array[] int rec,
                           array[] int parent, array[] int pdelay,
                           array[] int order, int i, edt_dpars_decl,
                           array[] int Dk, vector lnorm, int win, int ewin,
                           real growth, vector wq, vector pe, vector pm,
                           int tend) {
  int E = size(parent);
  int na = size(act);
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
    real lp = epidisttree_sampled_branch(
      b, day, rec, u, w, parent, pdelay, order, i, edt_dpars_pack, Dk,
      lnorm, win, ewin, growth, wq, pe, pm, tend
    );
    if (!is_inf(lp)) {
      total += wt * exp(lp);
    }
  }
  return total;
}

real sampled_test_total(vector nodes, vector gw, array[] int parent,
                        array[] int pdelay, array[] int order, int i,
                        edt_dpars_decl, array[] int Dk, vector lnorm, int win,
                        int ewin, real growth, vector wq, vector pe,
                        vector pm, int tend) {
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
      for (j in 1:na) {
        b[act[j]] = bits % 2;
        bits = bits %/% 2;
      }
      total += sampled_test_integral(
        b, act[1:na], nodes, gw, day, rec, parent, pdelay, order, i,
        edt_dpars_pack, Dk, lnorm, win, ewin, growth, wq, pe, pm, tend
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

# The log density of one row of the sampled time model with its times
# integrated out: the branches of the events are added, and each one's times
# are integrated on `q` nodes. A branch that is not possible without an
# observation date is skipped.
sampled_integrated <- function(data, st, dp, dates, win, D, tend,
                               ewin = win, q = 6L, wq = numeric(0),
                               growth = 0) {
  fns <- compile_edt_functions(data, extra = sampled_integrator(data))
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
    total <- total + do.call(fns$sampled_test_integral, c(
      list(
        b = b, act = as.integer(act), nodes = quad$x, gw = quad$w,
        day = as.integer(ifelse(rec, dates, 0L)), rec = as.integer(rec),
        parent = as.integer(st$parent[1, ]),
        pdelay = as.integer(st$pdelay[1, ]),
        order = as.integer(st$order[1, ]), i = 1L
      ),
      dp,
      list(
        Dk = rep(D, 3), lnorm = lnorm, win = win, ewin = ewin,
        growth = growth, wq = wq, pe = rep(dp$perror, E),
        pm = rep(dp$pmiss, E), tend = tend
      )
    ))
  }
  return(log(total))
}

# The sum over every record that has a date of the integrated density, which
# is 1 if the probability of being in the line list given the root time is
# exact. Dates are days from 0 to `tend - 1`.
sampled_total <- function(data, st, dp, win, D, tend, q = 6L) {
  fns <- compile_edt_functions(data, extra = sampled_integrator(data))
  quad <- latent_gauss(q)
  E <- length(st$events)
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = rep(D, 3))
  ))
  return(do.call(fns$sampled_test_total, c(
    list(
      nodes = quad$x, gw = quad$w, parent = as.integer(st$parent[1, ]),
      pdelay = as.integer(st$pdelay[1, ]), order = as.integer(st$order[1, ]),
      i = 1L
    ),
    dp,
    list(
      Dk = rep(D, 3), lnorm = lnorm, win = win, ewin = tend, growth = 0,
      wq = numeric(0), pe = rep(dp$perror, E), pm = rep(dp$pmiss, E),
      tend = tend
    )
  )))
}

# The log probability of being in the line list that the model with the times
# summed out uses, from the same Stan function: one minus the probability of
# a record with no dates.
sampled_log_listed <- function(data, st, dp, win, D, tobs, tend) {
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
      kwt = matrix(0, 0, 0), kw = 0L, wq = numeric(0), tcens = tend - 1L,
      entry = 0L, tend = tend
    )
  ))
  return(log1p(-exp(none)))
}

# The sampled time density of a record with its times integrated out, over
# the probability of being in the line list, and the same row's marginal
# likelihood.
sampled_vs_marginal <- function(delays, dates, dp, D = 20L, win = 12L,
                                shift = 3L, inf = FALSE, q = 16L) {
  st <- .edt_delay_structure(delays)
  ev <- c("onset", "report", "hosp", "death")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  fit_data <- suppressMessages(as_epidist_tree_sampled_model(
    ll, delays,
    obs_date = as.Date("2025-01-02"), max_delay = D,
    primary = "uniform", quad_nodes = 5L
  ))
  rel <- dates[match(st$events, ev)] + shift
  tobs <- win - 1L
  tend <- if (inf) max(tobs + 1L, win + 3L * D) else tobs + 1L
  pars <- stan_dpars(fit_data, dp)
  return(list(
    marginal = latent_vs_marginal(
      delays, dates, dp,
      D = D, win = win, shift = shift, inf = inf
    )$marginal,
    sampled = sampled_integrated(
      fit_data, st, pars, rel, win, D, tend,
      q = q
    ) - sampled_log_listed(fit_data, st, pars, win, D, tobs, tend)
  ))
}
