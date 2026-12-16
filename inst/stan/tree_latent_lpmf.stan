/**
  * Log density of a delay at a lag, truncated at its maximum
  *
  * Filled in by .edt_stan_lpmf() with one case per delay, from the
  * family's own Stan density and distribution function, so every family
  * the model supports works.
  *
  * @param k Delay.
  * @param i Row.
  * @param x Lag in days.
  * @param D Maximum delay.
  * @return The log density given the delay is below `D`, negative infinity
  *   outside `(0, D)`.
  * @ingroup epidisttree
  */
real epidisttree_delay_ltrunc_k(int k, int i, edt_dpars_decl, real x,
                               int D) {
  if (x <= 0 || x >= D) {
    return negative_infinity();
  }
edt_delay_lpdf_cases
}

/**
  * Distribution function of a delay at a lag, truncated at its maximum
  *
  * As epidisttree_delay_ltrunc_k().
  *
  * @return The probability the delay is at most `x` given it is below `D`.
  * @ingroup epidisttree
  */
real epidisttree_delay_ctrunc_k(int k, int i, edt_dpars_decl, real x,
                               int D) {
  if (x <= 0) {
    return 0;
  }
  if (x >= D) {
    return 1;
  }
edt_delay_lcdf_cases
}

/**
  * Probability the root is at or after the end of the record
  *
  * @param win Days of the root window.
  * @param growth Growth rate of the root.
  * @param tend Time the record is seen.
  * @return The probability, 0 if the window ends before `tend`.
  * @ingroup epidisttree
  */
real epidisttree_latent_root_after(real win, real growth, real tend) {
  if (tend >= win) {
    return 0;
  }
  if (growth == 0) {
    return (win - tend) / win;
  }
  return expm1(growth * win - growth * tend) * exp(growth * tend)
         / expm1(growth * win);
}

/**
  * The delays between the nodes of two days
  *
  * The delay between a node of one day and a node of another depends on the
  * days' difference only. Each delay's densities are built once, as a matrix
  * for each difference up to its maximum, with the parent's nodes in rows
  * and the child's in columns.
  *
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @return For each delay and difference from 0, the densities of the lags
  *   between the nodes. Differences past a delay's maximum are 0.
  * @ingroup epidisttree
  */
array[,] matrix epidisttree_latent_lags(int i, edt_dpars_decl,
                                       array[] int Dk) {
  int Q = rows(epidisttree_quad_nodes());
  vector[Q] un = epidisttree_quad_nodes()[:, 1];
  array[size(Dk), max(Dk) + 1] matrix[Q, Q] out
    = rep_array(rep_matrix(0, Q, Q), size(Dk), max(Dk) + 1);
  for (k in 1:size(Dk)) {
    for (dd in 0:Dk[k]) {
      for (a in 1:Q) {
        for (b in 1:Q) {
          out[k, dd + 1, a, b] = exp(epidisttree_delay_ltrunc_k(
            k, i, edt_dpars_pack, dd + un[b] - un[a], Dk[k]
          ));
        }
      }
    }
  }
  return out;
}

/**
  * Whether two rows have the same distributional parameters
  *
  * @param i,j Rows.
  * @return 1 if every distributional parameter is the same, 0 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_same_dpars(int i, int j, edt_dpars_decl) {
  for (k in 1:edt_dpar_count) {
    if (epidisttree_dpar(k, i, edt_dpars_pack)
        != epidisttree_dpar(k, j, edt_dpars_pack)) {
      return 0;
    }
  }
  return 1;
}

/**
  * Log density of a record given the time of each recorded event
  *
  * A recorded date is correct, so the event is at its time, or wrong, so
  * the event is at any time. Both are carried through the message passing,
  * and a message to a parent is the sum of the two. The time of a wrong or
  * unrecorded event is integrated out at the Gauss-Legendre nodes of each
  * day of the record, as epidisttree_quad_nodes(). Events at or after
  * `tend` are not seen. A subtree whose events are all unrecorded also has
  * the events after `tend`, from the delay's distribution function.
  *
  * Only the days within a delay's maximum of the parent are summed, and the
  * delay between the nodes of two days depends on the days' difference only,
  * so each delay's densities are built once as one matrix for each
  * difference.
  *
  * @param day,frac Day of each event from the start of the root window and
  *   its time within the day, read for recorded events.
  * @param rec Whether each event is recorded.
  * @param parent,pdelay,active Parent of each event, 0 for the root, the
  *   delay into it, and whether the pathway has the event. Parents come
  *   before their children. An event the pathway lacks is never recorded.
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @param lag Densities of the lags between nodes, from
  *   epidisttree_latent_lags().
  * @param win,ewin Days of the root window and of the window a wrong date
  *   can fall in.
  * @param growth Growth rate of the root.
  * @param pe,pm Probability of each event's date being wrong and missing.
  * @param tend Day the record is seen to, the end of its last day.
  * @return The log density.
  * @ingroup epidisttree
  */
real epidisttree_latent_ll(array[] int day, vector frac, array[] int rec,
                          array[] int parent, array[] int pdelay,
                          array[] int active, int i, edt_dpars_decl,
                          array[] int Dk, array[,] matrix lag, int win,
                          real ewin, real growth, vector pe, vector pm,
                          int tend) {
  int E = num_elements(frac);
  if (rows(epidisttree_quad_nodes()) == 0) {
    reject("The latent time mode needs at least 2 nodes a day");
  }
  int Q = rows(epidisttree_quad_nodes());
  vector[Q] un = epidisttree_quad_nodes()[:, 1];
  vector[Q] gw = epidisttree_quad_nodes()[:, 2];
  int M = tend * Q;
  vector[E] time = rep_vector(0, E);
  for (e in 1:E) {
    if (rec[e]) {
      time[e] = day[e] + frac[e];
    }
  }
  // The product of the messages from an event's children, at its time if it
  // is recorded and correct, and on the grid.
  vector[E] at_t = rep_vector(1, E);
  array[E] vector[M] at_x;
  // Whether the event and every event below it are unrecorded.
  array[E] int clear;
  for (e in 1:E) {
    at_x[e] = rep_vector(1, M);
    clear[e] = !rec[e];
  }
  for (e in 1:E) {
    int ee = E - e + 1;
    if (active[ee] && parent[ee] > 0 && !clear[ee]) {
      clear[parent[ee]] = 0;
    }
  }
  for (e in 1:E) {
    int ee = E - e + 1;
    if (!active[ee]) {
      continue;
    }
    int p = parent[ee];
    real right = 0;
    vector[M] wrong;
    if (rec[ee]) {
      if (day[ee] < tend) {
        right = at_t[ee] * (1 - pe[ee]) * (1 - pm[ee]);
      }
      wrong = at_x[ee] * (pe[ee] / ewin) * (1 - pm[ee]);
    } else {
      wrong = at_x[ee] * pm[ee];
    }
    if (p == 0) {
      real out = clear[ee]
                 ? epidisttree_latent_root_after(win, growth, tend) : 0;
      for (j in 1:min(M, win * Q)) {
        real x = (j - 1) %/% Q + un[(j - 1) % Q + 1];
        out += gw[(j - 1) % Q + 1] * wrong[j] * (
          growth == 0 ? 1.0 / win
          : growth * exp(growth * x) / expm1(growth * win)
        );
      }
      if (rec[ee]) {
        out += right * (
          growth == 0 ? 1.0 / win
          : growth * exp(growth * time[ee]) / expm1(growth * win)
        );
      }
      return log(out);
    }
    int k = pdelay[ee];
    int Dm = Dk[k];
    // The weighted wrong branch on the grid.
    vector[M] ww;
    for (j in 1:M) {
      ww[j] = gw[(j - 1) % Q + 1] * wrong[j];
    }
    // The message to the parent when it is recorded and correct.
    if (rec[p]) {
      real tot = 0;
      if (rec[ee]) {
        tot += exp(epidisttree_delay_ltrunc_k(
          k, i, edt_dpars_pack, time[ee] - time[p], Dm
        )) * right;
      }
      for (d in max(0, day[p]):min(tend - 1, day[p] + Dm)) {
        for (a in 1:Q) {
          int j = d * Q + a;
          tot += exp(epidisttree_delay_ltrunc_k(
            k, i, edt_dpars_pack, d + un[a] - time[p], Dm
          )) * ww[j];
        }
      }
      if (clear[ee]) {
        tot += 1 - epidisttree_delay_ctrunc_k(
          k, i, edt_dpars_pack, tend - time[p], Dm
        );
      }
      at_t[p] *= tot;
    }
    // The message to the parent at each node of the grid.
    vector[M] val = rep_vector(0, M);
    if (rec[ee]) {
      for (d in max(0, day[ee] - Dm):min(tend - 1, day[ee])) {
        for (a in 1:Q) {
          val[d * Q + a] += exp(epidisttree_delay_ltrunc_k(
            k, i, edt_dpars_pack, time[ee] - (d + un[a]), Dm
          )) * right;
        }
      }
    }
    if (clear[ee]) {
      for (d in max(0, tend - Dm):(tend - 1)) {
        for (a in 1:Q) {
          val[d * Q + a] += 1 - epidisttree_delay_ctrunc_k(
            k, i, edt_dpars_pack, tend - (d + un[a]), Dm
          );
        }
      }
    }
    for (d in 0:(tend - 1)) {
      for (dd in 0:min(Dm, tend - 1 - d)) {
        val[(d * Q + 1):(d * Q + Q)] += lag[k, dd + 1]
          * ww[((d + dd) * Q + 1):((d + dd) * Q + Q)];
      }
    }
    at_x[p] .*= val;
  }
  return negative_infinity();
}

/**
  * Log-likelihood of a slice of rows with the time within the day latent
  *
  * Each row's recorded dates are at `u`, a time within their day, a
  * parameter of the model. The likelihood is that of the row's record given
  * the times, from epidisttree_latent_ll(), over the probability that the
  * pathway is in the line list.
  *
  * @param y Number of recorded dates of each row.
  * @param g,tobs,tref,win,ewin Pathway, observation day, first day and
  *   number of days of the root window, and days a wrong date can fall on,
  *   by row. A row not observed to a time is seen to `ewin` days.
  * @param tree Each pathway's `active`, `parent`, `pdelay` and `order`.
  * @param Dk Maximum delay of each delay.
  * @param w Number of individuals of each row.
  * @param start First row of the slice.
  * @param u Each row's time within the day of each event.
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
real tree_lpmf(array[] int y, edt_dpars_decl,
               array[] int g, array[] int tobs, array[] int tref,
               array[] int win, array[] int ewin, edt_dates_decl,
               data array[] real w, data array[,,] int tree,
               array[] int Dk, int start,
               array[] real primary_params, matrix u) {
  int N = size(g);
  int E = dims(tree)[3];
  array[E, N] int dates = {edt_dates_pack};
  real tgt = 0;
  // The lags between nodes, built again only when the parameters change.
  int held = 0;
  // The probability of no record, by pathway, root window and last day,
  // for the parameters of the lags.
  int nk = 0;
  array[N, 3] int seen;
  vector[N] lnone;
  array[size(Dk), max(Dk) + 1] matrix[rows(epidisttree_quad_nodes()),
                                      rows(epidisttree_quad_nodes())] lag;
  for (n in 1:N) {
    int i = start + n - 1;
    if (held == 0 || !epidisttree_same_dpars(i, held, edt_dpars_pack)) {
      lag = epidisttree_latent_lags(i, edt_dpars_pack, Dk);
      held = i;
      nk = 0;
    }
    array[E] int rec;
    array[E] int day = rep_array(0, E);
    for (e in 1:E) {
      rec[e] = dates[e, n] != epidisttree_missing_date();
      if (rec[e]) {
        day[e] = dates[e, n] - tref[n];
      }
    }
    int tend = tobs[n] >= epidisttree_inf_time()
                ? ewin[n] : tobs[n] - tref[n] + 1;
    real growth = edt_pgrowth_dp > 0
                  ? epidisttree_dpar(edt_pgrowth_dp, i, edt_dpars_pack) : 0;
    vector[E] pe = epidisttree_event_prob(
      edt_perror_dp, {edt_perror_off}, i, edt_dpars_pack
    );
    vector[E] pm = epidisttree_event_prob(
      edt_pmiss_dp, {edt_pmiss_off}, i, edt_dpars_pack
    );
    real ll = epidisttree_latent_ll(
      day, u[n]', rec, tree[g[n], 2], tree[g[n], 3], tree[g[n], 1], i,
      edt_dpars_pack, Dk, lag, win[n], ewin[n], growth, pe, pm, tend
    );
    int at = 0;
    for (j in 1:nk) {
      if (seen[j, 1] == g[n] && seen[j, 2] == win[n]
          && seen[j, 3] == tend) {
        at = j;
        break;
      }
    }
    if (at == 0) {
      nk += 1;
      at = nk;
      seen[at] = {g[n], win[n], tend};
      lnone[at] = epidisttree_latent_ll(
        rep_array(0, E), rep_vector(0, E), rep_array(0, E),
        tree[g[n], 2], tree[g[n], 3], tree[g[n], 1], i, edt_dpars_pack, Dk,
        lag, win[n], ewin[n], growth, pe, pm, tend
      );
    }
    real none = lnone[at];
    tgt += w[n] * (ll - log1m_exp(none));
  }
  return tgt;
}
