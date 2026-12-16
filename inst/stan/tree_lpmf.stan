/**
  * Daily pmf of one delay on one row
  *
  * This file is read into R by .edt_stan_lpmf(), which fills in its
  * placeholders for the model's delays, events and root prior, as epidist
  * does for its model chunks. Here they give one case per delay, calling
  * epidisttree_delay_pmf() with the delay's primarycensored parameters. The
  * distributional parameters, one vector over rows each, are passed as
  * brms passes them, so they are not copied.
  *
  * @param k Delay.
  * @param i Row.
  * @param D Maximum delay.
  * @param primary_params Parameters of the primary distribution that are
  *   not distributional parameters.
  * @return The pmf over 0 to D - 1 days.
  * @ingroup epidisttree
  */
vector epidisttree_delay_pmf_k(int k, int i, edt_dpars_decl, data int D,
                              array[] real primary_params) {
edt_delay_pmf_cases
}

/**
  * Delay probabilities between the times of two events, on a row
  *
  * Filled in by .edt_stan_lpmf() with one case per delay, as for
  * epidisttree_delay_pmf_k(), from epidisttree_node_kernel().
  *
  * @param k Delay.
  * @param i Row.
  * @param D Maximum delay.
  * @param primary_params Parameters of the primary event distribution.
  * @param from,u,glw,to_nodes As in epidisttree_node_kernel().
  * @return The probabilities of each lag and child node.
  * @ingroup epidisttree
  */
matrix epidisttree_delay_kernel_k(int k, int i, edt_dpars_decl, data int D,
                                 array[] real primary_params,
                                 data real from, data vector u,
                                 data vector glw, data int to_nodes) {
edt_delay_kernel_cases
}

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
                               data int D) {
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
                               data int D) {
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
  * Likelihood of a record given which dates are correct
  *
  * Each event's status is 1 for a recorded date that is correct, so the
  * event is at the time `t`, 2 for a recorded date that is wrong, and 3 for
  * an unrecorded event. A wrong or unrecorded event has its time integrated
  * out on a grid of `K` steps a day, by the trapezoid rule, over the
  * record's days. Events at or after `tend` are not seen. A subtree whose
  * events are all unrecorded is also summed for the events after `tend`,
  * with the delay's distribution function.
  *
  * @param t Time of each event in days from the start of the root window,
  *   read for events with status 1.
  * @param status Status of each event.
  * @param parent,pdelay Parent of each event, 0 for the root, and the delay
  *   into it. Parents come before their children.
  * @param i Row.
  * @param D Maximum delay.
  * @param win,ewin Days of the root window and of the window a wrong date
  *   can fall in.
  * @param growth Growth rate of the root.
  * @param pe,pm Probability of each event's date being wrong and missing.
  * @param tend Time the record is seen. It is a whole number of days.
  * @param K Grid steps a day.
  * @return The likelihood.
  * @ingroup epidisttree
  */
real epidisttree_latent_subset(vector t, array[] int status,
                              array[] int parent, array[] int pdelay, int i,
                              edt_dpars_decl, int D, real win, real ewin,
                              real growth, vector pe, vector pm,
                              data real tend, data int K) {
  int E = num_elements(t);
  int M = to_int(floor(tend * K)) + 1;
  real h = 1.0 / K;
  vector[M] x;
  for (j in 1:M) {
    x[j] = (j - 1) * h;
  }
  vector[M] w = rep_vector(h, M);
  w[1] = h / 2;
  w[M] = h / 2;
  array[E] vector[M] acc;
  vector[E] fix = rep_vector(1, E);
  // Whether the event and every event below it are unrecorded.
  array[E] int clear;
  for (e in 1:E) {
    acc[e] = rep_vector(1, M);
    clear[e] = status[e] == 3;
  }
  for (e in 1:E) {
    int ee = E - e + 1;
    if (parent[ee] > 0 && !clear[ee]) {
      clear[parent[ee]] = 0;
    }
  }
  for (e in 1:E) {
    int ee = E - e + 1;
    int p = parent[ee];
    vector[M] below;
    real below_fixed = 1;
    if (status[ee] == 1) {
      if (t[ee] >= tend) {
        return 0;
      }
      below_fixed = fix[ee] * (1 - pe[ee]) * (1 - pm[ee]);
    } else if (status[ee] == 2) {
      below = acc[ee] * (pe[ee] / ewin) * (1 - pm[ee]);
    } else {
      below = acc[ee] * pm[ee];
    }
    if (p == 0) {
      vector[M] rt;
      for (j in 1:M) {
        rt[j] = x[j] > win ? 0 : (
          growth == 0 ? 1.0 / win
          : growth * exp(growth * x[j]) / expm1(growth * win)
        );
        if (x[j] == win) {
          rt[j] = rt[j] / 2;
        }
      }
      if (status[ee] == 1) {
        return below_fixed * (
          growth == 0 ? 1.0 / win
          : growth * exp(growth * t[ee]) / expm1(growth * win)
        );
      }
      return dot_product(w .* rt, below)
             + (clear[ee] ? epidisttree_latent_root_after(win, growth, tend)
                          : 0);
    }
    // The message to the parent, as a function of its time.
    if (status[p] == 1) {
      real s = t[p];
      if (status[ee] == 1) {
        fix[p] *= exp(epidisttree_delay_ltrunc_k(
          pdelay[ee], i, edt_dpars_pack, t[ee] - s, D
        )) * below_fixed;
      } else {
        real tot = 0;
        for (j in 1:M) {
          tot += w[j] * exp(epidisttree_delay_ltrunc_k(
            pdelay[ee], i, edt_dpars_pack, x[j] - s, D
          )) * below[j];
        }
        if (clear[ee]) {
          tot += 1 - epidisttree_delay_ctrunc_k(
            pdelay[ee], i, edt_dpars_pack, tend - s, D
          );
        }
        fix[p] *= tot;
      }
    } else {
      vector[M] lag;
      for (l in 1:M) {
        lag[l] = exp(epidisttree_delay_ltrunc_k(
          pdelay[ee], i, edt_dpars_pack, (l - 1) * h, D
        ));
      }
      for (k in 1:M) {
        real val = 0;
        if (status[ee] == 1) {
          val = exp(epidisttree_delay_ltrunc_k(
            pdelay[ee], i, edt_dpars_pack, t[ee] - x[k], D
          )) * below_fixed;
        } else {
          for (j in k:M) {
            val += w[j] * lag[j - k + 1] * below[j];
          }
          if (clear[ee]) {
            val += 1 - epidisttree_delay_ctrunc_k(
              pdelay[ee], i, edt_dpars_pack, tend - x[k], D
            );
          }
        }
        acc[p][k] *= val;
      }
    }
  }
  return 0;
}

/**
  * Log density of a record given the time of each recorded event
  *
  * The sum of epidisttree_latent_subset() over the recorded events whose
  * dates are correct and those whose dates are wrong.
  *
  * @param t Time of each event, in days from the start of the root window,
  *   read for recorded events.
  * @param rec Whether each event is recorded.
  * @param ewin,K As in epidisttree_latent_subset().
  * @inheritParams epidisttree_latent_subset
  * @return The log density.
  * @ingroup epidisttree
  */
real epidisttree_latent_ll(vector t, array[] int rec, array[] int parent,
                          array[] int pdelay, int i, edt_dpars_decl,
                          int D, real win, real ewin, real growth,
                          vector pe, vector pm, data real tend, data int K) {
  int E = num_elements(t);
  int R = sum(rec);
  array[R] int idx;
  int NS = 1;
  {
    int n = 0;
    for (e in 1:E) {
      if (rec[e]) {
        n += 1;
        idx[n] = e;
        NS *= 2;
      }
    }
  }
  vector[NS] lps;
  for (code in 0:(NS - 1)) {
    array[E] int status = rep_array(3, E);
    for (r in 1:R) {
      status[idx[r]] = (code %/% to_int(2^(r - 1))) % 2 == 1 ? 1 : 2;
    }
    lps[code + 1] = log(epidisttree_latent_subset(
      t, status, parent, pdelay, i, edt_dpars_pack, D, win, ewin, growth,
      pe, pm, tend, K
    ));
  }
  return log_sum_exp(lps);
}

/**
  * Nodes within a day and their weights
  *
  * Filled in by .edt_stan_lpmf().
  *
  * @return A matrix with the nodes and their Gauss-Legendre weights in two
  *   columns, and no rows if the time within the day is not integrated.
  * @ingroup epidisttree
  */
matrix epidisttree_quad_nodes() {
edt_quad_nodes
}

/**
  * One distributional parameter on one row
  *
  * Filled in by .edt_stan_lpmf() with one case per distributional parameter,
  * in the order brms passes them.
  *
  * @param j Distributional parameter.
  * @param i Row.
  * @return Its value on the row.
  * @ingroup epidisttree
  */
real epidisttree_dpar(int j, int i, edt_dpars_decl) {
edt_dpar_cases
}

/**
  * A probability of each event on one row
  *
  * The shared probability, moved for each event by its offset on the logit
  * scale. An offset fixed at 0 has index 0 and is not read, so events
  * without one take the shared probability as it is.
  *
  * @param j Distributional parameter of the shared probability.
  * @param off Distributional parameter of each event's offset, 0 if fixed
  *   at 0.
  * @param i Row.
  * @return The probability of each event on the row.
  * @ingroup epidisttree
  */
vector epidisttree_event_prob(int j, data array[] int off, int i,
                             edt_dpars_decl) {
  int E = size(off);
  real p = epidisttree_dpar(j, i, edt_dpars_pack);
  vector[E] out = rep_vector(p, E);
  for (e in 1:E) {
    if (off[e] > 0) {
      out[e] = inv_logit(logit(p) + epidisttree_dpar(off[e], i, edt_dpars_pack));
    }
  }
  return out;
}

/**
  * Log-likelihood of a slice of rows
  *
  * The body of tree_lpmf(). Rows are sorted by stratum, and every
  * parameter is shared within a stratum, so each delay pmf, pair of delays,
  * table and normaliser is built once per stratum, and again only when it
  * changes. Pathways the closed form covers use epidisttree_closed_ll() and
  * the others epidisttree_ll().
  *
  * The distributional parameters, one vector over rows each, come first,
  * as brms passes them. They are read with epidisttree_dpar() and
  * epidisttree_delay_pmf_k() rather than packed into one array, which would
  * copy every one of them on each call.
  *
  * @param dates Recorded date of each event by row, relative to the row's
  *   earliest.
  * @param g,tobs,tref,win Pathway, observation time, and first day and
  *   number of days of the root window, by row.
  * @param ewin Number of days from `tref` a wrong date can fall on, by row.
  *   It is `win` unless the row is not censored.
  * @param stratum,w Stratum and number of individuals of each row.
  * @param active,parent,pdelay,order,depth Pathway tree structure.
  * @param reach Latest an event can fall after the root, by pathway, as in
  *   epidisttree_ll().
  * @param srange,spaths,spmf First and last row, pathways used and pmf of
  *   each delay, by stratum. The third column of `srange` is the stratum's
  *   root curve, a column of `lqs`.
  * @param D Largest maximum delay, the length of every pmf.
  * @param Dk Maximum delay of each delay. Each pmf is zero from it on.
  * @param NF Number of pathway and recorded pattern combinations.
  * @param entry Entry event, 0 for the root.
  * @param pairs,pair,closed Pairs of delays in sequence, the pair of each
  *   event with a leaf below it, and whether the closed form covers each
  *   pathway.
  * @param lags,tails,lagid,tailid Closed-form tables and their indices.
  * @param cfcol,root,basis,term_offset,far,late Row indices built in R,
  *   for each component of a possible pathway.
  * @param crow Each component's pathway, whether it is a possible pathway
  *   of its individual, its position in the index arrays (0 if not
  *   possible), and its far and late keys, as for far and late rows below.
  *   A component is one pathway of an individual, with the row whose
  *   parameters it takes.
  * @param cmp For each row, its first component and number of components,
  *   then for the row an individual is counted on, the first position of
  *   its components in unit and their number.
  * @param unit The components of each individual in turn. Without the
  *   pathway probabilities an individual is one component. With them it
  *   has one for every pathway: its possible pathways give its likelihood,
  *   weighted by their probabilities, and every pathway normalises it.
  * @param ppath_dp Index of each `ppath` parameter among the distributional
  *   parameters, for the pathways after the first.
  * @param mpat Pattern of each row, built in R: its number, 0 for none, and
  *   the first and last position of its messages in the stratum's store.
  *   Rows of a pattern share their messages below the root, so they are
  *   built once per stratum (epidisttree_closed_msgs() and
  *   epidisttree_grid_msgs()). Then for each child of the root, the number
  *   of its table, the position before it in the stratum's store of tables
  *   and its length, or 0 for no table. Patterns of the stratum with the
  *   same child share its table (epidisttree_kid_table()).
  * @param kids,below Children of the root and the leaf below each.
  * @param start First row of the slice.
  * @param primary_params As in epidisttree_delay_pmf_k().
  * @param lqs Log root curves over the root window, one column per curve,
  *   or a 1 by 1 matrix of 0 without a root curve.
  * @param root_prior The root prior, as in the group description.
  * @param perror_dp,pmiss_dp,pgrowth_dp Index of `perror`, `pmiss` and
  *   `pgrowth` among the distributional parameters, 0 without growth.
  * @param perror_off,pmiss_off Index of each event's offset to `perror`
  *   and `pmiss`, as in epidisttree_event_prob().
  * @param error_kind The error families, 1 for uniform, 2 for Laplace and
  *   3 for normal.
  * @param error_size_dp,error_theta_dp Index of each family's kernel
  *   parameter and mixing weight among the distributional parameters, 0
  *   for none.
  * @param error_reach Largest shift of an error kernel, 0 without one.
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
real tree_lpmf_impl(edt_dpars_decl, array[,] int dates,
                          array[] int g, array[] int tobs,
                          array[] int tref, array[] int win,
                          array[] int ewin,
                          array[] int stratum, data array[] real w,
                          array[,] int active, array[,] int parent,
                          array[,] int pdelay, array[,] int order,
                          array[] int depth, array[] int reach,
                          data array[,] int srange,
                          data array[,] int spaths, data array[,] int spmf,
                          data int D, data array[] int Dk, data int NF,
                          data int entry,
                          data array[,] int pairs, data array[,] int pair,
                          data array[] int closed, data array[,] int lags,
                          data array[,] int tails, data array[,] int lagid,
                          data array[,] int tailid, data array[,] int cfcol,
                          data array[,] int root, data array[,,] int basis,
                          data array[,,] int term_offset,
                          data array[,] int crow,
                          data array[,] int mpat,
                          data array[,] int kids, data array[,] int below,
                          data array[,] int cmp, data array[] int unit,
                          data array[] int ppath_dp,
                          int start, array[] real primary_params, matrix lqs,
                          data int root_prior, data int perror_dp,
                          data int pmiss_dp, data array[] int perror_off,
                          data array[] int pmiss_off, data int pgrowth_dp,
                          data array[] int error_kind,
                          data array[] int error_size_dp,
                          data array[] int error_theta_dp,
                          data int error_reach) {
  int N = size(g);
  int last = start + N - 1;
  int G = size(depth);
  int E = dims(active)[2];
  int K = dims(spmf)[2];
  int P = size(pairs);
  int NT = size(lags) + size(tails) + 1;
  // Nodes for the time within the day of an event shared by two or more
  // delays, none for the daily pmfs alone.
  int nq = rows(epidisttree_quad_nodes());
  // For each delay the kernels of epidisttree_quad_msgs(): into the nodes
  // from a day, then from each node into a day, and into the nodes.
  array[K, nq > 0 ? 1 + 2 * nq : 0] matrix[D, nq] kern
    = rep_array(rep_matrix(0, D, nq), K, nq > 0 ? 1 + 2 * nq : 0);
  int kern_step = 0;
  vector[nq] wroot = rep_vector(0, nq);
  // Children of the root that can have a table.
  int nt = (dims(mpat)[2] - 3) %/% 3;
  // Delays a slice never uses stay at zero.
  array[K] vector[D] pmf = rep_array(rep_vector(0, D), K);
  array[K] vector[D] cdf = pmf;
  array[P] vector[2 * D - 1] conv = rep_array(rep_vector(0, 2 * D - 1), P);
  array[P] vector[2 * D - 1] cconv = conv;
  array[NT] vector[max(4 * D - 3, 2 * K + 2 * P)] tab;
  // The pmf each delay holds, and the step at which each delay, pair and
  // table was last built, so each is built again only when it changes.
  array[K] int held = rep_array(0, K);
  array[K] int kstep = rep_array(0, K);
  array[P] int pstep = rep_array(0, P);
  array[NT - 1] int tstep = rep_array(0, NT - 1);
  int step = 0;
  array[G] real lnorm;
  array[E] int di;
  vector[E] pe;
  vector[E] pm;
  matrix[4, 3 * E] cf;
  // The error families: the uniform family's mixing weight, and the
  // weights of each kernel's shifts and its mixing weight.
  int NE = size(error_kind);
  int NK = 0;
  for (c in 1:NE) {
    NK += error_kind[c] > 1;
  }
  real pu;
  matrix[error_reach, NK] kwt;
  vector[NK] kth;
  // The stratum's kernel, and each delay's and pair's pmf smoothed by it,
  // for records the window and the observation time do not cut.
  vector[NK > 0 ? 2 * error_reach + 1 : 0] k0;
  array[K] vector[NK > 0 ? D + 2 * error_reach : 0] sk;
  array[P] vector[NK > 0 ? 2 * D - 1 + 2 * error_reach : 0] sk2;
  vector[0] nok0;
  real rho;
  real lwin;
  real tgt = 0;
  // The likelihood of roots after every recorded date, by pathway and
  // recorded pattern and by the number of days before the observation
  // time, and the step it was built at.
  array[NF] vector[max(reach)] ftail;
  array[NF] int fstep = rep_array(0, NF);
  // The terms of each child's message that pin no recorded date, by
  // pathway and recorded pattern, which near rows look up and the
  // likelihood of roots after every recorded date is built from.
  array[NF, E] vector[2 * D - 2] kfree;
  array[NF] int kfstep = rep_array(0, NF);
  array[0] vector[2 * D - 2] none;
  // The root message of grid rows whose every record is wrong, by pathway
  // and recorded pattern, and the step it was built at.
  array[NF] vector[max(reach) + 1] gtail;
  array[NF] int gstep = rep_array(0, NF);
  vector[0] nomsgs;
  // The root curve of the stratum being summed, its weights and their
  // running sums for the closed form, set again only when the curve
  // changes from one stratum to the next.
  int held_curve = 0;
  vector[rows(lqs)] lq;
  vector[rows(lqs)] wq;
  vector[rows(lqs) + 1] cw;
  // Each component's likelihood and its pathway's normalising constant, for
  // the components of the slice's rows.
  int u0 = cmp[start, 1];
  int nu = cmp[last, 1] + cmp[last, 2] - u0;
  vector[nu] lpc = rep_vector(0, nu);
  vector[nu] lnc = rep_vector(0, nu);
  // Rows are sorted by stratum, so each stratum's rows in this slice are a
  // block, and the slice holds only strata from its first row's to its
  // largest.
  for (s in stratum[1]:max(stratum)) {
    // Ternaries rather than max() and min(), which do not compile for the
    // slice bounds `reduce_sum` passes.
    int r = (srange[s, 1] > start ? srange[s, 1] : start) - start + 1;
    int r_hi = (srange[s, 2] < last ? srange[s, 2] : last) - start + 1;
    if (r > r_hi) {
      continue;
    }
    step += 1;
    int sc = root_prior == 2 ? srange[s, 3] : 1;
    if (sc != held_curve) {
      lq = col(lqs, sc);
      wq = exp(lq);
      cw = append_row(0, cumulative_sum(wq));
      held_curve = sc;
    }
    // The pathways of the stratum's components.
    array[G] int gused = spaths[s];
    array[K] int used = epidisttree_paths_delays(gused, active, pdelay, K);
    // Every parameter is shared within a stratum, so so is everything built
    // from them.
    pe = epidisttree_event_prob(perror_dp, perror_off, r, edt_dpars_pack);
    pm = epidisttree_event_prob(pmiss_dp, pmiss_off, r, edt_dpars_pack);
    if (root_prior == 1) {
      rho = epidisttree_dpar(pgrowth_dp, r, edt_dpars_pack);
      lwin = epidisttree_root_lnorm(rho, win[r]);
    } else {
      rho = 0;
      lwin = log(win[r]);
    }
    // A wrong date is uniform over the row's root window, or near the true
    // date, with mixing weights from a softmax with the first family as
    // reference.
    {
      vector[NE] eta;
      vector[NE] scale;
      for (c in 1:NE) {
        eta[c] = error_theta_dp[c] > 0
                   ? epidisttree_dpar(error_theta_dp[c], r, edt_dpars_pack)
                   : 0;
        scale[c] = error_size_dp[c] > 0
                     ? epidisttree_dpar(error_size_dp[c], r, edt_dpars_pack)
                     : 0;
      }
      pu = epidisttree_error_pu(eta, error_kind);
      kth = epidisttree_error_kth(eta, error_kind);
      kwt = epidisttree_error_kwt(error_kind, scale, error_reach);
    }
    cf = epidisttree_cf_kinds(pe, pu, pm, ewin[r], entry);
    // A root more than a kernel's reach after every record makes each record
    // a uniform error.
    int kws = pu < 1 ? error_reach : 0;
    profile("edt_pmf") {
      for (k in 1:K) {
        if (used[k] && spmf[s, k] != held[k]) {
          // Each delay is truncated at its own maximum.
          pmf[k][1:Dk[k]] = epidisttree_delay_pmf_k(
            k, r, edt_dpars_pack, Dk[k], primary_params
          );
          cdf[k] = cumulative_sum(pmf[k]);
          held[k] = spmf[s, k];
          kstep[k] = step;
        }
      }
    }
    profile("edt_pairs") {
      for (p in 1:P) {
        int k1 = pairs[p, 1];
        int k2 = pairs[p, 2];
        if (used[k1] && used[k2]
            && pstep[p] < max(kstep[k1], kstep[k2])) {
          // Each delay is convolved only up to its own maximum.
          array[2] vector[2 * D - 1] pc = epidisttree_pair_pmf(
            pmf[k1][1:Dk[k1]], pmf[k2][1:Dk[k2]], 2 * D - 1
          );
          conv[p] = pc[1];
          cconv[p] = pc[2];
          pstep[p] = step;
        }
      }
    }
    // Only a window of 4 kws + 1 days or more leaves a record's kernel uncut.
    int wide = 0;
    for (i in r:r_hi) {
      wide = wide || ewin[i] > 4 * kws;
    }
    if (kws > 0 && wide) {
      profile("edt_kernel") {
        k0 = epidisttree_kernel_k0(kwt, kth);
        for (k in 1:K) {
          if (used[k]) {
            sk[k] = epidisttree_smooth(k0, pmf[k]);
          }
        }
        for (p in 1:P) {
          if (used[pairs[p, 1]] && used[pairs[p, 2]]) {
            sk2[p] = epidisttree_smooth(k0, conv[p]);
          }
        }
      }
    }
    // A root curve sums over the root's days without the tables.
    if (root_prior != 2) {
      profile("edt_tables") {
        array[NT - 1] int todo = epidisttree_tables_todo(
          lags, tails, used, pairs, kstep, tstep
        );
        tab = epidisttree_tables(
          tab, todo, pmf, cdf, conv, cconv, lags, tails, rho, D, Dk, used,
          pairs
        );
        for (l in 1:(NT - 1)) {
          if (todo[l]) {
            tstep[l] = step;
          }
        }
      }
    }
    lnorm = rep_array(0, G);
    profile("edt_lnorm") {
      for (h in 1:G) {
        if (!gused[h]) {
          continue;
        }
        if (tobs[r] >= epidisttree_inf_time()) {
          lnorm[h] = epidisttree_inf_lnorm(pm, active[h]);
        } else {
          lnorm[h] = epidisttree_cond_lnorm(
            pmf, parent[h], pdelay[h], order[h], entry, reach[h], win[r],
            rho, root_prior, lq, pm, D
          );
        }
      }
    }
    // Each pattern's messages are stored once for the stratum, from the
    // positions built in R.
    int m_lo = 0;
    int m_hi = 0;
    int p_lo = 0;
    int p_hi = 0;
    // The same for the tables of the children of the root.
    int k_lo = 0;
    int k_hi = 0;
    int t_lo = 0;
    int t_hi = 0;
    for (i in r:r_hi) {
      int ri = start + i - 1;
      for (u in cmp[ri, 1]:(cmp[ri, 1] + cmp[ri, 2] - 1)) {
        int ci = crow[u, 3];
        if (ci > 0 && mpat[ci, 1] > 0) {
          for (q in 1:nt) {
            int tid = mpat[ci, 4 + 3 * (q - 1)];
            if (tid > 0) {
              int t0 = mpat[ci, 5 + 3 * (q - 1)];
              int t1 = t0 + mpat[ci, 6 + 3 * (q - 1)];
              if (t_lo == 0) {
                k_lo = t0;
                k_hi = t1;
                t_lo = tid;
                t_hi = tid;
              }
              k_lo = min(k_lo, t0);
              k_hi = max(k_hi, t1);
              t_lo = min(t_lo, tid);
              t_hi = max(t_hi, tid);
            }
          }
          if (p_lo == 0) {
            m_lo = mpat[ci, 2];
            m_hi = mpat[ci, 3];
            p_lo = mpat[ci, 1];
            p_hi = p_lo;
          }
          m_lo = min(m_lo, mpat[ci, 2]);
          m_hi = max(m_hi, mpat[ci, 3]);
          p_lo = min(p_lo, mpat[ci, 1]);
          p_hi = max(p_hi, mpat[ci, 1]);
        }
      }
    }
    vector[m_hi - m_lo] mstore;
    array[p_hi - p_lo + 1] int mbuilt = rep_array(0, p_hi - p_lo + 1);
    vector[k_hi - k_lo] kstore;
    array[t_hi - t_lo + 1] int kbuilt = rep_array(0, t_hi - t_lo + 1);
    profile("edt_rows") {
      for (i in r:r_hi) {
        int ri = start + i - 1;
        // Rows without components, such as the days of the root window a
        // smooth curve is built on, add nothing.
        if (cmp[ri, 2] == 0) {
          continue;
        }
        // Filled element by element: whole-array assignments allocate and
        // check sizes once per row.
        for (e in 1:E) {
          di[e] = dates[e, i];
        }
        // One message pass per possible pathway on this row.
        for (u in cmp[ri, 1]:(cmp[ri, 1] + cmp[ri, 2] - 1)) {
          int gc = crow[u, 1];
          int ci = crow[u, 3];
          lnc[u - u0 + 1] = lnorm[gc];
          if (!crow[u, 2]) {
            continue;
          }
          real lp;
          int scoped = nq > 0 && crow[u, 7] > 0;
          if (closed[gc] && !scoped) {
            // A far row sums its early roots with no observation time. A near
            // row sums its roots up to its latest record. Both look up the
            // later roots, which make every record wrong.
            int fk = crow[u, 4];
            int lk = crow[u, 5];
            int t_ev = fk > 0 ? epidisttree_inf_time() : tobs[i];
            int tcut = tobs[i];
            if (fk > 0) {
              tcut -= reach[gc];
            } else if (lk > 0) {
              tcut = min(root[ci, 2] + kws, tobs[i]);
            }
            int nk = 0;
            while (nk < E && kids[gc, nk + 1] > 0) {
              nk += 1;
            }
            if (lk > 0 && kfstep[lk] != step) {
              for (j in 1:nk) {
                int e = kids[gc, j];
                kfree[lk, j] = epidisttree_kid_free(
                  e, below[gc, e], gc, pair, pdelay, cfcol, ci, cf, cdf,
                  cconv, D
                );
              }
              kfstep[lk] = step;
            }
            real tail = 0;
            if (lk > 0 && tobs[i] > tcut) {
              if (fstep[lk] != step) {
                ftail[lk][1:reach[gc]] = epidisttree_late_tail_closed(
                  kfree[lk, 1:nk], cf[2, cfcol[ci, order[gc, 1]]],
                  reach[gc], win[i], rho, root_prior, lq, D
                );
                fstep[lk] = step;
              }
              tail = ftail[lk][tobs[i] - tcut];
            }
            int cached = fk == 0 && lk > 0;
            int mp = mpat[ci, 1];
            int moff = mpat[ci, 2] - m_lo;
            if (mp > 0 && !mbuilt[mp - p_lo + 1]
                && epidisttree_closed_window(
                  tref[i], win[i], tcut, root[ci, 1], root[ci, 2], reach[gc],
                  depth[gc], nk, root_prior, kws
                )) {
              // A kernel error's evidence is built once for the pattern.
              int kw = kws > 0
                         ? epidisttree_row_kw(cfcol, ci, E, cf, kwt, ewin[i])
                         : 0;
              int kwin = kws > 0 ? min(kws, ewin[i] - 1) : 0;
              matrix[kw, cols(kwt)] wk;
              array[E] vector[kw > 0 ? D + 2 * kw : 0] pks;
              array[E] vector[kw > 0 ? 2 * D - 1 + 2 * kw : 0] pks2;
              if (kw > 0) {
                wk = kwt[1:kw];
                array[2 * E] vector[2 * D - 1 + 2 * kw] kk
                  = epidisttree_closed_kernel(
                    gc, nk, kids, below, pair, pdelay, di, cfcol, ci, cf, pmf,
                    cdf, conv, D, tref[i], tref[i] + ewin[i] - 1, t_ev, kw, wk,
                    kth, wide ? k0 : nok0, sk, sk2
                  );
                for (e in 1:E) {
                  pks[e] = kk[e][1:(D + 2 * kw)];
                  pks2[e] = kk[E + e];
                }
              }
              array[2] int ks = epidisttree_kid_span(
                di, cfcol, ci, order[gc, 1]
              );
              if (ks[1] <= ks[2]) {
                ks = {ks[1] - kw, ks[2] + kw};
              }
              array[2, 2] int iv = epidisttree_msg_runs(
                ks[1], ks[2], t_ev, reach[gc], fk == 0, tcut
              );
              int sz = epidisttree_msgs_size(iv, root_prior);
              if (sz > mpat[ci, 3] - mpat[ci, 2]) {
                reject("epidisttree: too little room for a row's messages.");
              }
              // A child of the root reads its message from a table that every
              // pattern of the stratum with the same child shares.
              array[E, 3] int kt = rep_array(0, E, 3);
              for (q in 1:nt) {
                int tid = mpat[ci, 4 + 3 * (q - 1)];
                if (tid == 0) {
                  continue;
                }
                int e = kids[gc, q];
                int x = below[gc, e];
                array[2] int win_k = epidisttree_kid_window(
                  e, x, di, cfcol, ci,
                  Dk[pdelay[gc, e]] + (x > 0 ? Dk[pdelay[gc, x]] : 0), t_ev,
                  kwin
                );
                int len = mpat[ci, 6 + 3 * (q - 1)];
                if (win_k[2] != len) {
                  reject("epidisttree: a child's table has the wrong length.");
                }
                int at_k = mpat[ci, 5 + 3 * (q - 1)] - k_lo;
                if (!kbuilt[tid - t_lo + 1]) {
                  profile("edt_msgs") {
                    kstore[(at_k + 1):(at_k + len)] = epidisttree_kid_table(
                      q, win_k[1], len, gc, kids, below, pair, pdelay, di,
                      cfcol, ci, cf, pmf, cdf, conv, cconv, D, t_ev, pks, pks2,
                      kw
                    );
                  }
                  kbuilt[tid - t_lo + 1] = 1;
                }
                kt[q] = {at_k, len, win_k[1]};
              }
              profile("edt_msgs") {
                mstore[(moff + 1):(moff + sz)] = epidisttree_closed_msgs(
                  iv, gc, kids, below, pair, pdelay, di, cfcol, ci, cf, pmf,
                  cdf, conv, cconv, D, t_ev, cached ? kfree[lk] : none, rho,
                  root_prior, pks, pks2, kw, kstore, kt
                );
              }
              mbuilt[mp - p_lo + 1] = 1;
            }
            lp = epidisttree_closed_ll(
              di, gc, t_ev, tcut, tref[i], win[i], ewin[i], cfcol, root,
              basis,
              term_offset, ci, cf, pmf, cdf, conv, cconv, tab, rho, root_prior,
              lwin, lq, wq, cw, fk == 0, order, depth, reach, kids, below,
              pair,
              pdelay, lagid, tailid, tail, cached ? kfree[lk] : none, kwt, kth,
              kws > 0 && wide ? k0 : nok0, sk, sk2, D,
              mp > 0 ? mstore : nomsgs, moff
            );
          } else {
            int mp = mpat[ci, 1];
            if (scoped && kern_step != step) {
              profile("edt_nodes") {
                for (k in 1:K) {
                  if (!used[k]) {
                    continue;
                  }
                  kern[k, 1][1:Dk[k], :] = epidisttree_delay_kernel_k(
                    k, r, edt_dpars_pack, Dk[k], primary_params, -1,
                    epidisttree_quad_nodes()[:, 1],
                    epidisttree_quad_nodes()[:, 2], 1
                  );
                  for (j in 1:nq) {
                    kern[k, 1 + j][1:Dk[k], :]
                      = epidisttree_delay_kernel_k(
                        k, r, edt_dpars_pack, Dk[k], primary_params,
                        epidisttree_quad_nodes()[j, 1],
                        epidisttree_quad_nodes()[:, 1],
                        epidisttree_quad_nodes()[:, 2], 0
                      );
                    kern[k, 1 + nq + j][1:Dk[k], :]
                      = epidisttree_delay_kernel_k(
                        k, r, edt_dpars_pack, Dk[k], primary_params,
                        epidisttree_quad_nodes()[j, 1],
                        epidisttree_quad_nodes()[:, 1],
                        epidisttree_quad_nodes()[:, 2], 1
                      );
                  }
                }
              }
              // Only the root's time follows the growth prior.
              wroot = epidisttree_quad_nodes()[:, 2];
              if (root_prior == 1) {
                wroot = wroot .* exp(rho * epidisttree_quad_nodes()[:, 1]);
                wroot /= sum(wroot);
              }
              kern_step = step;
            }

            int moff = mpat[ci, 2] - m_lo;
            if (mp > 0 && !mbuilt[mp - p_lo + 1]) {
              int sz = epidisttree_grid_size(
                di, gc, tobs[i], active, order, depth, reach, 0
              );
              if (sz > mpat[ci, 3] - mpat[ci, 2]) {
                reject("epidisttree: too little room for a row's messages.");
              }
              profile("edt_msgs") {
                if (scoped) {
                  mstore[(moff + 1):(moff + sz)] = epidisttree_quad_msgs(
                    di, gc, tobs[i], pmf, cdf, kern, wroot, pe, pu, kwt, kth,
                    pm, active, parent, pdelay, order, depth, reach, D,
                    entry, tref[i], ewin[i]
                  );
                } else {
                  mstore[(moff + 1):(moff + sz)] = epidisttree_grid_msgs(
                    di, gc, tobs[i], pmf, cdf, pe, pu, kwt, kth, pm, active,
                    parent, pdelay, order, depth, reach, D, entry, tref[i],
                    ewin[i]
                  );
                }
              }
              mbuilt[mp - p_lo + 1] = 1;
            }
            // The root message when every record is wrong depends only on
            // the recorded pattern.
            int lk = crow[u, 5];
            int L = reach[gc] + 1;
            if (lk > 0 && gstep[lk] != step) {
              gtail[lk][1:L] = epidisttree_grid_tail(
                di, gc, pmf, pe, pu, pm, ewin[i], active, parent, pdelay,
                order, L, D, entry
              );
              gstep[lk] = step;
            }
            lp = epidisttree_grid_ll(
              di, gc, tobs[i], tref[i], win[i], ewin[i], pmf, cdf, pe, pu,
              kwt, kth,
              pm, rho,
              root_prior, lq, cw, active, parent, pdelay, order, depth, reach, D,
              entry,
              mp > 0 ? mstore
                     : (scoped ? epidisttree_quad_msgs(
                         di, gc, tobs[i], pmf, cdf, kern, wroot, pe, pu, kwt,
                         kth, pm, active, parent, pdelay, order, depth, reach,
                         D, entry, tref[i], ewin[i]
                       ) : nomsgs),
              mp > 0 ? moff : 0,
              lk > 0 ? gtail[lk][1:L] : nomsgs
            );
          }
          lpc[u - u0 + 1] = lp;
        }
      }
    }
  }
  // Each individual is its possible pathways' likelihoods weighted by
  // their probabilities, normalised by the probability of being in the
  // line list averaged over every pathway. Without pathway probabilities
  // it is its own pathway's likelihood over its normalising constant.
  for (i in 1:N) {
    int ri = start + i - 1;
    int n_u = cmp[ri, 4];
    if (n_u == 0) {
      continue;
    }
    if (!edt_mix_id) {
      int u = unit[cmp[ri, 3]] - u0 + 1;
      tgt += w[i] * (lpc[u] - lnc[u]);
      continue;
    }
    vector[G] eta = rep_vector(0, G);
    for (h in 2:G) {
      eta[h] = epidisttree_dpar(ppath_dp[h - 1], i, edt_dpars_pack);
    }
    array[n_u] int path;
    array[n_u] int possible;
    vector[n_u] lc;
    vector[n_u] nc;
    for (j in 1:n_u) {
      int u = unit[cmp[ri, 3] + j - 1];
      path[j] = crow[u, 1];
      possible[j] = crow[u, 2];
      lc[j] = lpc[u - u0 + 1];
      nc[j] = lnc[u - u0 + 1];
    }
    tgt += w[i] * epidisttree_path_mix(log_softmax(eta), path, possible, lc, nc);
  }
  return tgt;
}

/**
  * Log-likelihood of a slice of rows, as brms calls it
  *
  * Packs the recorded dates brms passes, one argument per event, and calls
  * tree_lpmf_impl().
  *
  * @param y Number of recorded dates of each row.
  * @param strata Each stratum's `srange`, `spaths` and `spmf` of
  *   tree_lpmf_impl() side by side.
  * @param crow Each row's `far` and `late` keys.
  * @param kb Each pathway's `kids`, then its `below`.
  * @param entry_reach The `entry` and `error_reach` of
  *   tree_lpmf_impl().
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
real tree_lpmf(array[] int y, edt_dpars_decl,
                     array[] int g, array[] int tobs, array[] int tref,
                     array[] int win, array[] int ewin, edt_dates_decl,
                     array[] int stratum, data array[] real w,
                     data array[,,] int tree,
                     array[] int depth, array[] int reach,
                     data array[,] int strata,
                     data int D, data array[] int Dk, data int NF,
                     data array[] int entry_reach,
                     data array[,] int pairs, data array[,] int pair,
                     data array[] int closed, data array[,] int lags,
                     data array[,] int tails, data array[,] int lagid,
                     data array[,] int tailid, data array[,] int cix,
                     data array[,,] int basis, data array[,] int crow,
                     data array[,,] int kb, data array[,] int cmp,
                     int start,
                     array[] real primary_paramsedt_lq_decl) {
  // The columns of `cix` that hold the tables of the children of the root.
  int nm = dims(cix)[2] - 5 - dims(tree)[3];
  return tree_lpmf_impl(
    edt_dpars_pack, {edt_dates_pack}, g, tobs, tref, win, ewin, stratum, w,
    tree[:, 1], tree[:, 2], tree[:, 3], tree[:, 4], depth, reach,
    strata[:, 1:3],
    strata[:, 4:(3 + size(depth))],
    strata[:, (4 + size(depth)):(3 + size(depth) + size(Dk))], D,
    Dk, NF,
    entry_reach[1], pairs, pair, closed, lags, tails, lagid, tailid,
    cix[:, (6 + nm):(5 + nm + dims(tree)[3])], cix[:, (4 + nm):(5 + nm)],
    basis[:, 1:2],
    basis[:, 3:4], crow, cix[:, 1:(3 + nm)], kb[:, 1], kb[:, 2], cmp,
    crow[:, 6],
    edt_ppath_dp,
    start,
    primary_params,
    edt_lq_pass, edt_root_prior_id, edt_perror_dp, edt_pmiss_dp,
    {edt_perror_off}, {edt_pmiss_off}, edt_pgrowth_dp, {edt_error_kind},
    {edt_error_size_dp}, {edt_error_theta_dp}, entry_reach[2]
  );
}
