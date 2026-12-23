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
  * The kernels each delay can need
  *
  * A kernel into the nodes of a delay's child is for a child with children
  * of its own, and one out of the nodes of its parent is for a parent that
  * has a parent or two children.
  *
  * @param parent,pdelay Parent and delay of each event, by pathway.
  * @param K Number of delays.
  * @return A row for kernels into the nodes and one for kernels out of
  *   them, with 1 for each delay that needs one.
  * @ingroup epidisttree
  */
array[,] int epidisttree_kernel_needs(array[,] int parent,
                                      array[,] int pdelay, int K) {
  int G = size(parent);
  int E = dims(parent)[2];
  array[2, K] int need = rep_array(0, 2, K);
  for (h in 1:G) {
    for (v in 1:E) {
      int p = parent[h, v];
      int d = pdelay[h, v];
      if (p == 0 || d == 0) {
        continue;
      }
      int n_children = 0;
      int n_sibs = 0;
      for (x in 1:E) {
        if (pdelay[h, x] > 0) {
          n_children += parent[h, x] == v;
          n_sibs += parent[h, x] == p;
        }
      }
      need[1, d] = need[1, d] || n_children > 0;
      need[2, d] = need[2, d] || parent[h, p] > 0 || n_sibs >= 2;
    }
  }
  return need;
}

/**
  * The softmax logits and kernel parameter of each error family
  *
  * @param i Row.
  * @param error_theta_dp,error_size_dp Index of each family's mixing
  *   weight and kernel parameter among the distributional parameters, 0
  *   for none.
  * @return A column of logits and one of kernel parameters, one row for
  *   each family.
  * @ingroup epidisttree
  */
matrix epidisttree_error_params(int i, edt_dpars_decl,
                                data array[] int error_theta_dp,
                                data array[] int error_size_dp) {
  int NE = size(error_theta_dp);
  matrix[NE, 2] out;
  for (c in 1:NE) {
    out[c, 1] = error_theta_dp[c] > 0
                  ? epidisttree_dpar(error_theta_dp[c], i, edt_dpars_pack)
                  : 0;
    out[c, 2] = error_size_dp[c] > 0
                  ? epidisttree_dpar(error_size_dp[c], i, edt_dpars_pack)
                  : 0;
  }
  return out;
}

/**
  * The normalising constant of each pathway in a stratum
  *
  * @param gused Whether each pathway is in the stratum.
  * @param tobs,win Observation time and root window of the stratum's first
  *   row.
  * @param pmf Pmf of each delay.
  * @param parent,pdelay,order,active,reach The tree of each pathway.
  * @param entry,rho,root_prior,lq,pm,D As in epidisttree_cond_lnorm().
  * @return The log normalising constant of each pathway, 0 for one that is
  *   not in the stratum.
  * @ingroup epidisttree
  */
array[] real epidisttree_stratum_lnorm(
  array[] int gused, int tobs, int win, array[] vector pmf,
  array[,] int parent, array[,] int pdelay, array[,] int order,
  array[,] int active, array[] int reach, int entry, real rho,
  int root_prior, vector lq, vector pm, int D
) {
  int G = size(gused);
  array[G] real lnorm = rep_array(0, G);
  for (h in 1:G) {
    if (!gused[h]) {
      continue;
    }
    if (tobs >= epidisttree_inf_time()) {
      lnorm[h] = epidisttree_inf_lnorm(pm, active[h]);
    } else {
      lnorm[h] = epidisttree_cond_lnorm(
        pmf, parent[h], pdelay[h], order[h], entry, reach[h], win, rho,
        root_prior, lq, pm, D
      );
    }
  }
  return lnorm;
}

/**
  * Where a stratum's messages and tables sit in the stores
  *
  * @param r,r_hi First and last row of the stratum in the slice.
  * @param start First row of the slice.
  * @param cmp,crow,mpat As in tree_lpmf_impl().
  * @param nt Children of the root that can have a table.
  * @return The first and last position of the stratum's messages, then of
  *   its patterns, of its tables and of their numbers, 0 for none.
  * @ingroup epidisttree
  */
array[] int epidisttree_store_span(int r, int r_hi, int start,
                                   array[,] int cmp, array[,] int crow,
                                   array[,] int mpat, int nt) {
  int m_lo = 0;
  int m_hi = 0;
  int p_lo = 0;
  int p_hi = 0;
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
  return {m_lo, m_hi, p_lo, p_hi, k_lo, k_hi, t_lo, t_hi};
}

/**
  * Each row's likelihood from its possible pathways'
  *
  * Each individual is its possible pathways' likelihoods weighted by their
  * probabilities, normalised by the probability of being in the line list
  * averaged over every pathway. Without pathway probabilities it is its
  * own pathway's likelihood over its normalising constant.
  *
  * @param start First row of the slice.
  * @param cmp,crow,unit,w,ppath_dp As in tree_lpmf_impl().
  * @param lpc,lnc Each component's likelihood and normalising constant.
  * @param G Number of pathways.
  * @param u0 The component before the slice's first.
  * @return The log-likelihood of each row, times its number of
  *   individuals.
  * @ingroup epidisttree
  */
vector epidisttree_row_mix(edt_dpars_decl, int start, array[,] int cmp,
                           array[,] int crow, array[] int unit,
                           array[] real w, vector lpc, vector lnc,
                           array[] int ppath_dp, int G, int u0) {
  int N = size(w);
  vector[N] tgt = rep_vector(0, N);
  for (i in 1:N) {
    int ri = start + i - 1;
    int n_u = cmp[ri, 4];
    // A row that counts no one adds nothing, also when its record is
    // impossible under the parameters.
    if (n_u == 0 || w[i] == 0) {
      continue;
    }
    if (!edt_mix_id) {
      int u = unit[cmp[ri, 3]] - u0 + 1;
      tgt[i] = w[i] * (lpc[u] - lnc[u]);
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
    tgt[i] = w[i] * epidisttree_path_mix(
      log_softmax(eta), path, possible, lc, nc
    );
  }
  return tgt;
}

/**
  * Log-likelihood of a slice of rows
  *
  * The body of tree_lpmf(). Rows are sorted by stratum, and every
  * parameter is shared within a stratum, so each delay pmf, pair of delays,
  * table and normaliser is built once per stratum, and again only when it
  * changes. Pathways the closed form covers use epidisttree_closed_ll() and
  * the others epidisttree_grid_ll().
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
  * @param tcens Last contact time by row, as in epidisttree_grid_ll().
  * @param ewin Number of days from `tref` a wrong date can fall on, by row.
  *   It is `win` unless the row is not censored.
  * @param uppers Last day of each recorded date, one row for each row of
  *   the data and one column for each event, as `dates`. It holds every
  *   row, so row `start + i - 1` is the slice's row `i`.
  * @param stratum,w Stratum and number of individuals of each row.
  * @param active,parent,pdelay,order,depth Pathway tree structure.
  * @param reach Latest an event can fall after the root, by pathway, as in
  *   epidisttree_grid_ll().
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
  * @param cfcol,root,basis,term_offset Row indices built in R,
  *   for each component of a possible pathway.
  * @param crow Each component's pathway, whether it is a possible pathway of
  *   its individual, its position in the index arrays (0 if not possible), its
  *   `all_occurred_key` and `all_wrong_key` from .edt_data_index(), a column
  *   passed as `unit`, and whether it is a within-day row. A component is one
  *   pathway of an individual, with the row whose parameters it takes.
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
  *   same child share its table (epidisttree_root_child_table()).
  * @param root_children,below Children of the root and the leaf below each.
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
  * @return The log-likelihood of each row of the slice, times its number
  *   of individuals, and 0 for a row with none.
  * @ingroup epidisttree
  */
vector tree_lpmf_impl(edt_dpars_decl, array[,] int dates,
                          array[] int g, array[] int tobs,
                          array[] int tcens, array[] int tref,
                          array[] int win,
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
                          data array[,] int root_children,
                          data array[,] int below,
                          data array[,] int cmp, data array[,] int uppers,
                          data array[] int unit,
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
  // The kernels each delay can need, into and out of the nodes.
  array[2, K] int kern_need = epidisttree_kernel_needs(parent, pdelay, K);
  array[K] int kern_into = kern_need[1];
  array[K] int kern_from = kern_need[2];
  int kern_step = 0;
  // The pmf each delay's kernels were built for, so a stratum that shares a
  // delay's parameters with the one before keeps its kernels.
  array[K] int kern_held = rep_array(0, K);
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
  // The message tables of rows with a last contact (see
  // epidisttree_cens_tab()), by pathway, child and recorded pattern, or by
  // pair of delays, recorded leaf and the days from the last contact to the
  // observation time, and the step each was built at. Every evaluation
  // allocates them, so they hold only the numbers of days the rows have.
  array[D] int cslot = epidisttree_cens_slots(tobs, tcens, D);
  int nslot = max(cslot);
  int G0 = nslot > 0 ? G : 0;
  array[G0, E, 4] matrix[2 * D, 2] ctab0;
  array[G0, E, 4] int cbuilt0 = rep_array(0, G0, E, 4);
  array[P, 8, nslot] matrix[2 * D, 2] ctabd;
  array[P, 8, nslot] int cbuiltd = rep_array(0, P, 8, nslot);
  int step = 0;
  array[G] real lnorm;
  array[E] int di;
  array[E] int ui;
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
  // Only a component with an `all_wrong_key` uses the tables below, so a slice
  // without one leaves them empty.
  int NL = 0;
  for (u in cmp[start, 1]:(cmp[last, 1] + cmp[last, 2] - 1)) {
    if (crow[u, 5] > 0) {
      NL = NF;
      break;
    }
  }
  // The likelihood of roots after every recorded date, by pathway and
  // recorded pattern and by the number of days before the observation
  // time, and the step it was built at.
  array[NL] vector[max(reach)] ftail;
  array[NL] int fstep = rep_array(0, NL);
  // The terms of each child's message that are not at a record, by pathway and
  // recorded pattern. The likelihood of roots after every recorded date is
  // built from them.
  array[NL, E] vector[2 * D - 2] kfree;
  array[NL] int kfstep = rep_array(0, NL);
  array[0] vector[2 * D - 2] none;
  // The root message of grid rows whose every record is wrong, by pathway
  // and recorded pattern, and the step it was built at.
  array[NL] vector[max(reach) + 1] gtail;
  array[NL] int gstep = rep_array(0, NL);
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
      matrix[NE, 2] ep = epidisttree_error_params(
        r, edt_dpars_pack, error_theta_dp, error_size_dp
      );
      pu = epidisttree_error_pu(ep[, 1], error_kind);
      kth = epidisttree_error_kth(ep[, 1], error_kind);
      kwt = epidisttree_error_kwt(error_kind, ep[, 2], error_reach);
    }
    cf = epidisttree_cf_kinds(pe, pu, pm, ewin[r], entry);
    // A root more than a kernel's reach after every record makes each record
    // a uniform error.
    int max_shift = pu < 1 ? error_reach : 0;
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
    // Only a window of `4 * max_shift + 1` days or more leaves a record's
    // kernel uncut.
    int wide = 0;
    for (i in r:r_hi) {
      wide = wide || ewin[i] > 4 * max_shift;
    }
    if (max_shift > 0 && wide) {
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
    profile("edt_lnorm") {
      lnorm = epidisttree_stratum_lnorm(
        gused, tobs[r], win[r], pmf, parent, pdelay, order, active, reach,
        entry, rho, root_prior, lq, pm, D
      );
    }
    // Each pattern's messages are stored once for the stratum, from the
    // positions built in R, and the tables of the children of the root
    // likewise.
    array[8] int span = epidisttree_store_span(
      r, r_hi, start, cmp, crow, mpat, nt
    );
    int m_lo = span[1];
    int m_hi = span[2];
    int p_lo = span[3];
    int p_hi = span[4];
    int k_lo = span[5];
    int k_hi = span[6];
    int t_lo = span[7];
    int t_hi = span[8];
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
        // Whether any date is known only to a range of days.
        int ranged = 0;
        for (e in 1:E) {
          di[e] = dates[e, i];
          ui[e] = uppers[ri, e];
          ranged = ranged || ui[e] > di[e];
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
          int within_day = nq > 0 && crow[u, 7] > 0;
          int rt = order[gc, 1];
          int cl = closed[gc] && !within_day;
          // Stored messages can be shared by rows whose patterns hold every
          // range they depend on. The closed form's depend on the ranges
          // below the root, which are in its pattern, and not on the root's.
          // A row that uses the grid and has a range, or that is censored
          // before its observation time, has every root summed and builds its
          // own.
          int cens = tcens[i] < tobs[i]
                     || (ranged && !cl
                         && epidisttree_range_days(di, ui, cfcol, ci, 0) > 0);
          // The longest range the closed form's messages hold.
          int extra = ranged && cl
                        ? epidisttree_range_days(di, ui, cfcol, ci, rt)
                        : 0;
          if (cl && !cens) {
            // A row whose events have all occurred sums its early roots with no
            // observation time. A pending row sums its roots up to its latest
            // record. Both look up the later roots, which make every record
            // wrong.
            int all_occurred_key = crow[u, 4];
            int all_wrong_key = crow[u, 5];
            int t_ev = all_occurred_key > 0 ? epidisttree_inf_time() : tobs[i];
            int tcut = tobs[i];
            if (all_occurred_key > 0) {
              tcut -= reach[gc];
            } else if (all_wrong_key > 0) {
              tcut = min(root[ci, 2] + max_shift, tobs[i]);
            }
            int nk = 0;
            while (nk < E && root_children[gc, nk + 1] > 0) {
              nk += 1;
            }
            if (all_wrong_key > 0 && kfstep[all_wrong_key] != step) {
              for (j in 1:nk) {
                int e = root_children[gc, j];
                kfree[all_wrong_key, j] = epidisttree_root_child_free(
                  e, below[gc, e], gc, pair, pdelay, cfcol, ci, cf, cdf,
                  cconv, D
                );
              }
              kfstep[all_wrong_key] = step;
            }
            real tail = 0;
            if (all_wrong_key > 0 && tobs[i] > tcut) {
              if (fstep[all_wrong_key] != step) {
                ftail[all_wrong_key][1:reach[gc]]
                  = epidisttree_all_wrong_tail_closed(
                  kfree[all_wrong_key, 1:nk], cf[2, cfcol[ci, order[gc, 1]]],
                  reach[gc], win[i], rho, root_prior, lq
                );
                fstep[all_wrong_key] = step;
              }
              tail = ftail[all_wrong_key][tobs[i] - tcut];
            }
            int cached = all_occurred_key == 0 && all_wrong_key > 0;
            int mp = mpat[ci, 1];
            int moff = mpat[ci, 2] - m_lo;
            if (mp > 0 && !mbuilt[mp - p_lo + 1]
                && epidisttree_closed_window(
                  tref[i], win[i], tcut, root[ci, 1], root[ci, 2], reach[gc],
                  depth[gc], nk, root_prior, max_shift,
                  extra > 0 || ui[rt] > di[rt]
                )) {
              // The evidence near the pattern's records is built once for it.
              int row_max_shift = max_shift > 0
                                    ? epidisttree_row_max_shift(
                                      cfcol, ci, E, cf, kwt, ewin[i]
                                    )
                                    : 0;
              int window_max_shift = max_shift > 0
                                       ? min(max_shift, ewin[i] - 1)
                                       : 0;
              matrix[row_max_shift, cols(kwt)] wk;
              int near_rec = row_max_shift > 0 || extra > 0;
              int n_near = near_rec ? 2 * D - 1 + extra + 2 * row_max_shift : 0;
              array[E] vector[n_near] pks;
              array[E] vector[n_near] pks2;
              if (row_max_shift > 0) {
                wk = kwt[1:row_max_shift];
              }
              if (near_rec) {
                array[2 * E] vector[n_near] kk
                  = epidisttree_closed_near(
                    gc, nk, root_children, below, pair, pdelay, di, ui, cfcol,
                    ci, cf, pmf, cdf, conv, D, tref[i], tref[i] + ewin[i] - 1,
                    t_ev, row_max_shift, extra, wk, kth, wide ? k0 : nok0, sk,
                    sk2
                  );
                for (e in 1:E) {
                  pks[e] = kk[e];
                  pks2[e] = kk[E + e];
                }
              }
              array[2] int ks = epidisttree_below_root_span(
                di, ui, cfcol, ci, order[gc, 1]
              );
              if (ks[1] <= ks[2]) {
                ks = {ks[1] - row_max_shift, ks[2] + row_max_shift};
              }
              array[2, 2] int iv = epidisttree_msg_runs(
                ks[1], ks[2], t_ev, reach[gc], all_occurred_key == 0, tcut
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
                int e = root_children[gc, q];
                int x = below[gc, e];
                array[2] int win_k = epidisttree_root_child_window(
                  e, x, di, ui, cfcol, ci,
                  Dk[pdelay[gc, e]] + (x > 0 ? Dk[pdelay[gc, x]] : 0), t_ev,
                  window_max_shift
                );
                int len = mpat[ci, 6 + 3 * (q - 1)];
                if (win_k[2] != len) {
                  reject("epidisttree: a child's table has the wrong length.");
                }
                int at_k = mpat[ci, 5 + 3 * (q - 1)] - k_lo;
                if (!kbuilt[tid - t_lo + 1]) {
                  profile("edt_msgs") {
                    kstore[(at_k + 1):(at_k + len)]
                      = epidisttree_root_child_table(
                      q, win_k[1], len, gc, root_children, below, pair, pdelay,
                      di, ui, cfcol, ci, cf, pmf, cdf, conv, cconv, D, t_ev,
                      pks, pks2, row_max_shift
                    );
                  }
                  kbuilt[tid - t_lo + 1] = 1;
                }
                kt[q] = {at_k, len, win_k[1]};
              }
              profile("edt_msgs") {
                mstore[(moff + 1):(moff + sz)] = epidisttree_closed_msgs(
                  iv, gc, root_children, below, pair, pdelay, di, ui, cfcol, ci,
                  cf, pmf, cdf, conv, cconv, D, t_ev,
                  cached ? kfree[all_wrong_key] : none, rho, root_prior, pks,
                  pks2, row_max_shift, kstore, kt
                );
              }
              mbuilt[mp - p_lo + 1] = 1;
            }
            lp = epidisttree_closed_ll(
              di, ui, extra, gc, t_ev, tcut, tref[i], win[i], ewin[i], cfcol,
              root, basis, term_offset, ci, cf, pmf, cdf, conv, cconv, tab, rho,
              root_prior, lwin, lq, wq, cw, all_occurred_key == 0, order, depth,
              reach, root_children, below, pair, pdelay, lagid, tailid, tail,
              cached ? kfree[all_wrong_key] : none, kwt, kth,
              max_shift > 0 && wide ? k0 : nok0, sk, sk2, D,
              mp > 0 ? mstore : nomsgs, moff
            );
          } else if (cl && cens && !ranged && max_shift == 0
                     && root[ci, 2] <= tcens[i]) {
            // A last contact before the observation time keeps the closed
            // form when no recorded date is after it. A row with a range
            // takes the grid.
            int dcap = min(tobs[i] - tcens[i], D - 1);
            int slot = cslot[dcap + 1];
            // A wrong date of an event other than the entry event falls on
            // a day up to the last contact, so the row has its own
            // coefficients.
            matrix[4, 3 * E] cfr = epidisttree_cf_cens(
              pe, pu, pm, ewin[i], entry, order[gc, 1], tref[i], tobs[i],
              tcens[i]
            );
            for (j in 1:E) {
              int e = root_children[gc, j];
              if (e == 0) {
                break;
              }
              int x = below[gc, e];
              int pj = pair[gc, e];
              array[4] int ck = epidisttree_cens_key(
                gc, j, e, x, pj, cfcol, ci, E, slot, entry
              );
              if (ck[1] && cbuiltd[ck[2], ck[3], ck[4]] != step) {
                ctabd[ck[2], ck[3], ck[4]] = epidisttree_cens_tab(
                  e, x, gc, pj, pdelay, cfcol, ci, cf, pmf, cdf, cconv,
                  dcap, entry, D
                );
                cbuiltd[ck[2], ck[3], ck[4]] = step;
              } else if (!ck[1] && cbuilt0[ck[2], ck[3], ck[4]] != step) {
                ctab0[ck[2], ck[3], ck[4]] = epidisttree_cens_tab(
                  e, x, gc, pj, pdelay, cfcol, ci, cf, pmf, cdf, cconv,
                  dcap, entry, D
                );
                cbuilt0[ck[2], ck[3], ck[4]] = step;
              }
            }
            profile("edt_cens") {
              lp = epidisttree_cens_ll(
                di, gc, tobs[i], tcens[i], tref[i], win[i], cfcol, ci, cfr,
                pmf, cdf, conv, ctab0, ctabd, slot, rho, root_prior, lwin,
                lq, wq, order, root_children, below, pair, pdelay, entry, D
              );
            }
          } else {
            int mp = cens ? 0 : mpat[ci, 1];
            if (within_day && kern_step != step) {
              profile("edt_nodes") {
                for (k in 1:K) {
                  if (!used[k] || spmf[s, k] == kern_held[k]) {
                    continue;
                  }
                  kern_held[k] = spmf[s, k];
                  if (kern_into[k]) {
                    kern[k, 1][1:Dk[k], :] = epidisttree_delay_kernel_k(
                      k, r, edt_dpars_pack, Dk[k], primary_params, -1,
                      epidisttree_quad_nodes()[:, 1],
                      epidisttree_quad_nodes()[:, 2], 1
                    );
                  }
                  if (!kern_from[k]) {
                    continue;
                  }
                  for (j in 1:nq) {
                    kern[k, 1 + j][1:Dk[k], :]
                      = epidisttree_delay_kernel_k(
                        k, r, edt_dpars_pack, Dk[k], primary_params,
                        epidisttree_quad_nodes()[j, 1],
                        epidisttree_quad_nodes()[:, 1],
                        epidisttree_quad_nodes()[:, 2], 0
                      );
                    if (kern_into[k]) {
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
            // Local errors on the grid, as epidisttree_grid_msgs() finds them.
            int grid_max_shift = max_shift > 0
                                   ? epidisttree_error_max_shift(
                                     pe, pu, kwt, ewin[i]
                                   )
                                   : 0;
            if (mp > 0 && !mbuilt[mp - p_lo + 1]) {
              int sz = epidisttree_grid_size(
                di, gc, tobs[i], active, order, depth, reach, grid_max_shift
              );
              if (sz > mpat[ci, 3] - mpat[ci, 2]) {
                reject("epidisttree: too little room for a row's messages.");
              }
              // Patterns with a child of the root table share it, as the
              // closed form does. A root at its nodes has a column of the
              // table for each node.
              array[E, 3] int gkt = rep_array(0, E, 3);
              // A row whose events have all occurred sees no observation time.
              int t_g = crow[u, 4] > 0 ? epidisttree_inf_time() : tobs[i];
              array[E] int gobs = epidisttree_recorded(di, active[gc]);
              int ncol = 1;
              if (within_day) {
                array[E] int gsc = epidisttree_within_day(
                  gobs, active[gc], parent[gc], order[gc]
                );
                if (gsc[order[gc, 1]]) {
                  ncol = nq;
                }
              }
              for (q in 1:nt) {
                int tid = mpat[ci, 4 + 3 * (q - 1)];
                if (tid == 0) {
                  continue;
                }
                int e = root_children[gc, q];
                array[3] int win_k = epidisttree_subtree_window(
                  e, gc, di, gobs, parent, pdelay, order, Dk, t_g,
                  max_shift > 0 ? min(max_shift, ewin[i] - 1) : 0
                );
                int len = mpat[ci, 6 + 3 * (q - 1)];
                if (win_k[2] * ncol != len) {
                  reject(
                    "epidisttree: a subtree's table has the wrong length."
                  );
                }
                int at_k = mpat[ci, 5 + 3 * (q - 1)] - k_lo;
                if (!kbuilt[tid - t_lo + 1]) {
                  profile("edt_msgs") {
                    if (within_day) {
                      kstore[(at_k + 1):(at_k + len)]
                        = epidisttree_quad_root_child_table(
                          e, win_k[1], win_k[2], win_k[3], gc, di, t_g, pmf,
                          cdf, kern, pe, pu, pm, active, parent, pdelay,
                          order, D, entry, ewin[i], kwt, kth, grid_max_shift,
                          tref[i]
                        );
                    } else {
                      kstore[(at_k + 1):(at_k + len)]
                        = epidisttree_grid_root_child_table(
                          e, win_k[1], len, win_k[3], gc, di, t_g, pmf, cdf,
                          pe, pu, pm, active, parent, pdelay, order, D,
                          entry, ewin[i], kwt, kth, grid_max_shift, tref[i]
                        );
                    }
                  }
                  kbuilt[tid - t_lo + 1] = 1;
                }
                gkt[q] = {at_k, win_k[2], win_k[1]};
              }
              profile("edt_msgs") {
                if (within_day) {
                  mstore[(moff + 1):(moff + sz)] = epidisttree_quad_msgs_shared(
                    di, gc, tobs[i], active, parent, order, depth, reach,
                    wroot, grid_max_shift, kstore, gkt
                  );
                } else {
                  mstore[(moff + 1):(moff + sz)] = epidisttree_grid_msgs_shared(
                    di, gc, tobs[i], active, order, depth, reach, kstore, gkt,
                    grid_max_shift
                  );
                }
              }
              mbuilt[mp - p_lo + 1] = 1;
            }
            // The root message when every record is wrong depends only on
            // the recorded pattern.
            int all_wrong_key = cens ? 0 : crow[u, 5];
            int L = reach[gc] + 1;
            if (all_wrong_key > 0 && gstep[all_wrong_key] != step) {
              gtail[all_wrong_key][1:L] = within_day
                ? epidisttree_quad_tail(
                  di, gc, pmf, kern, wroot, pe, pu, pm, ewin[i], active,
                  parent, pdelay, order, L, D, entry
                )
                : epidisttree_grid_tail(
                  di, gc, pmf, pe, pu, pm, ewin[i], active, parent, pdelay,
                  order, L, D, entry
                );
              gstep[all_wrong_key] = step;
            }
            // A row on the full grid has no roots off it, so it needs no
            // root message for them.
            int own_tail = all_wrong_key == 0 && within_day
                           && !epidisttree_full_row(
                             tcens[i], tobs[i], di, ui,
                             epidisttree_recorded(di, active[gc])
                           );
            lp = epidisttree_grid_ll(
              di, ui, gc, tobs[i], tref[i], win[i], ewin[i], pmf, cdf, pe, pu,
              kwt, kth, pm, rho, root_prior, lq, cw, active, parent, pdelay,
              order, depth, reach, D, entry,
              mp > 0 ? mstore
                     : (within_day ? epidisttree_quad_msgs(
                         di, ui, gc, tobs[i], pmf, cdf, kern, wroot, pe, pu,
                         kwt, kth, pm, active, parent, pdelay, order, depth,
                         reach, D, entry, tref[i], ewin[i], tcens[i]
                       ) : nomsgs),
              mp > 0 ? moff : 0,
              all_wrong_key > 0 ? gtail[all_wrong_key][1:L]
                     : (own_tail ? epidisttree_quad_tail(
                         di, gc, pmf, kern, wroot, pe, pu, pm, ewin[i], active,
                         parent, pdelay, order, L, D, entry
                       ) : nomsgs),
              tcens[i]
            );
          }
          lpc[u - u0 + 1] = lp;
        }
      }
    }
  }
  return epidisttree_row_mix(
    edt_dpars_pack, start, cmp, crow, unit, w, lpc, lnc, ppath_dp, G, u0
  );
}

/**
  * Log-likelihood of each row of a slice, as tree_lpmf() calls it
  *
  * The same arguments as tree_lpmf(), whose value is the sum of this one.
  * It is called on its own for the log-likelihood of each row (see
  * .edt_stan_log_lik()).
  *
  * Packs the recorded dates brms passes, one argument per event, and calls
  * tree_lpmf_impl().
  *
  * @param y Number of recorded dates of each row.
  * @param tree Each pathway's `active`, `parent`, `pdelay` and `order`.
  * @param strata Each stratum's `srange`, `spaths` and `spmf` of
  *   tree_lpmf_impl() side by side.
  * @param cix Each component's `mpat` with the tables of its children of
  *   the root, its `root` range, and its `cfcol`, side by side.
  * @param basis The closed form's `basis`, then its `term_offset`.
  * @param crow Each component's pathway, whether it is possible, its closed
  *   form index, its `all_occurred_key` and `all_wrong_key`, its position in
  *   `unit` and whether it is a within-day row.
  * @param kb Each pathway's `root_children`, then its `below`.
  * @param entry_reach The `entry` and `error_reach` of
  *   tree_lpmf_impl(). Arguments not listed are as there.
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
vector tree_rows(array[] int y, edt_dpars_decl,
                     array[] int g, array[] int tobs, array[] int tcens,
                     array[] int tref, array[] int win, array[] int ewin,
                     edt_dates_decl,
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
                     data array[,] int uppers, int start,
                     array[] real primary_paramsedt_lq_decl) {
  int G = size(depth);
  int K = size(Dk);
  int E = dims(tree)[3];
  int S = dims(strata)[1];
  int NC = dims(cix)[1];
  int NU = dims(crow)[1];
  // `cix` holds `mpat` and the tables of the children of the root, `root`
  // and `cfcol` side by side. `nm` is the width of the tables.
  int nm = dims(cix)[2] - 5 - E;
  // The packed arrays, each slice named as in tree_lpmf_impl().
  // `tree`: active, parent, pdelay and order in the second dimension.
  array[G, E] int active = tree[:, 1];
  array[G, E] int parent = tree[:, 2];
  array[G, E] int pdelay = tree[:, 3];
  array[G, E] int order = tree[:, 4];
  // `strata`: srange (3 columns), spaths (G) and spmf (K) side by side.
  array[S, 3] int srange = strata[:, 1:3];
  array[S, G] int spaths = strata[:, 4:(3 + G)];
  array[S, K] int spmf = strata[:, (4 + G):(3 + G + K)];
  // `cix`: mpat and the tables (3 + nm columns), root (2), then cfcol (E).
  array[NC, 3 + nm] int mpat = cix[:, 1:(3 + nm)];
  array[NC, 2] int root = cix[:, (4 + nm):(5 + nm)];
  array[NC, E] int cfcol = cix[:, (6 + nm):(5 + nm + E)];
  // `basis`: the closed form's basis then its offsets in the second
  // dimension.
  array[NC, 2, 5] int term_basis = basis[:, 1:2];
  array[NC, 2, 5] int term_offset = basis[:, 3:4];
  // `kb`: each pathway's root children, then the events below them.
  array[G, E] int root_children = kb[:, 1];
  array[G, E] int below = kb[:, 2];
  // `crow`: columns 1 to 5 and 7 are read by tree_lpmf_impl() as they are.
  // Column 6 is each individual's components in turn.
  array[NU] int unit = crow[:, 6];
  return tree_lpmf_impl(
    edt_dpars_pack, {edt_dates_pack}, g, tobs, tcens, tref, win, ewin, stratum,
    w, active, parent, pdelay, order, depth, reach, srange, spaths, spmf, D, Dk,
    NF, entry_reach[1], pairs, pair, closed, lags, tails, lagid, tailid, cfcol,
    root, term_basis, term_offset, crow, mpat, root_children, below, cmp,
    uppers, unit, edt_ppath_dp, start, primary_params, edt_lq_pass,
    edt_root_prior_id, edt_perror_dp, edt_pmiss_dp, {edt_perror_off},
    {edt_pmiss_off}, edt_pgrowth_dp, {edt_error_kind}, {edt_error_size_dp},
    {edt_error_theta_dp}, entry_reach[2]
  );
}

/**
  * Log-likelihood of a slice of rows, as brms calls it
  *
  * The sum of tree_rows() over the slice. Arguments not listed are as there.
  *
  * @param entry_reach The `entry` and `error_reach` of
  *   tree_lpmf_impl(), then the block size of a model with rows per
  *   pathway, 0 for none.
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
real tree_lpmf(array[] int y, edt_dpars_decl,
                     array[] int g, array[] int tobs, array[] int tcens,
                     array[] int tref, array[] int win, array[] int ewin,
                     edt_dates_decl,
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
                     data array[,] int uppers, int start,
                     array[] real primary_paramsedt_lq_decl) {
  // With rows per pathway the rows are in blocks of whole individuals, and
  // a slice must be whole blocks, as an individual's likelihood sums over
  // its rows. `reduce_sum_static` cuts its range by halving until a piece is
  // no longer than the grainsize, which is the block size.
  int block = entry_reach[3];
  if (block > 0 && ((start - 1) % block != 0 || size(y) % block != 0)) {
    reject(
      "epidisttree: a slice must be whole blocks of ", block, " rows, but ",
      "it is rows ", start, " to ", start + size(y) - 1,
      ". Give threading() the block size as its grainsize."
    );
  }
  // The columns of `cix` that hold the tables of the children of the root.
  int nm = dims(cix)[2] - 5 - dims(tree)[3];
  return sum(tree_lpmf_impl(
    edt_dpars_pack, {edt_dates_pack}, g, tobs, tcens, tref, win, ewin, stratum,
    w,
    tree[:, 1], tree[:, 2], tree[:, 3], tree[:, 4], depth, reach,
    strata[:, 1:3],
    strata[:, 4:(3 + size(depth))],
    strata[:, (4 + size(depth)):(3 + size(depth) + size(Dk))], D,
    Dk, NF,
    entry_reach[1], pairs, pair, closed, lags, tails, lagid, tailid,
    cix[:, (6 + nm):(5 + nm + dims(tree)[3])], cix[:, (4 + nm):(5 + nm)],
    basis[:, 1:2],
    basis[:, 3:4], crow, cix[:, 1:(3 + nm)], kb[:, 1], kb[:, 2], cmp,
    uppers, crow[:, 6],
    edt_ppath_dp,
    start,
    primary_params,
    edt_lq_pass, edt_root_prior_id, edt_perror_dp, edt_pmiss_dp,
    {edt_perror_off}, {edt_pmiss_off}, edt_pgrowth_dp, {edt_error_kind},
    {edt_error_size_dp}, {edt_error_theta_dp}, entry_reach[2]
  ));
}
