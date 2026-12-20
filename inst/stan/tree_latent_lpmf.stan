/**
  * Log-likelihood of a slice of rows with the time within the day latent
  *
  * Each row's recorded dates are at `u`, a time within their day, a
  * parameter of the model. The likelihood is that of the row's record given
  * the times, from epidisttree_latent_ll(), over the probability that the
  * pathway is in the line list. A row with more than one possible pathway
  * is the likelihood of each, weighted by the pathway's probability, over
  * the probability of being in the line list averaged over every pathway,
  * as epidisttree_path_mix().
  *
  * @param y Number of recorded dates of each row.
  * @param curve Root curve of each row, a column of `lq`.
  * @param g,tobs,tcens,tref,win,ewin Pathway, observation day, censoring
  *   day of the unrecorded events, first day and
  *   number of days of the root window, and days a wrong date can fall on,
  *   by row. A row not observed to a time is seen to `ewin` days.
  * @param paths The possible pathways of each row, as a bit for each.
  * @param tree Each pathway's `active`, `parent`, `pdelay` and `order`.
  * @param Dk Maximum delay of each delay.
  * @param w Number of individuals of each row.
  * @param start First row of the slice.
  * @param error_reach Largest shift of an error kernel, 0 without one.
  * @param entry The event that puts a row in the line list, 0 for the root.
  * @param u Each row's time within the day of each event.
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
real tree_lpmf(array[] int y, edt_dpars_decl,
               array[] int g, array[] int tobs, array[] int tcens,
               array[] int tref, array[] int win, array[] int ewin, edt_dates_decl,
               array[] int curve, data array[] real w, array[] int paths,
               data array[,,] int tree, array[] int Dk, int start, data int error_reach, data int entry,
               array[] real primary_params, matrix u edt_lq_decl) {
  int N = size(g);
  int E = dims(tree)[3];
  int G = dims(tree)[1];
  array[E, N] int dates = {edt_dates_pack};
  array[edt_ppath_count] int ppath_dp = edt_ppath_dp;
  // The root curve, one column for each, as weights by day.
  matrix[rows(edt_lq_pass), cols(edt_lq_pass)] lqs = edt_lq_pass;
  int curved = edt_root_prior_id == 2;
  matrix[curved ? rows(lqs) : 0, curved ? cols(lqs) : 0] wqs
    = curved ? exp(lqs) : rep_matrix(0, 0, 0);
  // The error families, 1 for uniform, 2 for Laplace and 3 for normal, and
  // each one's kernel parameter and mixing weight among the dpars.
  array[size({edt_error_kind})] int error_kind = {edt_error_kind};
  array[size(error_kind)] int error_size_dp = {edt_error_size_dp};
  array[size(error_kind)] int error_theta_dp = {edt_error_theta_dp};
  int NE = size(error_kind);
  int NK = 0;
  for (c in 1:NE) {
    NK += error_kind[c] != 1;
  }
  real tgt = 0;
  // The lags between nodes, built again only when the parameters change.
  int held = 0;
  vector[size(Dk)] lnorm;
  // The probability of no record, by pathway, root window and last day,
  // for the parameters of the lags.
  int nk = 0;
  array[N * G, 3] int seen;
  vector[N * G] lnone;
  // The probability the entry event has happened, for the same keys.
  vector[N * G] lent;
  // The distribution functions before the end of the record, by end day.
  int cap = min(N, 16);
  int nt = 0;
  array[cap] int tkey;
  array[cap, size(Dk)] vector[0] tcache;
  array[size(Dk)] matrix[0, 0] lag;
  // The longest record of the slice, and from the trees the lags and tails
  // that messages use. A message from an event with children to a parent on
  // the grid uses lags.
  int tmax = 0;
  for (n in 1:N) {
    tmax = max(tmax, tobs[n] >= epidisttree_inf_time()
                     ? max(ewin[n], win[n] + sum(Dk)) : tobs[n] - tref[n] + 1);
  }
  array[size(Dk)] int lagmax = rep_array(-1, size(Dk));
  for (h in 1:G) {
    for (e in 1:E) {
      if (tree[h, 2, e] > 0) {
        int k = tree[h, 3, e];
        int kids = 0;
        for (c in 1:E) {
          kids += tree[h, 2, c] == e;
        }
        if (kids > 0) {
          lagmax[k] = min(Dk[k], tmax - 1);
        }
      }
    }
  }
  for (n in 1:N) {
    // A row that holds a day of the root curve's window has no individual.
    if (w[n] == 0) {
      continue;
    }
    int i = start + n - 1;
    if (held == 0 || !epidisttree_same_dpars(i, held, edt_dpars_pack)) {
      profile("lat_lags") {
        lnorm = epidisttree_latent_lnorm(i, edt_dpars_pack, Dk);
        lag = epidisttree_latent_lags(i, edt_dpars_pack, Dk, lagmax, lnorm);
      }
      held = i;
      nk = 0;
      nt = 0;
    }
    array[E] int rec;
    array[E] int day = rep_array(0, E);
    for (e in 1:E) {
      rec[e] = dates[e, n] != epidisttree_missing_date();
      if (rec[e]) {
        day[e] = dates[e, n] - tref[n];
      }
    }
    // Without an observation time every event has happened by the end, so
    // the record is seen past the latest any event can fall.
    int tend = tobs[n] >= epidisttree_inf_time()
                ? max(ewin[n], win[n] + sum(Dk)) : tobs[n] - tref[n] + 1;
    real growth = edt_pgrowth_dp > 0
                  ? epidisttree_dpar(edt_pgrowth_dp, i, edt_dpars_pack) : 0;
    vector[E] pe = epidisttree_event_prob(
      edt_perror_dp, {edt_perror_off}, i, edt_dpars_pack
    );
    vector[E] pm = epidisttree_event_prob(
      edt_pmiss_dp, {edt_pmiss_off}, i, edt_dpars_pack
    );
    // A wrong date is uniform over the window, or near the true date, with
    // mixing weights from a softmax with the first family as reference.
    vector[NE] eta;
    vector[NE] scale;
    for (c in 1:NE) {
      eta[c] = error_theta_dp[c] > 0
                 ? epidisttree_dpar(error_theta_dp[c], i, edt_dpars_pack)
                 : 0;
      scale[c] = error_size_dp[c] > 0
                   ? epidisttree_dpar(error_size_dp[c], i, edt_dpars_pack)
                   : 0;
    }
    real pu = epidisttree_error_pu(eta, error_kind);
    vector[NK] kth = epidisttree_error_kth(eta, error_kind);
    matrix[error_reach, NK] kwt
      = epidisttree_error_kwt(error_kind, scale, error_reach);
    int kw = epidisttree_error_kw(pe, pu, kwt, ewin[n]);
    array[size(Dk)] vector[0] tails;
    int slot = 0;
    for (j in 1:nt) {
      if (tkey[j] == tend) {
        slot = j;
        break;
      }
    }
    if (slot > 0) {
      tails = tcache[slot];
    } else {
      tails = epidisttree_latent_tails(i, edt_dpars_pack, Dk, lnorm, tend);
      if (nt < cap) {
        nt += 1;
        tkey[nt] = tend;
        tcache[nt] = tails;
      }
    }
    vector[curved ? rows(lqs) : 0] wq = curved ? col(wqs, curve[n])
                                                : rep_vector(0, 0);
    vector[G] lc = rep_vector(negative_infinity(), G);
    vector[G] nc = rep_vector(0, G);
    for (h in 1:G) {
      int possible = (paths[n] %/% to_int(2^(h - 1))) % 2 == 1;
      if (!edt_mix_id && h != g[n]) {
        continue;
      }
      if (possible) {
        profile("lat_lc") {
          lc[h] = epidisttree_latent_ll(
            day, u[n]', rec, tree[h, 2], tree[h, 3], tree[h, 4], i,
            edt_dpars_pack, Dk, lnorm, lag, tails, win[n], ewin[n], growth,
            pe, pm, pu, kth, kwt, kw, wq, tcens[n] - tref[n], entry, tend
          );
        }
      }
      // Being in the line list is not conditioned on the censoring.
      int at = epidisttree_latent_find(seen, nk, {h, win[n], tend});
      if (at == 0) {
        nk += 1;
        at = nk;
        seen[at] = {h, win[n], tend};
        lnone[at] = epidisttree_latent_ll(
          rep_array(0, E), rep_vector(0, E), rep_array(0, E), tree[h, 2],
          tree[h, 3], tree[h, 4], i, edt_dpars_pack, Dk, lnorm, lag, tails,
          win[n], ewin[n], growth, pe, pm, pu, kth, kwt, kw, wq, tend - 1,
          entry, tend
        );
        lent[at] = 0;
        if (entry > 0 && tree[h, 2, entry] > 0) {
          lent[at] = epidisttree_latent_ll(
            rep_array(0, E), rep_vector(0, E), rep_array(0, E), tree[h, 2],
            tree[h, 3], tree[h, 4], i, edt_dpars_pack, Dk, lnorm, lag, tails,
            win[n], ewin[n], growth, pe, rep_vector(1, E), pu, kth, kwt, kw,
            wq, tend - 1, entry, tend
          );
        }
      }
      if (entry > 0 && tree[h, 2, entry] > 0) {
        // In the line list is the entry event having happened, and a date
        // recorded.
        nc[h] = log_diff_exp(lent[at], lnone[at]);
      } else {
        nc[h] = log1m_exp(lnone[at]);
      }
    }
    if (!edt_mix_id) {
      tgt += w[n] * (lc[g[n]] - nc[g[n]]);
      continue;
    }
    vector[G] pp_eta = rep_vector(0, G);
    for (h in 2:G) {
      pp_eta[h] = epidisttree_dpar(ppath_dp[h - 1], i, edt_dpars_pack);
    }
    vector[G] lpp = log_softmax(pp_eta);
    tgt += w[n] * (log_sum_exp(lpp + lc) - log_sum_exp(lpp + nc));
  }
  return tgt;
}
