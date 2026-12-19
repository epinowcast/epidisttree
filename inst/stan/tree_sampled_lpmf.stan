/**
  * Log density of the root time
  *
  * @param t Time of the root in days from the start of the root window.
  * @param win Days of the root window.
  * @param growth Growth rate of the root, 0 for a flat root.
  * @param wq The root curve as a weight for each day, empty if there is none.
  * @return The log density of the root time over the window.
  * @ingroup epidisttree
  */
real epidisttree_sampled_root_logdens(real t, int win, real growth,
                                   vector wq) {
  if (t < 0 || t >= win) {
    return negative_infinity();
  }
  if (rows(wq) > 0) {
    int day = 1;
    while (day < win && t >= day) {
      day += 1;
    }
    return log(wq[day]);
  }
  if (growth == 0) {
    return -log(win);
  }
  return log(abs(growth)) + growth * t - log(abs(expm1(growth * win)));
}

/**
  * Log probability that no event is recorded, given the root time
  *
  * An event that has happened by `tend` is missed with its probability
  * `pm`, and an event that has not happened is not recorded. A child of
  * the root with no children of its own has the closed form from its delay's
  * distribution function. An event below a child that has children of its
  * own is taken as having happened, as it is when `tend` is past every
  * event.
  *
  * @param t0 Time of the root.
  * @param parent,pdelay Parent and delay into each event, `parent` 0 for
  *   the root and -1 for an event not on the pathway.
  * @param Dk,lnorm Maximum delay of each delay and its log normaliser.
  * @param pm Probability each event is missed.
  * @param tend Time the record is seen.
  * @return The log probability.
  * @ingroup epidisttree
  */
real epidisttree_sampled_lnone(real t0, array[] int parent,
                               array[] int pdelay, int i, edt_dpars_decl,
                               array[] int Dk, vector lnorm, vector pm,
                               int tend) {
  int E = size(parent);
  int root = 0;
  array[E] int top = rep_array(0, E);
  for (e in 1:E) {
    if (parent[e] == 0) {
      root = e;
    }
  }
  // The child of the root that each event is below, and how many events each
  // child of the root has below it.
  array[E] int kids = rep_array(0, E);
  for (e in 1:E) {
    if (parent[e] > 0) {
      top[e] = parent[e] == root ? e : top[parent[e]];
    }
  }
  for (e in 1:E) {
    if (top[e] > 0 && top[e] != e) {
      kids[top[e]] += 1;
    }
  }
  real out = t0 < tend ? log(pm[root]) : 0;
  for (e in 1:E) {
    if (top[e] == 0) {
      continue;
    }
    if (top[e] == e && kids[e] == 0) {
      int k = pdelay[e];
      real cdf = epidisttree_latent_cum(
        k, i, edt_dpars_pack, tend - t0, Dk[k], lnorm[k]
      );
      out += log1m((1 - pm[e]) * cdf);
    } else if (top[e] == e || kids[top[e]] > 0) {
      out += log(pm[e]);
    }
  }
  return out;
}

/**
  * Log density of one row for one branch of each of its events
  *
  * Every event of the pathway has a time, a continuous parameter. The record
  * of an event is one of two cases, and the probabilities of the two are
  * the only sum, as Stan has no discrete parameters.
  * - A recorded date is correct, and the time is in the recorded day, `day +
  *   u`, or it is wrong, and the time is anywhere that its parent and the
  *   end of the record allow, at `w` of the way across, over a window of
  *   `ewin` days.
  * - An unrecorded event happened before `tend` and was missed, at `u` of the
  *   way between its parent and the first of `tend` and the longest delay,
  *   or it has not happened by `tend` and is at `w` of the way between the
  *   later of its parent and `tend`, and the longest delay.
  * A time that is placed over a range has the range's width as the
  * Jacobian. The density is the root's density at the root's time, each
  * delay's density at the lag between the times, and each event's record,
  * over the probability the row is in the line list given the root time.
  *
  * @param b The branch of each event, 0 for a correct date or a missed
  *   event, and 1 for a wrong date or an event not yet happened.
  * @param day,rec Recorded day of each event and whether it is recorded.
  * @param u,w Position of each event's time within the range of its branch.
  * @param parent,pdelay,order Parent and delay of each event, and the
  *   events in an order with each parent first and 0 after the last.
  * @param Dk,lnorm Maximum delay of each delay and its log normaliser.
  * @param win,ewin Days of the root window, and over which a wrong date
  *   is spread.
  * @param growth,wq Growth rate or root curve.
  * @param pe,pm Probability each event's date is wrong or missed.
  * @param tend Time the record is seen.
  * @return The log density, negative infinity where the branches are not
  *   possible.
  * @ingroup epidisttree
  */
real epidisttree_sampled_branch(array[] int b, array[] int day,
                                array[] int rec, vector u, vector w,
                                array[] int parent, array[] int pdelay,
                                array[] int order, int i, edt_dpars_decl,
                                array[] int Dk, vector lnorm, int win,
                                int ewin, real growth, vector wq,
                                vector pe, vector pm, int tend) {
  int E = size(parent);
  vector[E] t = rep_vector(0, E);
  real lp = 0;
  real t0 = 0;
  for (idx in 1:E) {
    int e = order[idx];
    if (e == 0) {
      break;
    }
    int p = parent[e];
    int k = p > 0 ? pdelay[e] : 0;
    real lo = p > 0 ? t[p] : 0;
    real top = p > 0 ? lo + Dk[k] : win;
    if (rec[e] && b[e] == 0) {
      t[e] = day[e] + u[e];
      if (t[e] >= tend || t[e] < 0) {
        return negative_infinity();
      }
      lp += log1m(pe[e]) + log1m(pm[e]);
    } else {
      real from = lo;
      real to = fmin(top, tend);
      if (!rec[e] && b[e] == 1) {
        if (p == 0) {
          return negative_infinity();
        }
        from = fmax(lo, tend);
        to = top;
      }
      if (to <= from) {
        return negative_infinity();
      }
      t[e] = from + (to - from) * (b[e] == 1 ? w[e] : u[e]);
      lp += log(to - from);
      if (rec[e]) {
        lp += log(pe[e]) - log(ewin) + log1m(pm[e]);
      } else if (b[e] == 0) {
        lp += log(pm[e]);
      }
    }
    if (p == 0) {
      t0 = t[e];
      lp += epidisttree_sampled_root_logdens(t[e], win, growth, wq);
    } else {
      real x = t[e] - t[p];
      if (x <= 0 || x >= Dk[k]) {
        return negative_infinity();
      }
      lp += epidisttree_delay_lpdf_k(k, i, edt_dpars_pack, x) - lnorm[k];
    }
  }
  return lp - log1m_exp(epidisttree_sampled_lnone(
    t0, parent, pdelay, i, edt_dpars_pack, Dk, lnorm, pm, tend
  ));
}

/**
  * Log density of one row, summed over the branch of each event
  *
  * @param act The events on the pathway.
  * @inheritParams epidisttree_sampled_branch
  * @return The log of the sum of the densities of every branch.
  * @ingroup epidisttree
  */
real epidisttree_sampled_ll(array[] int day, array[] int rec, vector u,
                            vector w, array[] int parent,
                            array[] int pdelay, array[] int order, int i,
                            edt_dpars_decl, array[] int Dk, vector lnorm,
                            int win, int ewin, real growth, vector wq,
                            vector pe, vector pm, int tend) {
  int E = size(parent);
  array[E] int act = rep_array(0, E);
  int na = 0;
  for (e in 1:E) {
    if (parent[e] >= 0) {
      na += 1;
      act[na] = e;
    }
  }
  vector[to_int(2^na)] lps;
  for (s in 0:(to_int(2^na) - 1)) {
    array[E] int b = rep_array(0, E);
    int rest = s;
    for (j in 1:na) {
      b[act[j]] = rest % 2;
      rest = rest %/% 2;
    }
    lps[s + 1] = epidisttree_sampled_branch(
      b, day, rec, u, w, parent, pdelay, order, i, edt_dpars_pack, Dk,
      lnorm, win, ewin, growth, wq, pe, pm, tend
    );
  }
  return log_sum_exp(lps);
}

/**
  * Log-likelihood of a slice of rows with a sampled time for every event
  *
  * Each row's events have times `u` and `w`, parameters of the model, from
  * epidisttree_sampled_ll(). A row's pathway is known.
  *
  * @param y Number of recorded dates of each row.
  * @param curve Root curve of each row, a column of `lq`.
  * @param g,tobs,tref,win,ewin Pathway, observation day, first day and
  *   number of days of the root window, and days a wrong date can fall on,
  *   by row.
  * @param tree Each pathway's `active`, `parent`, `pdelay` and `order`.
  * @param Dk Maximum delay of each delay.
  * @param w Number of individuals of each row.
  * @param u,wt Each row's position of each event in its range.
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
real tree_lpmf(array[] int y, edt_dpars_decl,
               array[] int g, array[] int tobs, array[] int tcens,
               array[] int tref, array[] int win, array[] int ewin, edt_dates_decl,
               array[] int curve, data array[] real w, array[] int paths,
               data array[,,] int tree, array[] int Dk, int start, data int error_reach, data int entry,
               array[] real primary_params, matrix u, matrix wt edt_lq_decl) {
  int N = size(g);
  int E = dims(tree)[3];
  array[E, N] int dates = {edt_dates_pack};
  matrix[rows(edt_lq_pass), cols(edt_lq_pass)] lqs = edt_lq_pass;
  int curved = edt_root_prior_id == 2;
  matrix[curved ? rows(lqs) : 0, curved ? cols(lqs) : 0] wqs
    = curved ? exp(lqs) : rep_matrix(0, 0, 0);
  real tgt = 0;
  int held = 0;
  vector[size(Dk)] lnorm;
  for (n in 1:N) {
    // A row that holds a day of the root curve's window has no individual.
    if (w[n] == 0) {
      continue;
    }
    int i = start + n - 1;
    if (held == 0 || !epidisttree_same_dpars(i, held, edt_dpars_pack)) {
      lnorm = epidisttree_latent_lnorm(i, edt_dpars_pack, Dk);
      held = i;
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
                ? max(ewin[n], win[n] + sum(Dk)) : tobs[n] - tref[n] + 1;
    real growth = edt_pgrowth_dp > 0
                  ? epidisttree_dpar(edt_pgrowth_dp, i, edt_dpars_pack) : 0;
    vector[E] pe = epidisttree_event_prob(
      edt_perror_dp, {edt_perror_off}, i, edt_dpars_pack
    );
    vector[E] pm = epidisttree_event_prob(
      edt_pmiss_dp, {edt_pmiss_off}, i, edt_dpars_pack
    );
    vector[curved ? rows(lqs) : 0] wq = curved ? col(wqs, curve[n])
                                                : rep_vector(0, 0);
    tgt += w[n] * epidisttree_sampled_ll(
      day, rec, u[n]', wt[n]', tree[g[n], 2], tree[g[n], 3], tree[g[n], 4],
      i, edt_dpars_pack, Dk, lnorm, win[n], ewin[n], growth, wq, pe, pm,
      tend
    );
  }
  return tgt;
}
