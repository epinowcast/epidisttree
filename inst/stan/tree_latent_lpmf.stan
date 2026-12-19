/**
  * Log density of a delay at a lag
  *
  * Filled in by .edt_stan_lpmf() with one case per delay, from the
  * family's own Stan density, so every family the model supports works.
  *
  * @param k Delay.
  * @param i Row.
  * @param x Lag in days, above 0.
  * @return The log density.
  * @ingroup epidisttree
  */
real epidisttree_delay_lpdf_k(int k, int i, edt_dpars_decl, real x) {
edt_delay_lpdf_cases
}

/**
  * Log distribution function of a delay at a lag
  *
  * As epidisttree_delay_lpdf_k(), from the family's distribution function.
  *
  * @param x Lag in days, above 0.
  * @return The log probability the delay is at most `x`.
  * @ingroup epidisttree
  */
real epidisttree_delay_lcdf_k(int k, int i, edt_dpars_decl, real x) {
edt_delay_lcdf_cases
}

/**
  * Log probability each delay is below its maximum
  *
  * The delays are truncated at their maximum, so their densities and
  * distribution functions are divided by this.
  *
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @return The log normalising constant of each delay.
  * @ingroup epidisttree
  */
vector epidisttree_latent_lnorm(int i, edt_dpars_decl, array[] int Dk) {
  int K = size(Dk);
  vector[K] out;
  for (k in 1:K) {
    out[k] = epidisttree_delay_lcdf_k(k, i, edt_dpars_pack, Dk[k]);
  }
  return out;
}

/**
  * Density of a delay truncated at its maximum
  *
  * @param k Delay.
  * @param i Row.
  * @param x Lag in days.
  * @param D,lnorm Maximum delay and the log of its probability.
  * @return The density, 0 outside `(0, D)`.
  * @ingroup epidisttree
  */
real epidisttree_latent_dens(int k, int i, edt_dpars_decl, real x, int D,
                            real lnorm) {
  if (x <= 0 || x >= D) {
    return 0;
  }
  return exp(epidisttree_delay_lpdf_k(k, i, edt_dpars_pack, x) - lnorm);
}

/**
  * Distribution function of a delay truncated at its maximum
  *
  * @param k,i,x,D,lnorm As epidisttree_latent_dens().
  * @return The probability the delay is at most `x`.
  * @ingroup epidisttree
  */
real epidisttree_latent_cum(int k, int i, edt_dpars_decl, real x, int D,
                           real lnorm) {
  if (x <= 0) {
    return 0;
  }
  if (x >= D) {
    return 1;
  }
  return exp(epidisttree_delay_lcdf_k(k, i, edt_dpars_pack, x) - lnorm);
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
  * days' difference only. Each delay's densities are built once, as one
  * matrix with the parent's nodes in rows and, for each difference up to
  * the delay's maximum from 0, the child's nodes in a block of columns.
  *
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @param lagmax The greatest difference in days of each delay that a
  *   message uses, or -1 for a delay whose messages use none.
  * @param lnorm From epidisttree_latent_lnorm().
  * @return For each delay, the densities of the lags between the nodes, with
  *   the difference `dd` in columns `dd * Q + 1` to `(dd + 1) * Q`, up to
  *   `lagmax`, each column times the quadrature weight of its node. A delay with a `lagmax` of -1 has no columns.
  * @ingroup epidisttree
  */
array[] matrix epidisttree_latent_lags(int i, edt_dpars_decl,
                                       array[] int Dk, array[] int lagmax,
                                       vector lnorm) {
  int Q = rows(epidisttree_quad_nodes());
  vector[Q] un = epidisttree_quad_nodes()[:, 1];
  vector[Q] gw = epidisttree_quad_nodes()[:, 2];
  array[size(Dk)] matrix[0, 0] out;
  for (k in 1:size(Dk)) {
    out[k] = rep_matrix(0, Q, Q * (lagmax[k] + 1));
    for (dd in 0:lagmax[k]) {
      for (a in 1:Q) {
        for (b in 1:Q) {
          out[k, a, dd * Q + b] = gw[b] * epidisttree_latent_dens(
            k, i, edt_dpars_pack, dd + un[b] - un[a], Dk[k], lnorm[k]
          );
        }
      }
    }
  }
  return out;
}

/**
  * The message from an event on the grid to its parent
  *
  * Sums, for each node of each day, the weighted message of the child over
  * the nodes of the `nb` days from it, as a product of the lag matrix with
  * the child's message on the days after. Most days of the child's message
  * are the same, as the days away from any recorded date have the same
  * probability, so the product is split. The most common column of the
  * message, its baseline, is summed with the cumulative sums of the lags,
  * and only the days that differ from it, and the days before them that
  * reach them, take the product. The split is exact for any baseline.
  *
  * @param lagk Lags of the delay from epidisttree_latent_lags().
  * @param ww The child's weighted message, with the nodes of each day in a
  *   column.
  * @param nb The days from a day to the last one it reaches, including 0.
  * @return The message at each node of the grid, one day after another.
  * @ingroup epidisttree
  */
vector epidisttree_latent_conv(matrix lagk, matrix ww, int nb) {
  int Q = rows(ww);
  int L = cols(ww);
  // The longest run of equal columns, its first column the baseline.
  int best = 1;
  int best_len = 1;
  int run = 1;
  array[L] int differs = rep_array(0, L);
  for (d in 2:L) {
    int same = 1;
    for (a in 1:Q) {
      if (ww[a, d] != ww[a, d - 1]) {
        same = 0;
        break;
      }
    }
    run = same ? run + 1 : 1;
    if (run > best_len) {
      best_len = run;
      best = d - run + 1;
    }
  }
  vector[Q] base = ww[:, best];
  for (d in 1:L) {
    for (a in 1:Q) {
      if (ww[a, d] != base[a]) {
        differs[d] = 1;
        break;
      }
    }
  }
  // The baseline summed over the days it reaches, cumulatively in the
  // days, so that a day near the end of the grid reaches fewer.
  matrix[Q, nb] cum;
  vector[Q] acc = rep_vector(0, Q);
  for (dd in 0:(nb - 1)) {
    acc += lagk[:, (dd * Q + 1):((dd + 1) * Q)] * base;
    cum[:, dd + 1] = acc;
  }
  matrix[Q, L] out = rep_matrix(cum[:, nb], L);
  for (d in (L - nb + 2):L) {
    out[:, d] = cum[:, L - d + 1];
  }
  // Runs of days that differ from the baseline, joined when closer than
  // the days a day reaches.
  int d = 1;
  while (d <= L) {
    if (!differs[d]) {
      d += 1;
      continue;
    }
    int lo = d;
    int hi = d;
    int e = d + 1;
    while (e <= L && e - hi - 1 < nb) {
      if (differs[e]) {
        hi = e;
      }
      e += 1;
    }
    int len = hi - lo + 1;
    int first = max(1, lo - (nb - 1));
    matrix[Q * nb, hi - first + 1] stack = rep_matrix(0, Q * nb, hi - first + 1);
    matrix[Q, len] dev = ww[:, lo:hi] - rep_matrix(base, len);
    for (dd in 0:(nb - 1)) {
      int from = max(first, lo - dd);
      int to = hi - dd;
      if (from <= to) {
        stack[(dd * Q + 1):((dd + 1) * Q), (from - first + 1):(to - first + 1)]
          = dev[:, (from + dd - lo + 1):(to + dd - lo + 1)];
      }
    }
    out[:, first:hi] += lagk[:, 1:(Q * nb)] * stack;
    d = hi + 1;
  }
  return to_vector(out);
}

/**
  * Distribution functions of the delays at the nodes before a record's end
  *
  * Events whose children are not recorded need, for each node a delay's
  * maximum or less before the end of the record, the probability the delay
  * ends after it. These depend on the end only, so every row with the same
  * parameters and end shares them.
  *
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @param lnorm From epidisttree_latent_lnorm().
  * @param tend Day the record is seen to.
  * @return For each delay, the distribution function at `j - un[a]`, in
  *   position `(j - 1) * Q + a`, for the days `j` from 1 to its maximum.
  * @ingroup epidisttree
  */
array[] vector epidisttree_latent_tails(int i, edt_dpars_decl,
                                       array[] int Dk, vector lnorm,
                                       int tend) {
  int Q = rows(epidisttree_quad_nodes());
  vector[Q] un = epidisttree_quad_nodes()[:, 1];
  array[size(Dk)] vector[0] out;
  for (k in 1:size(Dk)) {
    out[k] = rep_vector(0, Dk[k] * Q);
    for (j in 1:min(Dk[k], tend)) {
      for (a in 1:Q) {
        out[k, (j - 1) * Q + a] = epidisttree_latent_cum(
          k, i, edt_dpars_pack, j - un[a], Dk[k], lnorm[k]
        );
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
  * Probability a recorded date is wrong, by the day of the true date
  *
  * A wrong date is uniform over the days a wrong date can fall on, or
  * near the true date, as in epidisttree_kernel_ev(). The kernel gives
  * each day other than the record a weight that falls with its distance
  * from it, normalised over the true dates the window allows.
  *
  * @param y Recorded day from the start of the window.
  * @param L Days of the grid.
  * @param ewin Days a wrong date can fall on.
  * @param pe,pm Probability the date is wrong and missing.
  * @param pu,kth,kwt,kw Mixing weight of the uniform family, of each
  *   kernel and the weights of each shift from 1 to `kw` days, as in
  *   epidisttree_error_kwt().
  * @return The probability the date is recorded, wrong and on `y`, for
  *   the true date on each day of the grid.
  * @ingroup epidisttree
  */
vector epidisttree_latent_wrong(int y, int L, int ewin, real pe, real pm,
                               real pu, vector kth, matrix kwt, int kw) {
  vector[L] out = rep_vector(pe * pu / ewin * (1 - pm), L);
  if (kw == 0 || y < 0 || y >= ewin) {
    return out;
  }
  for (m in 1:cols(kwt)) {
    for (s in max(0, y - kw):min(L - 1, y + kw)) {
      if (s == y) {
        continue;
      }
      int a1 = max(1, s - (ewin - 1));
      int b1 = min(kw, s);
      int b2 = min(kw, ewin - 1 - s);
      real z = (b1 >= a1 ? sum(kwt[a1:b1, m]) : 0)
               + (b2 >= 1 ? sum(kwt[1:b2, m]) : 0);
      out[s + 1] += pe * (1 - pm) * kth[m] * kwt[abs(y - s), m] / z;
    }
  }
  return out;
}

/**
  * Log density of a record given the time of each recorded event
  *
  * A recorded date is correct, so the event is at its time, or wrong, so
  * the event is at any time. Both are carried through the message passing,
  * and a message to a parent is the sum of the two. The time of a wrong or
  * unrecorded event that has children is integrated out at the
  * Gauss-Legendre nodes of each day of the record, as
  * epidisttree_quad_nodes(). One without children is integrated in closed
  * form with the delay's distribution function. Events at or after `tend`
  * are not seen. A subtree whose events are all unrecorded also has the
  * events after `tend`.
  *
  * Only the days within a delay's maximum of the parent are summed, and the
  * delay between the nodes of two days depends on the days' difference only,
  * so a message between two events on the grid is a sum of one matrix
  * product for each difference.
  *
  * @param day,frac Day of each event from the start of the root window and
  *   its time within the day, read for recorded events.
  * @param rec Whether each event is recorded.
  * @param parent,pdelay Parent of each event, 0 for the root, and the
  *   delay into it. An event the pathway lacks is never recorded.
  * @param order The pathway's events, each after its parent, then zeros.
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @param lnorm,lag,tails From epidisttree_latent_lnorm(),
  *   epidisttree_latent_lags() and epidisttree_latent_tails().
  * @param win,ewin Days of the root window and of the window a wrong date
  *   can fall in.
  * @param growth Growth rate of the root.
  * @param pe,pm Probability of each event's date being wrong and missing.
  * @param pu,kth,kwt,kw As in epidisttree_latent_wrong().
  * @param tcens Last day an unrecorded event can be recorded, from the start
  *   of the window.
  * @param entry The event that puts a row in the line list, 0 for the root.
  * @param wq Probability of the root on each day from a root curve, or
  *   empty for a flat or growing root.
  * @param tend Day the record is seen to, the end of its last day.
  * @return The log density.
  * @ingroup epidisttree
  */
real epidisttree_latent_ll(array[] int day, vector frac, array[] int rec,
                          array[] int parent, array[] int pdelay,
                          array[] int order, int i, edt_dpars_decl,
                          array[] int Dk, vector lnorm, array[] matrix lag,
                          array[] vector tails, int win, int ewin, real growth,
                          vector pe, vector pm, real pu, vector kth,
                          matrix kwt, int kw, vector wq, int tcens, int entry,
                          int tend) {
  int E = num_elements(frac);
  if (rows(epidisttree_quad_nodes()) == 0) {
    reject("The latent time mode needs at least 2 nodes a day");
  }
  int Q = rows(epidisttree_quad_nodes());
  vector[Q] un = epidisttree_quad_nodes()[:, 1];
  vector[Q] gw = epidisttree_quad_nodes()[:, 2];
  // Days on the grid. An event falls less than the delays' maxima after the
  // root window starts, so later days have no density.
  array[E] int span = rep_array(0, E);
  int L = 0;
  int n_act = 0;
  for (e in 1:E) {
    if (order[e] > 0) {
      n_act += 1;
      int ee = order[e];
      span[ee] = parent[ee] > 0 ? span[parent[ee]] + Dk[pdelay[ee]] : win;
      L = max(L, span[ee]);
    }
  }
  L = min(L, tend);
  int M = L * Q;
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
  // Whether the event and every event below it are unrecorded, and its
  // number of children.
  array[E] int clear;
  array[E] int kids = rep_array(0, E);
  for (e in 1:E) {
    at_x[e] = rep_vector(1, M);
    clear[e] = !rec[e];
  }
  for (e in 1:n_act) {
    int ee = order[n_act - e + 1];
    if (parent[ee] > 0) {
      kids[parent[ee]] += 1;
      if (!clear[ee]) {
        clear[parent[ee]] = 0;
      }
    }
  }
  // The entry event must have happened by the end of the record, so it and
  // the events before it have no time after it.
  if (entry > 0 && parent[entry] > 0) {
    int up = entry;
    while (up > 0) {
      clear[up] = 0;
      up = parent[up];
    }
  }
  for (e in 1:n_act) {
    int ee = order[n_act - e + 1];
    int p = parent[ee];
    real right = 0;
    // The probability of the event's own record when its date is wrong or
    // it is unrecorded, before its children.
    real own;
    // With an error kernel, the probability for each day of the true date.
    // A row censored before the end of the record has an unrecorded event
    // after its censoring day not recorded, however it happened.
    int cens = tcens < tend - 1;
    int useown = rec[ee] ? kw > 0 : cens;
    vector[useown ? tend : 0] ownv;
    if (rec[ee]) {
      if (day[ee] < tend) {
        right = at_t[ee] * (1 - pe[ee]) * (1 - pm[ee]);
      }
      own = (pe[ee] / ewin) * (1 - pm[ee]);
      if (useown) {
        ownv = epidisttree_latent_wrong(
          day[ee], tend, ewin, pe[ee], pm[ee], pu, kth, kwt, kw
        );
      }
    } else {
      own = pm[ee];
      if (useown) {
        ownv = rep_vector(1, tend);
        int nc = max(0, min(tend, tcens + 1));
        ownv[1:nc] = rep_vector(pm[ee], nc);
      }
    }
    vector[M] wrong = at_x[ee] * own;
    if (useown) {
      for (d in 1:L) {
        wrong[((d - 1) * Q + 1):(d * Q)]
          = at_x[ee][((d - 1) * Q + 1):(d * Q)] * ownv[d];
      }
    }
    if (p == 0) {
      // The root is on a day with the weight of the root curve, if there is
      // one, flat within the day.
      int curve = num_elements(wq) > 0;
      real out = 0;
      if (clear[ee]) {
        out = curve ? (tend < num_elements(wq) ? 1 - sum(wq[1:tend]) : 0)
                    : epidisttree_latent_root_after(win, growth, tend);
      }
      int nr = min(M, win * Q);
      // The weight of each node, as the weight of its quadrature rule times
      // the root density at it.
      vector[nr] node_gw;
      vector[nr] node_x;
      for (j in 1:nr) {
        node_gw[j] = gw[(j - 1) % Q + 1];
        node_x[j] = (j - 1) %/% Q + un[(j - 1) % Q + 1];
      }
      if (curve) {
        vector[nr] node_q;
        for (j in 1:nr) {
          node_q[j] = wq[(j - 1) %/% Q + 1];
        }
        out += dot_product(node_gw .* node_q, wrong[1:nr]);
      } else if (growth == 0) {
        out += dot_product(node_gw, wrong[1:nr]) / win;
      } else {
        out += dot_product(
          node_gw .* exp(growth * node_x), wrong[1:nr]
        ) * growth / expm1(growth * win);
      }
      if (rec[ee] && day[ee] >= 0 && day[ee] < win) {
        out += right * (
          curve ? wq[day[ee] + 1]
          : growth == 0 ? 1.0 / win
          : growth * exp(growth * time[ee]) / expm1(growth * win)
        );
      }
      return log(out);
    }
    int k = pdelay[ee];
    int Dm = Dk[k];
    // The message to the parent when it is recorded and correct.
    if (rec[p]) {
      real tot = 0;
      if (rec[ee]) {
        tot += epidisttree_latent_dens(
          k, i, edt_dpars_pack, time[ee] - time[p], Dm, lnorm[k]
        ) * right;
      }
      if (kids[ee] == 0) {
        // Without children the wrong or unrecorded time is summed in
        // closed form.
        real cdf = epidisttree_latent_cum(
          k, i, edt_dpars_pack, tend - time[p], Dm, lnorm[k]
        );
        if (useown) {
          // The mass of the wrong date's true time on each day.
          real lo = 0;
          real mass = 0;
          for (d in max(0, day[p]):min(tend - 1, day[p] + Dm)) {
            real hi = epidisttree_latent_cum(
              k, i, edt_dpars_pack, d + 1 - time[p], Dm, lnorm[k]
            );
            mass += ownv[d + 1] * (hi - lo);
            lo = hi;
          }
          tot += mass + (clear[ee] ? 1 - cdf : 0);
        } else {
          tot += own * cdf + (clear[ee] ? 1 - cdf : 0);
        }
      } else {
        for (d in max(0, day[p]):min(L - 1, day[p] + Dm)) {
          for (a in 1:Q) {
            tot += gw[a] * wrong[d * Q + a] * epidisttree_latent_dens(
              k, i, edt_dpars_pack, d + un[a] - time[p], Dm, lnorm[k]
            );
          }
        }
      }
      at_t[p] *= tot;
    }
    // The message to the parent at each node of the grid.
    vector[M] val = rep_vector(0, M);
    if (rec[ee]) {
      for (d in max(0, day[ee] - Dm):min(L - 1, day[ee])) {
        for (a in 1:Q) {
          val[d * Q + a] += epidisttree_latent_dens(
            k, i, edt_dpars_pack, time[ee] - (d + un[a]), Dm, lnorm[k]
          ) * right;
        }
      }
    }
    if (kids[ee] == 0) {
      if (useown) {
        // The mass of the wrong date's true time on each day after the
        // parent's node, from the distribution functions at the days'
        // edges.
        for (d in 0:(L - 1)) {
          for (a in 1:Q) {
            real lo = 0;
            real mass = 0;
            for (s in d:min(tend - 1, d + Dm)) {
              int j = s - d + 1;
              real hi = j <= Dm ? tails[k, (j - 1) * Q + a] : 1;
              mass += ownv[s + 1] * (hi - lo);
              lo = hi;
            }
            val[d * Q + a] += mass;
          }
        }
      } else {
        val += rep_vector(own, M);
      }
      for (d in max(0, tend - Dm):(L - 1)) {
        for (a in 1:Q) {
          real cdf = tails[k, (tend - d - 1) * Q + a];
          if (!useown) {
            val[d * Q + a] += own * (cdf - 1);
          }
          val[d * Q + a] += clear[ee] ? 1 - cdf : 0;
        }
      }
    } else {
      profile("lat_conv") {
        val += epidisttree_latent_conv(
          lag[k], to_matrix(wrong, Q, L), min(Dm, L - 1) + 1
        );
      }
      if (clear[ee]) {
        for (d in max(0, tend - Dm):(L - 1)) {
          for (a in 1:Q) {
            val[d * Q + a] += 1 - tails[k, (tend - d - 1) * Q + a];
          }
        }
      }
    }
    at_x[p] .*= val;
  }
  return negative_infinity();
}

/**
  * Index of a pathway, root window and last day in a list, 0 if absent
  *
  * @param seen Pathway, root window and last day of each entry.
  * @param n Number of entries.
  * @param key Pathway, root window and last day to find.
  * @return The index, or 0.
  * @ingroup epidisttree
  */
int epidisttree_latent_find(array[,] int seen, int n, array[] int key) {
  for (j in 1:n) {
    if (seen[j, 1] == key[1] && seen[j, 2] == key[2]
        && seen[j, 3] == key[3]) {
      return j;
    }
  }
  return 0;
}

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
