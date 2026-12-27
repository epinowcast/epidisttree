/**
  * The delays between the nodes of two days
  *
  * The delay between a node of one day and a node of another depends on the
  * days' difference only. Each delay's probabilities are built once, as one
  * matrix with the parent's nodes in rows and, for each difference up to
  * the delay's maximum from 0, the child's nodes in a block of columns.
  *
  * From a node of the parent's day, the probability of the child falling on
  * each day is a difference of the distribution function. It is shared
  * between the nodes of the child's day in proportion to the density at them
  * and their quadrature weights, so a density that is steep or infinite near
  * 0 does not change the probability of a day. A day with no node after the
  * parent's, or none before the delay's maximum, has its probability on the
  * node nearest to the days it can fall in.
  *
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @param lagmax The greatest difference in days of each delay that a
  *   message uses, or -1 for a delay whose messages use none.
  * @param tails From epidisttree_latent_tails(), for `lagmax + 1` days or to
  *   the delay's maximum.
  * @return For each delay, the probability of each node of the child from each
  *   node of the parent, with the difference `dd` in columns `dd * nq + 1` to
  *   `(dd + 1) * nq`, up to `lagmax`. A delay with a `lagmax` of -1 has no
  *   columns.
  * @ingroup epidisttree
  */
array[] matrix epidisttree_latent_lags(int i, edt_dpars_decl,
                                       array[] int Dk, array[] int lagmax,
                                       array[] vector tails) {
  int nq = rows(epidisttree_quad_nodes());
  vector[nq] un = epidisttree_quad_nodes()[:, 1];
  vector[nq] lgw = log(epidisttree_quad_nodes()[:, 2]);
  array[size(Dk)] matrix[0, 0] out;
  for (k in 1:size(Dk)) {
    out[k] = rep_matrix(0, nq, nq * (lagmax[k] + 1));
    for (dd in 0:lagmax[k]) {
      for (a in 1:nq) {
        // The probability that the child falls on the day.
        real mass = (dd < Dk[k] ? tails[k, dd * nq + a] : 1)
                    - (dd > 0 ? tails[k, (dd - 1) * nq + a] : 0);
        vector[nq] lp = rep_vector(negative_infinity(), nq);
        int any = 0;
        for (b in 1:nq) {
          real x = dd + un[b] - un[a];
          if (x > 0 && x < Dk[k]) {
            real ld = epidisttree_delay_lpdf_k(k, i, edt_dpars_pack, x);
            if (!is_inf(ld)) {
              lp[b] = lgw[b] + ld;
              any = 1;
            }
          }
        }
        if (any) {
          out[k, a, (dd * nq + 1):((dd + 1) * nq)] = mass * softmax(lp)';
        } else {
          out[k, a, dd * nq + (dd == 0 ? nq : 1)] = mass;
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
  int nq = rows(ww);
  int L = cols(ww);
  // The longest run of equal columns, its first column the baseline.
  int best = 1;
  int best_len = 1;
  int run = 1;
  array[L] int differs = rep_array(0, L);
  for (d in 2:L) {
    int same = 1;
    for (a in 1:nq) {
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
  vector[nq] base = ww[:, best];
  for (d in 1:L) {
    for (a in 1:nq) {
      if (ww[a, d] != base[a]) {
        differs[d] = 1;
        break;
      }
    }
  }
  // The baseline summed over the days it reaches, cumulatively in the
  // days, so that a day near the end of the grid reaches fewer.
  matrix[nq, nb] cum;
  vector[nq] acc = rep_vector(0, nq);
  for (dd in 0:(nb - 1)) {
    acc += lagk[:, (dd * nq + 1):((dd + 1) * nq)] * base;
    cum[:, dd + 1] = acc;
  }
  matrix[nq, L] out = rep_matrix(cum[:, nb], L);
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
    matrix[nq * nb, hi - first + 1] stack = rep_matrix(
      0, nq * nb, hi - first + 1
    );
    matrix[nq, len] dev = ww[:, lo:hi] - rep_matrix(base, len);
    for (dd in 0:(nb - 1)) {
      int from = max(first, lo - dd);
      int to = hi - dd;
      if (from <= to) {
        stack[(dd * nq + 1):((dd + 1) * nq),
              (from - first + 1):(to - first + 1)]
          = dev[:, (from + dd - lo + 1):(to + dd - lo + 1)];
      }
    }
    out[:, first:hi] += lagk[:, 1:(nq * nb)] * stack;
    d = hi + 1;
  }
  return to_vector(out);
}

/**
  * Distribution functions of the delays from the nodes to the end of a day
  *
  * Events whose children are not recorded need, for each node a delay's
  * maximum or less before the end of the record, the probability the delay
  * ends after it. epidisttree_latent_lags() needs the probability of each day.
  * Every row with the same parameters shares them.
  *
  * @param i Row.
  * @param Dk Maximum delay of each delay.
  * @param lnorm From epidisttree_latent_lnorm().
  * @param tend Most days that are needed, that of the longest record.
  * @return For each delay, the distribution function at `j - un[a]`, in
  *   position `(j - 1) * nq + a`, for the days `j` from 1 to its maximum.
  * @ingroup epidisttree
  */
array[] vector epidisttree_latent_tails(int i, edt_dpars_decl,
                                       array[] int Dk, vector lnorm,
                                       int tend) {
  int nq = rows(epidisttree_quad_nodes());
  vector[nq] un = epidisttree_quad_nodes()[:, 1];
  array[size(Dk)] vector[0] out;
  for (k in 1:size(Dk)) {
    out[k] = rep_vector(0, Dk[k] * nq);
    for (j in 1:min(Dk[k], tend)) {
      for (a in 1:nq) {
        out[k, (j - 1) * nq + a] = epidisttree_latent_cum(
          k, i, edt_dpars_pack, j - un[a], Dk[k], lnorm[k]
        );
      }
    }
  }
  return out;
}

/**
  * The entry event and the events before it on the pathway
  *
  * @param entry The event that puts a row in the line list, 0 for the root.
  * @param parent Parent of each event.
  * @return 1 for the entry event and each event it follows from, and 0 for
  *   the others. All 0 when the entry event is the root or not on the
  *   pathway.
  * @ingroup epidisttree
  */
array[] int epidisttree_latent_before_entry(int entry, array[] int parent) {
  array[size(parent)] int out = rep_array(0, size(parent));
  if (entry > 0 && parent[entry] > 0) {
    int up = entry;
    while (up > 0) {
      out[up] = 1;
      up = parent[up];
    }
  }
  return out;
}

/**
  * Log probability that a pathway leaves no record
  *
  * The probability that every event of the pathway was missed or falls at
  * or after `tend`. With every `pm` at 1 it is the probability that the
  * entry event has happened, whatever is recorded.
  *
  * Messages are passed from the last events to the root. An event with
  * children is integrated at the Gauss-Legendre nodes of each day before
  * `tend`, as epidisttree_quad_nodes(), and one without children in closed
  * form with the delay's distribution function. An event at or after `tend`
  * has every event below it after `tend` too, so its message adds the
  * probability of that and does not read its children.
  *
  * Only the days within a delay's maximum of the parent are summed, and the
  * delay between the nodes of two days depends on the days' difference only,
  * so a message between two events on the grid is a sum of one matrix
  * product for each difference.
  *
  * @param parent,pdelay Parent of each event, 0 for the root, and the
  *   delay into it.
  * @param order The pathway's events, each after its parent, then zeros.
  * @param Dk Maximum delay of each delay.
  * @param lag,tails From epidisttree_latent_lags() and
  *   epidisttree_latent_tails().
  * @param win Days of the root window, at most `tend` without a root curve.
  * @param growth Growth rate of the root.
  * @param pm Probability of each event's date being missing.
  * @param wq Probability of the root on each day from a root curve, or
  *   empty for a flat or growing root.
  * @param entry The event that puts a row in the line list, 0 for the root.
  *   It and the events before it have happened by `tend`.
  * @param tend Day the record is seen to, the end of its last day.
  * @return The log probability.
  * @ingroup epidisttree
  */
real epidisttree_latent_no_record(array[] int parent, array[] int pdelay,
                                  array[] int order, array[] int Dk,
                                  array[] matrix lag, array[] vector tails,
                                  int win, real growth, vector pm, vector wq,
                                  int entry, int tend) {
  int E = size(parent);
  int nq = rows(epidisttree_quad_nodes());
  vector[nq] un = epidisttree_quad_nodes()[:, 1];
  vector[nq] gw = epidisttree_quad_nodes()[:, 2];
  // Days on the grid. An event falls less than the delays' maxima after the
  // root window starts, so later days have no density.
  array[E] int span = rep_array(0, E);
  array[E] int n_children = rep_array(0, E);
  int L = 0;
  int n_act = 0;
  for (e in 1:E) {
    if (order[e] > 0) {
      n_act += 1;
      int ee = order[e];
      int p = parent[ee];
      span[ee] = p > 0 ? span[p] + Dk[pdelay[ee]] : win;
      L = max(L, span[ee]);
      if (p > 0) {
        n_children[p] += 1;
      }
    }
  }
  L = min(L, tend);
  int M = L * nq;
  // The product of the messages from an event's children on the grid.
  array[E] vector[M] at_x = rep_array(rep_vector(1, M), E);
  // The entry event and the events before it have happened by the end of the
  // record. The others can fall after it.
  array[E] int happened = epidisttree_latent_before_entry(entry, parent);
  for (e in 1:n_act) {
    int ee = order[n_act - e + 1];
    int p = parent[ee];
    vector[M] missed = at_x[ee] * pm[ee];
    if (p == 0) {
      // The root is on a day with the weight of the root curve, if there is
      // one, flat within the day.
      int curve = num_elements(wq) > 0;
      real out = 0;
      // A root curve can go on past the end of a row's record.
      if (!happened[ee] && tend < num_elements(wq)) {
        out = 1 - sum(wq[1:tend]);
      }
      int nr = min(M, win * nq);
      // The weight of each node, as the weight of its quadrature rule times
      // the root density at it.
      vector[nr] node_gw;
      vector[nr] node_x;
      for (j in 1:nr) {
        node_gw[j] = gw[(j - 1) % nq + 1];
        node_x[j] = (j - 1) %/% nq + un[(j - 1) % nq + 1];
      }
      if (curve) {
        vector[nr] node_q;
        for (j in 1:nr) {
          node_q[j] = wq[(j - 1) %/% nq + 1];
        }
        out += dot_product(node_gw .* node_q, missed[1:nr]);
      } else if (growth == 0) {
        out += dot_product(node_gw, missed[1:nr]) / win;
      } else {
        out += dot_product(
          node_gw .* exp(growth * node_x), missed[1:nr]
        ) * growth / expm1(growth * win);
      }
      return epidisttree_log(out);
    }
    // The message to the parent at each node of the grid.
    int k = pdelay[ee];
    int Dm = Dk[k];
    vector[M] val;
    if (n_children[ee] == 0) {
      val = rep_vector(pm[ee], M);
    } else {
      profile("lat_conv") {
        val = epidisttree_latent_conv(
          lag[k], to_matrix(missed, nq, L), min(Dm, L - 1) + 1
        );
      }
    }
    // The end of the record is within the delay's maximum of these days.
    for (d in max(0, tend - Dm):(L - 1)) {
      for (a in 1:nq) {
        real cdf = tails[k, (tend - d - 1) * nq + a];
        if (n_children[ee] == 0) {
          val[d * nq + a] *= cdf;
        }
        if (!happened[ee]) {
          val[d * nq + a] += 1 - cdf;
        }
      }
    }
    at_x[p] .*= val;
  }
  return negative_infinity();
}

/**
  * The most days from the root of a pathway to any of its events
  *
  * Delays are cut off at their maximum, so an event falls less than the sum
  * of the maxima on the way to it after the root.
  *
  * @param parent,pdelay,order,Dk As in epidisttree_latent_no_record().
  * @return The largest sum of maximum delays from the root to an event.
  * @ingroup epidisttree
  */
int epidisttree_latent_reach(array[] int parent, array[] int pdelay,
                             array[] int order, array[] int Dk) {
  array[size(parent)] int reach = rep_array(0, size(parent));
  for (e in order) {
    if (e > 0 && parent[e] > 0) {
      reach[e] = reach[parent[e]] + Dk[pdelay[e]];
    }
  }
  return max(reach);
}

/**
  * Index of a pathway, root window, last day and root curve in a list, 0 if
  * absent
  *
  * @param seen Pathway, root window, last day and root curve of each entry.
  * @param n Number of entries.
  * @param key Pathway, root window, last day and root curve to find.
  * @return The index, or 0.
  * @ingroup epidisttree
  */
int epidisttree_latent_find(array[,] int seen, int n, array[] int key) {
  for (j in 1:n) {
    if (seen[j, 1] == key[1] && seen[j, 2] == key[2]
        && seen[j, 3] == key[3] && seen[j, 4] == key[4]) {
      return j;
    }
  }
  return 0;
}
