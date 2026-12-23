/**
  * Earliest and latest recorded dates below the root
  *
  * The messages to the root depend only on the dates below it.
  *
  * @param dates,uppers First and last day of each recorded date.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row. Above the number of events means recorded.
  * @param r The root.
  * @return {earliest, latest}, or {1, 0} when nothing below the root is
  *   recorded.
  * @ingroup epidisttree
  */
array[] int epidisttree_below_root_span(array[] int dates, array[] int uppers,
                                       array[,] int cfcol, int ri, int r) {
  int E = size(dates);
  array[2] int out = {epidisttree_inf_time(), -epidisttree_inf_time()};
  for (e in 1:E) {
    if (e != r && cfcol[ri, e] > E) {
      out[1] = min(out[1], dates[e]);
      out[2] = max(out[2], uppers[e]);
    }
  }
  if (out[1] > out[2]) {
    return {1, 0};
  }
  return out;
}

/**
  * Root days on which the closed-form messages of a row vary
  *
  * Further than the pathway's reach below every date recorded below the root,
  * or after them all, every message to the root is constant, unless the row is
  * pending. Then it also varies over the reach before its observation time.
  * These runs move with the dates below the root and the observation time, so
  * every row of a pattern has them at the same place relative to its earliest
  * date below the root.
  *
  * @param kmin,kmax Output of epidisttree_below_root_span().
  * @param tlim Observation time.
  * @param reach As in epidisttree_all_wrong_tail_closed().
  * @param pending Whether the row is pending.
  * @param tcut As in epidisttree_closed_ll(). A pending row's root takes no
  *   later day here, so its runs stop there.
  * @return Up to two sorted, disjoint runs of days {first, last}, an empty
  *   one with first > last.
  * @ingroup epidisttree
  */
array[,] int epidisttree_msg_runs(int kmin, int kmax, int tlim, int reach,
                                 int pending, int tcut) {
  int hi = pending ? tcut : epidisttree_inf_time();
  array[2, 2] int iv;
  iv[1] = kmin <= kmax ? {kmin - reach, min(kmax, hi)} : {1, 0};
  iv[2] = pending ? {tlim - reach + 1, min(tlim, hi)} : {1, 0};
  if (iv[1, 1] > iv[1, 2]) {
    iv[1] = iv[2];
    iv[2] = {1, 0};
  }
  if (iv[2, 1] <= iv[2, 2]) {
    if (iv[2, 1] < iv[1, 1]) {
      array[2] int tmp = iv[1];
      iv[1] = iv[2];
      iv[2] = tmp;
    }
    if (iv[2, 1] <= iv[1, 2] + 1) {
      iv[1, 2] = max(iv[1, 2], iv[2, 2]);
      iv[2] = {1, 0};
    }
  }
  return iv;
}

/**
  * Number of values epidisttree_closed_msgs() returns
  *
  * @param iv Output of epidisttree_msg_runs().
  * @param root_prior The root prior, as in the group description.
  * @return The number of values.
  * @ingroup epidisttree
  */
int epidisttree_msgs_size(array[,] int iv, int root_prior) {
  int sz = 3;
  for (j in 1:2) {
    int n = iv[j, 2] - iv[j, 1] + 1;
    if (n > 0) {
      sz += root_prior == 2 ? n : 2 * n + 1;
    }
  }
  return sz;
}

/**
  * Day a growing root prior's weights on a run are taken relative to
  *
  * The run's last day when the prior grows and its first when it declines,
  * so every relative weight is at most one.
  *
  * @param a,b First and last day of the run.
  * @param rho Growth rate of the root prior, 0 unless it grows.
  * @return The day.
  * @ingroup epidisttree
  */
int epidisttree_run_ref(int a, int b, real rho) {
  return rho >= 0 ? b : a;
}

/**
  * Days a child of the root's shared table covers
  *
  * The message of a child of the root and the leaf below it is constant
  * before a recorded date's delay can reach the root's day, and after the
  * latest record and the observation time. The table runs from the day
  * before the first of these to the day after the last, and has one entry
  * when nothing is recorded and there is no observation time.
  *
  * @param e,x The child of the root and the leaf below it, 0 for none.
  * @param dates,uppers,cfcol,ri The row's recorded dates and evidence
  *   coefficient columns, as in epidisttree_root_msg().
  * @param R The longest the delays into `e` and `x` can take together.
  * @param tlim The observation time, epidisttree_inf_time() for none.
  * @param max_shift Largest shift of an error kernel, 0 for none. A kernel
  *   moves the days the message varies on by up to this many either way.
  * @return The first day of the table and its length.
  * @ingroup epidisttree
  */
array[] int epidisttree_root_child_window(int e, int x, array[] int dates,
                                         array[] int uppers, array[,] int cfcol,
                                         int ri, int R, int tlim,
                                         int max_shift) {
  int E = size(dates);
  int rec_e = cfcol[ri, e] > E;
  int rec_x = x > 0 && cfcol[ri, x] > E;
  int pending = tlim < epidisttree_inf_time();
  if (!rec_e && !rec_x && !pending) {
    return {0, 1};
  }
  int lo = pending ? tlim : (rec_e ? dates[e] : dates[x]);
  int hi = pending ? tlim : (rec_e ? uppers[e] : uppers[x]);
  if (rec_e) {
    lo = min(lo, dates[e]);
    hi = max(hi, uppers[e]);
  }
  if (rec_x) {
    lo = min(lo, dates[x]);
    hi = max(hi, uppers[x]);
  }
  return {lo - R - 1 - max_shift, hi - lo + R + 3 + 2 * max_shift};
}

/**
  * A child of the root's message on a run of days, from its shared table
  *
  * The message of a child of the root, and the leaf below it, depends on
  * the root's day only through the days to their records. It is constant
  * before the first day of its table and from the last on, so a run of days
  * reads the table where it overlaps it and the end values elsewhere.
  *
  * @param store Vector holding the table from position `pos + 1`.
  * @param pos,len Position before the table in `store` and its length.
  * @param i0 Position in the table, from 0, of the run's first day. It is
  *   below 0 or from `len` on where the run starts outside the table.
  * @param n Number of days in the run.
  * @return The message on each day of the run.
  * @ingroup epidisttree
  */
vector epidisttree_root_child_run(vector store, int pos, int len, int i0,
                                 int n) {
  int n_before = min(n, max(0, -i0));
  int from = max(i0, 0);
  int n_mid = max(0, min(i0 + n - 1, len - 1) - from + 1);
  int n_after = n - n_before - n_mid;
  vector[n] out;
  if (n_before > 0) {
    out[1:n_before] = rep_vector(store[pos + 1], n_before);
  }
  if (n_mid > 0) {
    out[(n_before + 1):(n_before + n_mid)]
      = store[(pos + from + 1):(pos + from + n_mid)];
  }
  if (n_after > 0) {
    out[(n_before + n_mid + 1):n] = rep_vector(store[pos + len], n_after);
  }
  return out;
}

/**
  * Product of the messages of a pattern's children of the root on one day
  *
  * @param s Root date.
  * @param kt The table of each child of the root by position in
  *   `root_children`, as in epidisttree_closed_msgs(). A child without a table
  *   is built here.
  * @param store Vector holding the tables.
  * @param g,root_children,below,pair,pdelay,dates,uppers,cfcol,ri,cf,pmf,cdf
  *   As in epidisttree_root_msg().
  * @param conv,cconv,D,tlim,ks,ks2,max_shift As in epidisttree_root_msg().
  * @return The product of the messages.
  * @ingroup epidisttree
  */
real epidisttree_pattern_msg(int s, array[,] int kt, vector store, int g,
                            array[,] int root_children, array[,] int below,
                            array[,] int pair, array[,] int pdelay,
                            array[] int dates, array[] int uppers,
                            array[,] int cfcol, int ri, matrix cf,
                            array[] vector pmf, array[] vector cdf,
                            array[] vector conv, array[] vector cconv, int D,
                            int tlim, array[] vector ks, array[] vector ks2,
                            int max_shift) {
  int E = size(dates);
  array[E] int own = rep_array(1, E);
  real out = 1;
  for (j in 1:E) {
    if (kt[j, 2] > 0) {
      own[j] = 0;
      out *= store[kt[j, 1] + 1 + min(max(s - kt[j, 3], 0), kt[j, 2] - 1)];
    }
  }
  return out * epidisttree_root_msg(
    s, g, root_children, below, pair, pdelay, dates, uppers, cfcol, ri, cf, pmf,
    cdf, conv, cconv, D, tlim, ks, ks2, max_shift, own
  );
}

/**
  * Closed-form messages to the root that every row of a pattern shares
  *
  * The product of the messages to the root on each day of the runs of
  * epidisttree_msg_runs(), from epidisttree_root_msg_cached(), and its value on
  * the days before, between and after them, where it is constant. These depend
  * on the row's pathway, its dates relative to their earliest, its stratum and
  * its observation time when the row is pending. They do not depend on where
  * the row's root window falls, so rows that differ only in their calendar
  * position share them.
  *
  * A child of the root with a table in `kt` reads its message from the
  * table, which every pattern with the same child shares, rather than
  * building it again (epidisttree_root_child_table()).
  *
  * Under a root curve each run holds the product on each day. Otherwise
  * each run holds the product times exp(pgrowth (t - ref)), with `ref`
  * from epidisttree_run_ref(), and then the sums of those values from each
  * day to the end of the run, ending in 0. A row then sums a flat or
  * growing prior over a run with one lookup.
  *
  * @param iv Output of epidisttree_msg_runs().
  * @param g,root_children,below,pair,pdelay,dates,uppers,cfcol,ri,cf,pmf,cdf
  *   As in epidisttree_root_msg().
  * @param conv,cconv,D,tlim As in epidisttree_root_msg().
  * @param kfree As in epidisttree_root_msg_cached().
  * @param rho Growth rate of the root prior, 0 unless it grows.
  * @param root_prior The root prior, as in the group description.
  * @param ks,ks2,max_shift As in epidisttree_root_msg().
  * @param store,kt Vector holding the tables of the children of the root, and
  *   for each child by position in `root_children` the position before its
  *   table in `store`, its length and the day of its first entry. A length of 0
  *   is a child without a table.
  * @return The runs in order, then the product before the first run,
  *   between the runs (0 with one run) and after the last.
  * @ingroup epidisttree
  */
vector epidisttree_closed_msgs(array[,] int iv, int g,
                              array[,] int root_children, array[,] int below,
                              array[,] int pair, array[,] int pdelay,
                              array[] int dates, array[] int uppers,
                              array[,] int cfcol, int ri, matrix cf,
                              array[] vector pmf, array[] vector cdf,
                              array[] vector conv, array[] vector cconv, int D,
                              int tlim, array[] vector kfree, real rho,
                              int root_prior, array[] vector ks,
                              array[] vector ks2, int max_shift, vector store,
                              array[,] int kt) {
  int E = size(dates);
  int sz = epidisttree_msgs_size(iv, root_prior);
  vector[sz] out;
  int at = 0;
  // Children without a table, and the product of those with a constant one.
  array[E] int own = rep_array(0, E);
  int n_own = 0;
  int n_const = 0;
  real kconst = 1;
  for (j in 1:E) {
    if (kt[j, 2] == 0 && root_children[g, j] > 0) {
      own[j] = 1;
      n_own += 1;
    } else if (kt[j, 2] == 1) {
      n_const += 1;
      kconst *= store[kt[j, 1] + 1];
    }
  }
  // With no run the product is constant on every day.
  int last = iv[1, 1] <= iv[1, 2] ? iv[1, 2] : iv[1, 1] - 1;
  for (j in 1:2) {
    int n = iv[j, 2] - iv[j, 1] + 1;
    if (n < 1) {
      continue;
    }
    vector[n] m;
    int has = 0;
    if (n_own > 0) {
      m = epidisttree_root_msg_cached(
        iv[j, 1], n, g, root_children, below, pair, pdelay, dates, uppers,
        cfcol, ri, cf, pmf, cdf, conv, cconv, D, tlim, kfree, ks, ks2,
        max_shift, own
      );
      has = 1;
    }
    for (q in 1:E) {
      if (kt[q, 2] > 1) {
        vector[n] v = epidisttree_root_child_run(
          store, kt[q, 1], kt[q, 2], iv[j, 1] - kt[q, 3], n
        );
        m = has ? m .* v : v;
        has = 1;
      }
    }
    if (!has) {
      m = rep_vector(kconst, n);
    } else if (n_const > 0) {
      m = kconst * m;
    }
    if (root_prior == 2) {
      out[(at + 1):(at + n)] = m;
      at += n;
    } else {
      int ref = epidisttree_run_ref(iv[j, 1], iv[j, 2], rho);
      vector[n] mw = m .* exp(
        rho * linspaced_vector(n, iv[j, 1] - ref, iv[j, 2] - ref)
      );
      out[(at + 1):(at + n)] = mw;
      out[(at + n + 1):(at + 2 * n)] = reverse(cumulative_sum(reverse(mw)));
      out[at + 2 * n + 1] = 0;
      at += 2 * n + 1;
    }
    last = iv[j, 2];
  }
  out[sz - 2] = epidisttree_pattern_msg(
    iv[1, 1] - 1, kt, store, g, root_children, below, pair, pdelay, dates,
    uppers, cfcol, ri, cf, pmf, cdf, conv, cconv, D, tlim, ks, ks2, max_shift
  );
  out[sz - 1] = iv[2, 1] > iv[2, 2]
                  ? 0
                  : epidisttree_pattern_msg(
                    iv[1, 2] + 1, kt, store, g, root_children, below, pair,
                    pdelay, dates, uppers, cfcol, ri, cf, pmf, cdf, conv, cconv,
                    D, tlim, ks, ks2, max_shift
                  );
  out[sz] = epidisttree_pattern_msg(
    last + 1, kt, store, g, root_children, below, pair, pdelay, dates, uppers,
    cfcol, ri, cf, pmf, cdf, conv, cconv, D, tlim, ks, ks2, max_shift
  );
  return out;
}

/**
  * Table of the message of one child of the root, shared by patterns
  *
  * The message of a child of the root and the leaf below it, on `len` days
  * from `start`. Before the first day and from the last on the message is
  * constant, so the table is read past its ends as its end values. It
  * depends only on the child's delays, on its records and the leaf's
  * relative to each other, and on the observation time relative to them, so
  * every pattern of a stratum with the same child shares it.
  *
  * @param q Position of the child in `root_children`.
  * @param start,len First day of the table and its length.
  * @param g,root_children,below,pair,pdelay,dates,uppers,cfcol,ri,cf,pmf,cdf
  *   As in epidisttree_root_msg().
  * @param conv,cconv,D,tlim,ks,ks2,max_shift As in epidisttree_root_msg().
  * @return The message on each day.
  * @ingroup epidisttree
  */
vector epidisttree_root_child_table(int q, int start, int len, int g,
                                   array[,] int root_children,
                                   array[,] int below, array[,] int pair,
                                   array[,] int pdelay, array[] int dates,
                                   array[] int uppers, array[,] int cfcol,
                                   int ri, matrix cf, array[] vector pmf,
                                   array[] vector cdf, array[] vector conv,
                                   array[] vector cconv, int D, int tlim,
                                   array[] vector ks, array[] vector ks2,
                                   int max_shift) {
  int E = size(dates);
  array[E] int only = rep_array(0, E);
  only[q] = 1;
  array[0] vector[1] none;
  return epidisttree_root_msg_cached(
    start, len, g, root_children, below, pair, pdelay, dates, uppers, cfcol, ri,
    cf, pmf, cdf, conv, cconv, D, tlim, none, ks, ks2, max_shift, only
  );
}

/**
  * Sum over a free root's date from messages shared by its pattern
  *
  * For roots with more than two children, or a window the tables cannot
  * sum. Runs of days on which every message is constant are summed in
  * closed form. On the other days the messages are looked up from
  * epidisttree_closed_msgs(), so each row costs a sum over the days of its
  * window that fall in the runs. Under a root curve that is one dot
  * product with the curve's weights. A flat or growing prior is one lookup
  * of the run's sums, or a sum of its values when the window ends within
  * the run.
  *
  * @param lo,tc First and last day the root can take.
  * @param iv Output of epidisttree_msg_runs().
  * @param msgs Vector holding the output of epidisttree_closed_msgs().
  * @param off Position in `msgs` before its first value.
  * @param tref,win First day and number of days of the root window.
  * @param rho Growth rate of the root prior, 0 unless it grows.
  * @param root_prior The root prior, as in the group description.
  * @param lnorm Log normalising constant of a flat or growing root prior.
  * @param wq,cw The root curve's weights over its window and their running
  *   sums, starting at 0. Used when `root_prior` is 2.
  * @return The prior-weighted sum of the product of the messages.
  * @ingroup epidisttree
  */
real epidisttree_free_shared(int lo, int tc, array[,] int iv, vector msgs,
                            int off, int tref, int win, real rho,
                            int root_prior, real lnorm, vector wq,
                            vector cw) {
  int sz = epidisttree_msgs_size(iv, root_prior);
  real free = 0;
  int at = off;
  int next = lo;
  for (j in 1:2) {
    int s = iv[j, 1];
    int e = iv[j, 2];
    int n = e - s + 1;
    if (n < 1) {
      continue;
    }
    // The days before the run, where the product is constant.
    int gap_end = min(s - 1, tc);
    if (gap_end >= next) {
      free += epidisttree_root_wsum(
        next, gap_end, tref, win, rho, root_prior, lnorm, cw
      ) * msgs[off + sz - 3 + j];
    }
    int a = max(s, lo);
    int b = min(e, tc);
    if (a <= b) {
      if (root_prior == 2) {
        // The caller keeps the root's days within the curve's window.
        free += dot_product(
          wq[(a - tref + 1):(b - tref + 1)],
          msgs[(at + a - s + 1):(at + b - s + 1)]
        );
      } else {
        real part = b == e
                      ? msgs[at + n + a - s + 1]
                      : sum(msgs[(at + a - s + 1):(at + b - s + 1)]);
        int ref = epidisttree_run_ref(s, e, rho);
        free += exp(rho * (ref - tref - win + 1) - lnorm) * part;
      }
    }
    next = max(next, e + 1);
    at += root_prior == 2 ? n : 2 * n + 1;
  }
  if (next <= tc) {
    free += epidisttree_root_wsum(
      next, tc, tref, win, rho, root_prior, lnorm, cw
    ) * msgs[off + sz];
  }
  // Messages that round slightly below zero can make the sum negative.
  return free < 0 ? 0 : free;
}

/**
  * The root prior's weight times the messages to the root on one day
  *
  * Looks up a day of epidisttree_closed_msgs(), as epidisttree_free_shared()
  * reads them: on a run, or before, between or after the runs, where the
  * product is constant. A run of a flat or growing prior holds the product
  * times exp(pgrowth (t - ref)). The rest of the weight is the same for
  * every day of the run, so the growth is never divided out, which would
  * overflow on a long run.
  *
  * @param u Root date, within the root window.
  * @param iv Output of epidisttree_msg_runs().
  * @param msgs,off epidisttree_closed_msgs() from position `off + 1`.
  * @param tref,win First day and number of days of the root window.
  * @param rho Growth rate of the root prior, 0 unless it grows.
  * @param root_prior The root prior, as in the group description.
  * @param lnorm,lq As in epidisttree_root_lw().
  * @param wq As in epidisttree_free_shared().
  * @return The weight of day `u` times the product of its messages. Rounding
  *   below 0 gives 0, and a NaN is kept.
  * @ingroup epidisttree
  */
real epidisttree_weighted_msg(int u, array[,] int iv, vector msgs, int off,
                             int tref, int win, real rho, int root_prior,
                             real lnorm, vector lq, vector wq) {
  int sz = epidisttree_msgs_size(iv, root_prior);
  int at = off;
  // The product after the last run, unless `u` is before or on a run.
  real msg = msgs[off + sz];
  for (j in 1:2) {
    int s = iv[j, 1];
    int e = iv[j, 2];
    int n = e - s + 1;
    if (n < 1) {
      continue;
    }
    if (u < s) {
      msg = msgs[off + sz - 3 + j];
      break;
    }
    if (u <= e) {
      msg = msgs[at + u - s + 1];
      if (root_prior != 2) {
        int ref = epidisttree_run_ref(s, e, rho);
        // A ternary rather than fmax(), which would hide a NaN.
        return exp(rho * (ref - tref - win + 1) - lnorm)
               * (msg < 0 ? 0 : msg);
      }
      break;
    }
    at += root_prior == 2 ? n : 2 * n + 1;
  }
  real w = root_prior == 2
             ? wq[u - tref + 1]
             : exp(epidisttree_root_lw(
                 u, 1, tref, win, rho, root_prior, lnorm, lq
               )[1]);
  return w * (msg < 0 ? 0 : msg);
}

/**
  * Days after the first of the longest range among a row's recorded dates
  *
  * @param dates,uppers First and last day of each recorded date.
  * @param cfcol,ri As in epidisttree_below_root_span().
  * @param skip Event to leave out, 0 for none.
  * @return The number of days, 0 when every other recorded date of the row's
  *   pathway is a single day.
  * @ingroup epidisttree
  */
int epidisttree_range_days(array[] int dates, array[] int uppers,
                          array[,] int cfcol, int ri, int skip) {
  int E = size(dates);
  int out = 0;
  for (e in 1:E) {
    if (e != skip && cfcol[ri, e] > E) {
      out = max(out, uppers[e] - dates[e]);
    }
  }
  return out;
}

/**
  * Whether a closed-form row sums its root day by day
  *
  * The tables of epidisttree_free_table() sum over every day the root can
  * reach, so a window that starts after the first of them, or ends before
  * the latest record, is summed day by day. So is a root with more than
  * two children. A curve's weights depend on the calendar day, so a curve
  * is always summed day by day.
  *
  * @param tref,win First day and number of days of the root window.
  * @param tcut As in epidisttree_closed_ll().
  * @param min_obs,max_obs Earliest and latest recorded dates.
  * @param reach,depth The pathway's reach and depth.
  * @param n_root_children Number of children of the root.
  * @param root_prior The root prior, as in the group description.
  * @param max_shift Largest shift of an error kernel. The tables hold delay
  *   pmfs and CDFs only, so a row with a kernel is summed day by day.
  * @param ranged Whether a recorded date is a range of more than one day. The
  *   tables hold single dates, so the row is summed day by day.
  * @return 1 to sum day by day with epidisttree_free_shared(), 0 to use the
  *   tables.
  * @ingroup epidisttree
  */
int epidisttree_closed_window(int tref, int win, int tcut, int min_obs,
                             int max_obs, int reach, int depth,
                             int n_root_children, int root_prior, int max_shift,
                             int ranged) {
  int tc = min(tref + win - 1, tcut);
  return root_prior == 2 || n_root_children > 2
         || tref > min_obs - reach - depth || tc < max_obs
         || max_shift > 0 || ranged;
}

/**
  * Number of values epidisttree_grid_msgs() returns
  *
  * @param dates,g,tobs,active,order,depth,reach As in epidisttree_grid_ll().
  * @param max_shift Largest shift of an error kernel, as in epidisttree_grid().
  * @return The number of values.
  * @ingroup epidisttree
  */
int epidisttree_grid_size(array[] int dates, int g, int tobs,
                         array[,] int active, array[,] int order,
                         array[] int depth, array[] int reach, int max_shift) {
  array[3] int bounds = epidisttree_shared_grid(
    dates, epidisttree_recorded(dates, active[g]), order[g, 1],
    reach[g] + depth[g], tobs, max_shift
  );
  return max(0, bounds[2] - bounds[1] + 1);
}

/**
  * Message to the root of a grid row when every recorded date is wrong
  *
  * epidisttree_all_wrong_root() with each event's weight when every recorded
  * date is wrong, leaving out the root's own weight. It depends only on the
  * pathway and which events are recorded, so every row of a stratum with them
  * shares it.
  *
  * @param dates,g,pmf,perror,pu,pmiss,win,active,parent,pdelay,order,D,entry
  *   As in epidisttree_grid_ll(). The records are too far from the root for a
  *   kernel error.
  * @param L Number of days to compute, the pathway's reach plus one.
  * @return As epidisttree_all_wrong_root().
  * @ingroup epidisttree
  */
vector epidisttree_grid_tail(array[] int dates, int g, array[] vector pmf,
                            vector perror, real pu, vector pmiss, int win,
                            array[,] int active, array[,] int parent,
                            array[,] int pdelay, array[,] int order, int L,
                            int D, int entry) {
  int E = size(dates);
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  vector[E] b = epidisttree_all_wrong(
    obs, active[g], pmiss,
    epidisttree_log_err(perror, pu, rep_array(win, E))
  );
  vector[E] pending = rep_vector(0, E);
  for (e in 1:E) {
    pending[e] = active[g, e] && !obs[e] && e != entry;
  }
  b[order[g, 1]] = 1;
  return epidisttree_all_wrong_root(
    pmf, parent[g], pdelay[g], order[g], b, pending, L, D
  );
}

/**
  * Days a child of the root's table covers, whatever its depth
  *
  * As epidisttree_root_child_window(), for a child and all the events below it.
  * The table runs from one day more than the longest sum of delays down
  * the subtree before the first record in it or the observation time, to
  * one day after the last.
  *
  * @param e The child of the root.
  * @param g Pathway.
  * @param dates,obs Recorded dates and epidisttree_recorded() of the row.
  * @param parent,pdelay,order Pathway tree structure.
  * @param Dk Maximum delay of each delay.
  * @param tlim The observation time, epidisttree_inf_time() for none.
  * @param max_shift Largest shift of an error kernel, 0 for none. A kernel
  *   moves the days the message varies on by up to this many either way.
  * @return The first day of the table and its length, and the longest sum
  *   of delays below the root down the subtree.
  * @ingroup epidisttree
  */
array[] int epidisttree_subtree_window(int e, int g, array[] int dates,
                                      array[] int obs, array[,] int parent,
                                      array[,] int pdelay, array[,] int order,
                                      array[] int Dk, int tlim, int max_shift) {
  int E = size(dates);
  array[E] int since = rep_array(0, E);
  int reach = 0;
  int recorded = 0;
  int lo = epidisttree_inf_time();
  int hi = -epidisttree_inf_time();
  for (i in 2:E) {
    int v = order[g, i];
    if (v == 0) {
      break;
    }
    since[v] = since[parent[g, v]] + Dk[pdelay[g, v]];
    if (epidisttree_in_subtree(v, e, g, parent)) {
      reach = max(reach, since[v]);
      if (obs[v]) {
        recorded = 1;
        lo = min(lo, dates[v]);
        hi = max(hi, dates[v]);
      }
    }
  }
  int pending = tlim < epidisttree_inf_time();
  if (!recorded && !pending) {
    return {0, 1, reach};
  }
  if (pending) {
    lo = min(lo, tlim);
    hi = max(hi, tlim);
  }
  return {
    lo - reach - 1 - max_shift, hi - lo + reach + 3 + 2 * max_shift, reach
  };
}

/**
  * Table of the message of a child of the root and all below it, on the grid
  *
  * The grid pass of epidisttree_grid_msgs() for the subtree of one child of the
  * root, on the days of its table. A pending row has its grid end at its
  * observation time, as in epidisttree_grid_msgs(). Otherwise the grid runs a
  * reach past the table, so no message at a table day sees its end. Days of the
  * table past the grid take the last value, as roots later than the observation
  * time are not summed.
  *
  * @param e The child of the root.
  * @param start,len First day of the table and its length.
  * @param reach The subtree's longest sum of delays, from
  *   epidisttree_subtree_window().
  * @param g,dates,pmf,cdf,perror,pu,pmiss,active,parent,pdelay,order,D,entry
  *   As in epidisttree_grid_ll().
  * @param tlim The observation time, epidisttree_inf_time() for none.
  * @param win Number of days a wrong date can fall on.
  * @param kwt,kth,max_shift,tref As in epidisttree_quad_pass(). `max_shift` is
  *   0 without local errors.
  * @return The log message on each day of the table.
  * @ingroup epidisttree
  */
vector epidisttree_grid_root_child_table(int e, int start, int len, int reach,
                                        int g, array[] int dates, int tlim,
                                        array[] vector pmf, array[] vector cdf,
                                        vector perror, real pu, vector pmiss,
                                        array[,] int active,
                                        array[,] int parent,
                                        array[,] int pdelay, array[,] int order,
                                        int D, int entry, int win, matrix kwt,
                                        vector kth, int max_shift, int tref) {
  int E = size(dates);
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  int tend = tref + win - 1;
  int pending = tlim < epidisttree_inf_time();
  int n = pending ? min(len, tlim - start + 1) : len + reach;
  array[2, E] int sub = epidisttree_subtrees(obs, parent[g], order[g], entry);
  vector[E] log_err = epidisttree_log_err(perror, pu, rep_array(win, E));
  vector[E] log_ok = epidisttree_log_ok(perror, log_err);
  vector[E] log_kept = log1m(pmiss);
  vector[E] log_miss = log(pmiss);
  array[E] vector[n] incoming;
  for (v in 1:E) {
    incoming[v] = rep_vector(0, n);
  }
  int r = order[g, 1];
  for (i in 1:E) {
    int v = order[g, E - i + 1];
    if (v == 0 || parent[g, v] == 0
        || !epidisttree_in_subtree(v, e, g, parent)) {
      continue;
    }
    int k = pdelay[g, v];
    int ke = obs[v] ? max_shift : 0;
    vector[2 * ke + 1] kap;
    if (ke > 0) {
      kap = epidisttree_kernel_ev(
        dates[v], exp(log_kept[v]) * perror[v], kwt[1:ke], kth, tref, tend,
        tlim
      );
    }
    if (sub[1, v]) {
      vector[n] ev = epidisttree_evidence(
        n, start, dates[v], dates[v], obs[v], log_kept[v], log_err[v],
        log_ok[v], log_miss[v]
      );
      if (ke > 0) {
        ev = epidisttree_add_near(ev, start, dates[v] - ke, kap);
      }
      incoming[parent[g, v]] += epidisttree_inner_msg(
        incoming[v] + ev, pmf[k], cdf[k], D, sub[2, v]
      );
    } else {
      incoming[parent[g, v]] += epidisttree_leaf_msg(
        n, start, dates[v], dates[v], obs[v], v != entry, pmf[k], cdf[k], D,
        tlim, perror[v], pmiss[v], log_kept[v], log_err[v],
        ke > 0 ? epidisttree_smooth(kap, pmf[k]) : pmf[k], ke, tlim
      );
    }
  }
  vector[len] out;
  int m = min(len, n);
  out[1:m] = incoming[r][1:m];
  if (m < len) {
    out[(m + 1):len] = rep_vector(incoming[r][m], len - m);
  }
  return out;
}

/**
  * Messages to the root on the grid, from tables shared by patterns
  *
  * epidisttree_grid_msgs() as the sum of the tables of the children of the root
  * (epidisttree_grid_root_child_table()) read on the row's grid days.
  *
  * @param dates,g,tobs,active,order,depth,reach As in epidisttree_grid_ll().
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @param store Vector holding the tables.
  * @param kt For each child of the root by position in `root_children`, the
  *   position before its table in `store`, its length and its first day. A
  *   length of 0 is no table.
  * @return The log message on each day from the first grid day to the last
  *   root day of the grid, empty if nothing sets the grid.
  * @ingroup epidisttree
  */
vector epidisttree_grid_msgs_shared(array[] int dates, int g, int tobs,
                                   array[,] int active, array[,] int order,
                                   array[] int depth, array[] int reach,
                                   vector store, array[,] int kt,
                                   int max_shift) {
  array[size(dates)] int obs = epidisttree_recorded(dates, active[g]);
  array[3] int bounds = epidisttree_shared_grid(
    dates, obs, order[g, 1], reach[g] + depth[g], tobs, max_shift
  );
  int n = max(0, bounds[2] - bounds[1] + 1);
  vector[n] out = rep_vector(0, n);
  if (n == 0) {
    return out;
  }
  for (q in 1:size(dates)) {
    if (kt[q, 2] > 0) {
      out += epidisttree_root_child_run(
        store, kt[q, 1], kt[q, 2], bounds[1] - kt[q, 3], n
      );
    }
  }
  return out;
}

/**
  * Table of the message of a child of the root and all below it, with events
  * at the nodes of their day
  *
  * epidisttree_grid_root_child_table() through epidisttree_quad_pass(). The
  * table has a column of `len` days for each node of the root if the root is at
  * its nodes (epidisttree_within_day()), and one column otherwise.
  *
  * @param e,start,len,reach,g,dates,tlim,pmf,cdf,perror,pu,pmiss,active,parent
  *   As in epidisttree_grid_root_child_table().
  * @param pdelay,order,D,entry,win As in epidisttree_grid_root_child_table().
  * @param kern For each delay, the kernels from epidisttree_node_kernel().
  * @param kwt,kth,max_shift,tref As in epidisttree_grid_root_child_table().
  * @return The columns one after another.
  * @ingroup epidisttree
  */
vector epidisttree_quad_root_child_table(int e, int start, int len, int reach,
                                        int g, array[] int dates, int tlim,
                                        array[] vector pmf, array[] vector cdf,
                                        array[,] matrix kern, vector perror,
                                        real pu, vector pmiss,
                                        array[,] int active,
                                        array[,] int parent,
                                        array[,] int pdelay, array[,] int order,
                                        int D, int entry, int win, matrix kwt,
                                        vector kth, int max_shift, int tref) {
  int E = size(dates);
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  array[E] int sc = epidisttree_within_day(obs, active[g], parent[g], order[g]);
  int pending = tlim < epidisttree_inf_time();
  int n = pending ? min(len, tlim - start + 1) : len + reach;
  array[2, E] int sub = epidisttree_subtrees(obs, parent[g], order[g], entry);
  array[sc[order[g, 1]] ? cols(kern[1, 1]) : 1] vector[n] msgs
    = epidisttree_quad_pass(
    dates, dates, g, tlim, pmf, cdf, kern, perror, pu, kwt, kth, pmiss, parent,
    pdelay, order, D, entry, tref, win, max_shift, start, n, obs, sc, sub, e,
    tlim
  );
  int ncol = size(msgs);
  vector[len * ncol] out;
  int m = min(len, n);
  for (j in 1:ncol) {
    out[((j - 1) * len + 1):((j - 1) * len + m)] = msgs[j][1:m];
    if (m < len) {
      out[((j - 1) * len + m + 1):(j * len)] = rep_vector(msgs[j][m], len - m);
    }
  }
  return out;
}

/**
  * Messages to the root on the grid with events at the nodes of their day,
  * from tables shared by patterns
  *
  * epidisttree_quad_msgs() from the tables of
  * epidisttree_quad_root_child_table().
  *
  * @param dates,g,tobs,active,parent,order,depth,reach As in
  *   epidisttree_quad_msgs().
  * @param wroot The weights of the root's nodes.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @param store,kt As in epidisttree_grid_msgs_shared(), with each table
  *   holding a column of its length for each node of the root if the root
  *   is at its nodes.
  * @return As epidisttree_quad_msgs().
  * @ingroup epidisttree
  */
vector epidisttree_quad_msgs_shared(array[] int dates, int g, int tobs,
                                   array[,] int active, array[,] int parent,
                                   array[,] int order, array[] int depth,
                                   array[] int reach, vector wroot,
                                   int max_shift, vector store,
                                   array[,] int kt) {
  int E = size(dates);
  int Q = num_elements(wroot);
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  array[E] int sc = epidisttree_within_day(obs, active[g], parent[g], order[g]);
  array[3] int bounds = epidisttree_shared_grid(
    dates, obs, order[g, 1], reach[g] + depth[g], tobs, max_shift
  );
  int n = max(0, bounds[2] - bounds[1] + 1);
  int ncol = sc[order[g, 1]] ? Q : 1;
  array[ncol] vector[n] bel = rep_array(rep_vector(0, n), ncol);
  if (n == 0) {
    return bel[1];
  }
  for (q in 1:E) {
    if (kt[q, 2] > 0) {
      for (j in 1:ncol) {
        bel[j] += epidisttree_root_child_run(
          store, kt[q, 1] + (j - 1) * kt[q, 2], kt[q, 2],
          bounds[1] - kt[q, 3], n
        );
      }
    }
  }
  return sc[order[g, 1]] ? epidisttree_node_root(bel, wroot) : bel[1];
}
