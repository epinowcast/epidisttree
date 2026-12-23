// Stan functions that only the tests call.

/**
  * epidisttree_grid_ll() with every message built in the row
  *
  * @param dates,uppers,g,tobs,tref,win,ewin,pmf,cdf,perror,pu,kwt,kth,pmiss
  *   As in epidisttree_grid_ll().
  * @param pgrowth,root_prior,lq,active,parent,pdelay,order,depth,reach,D,entry
  *   As in epidisttree_grid_ll().
  * @param tcens As in epidisttree_grid_ll().
  * @return The log-likelihood.
  * @ingroup epidisttree
  */
real epidisttree_ll(array[] int dates, array[] int uppers, int g, int tobs,
                   int tref, int win, int ewin,
                   array[] vector pmf, array[] vector cdf, vector perror,
                   real pu, matrix kwt, vector kth, vector pmiss,
                   real pgrowth, int root_prior, vector lq,
                   array[,] int active, array[,] int parent,
                   array[,] int pdelay, array[,] int order,
                   array[] int depth, array[] int reach, int D, int entry,
                   int tcens) {
  vector[0] none;
  return epidisttree_grid_ll(
    dates, uppers, g, tobs, tref, win, ewin, pmf, cdf, perror, pu, kwt, kth,
    pmiss,
    pgrowth, root_prior,
    lq, append_row(0, cumulative_sum(exp(lq))), active, parent, pdelay,
    order, depth, reach, D, entry, none, 0, none, tcens
  );
}

/**
  * Likelihood of the roots after a row's latest recorded date
  *
  * A root after every recorded date makes every recorded date wrong, so the
  * likelihood of such roots depends only on which events are recorded. It is
  * the same for every row of a stratum with that pathway and pattern. A row
  * whose events have all occurred by its observation time `T`, with its latest
  * recorded date at least its reach before it, takes the roots on those last
  * days from here. A pending row takes the roots after its latest recorded
  * date. Entry `u` is the likelihood of the roots on the last `u` days before
  * `T`, so a row reads the entry for its number of days. The root window must
  * end at `T`, as as_epidist_tree_model() builds it.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param active Whether each event is in the pathway.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row. Above the number of events means recorded.
  * @param cf Output of epidisttree_cf_kinds() for the stratum.
  * @param entry Entry event, 0 for the root.
  * @param reach Latest an event can fall after the root, in days: the
  *   longest sum along a path of the maximum delays less one.
  * @param win Number of days the root can fall on, ending at `T`.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param D Maximum delay.
  * @return The prior-weighted likelihood of the roots on the last 1 to
  *   `reach` days before `T`.
  * @ingroup epidisttree
  */
vector epidisttree_all_wrong_tail(array[] vector pmf, array[] int parent,
                                 array[] int pdelay, array[] int order,
                                 array[] int active, array[,] int cfcol, int ri,
                                 matrix cf, int entry, int reach, int win,
                                 real pgrowth, int root_prior, vector lq,
                                 int D) {
  int E = size(parent);
  int n = min(reach, win);
  vector[reach] out = rep_vector(0, reach);
  if (n < 1) {
    return out;
  }
  vector[E] b = rep_vector(1, E);
  vector[E] pending = rep_vector(0, E);
  for (e in 1:E) {
    if (active[e]) {
      // Every recorded date is wrong, so each event gives its B coefficient.
      b[e] = cf[2, cfcol[ri, e]];
      pending[e] = cfcol[ri, e] <= E && e != entry;
    }
  }
  vector[n] hr = epidisttree_all_wrong_root(
    pmf, parent, pdelay, order, b, pending, n, D
  );
  vector[win] lw = epidisttree_root_lw_back(win, pgrowth, root_prior, lq);
  out[1:n] = cumulative_sum(exp(lw[1:n]) .* hr);
  // The root cannot fall before the window.
  if (n < reach) {
    out[(n + 1):reach] = rep_vector(out[n], reach - n);
  }
  return out;
}
