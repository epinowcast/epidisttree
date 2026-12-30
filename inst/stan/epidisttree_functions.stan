/**
  * @defgroup epidisttree Line list likelihood with errors, censoring and truncation
  *
  * One individual's recorded event dates are explained by true dates on a
  * tree of delays. A recorded date is correct with probability 1 - perror,
  * which may differ by event. Otherwise its error family sets where it
  * falls: uniform over the `win` days of the root window, near the true
  * date (epidisttree_kernel_ev()) or a mixture of these. A recorded event
  * must have happened by the observation time and is recorded with
  * probability 1 - pmiss, which may differ by event. An unrecorded event is
  * missing or has not happened yet. An observation time of
  * epidisttree_inf_time() stands for none, so every event has happened.
  *
  * The true dates are summed out by passing messages from the leaves of the
  * tree to its root. For trees of depth one or two in which every event
  * below the root has at most one child, epidisttree_closed_ll() does this
  * in closed form from tables built once per stratum. Other trees use a
  * daily grid in epidisttree_grid_ll(). Dates are relative to the earliest
  * recorded date and epidisttree_missing_date() marks a missing one.
  *
  * The root event falls in a window of `win` days from `tref`. Its prior,
  * `root_prior`, is 0 for flat over the window, 1 for exponential growth
  * at rate `pgrowth` towards the window's last day, and 2 for the root
  * curve `lq`, the log prior of each day of the window
  * (epidisttree_root_lw()).
  *
  * These words have a set meaning throughout:
  * - A root child is an event whose parent is the root.
  * - The events of a row have all occurred when its latest recorded date is at
  *   least its pathway's reach, and any kernel's largest shift, before its
  *   observation time. The row is pending otherwise. An unrecorded event is
  *   pending when it may not have happened yet.
  * - All-wrong roots make every recorded date wrong. They are those after a
  *   pending row's latest recorded date, or in the last reach before the
  *   observation time of a row whose events have all occurred.
  * - A within-day event has its time within the day integrated over nodes
  *   (epidisttree_within_day()). A within-day row has such an event.
  * - A term is at the record when it has an event's true date at its recorded
  *   date, or on a day of its recorded range.
  *
  * Sources:
  * - Treating each recorded date as a mixture of right and wrong, with wrong
  *   dates uniform, follows chronofix by Ed Knock and Rebecca Nash (MIT
  *   licence, https://github.com/epic-ic/chronofix). chronofix samples the
  *   true dates and error indicators by MCMC. Here they are summed out, with
  *   right censoring and truncation by the observation time.
  * - Summing out the dates leaf to root is the sum-product algorithm on a
  *   tree (Pearl 1988, Probabilistic Reasoning in Intelligent Systems;
  *   Kschischang, Frey and Loeliger 2001, doi:10.1109/18.910572).
  * - The daily delay pmfs come from primarycensored
  *   (doi:10.5281/zenodo.13632839) and are built in the lpmf in
  *   tree_lpmf.stan.
  * - epidisttree_convolve() follows the dot-product convolution of EpiNow2
  *   (see that function).
  * - Building each delay quantity once per stratum of rows that share their
  *   parameters, and looking it up from every row, is the idea behind the
  *   aggregation of epidist's marginal model (R/marginal_model.R, epidist
  *   1.0.0, MIT licence). The closed-form tables here are written afresh.
  */

/**
  * Log of a probability that may be 0
  *
  * A probability that is 0, or rounds to below it, is taken as impossible
  * and gives -inf, as in the R reference. The branch keeps the gradient
  * finite, where the derivative of log(0) times a zero adjoint would be NaN.
  * A pmf that underflows to 0, a record about 37 standard deviations into a
  * delay's tail, is impossible in the same way. Only a row with no error
  * probability has nothing to fall back on there.
  *
  * @param x Probability.
  * @return log(x), -inf if `x` is not above 0, or NaN if `x` is NaN, so a
  *   broken pmf is not hidden.
  * @ingroup epidisttree
  */
real epidisttree_log(real x) {
  if (is_nan(x)) {
    return not_a_number();
  }
  return x > 0 ? log(x) : negative_infinity();
}

/**
  * Log of a sum of exponentials, where every term may be impossible
  *
  * log_sum_exp() of terms that are all -inf is -inf, but its gradient is
  * NaN. This returns -inf with no dependence on the terms in that case.
  *
  * @param x Log terms.
  * @return log(sum(exp(x))), or -inf if every term is -inf.
  * @ingroup epidisttree
  */
real epidisttree_log_sum_exp(vector x) {
  if (max(x) == negative_infinity()) {
    return negative_infinity();
  }
  return log_sum_exp(x);
}

/**
  * Daily delay distribution function
  *
  * @param cdf Cumulative delay pmf over 0 to D - 1 days.
  * @param x Delay in days.
  * @param D Maximum delay.
  * @return P(delay <= x).
  * @ingroup epidisttree
  */
real epidisttree_dcdf(vector cdf, int x, int D) {
  if (x < 0) {
    return 0;
  }
  if (x >= D - 1) {
    return 1;
  }
  return cdf[x + 1];
}

/**
  * Daily probability that a delay is longer
  *
  * 1 less the distribution function, or where that is above `1 - 1e-4` the
  * sum of the pmf from its far end. The difference loses its precision there,
  * and rounds to 0 for a delay much longer than usual.
  *
  * @param pmf Daily delay pmf over 0 to D - 1 days.
  * @param cdf Its cumulative sum.
  * @param x Delay in days.
  * @param D Maximum delay.
  * @return P(delay > x).
  * @ingroup epidisttree
  */
real epidisttree_dccdf(vector pmf, vector cdf, int x, int D) {
  if (x < 0) {
    return 1;
  }
  if (x >= D - 1) {
    return 0;
  }
  if (cdf[x + 1] > 1 - 1e-4) {
    return sum(pmf[(x + 2):D]);
  }
  return 1 - cdf[x + 1];
}

/**
  * Daily probabilities that a delay is longer, on every day
  *
  * @param pmf Daily delay pmf over 0 to D - 1 days.
  * @return P(delay > x) for x from 0 to D - 1, summed from the far end as in
  *   epidisttree_dccdf().
  * @ingroup epidisttree
  */
vector epidisttree_tail(vector pmf) {
  int D = num_elements(pmf);
  return append_row(reverse(cumulative_sum(reverse(pmf[2:D]))), 0);
}

/**
  * Daily delay probability mass
  *
  * @param pmf Delay pmf over 0 to D - 1 days.
  * @param x Delay in days.
  * @param D Maximum delay.
  * @return P(delay = x).
  * @ingroup epidisttree
  */
real epidisttree_dpmf(vector pmf, int x, int D) {
  if (x < 0 || x > D - 1) {
    return 0;
  }
  return pmf[x + 1];
}

/**
  * Probability mass of a delay over a range of days
  *
  * @param pmf Delay pmf over 0 to D - 1 days.
  * @param a,b First and last delay in days.
  * @param D Maximum delay.
  * @return P(a <= delay <= b), summed from the pmf.
  * @ingroup epidisttree
  */
real epidisttree_pmf_range(vector pmf, int a, int b, int D) {
  int from = max(a, 0);
  int to = min(b, D - 1);
  if (to < from) {
    return 0;
  }
  return sum(pmf[(from + 1):(to + 1)]);
}

/**
  * Whether a row needs the full grid and its own messages
  *
  * A row censored before its observation time sums every root of its
  * window, as does a row with a recorded date known only to a range of
  * days.
  *
  * @param tcens,tobs Censoring and observation times.
  * @param dates,uppers First and last day of each recorded date.
  * @param obs Output of epidisttree_recorded().
  * @return 1 if the row needs the full grid, 0 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_full_row(int tcens, int tobs, array[] int dates,
                        array[] int uppers, array[] int obs) {
  if (tcens < tobs) {
    return 1;
  }
  for (e in 1:size(dates)) {
    if (obs[e] && uppers[e] > dates[e]) {
      return 1;
    }
  }
  return 0;
}

/**
  * Daily pmf of a delay, truncated to 0 to D - 1 days
  *
  * The primary event censored pmf of primarycensored with a one day primary
  * and secondary window. The delay must have positive support.
  *
  * @param D Maximum delay.
  * @param dist_id primarycensored delay distribution identifier.
  * @param params Delay parameters.
  * @param primary_id primarycensored primary distribution identifier.
  * @param primary_params Primary distribution parameters.
  * @return The pmf over 0 to D - 1 days.
  * @ingroup epidisttree
  */
vector epidisttree_delay_pmf(data int D, data int dist_id,
                            array[] real params, data int primary_id,
                            array[] real primary_params) {
  return primarycensored_sone_pmf_vectorized(
    D - 1, 0, D, dist_id, params, 1, primary_id, primary_params
  );
}

/**
  * Upper tail of a delay at a lag
  *
  * One minus the distribution function rounds to 0 for a delay much longer
  * than usual, and this does not.
  *
  * @param x Lag in days, above 0.
  * @param dist_id,params As in epidisttree_delay_pmf(), for a lognormal,
  *   gamma, Weibull, exponential or generalised gamma delay.
  * @param day_level As in epidisttree_delay_cum(). If 1, the lag is one
  *   where epidisttree_has_tail() is 1.
  * @return The probability the delay is above `x`.
  * @ingroup epidisttree
  */
real epidisttree_delay_tail(data real x, data int dist_id,
                           array[] real params, data int day_level) {
  if (day_level) {
    return exp(primarycensored_uniform_lccdf(x | dist_id, params, 1));
  }
  if (dist_id == 1) {
    // The inverse of a lognormal delay is lognormal.
    return exp(dist_lcdf(inv(x) | {-params[1], params[2]}, 1));
  }
  if (dist_id == 2) {
    return exp(
      gamma_lcdf_lccdf_logx(log(x) + log(params[2]), params[1])[2]
    );
  }
  if (dist_id == 3) {
    // The gradient is not finite once the cumulative hazard overflows.
    return exp(-exp(fmin(700, params[1] * (log(x) - log(params[2])))));
  }
  if (dist_id == 4) {
    return exp(-params[1] * x);
  }
  return exp(
    gamma_lcdf_lccdf_logx(
      params[1] * (log(x) - log(params[2])), params[3]
    )[2]
  );
}

/**
  * Whether epidisttree_delay_tail() applies at a lag
  *
  * It always does for a parent at an exact time. For a parent integrated
  * over its day, primarycensored has the upper tail of three families with
  * a uniform primary event, at lags above their mean.
  *
  * @param x,dist_id,params,primary_id,day_level As in
  *   epidisttree_delay_cum().
  * @return 1 if it does, 0 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_has_tail(data real x, data int dist_id, array[] real params,
                        data int primary_id, data int day_level) {
  return !day_level
         || (check_for_uniform_survival(dist_id, primary_id)
             && check_uniform_survival_delay(x, dist_id, params, 1));
}

/**
  * Distribution function of a delay at a lag
  *
  * With `day_level` the delay is primary event censored over the parent's
  * day, so the lag is from the start of the parent's day. Otherwise the
  * parent is at an exact time and it is the delay's own distribution
  * function. Both are 0 at lags of 0 or less.
  *
  * With `far` it is less 1, from the upper tail. The difference of two such
  * values is the same, and keeps its precision when both are close to 1.
  *
  * @param x Lag in days.
  * @param dist_id,params,primary_id,primary_params As in
  *   epidisttree_delay_pmf().
  * @param day_level Whether the parent's time within its day is integrated
  *   out by the primary event distribution.
  * @param far Whether to take the upper tail.
  * @return The probability the delay is at most `x`, less 1 if `far`.
  * @ingroup epidisttree
  */
real epidisttree_delay_cum(data real x, data int dist_id,
                          array[] real params, data int primary_id,
                          array[] real primary_params, data int day_level,
                          int far) {
  if (far) {
    return -epidisttree_delay_tail(x, dist_id, params, day_level);
  }
  if (x <= 0) {
    return 0;
  }
  if (day_level) {
    return primarycensored_cdf(
      x | dist_id, params, 1, 0, positive_infinity(), primary_id,
      primary_params
    );
  }
  return exp(dist_lcdf(x | params, dist_id));
}

/**
  * Probabilities of the lags of a delay between two events' times
  *
  * An event whose time within its day is shared by the delay into it and
  * the delays out of it is at one of `Q` nodes of the day. The delay's
  * probability of each lag in days, and each child node, given the parent
  * at an exact time `from` within its day, or with its time integrated out
  * if `from` is negative. A child that has no nodes falls in a day, with
  * the exact difference of the distribution function over the day. A child
  * at the nodes falls in a small interval around each, so a lag of nearly
  * zero is a difference of the distribution function and not a density.
  * The probabilities are divided by their sum, which truncates the delay
  * at `D` days.
  *
  * @param D Maximum delay.
  * @param dist_id,params,primary_id,primary_params As in
  *   epidisttree_delay_pmf().
  * @param from The parent's time within its day, in `[0, 1)`, or -1 for a
  *   parent that is not at a node.
  * @param u,glw Nodes of the day and their Gauss-Legendre weights.
  * @param to_nodes Whether the child is at the nodes. If not, the matrix
  *   has one column.
  * @return A matrix with a row for each lag from 0 to `D - 1` and a column
  *   for each child node. A child that has no nodes has its day in the
  *   first column, and the others are 0.
  * @ingroup epidisttree
  */
matrix epidisttree_node_kernel(data int D, data int dist_id,
                              array[] real params, data int primary_id,
                              array[] real primary_params, data real from,
                              data vector u, data vector glw,
                              data int to_nodes) {
  int cols = to_nodes ? num_elements(u) : 1;
  int day_level = from < 0;
  matrix[D, num_elements(u)] out = rep_matrix(0, D, num_elements(u));
  // Once a lag is in the far tail, so are the later ones.
  array[cols] int far = rep_array(0, cols);
  // The lags are built from data in place, as an argument that is a local
  // variable counts as depending on the parameters.
  if (to_nodes) {
    for (l in 1:D) {
      for (j in 1:cols) {
        real below = epidisttree_delay_cum(
          l - 1 + u[j] - glw[j] / 8 - (day_level ? 0 : from), dist_id,
          params, primary_id, primary_params, day_level, far[j]
        );
        if (below > 1 - 1e-4
            && epidisttree_has_tail(
              l - 1 + u[j] - glw[j] / 8 - (day_level ? 0 : from), dist_id,
              params, primary_id, day_level
            )) {
          far[j] = 1;
          below = epidisttree_delay_cum(
            l - 1 + u[j] - glw[j] / 8 - (day_level ? 0 : from), dist_id,
            params, primary_id, primary_params, day_level, 1
          );
        }
        // The weight of a child's node is its Gauss-Legendre weight over
        // the width of the interval.
        out[l, j] = 4 * (
          epidisttree_delay_cum(
            l - 1 + u[j] + glw[j] / 8 - (day_level ? 0 : from), dist_id,
            params, primary_id, primary_params, day_level, far[j]
          ) - below
        );
      }
    }
  } else {
    // Consecutive lags share an end of their interval, so each distribution
    // function is evaluated once.
    real prev = epidisttree_delay_cum(
      -(day_level ? 0 : from), dist_id, params, primary_id, primary_params,
      day_level, 0
    );
    for (l in 1:D) {
      if (prev > 1 - 1e-4
          && epidisttree_has_tail(
            l - 1 - (day_level ? 0 : from), dist_id, params, primary_id,
            day_level
          )) {
        far[1] = 1;
        prev = epidisttree_delay_cum(
          l - 1 - (day_level ? 0 : from), dist_id, params, primary_id,
          primary_params, day_level, 1
        );
      }
      real cur = epidisttree_delay_cum(
        l - (day_level ? 0 : from), dist_id, params, primary_id,
        primary_params, day_level, far[1]
      );
      out[l, 1] = cur - prev;
      prev = cur;
    }
  }
  return out / sum(out);
}

/**
  * Share out the exact probability of each day between the child's nodes
  *
  * The nodes miss some of a day over which the delay's density changes fast,
  * as one with much of its density near 0 does on its first day. Each node
  * keeps its share of the day, and the shares add up to the day's
  * probability.
  *
  * @param kern Probabilities of the child's nodes from
  *   epidisttree_node_kernel(), a row for each day. Rounding can take one
  *   below 0, and it then counts as 0.
  * @param day The probability of each day, from the same parent.
  * @return `kern` with rows that add up to `day`.
  * @ingroup epidisttree
  */
matrix epidisttree_share_days(matrix kern, vector day) {
  int D = rows(kern);
  int Q = cols(kern);
  matrix[D, Q] pos = kern;
  if (min(kern) < 0) {
    pos = fmax(kern, 0);
  }
  vector[D] total = pos * rep_vector(1, Q);
  vector[D] scale = rep_vector(0, D);
  // The gradient of a ratio is not finite once the square of `total` rounds to
  // 0, so the ratio is taken on the log scale.
  for (l in 1:D) {
    if (total[l] > 0 && day[l] > 0) {
      scale[l] = exp(log(day[l]) - log(total[l]));
    }
  }
  return diag_pre_multiply(scale, pos);
}

/**
  * Log normalising constant of the exponential growth root prior
  *
  * @param r Daily growth rate.
  * @param win Number of days a root event can fall on.
  * @return log(sum_{k = 0}^{win - 1} exp(-r k)).
  * @ingroup epidisttree
  */
real epidisttree_root_lnorm(real r, int win) {
  if (win <= 1) {
    return 0;
  }
  // log1m_exp(-r) is -inf at r = 0, so exactly 0 needs its own branch. Its
  // zero gradient applies only there.
  if (r == 0) {
    return log(win);
  }
  // With decline the largest weight, exp(-r (win - 1)), is factored out so
  // the sum cannot overflow.
  if (r < 0) {
    return -r * (win - 1) + epidisttree_root_lnorm(-r, win);
  }
  return log1m_exp(-r * win) - log1m_exp(-r);
}

/**
  * Log weight of the root prior on a run of days
  *
  * @param a First day, relative to the row's anchor.
  * @param n Number of days.
  * @param tref,win First day and number of days of the root window.
  * @param rho Growth rate of the root prior, 0 unless it grows.
  * @param root_prior The root prior, as in the group description.
  * @param lnorm epidisttree_root_lnorm(rho, win), which normalises a flat or
  *   growing prior.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @return The log weight of each day, negative infinity outside the
  *   window.
  * @ingroup epidisttree
  */
vector epidisttree_root_lw(int a, int n, int tref, int win, real rho,
                          int root_prior, real lnorm, vector lq) {
  // Days `j0` to `j1` of the run are in the window.
  int j0 = max(1, tref - a + 1);
  int j1 = min(n, tref + win - a);
  if (j1 < j0) {
    return rep_vector(negative_infinity(), n);
  }
  vector[n] lw;
  if (j0 > 1) {
    lw[1:(j0 - 1)] = rep_vector(negative_infinity(), j0 - 1);
  }
  if (j1 < n) {
    lw[(j1 + 1):n] = rep_vector(negative_infinity(), n - j1);
  }
  if (root_prior == 2) {
    lw[j0:j1] = lq[(a + j0 - tref):(a + j1 - tref)];
  } else {
    // A growing prior is relative to the last day of the window.
    lw[j0:j1] = rho * linspaced_vector(
      j1 - j0 + 1, a + j0 - tref - win, a + j1 - tref - win
    ) - lnorm;
  }
  return lw;
}

/**
  * Log root prior weight on each day before the end of the root window
  *
  * @param win Number of days in the root window.
  * @param rho,root_prior,lq As in epidisttree_root_lw().
  * @return The log weight of the root falling 0 to win - 1 days before
  *   the last day of the window.
  * @ingroup epidisttree
  */
vector epidisttree_root_lw_back(int win, real rho, int root_prior,
                               vector lq) {
  return reverse(epidisttree_root_lw(
    0, win, 0, win, rho, root_prior, epidisttree_root_lnorm(rho, win), lq
  ));
}

/**
  * Which events of a pathway have a recorded date
  *
  * @param dates Recorded dates, epidisttree_missing_date() if missing.
  * @param active Whether each event is in the individual's pathway.
  * @return 1 for each recorded event in the pathway, 0 otherwise.
  * @ingroup epidisttree
  */
array[] int epidisttree_recorded(array[] int dates, array[] int active) {
  int E = size(dates);
  array[E] int obs;
  for (e in 1:E) {
    obs[e] = active[e] == 1 && dates[e] != epidisttree_missing_date();
  }
  return obs;
}

/**
  * The daily grid an individual's true dates are summed over
  *
  * The root is summed day by day on the grid from `span + max_shift` days
  * before the earliest recorded date, or the window's start if later, to
  * `max_shift` days after the latest recorded date. Every true date below such
  * a root lies within `span` days of it. The grid stops at the observation
  * time. Roots outside the grid make every recorded date wrong and too far from
  * its true date to be a local error. They are summed in epidisttree_grid_ll()
  * without the grid.
  *
  * @param dates Recorded dates.
  * @param obs Output of epidisttree_recorded().
  * @param span The pathway's reach plus its depth, more than the latest an
  *   event can fall after the root.
  * @param tobs Observation time.
  * @param wstart,wend First and last day of the root window.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @return {first grid day, last root day, last grid day}.
  * @ingroup epidisttree
  */
array[] int epidisttree_grid(array[] int dates, array[] int obs, int span,
                            int tobs, int wstart, int wend, int max_shift) {
  int min_obs = epidisttree_inf_time();
  int max_obs = -epidisttree_inf_time();
  for (e in 1:size(dates)) {
    if (obs[e]) {
      min_obs = min(min_obs, dates[e]);
      max_obs = max(max_obs, dates[e]);
    }
  }
  int rhi = min(wend, max_obs + max_shift);
  int hi = rhi + span;
  return {
    max(wstart, min_obs - span - max_shift), rhi, min(tobs, hi)
  };
}

/**
  * The daily grid of a row censored before its observation time
  *
  * Every root of the window is on the grid, so no root is summed off it.
  * The shortcuts for roots off the grid assume every event has happened
  * by the observation time or that none has, which a censoring time before
  * it breaks.
  *
  * @param span The pathway's reach plus its depth.
  * @param tobs Observation time.
  * @param wstart,wend First and last day of the root window.
  * @return {first grid day, last root day, last grid day}.
  * @ingroup epidisttree
  */
array[] int epidisttree_full_grid(int span, int tobs, int wstart, int wend) {
  int rhi = min(wend, tobs);
  return {wstart, rhi, min(tobs, rhi + span)};
}

/**
  * Recorded events that set a row's grid
  *
  * Without local errors the grid follows the recorded dates below the root,
  * and the root adds its own evidence row by row. A local error spreads the
  * root's evidence over nearby days, so then the root's date sets the grid
  * too.
  *
  * @param obs Output of epidisttree_recorded().
  * @param r The root event.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @return `obs`, with the root unrecorded when `max_shift` is 0.
  * @ingroup epidisttree
  */
array[] int epidisttree_grid_records(array[] int obs, int r, int max_shift) {
  array[size(obs)] int out = obs;
  if (max_shift == 0) {
    out[r] = 0;
  }
  return out;
}

/**
  * The daily grid that rows with different root windows share
  *
  * epidisttree_grid() with no root window to cut it and roots up to the
  * observation time.
  *
  * @param dates Recorded dates.
  * @param obs Output of epidisttree_recorded().
  * @param r The root event.
  * @param span,tobs,max_shift As in epidisttree_grid().
  * @return As epidisttree_grid().
  * @ingroup epidisttree
  */
array[] int epidisttree_shared_grid(array[] int dates, array[] int obs, int r,
                                   int span, int tobs, int max_shift) {
  return epidisttree_grid(
    dates, epidisttree_grid_records(obs, r, max_shift), span, tobs,
    -epidisttree_inf_time(), tobs, max_shift
  );
}

/**
  * The daily grid a row's messages are built on
  *
  * epidisttree_full_grid() for a row that needs every root of its window
  * (epidisttree_full_row()), and epidisttree_shared_grid() otherwise.
  *
  * @param dates,uppers First and last day of each recorded date.
  * @param obs Output of epidisttree_recorded().
  * @param r The root event.
  * @param span,tobs,max_shift As in epidisttree_grid().
  * @param tref,win First day and number of days of the row's window.
  * @param tcens Censoring time.
  * @return As epidisttree_grid().
  * @ingroup epidisttree
  */
array[] int epidisttree_msgs_grid(array[] int dates, array[] int uppers,
                                 array[] int obs, int r, int span, int tobs,
                                 int tref, int win, int tcens, int max_shift) {
  if (epidisttree_full_row(tcens, tobs, dates, uppers, obs)) {
    return epidisttree_full_grid(span, tobs, tref, tref + win - 1);
  }
  return epidisttree_shared_grid(dates, obs, r, span, tobs, max_shift);
}

/**
  * Which events have children and which are known to have happened
  *
  * An event has happened by the observation time if it or an event below it
  * is recorded, or if it is the entry event or above it.
  *
  * @param obs Output of epidisttree_recorded().
  * @param parent Parent event of each event, 0 for the root.
  * @param order Events in topological order, root first, padded with 0.
  * @param entry Entry event, 0 for the root.
  * @return Two rows: whether each event has a child, and whether it is known
  *   to have happened.
  * @ingroup epidisttree
  */
array[,] int epidisttree_subtrees(array[] int obs, array[] int parent,
                                 array[] int order, int entry) {
  int E = size(obs);
  array[2, E] int out;
  out[1] = rep_array(0, E);
  out[2] = obs;
  for (i in 1:E) {
    int e = order[E - i + 1];
    if (e > 0 && parent[e] > 0) {
      out[1, parent[e]] = 1;
      out[2, parent[e]] = out[2, parent[e]] || out[2, e];
    }
  }
  int a = entry;
  while (a > 0) {
    out[2, a] = 1;
    a = parent[a];
  }
  return out;
}

/**
  * Weights of an error kernel over shifts of 1 to `max_shift` days
  *
  * @param kind 2 for a Laplace kernel, `exp(-k / size)`, and 3 for a normal
  *   kernel, `exp(-k^2 / (2 size^2))`.
  * @param size The kernel's scale or standard deviation in days.
  * @param max_shift Largest shift.
  * @return Entry `k` is the weight of a shift of `k` days.
  * @ingroup epidisttree
  */
vector epidisttree_error_w(int kind, real size, int max_shift) {
  if (max_shift == 0) {
    return rep_vector(0, 0);
  }
  vector[max_shift] k = linspaced_vector(max_shift, 1, max_shift);
  if (kind == 2) {
    return exp(-k / size);
  }
  return exp(-square(k) / (2 * square(size)));
}

/**
  * Mixing weight of the uniform error family
  *
  * @param eta Linear predictor of each error family's mixing weight, 0 for
  *   the first, which is the reference of a softmax.
  * @param kind Each error family: 1 uniform, 2 Laplace, 3 normal.
  * @return The mixing weight of the uniform family, 0 without one.
  * @ingroup epidisttree
  */
real epidisttree_error_pu(vector eta, array[] int kind) {
  vector[size(kind)] th = softmax(eta);
  real pu = 0;
  for (c in 1:size(kind)) {
    if (kind[c] == 1) {
      pu += th[c];
    }
  }
  return pu;
}

/**
  * Mixing weight of each error kernel
  *
  * @param eta,kind As in epidisttree_error_pu().
  * @return The mixing weight of each family that is not uniform, in order.
  * @ingroup epidisttree
  */
vector epidisttree_error_kth(vector eta, array[] int kind) {
  vector[size(kind)] th = softmax(eta);
  int nk = 0;
  for (c in 1:size(kind)) {
    nk += kind[c] != 1;
  }
  vector[nk] out;
  int m = 0;
  for (c in 1:size(kind)) {
    if (kind[c] != 1) {
      m += 1;
      out[m] = th[c];
    }
  }
  return out;
}

/**
  * Weights of each shift of each error kernel
  *
  * @param kind As in epidisttree_error_pu().
  * @param scale Each family's kernel scale or standard deviation in days,
  *   not read for the uniform family.
  * @param max_shift Largest shift.
  * @return One column per family that is not uniform, from
  *   epidisttree_error_w().
  * @ingroup epidisttree
  */
matrix epidisttree_error_kwt(array[] int kind, vector scale, int max_shift) {
  int nk = 0;
  for (c in 1:size(kind)) {
    nk += kind[c] != 1;
  }
  matrix[max_shift, nk] out;
  int m = 0;
  for (c in 1:size(kind)) {
    if (kind[c] != 1) {
      m += 1;
      out[:, m] = epidisttree_error_w(kind[c], scale[c], max_shift);
    }
  }
  return out;
}

/**
  * Log-likelihood of an individual over its possible pathways
  *
  * The likelihood of each possible pathway weighted by its probability,
  * over the probability of being in the line list averaged over every
  * pathway, so the pathway is a categorical outcome of the model.
  *
  * @param lpp Log probability of each pathway.
  * @param path Pathway of each of the individual's components.
  * @param possible Whether each component's pathway is possible for the
  *   individual.
  * @param lpc Log-likelihood of each component, not read where it is not
  *   possible.
  * @param lnc Log normalising constant of each component's pathway.
  * @return The log-likelihood.
  * @ingroup epidisttree
  */
real epidisttree_path_mix(vector lpp, array[] int path,
                         array[] int possible, vector lpc, vector lnc) {
  int n = size(path);
  vector[n] num = rep_vector(negative_infinity(), n);
  vector[n] den;
  for (j in 1:n) {
    den[j] = lpp[path[j]] + lnc[j];
    if (possible[j]) {
      num[j] = lpp[path[j]] + lpc[j];
    }
  }
  return epidisttree_log_sum_exp(num) - log_sum_exp(den);
}

/**
  * Largest shift of an error kernel in a row
  *
  * @param perror,pu,kwt As in epidisttree_grid_ll().
  * @param win Number of days a wrong date can fall on. A shift is less
  *   than it.
  * @return The largest shift, 0 without a kernel.
  * @ingroup epidisttree
  */
int epidisttree_error_max_shift(vector perror, real pu, matrix kwt, int win) {
  // A ternary, as min() has no overload for rows() and an int in C++.
  int nr = rows(kwt);
  return pu < 1 && max(perror) > 0 ? (nr < win - 1 ? nr : win - 1) : 0;
}

/**
  * Evidence of a kernel error on the true dates near a recorded date
  *
  * A kernel error records the true date `u` as `y` with probability
  * proportional to the weight of the shift `|y - u|`, over the days of the
  * window from 1 to `max_shift` days from `u`. The event must have happened by
  * `tobs`. Each kernel of a mixture is normalised on its own.
  *
  * @param y Recorded date.
  * @param c Probability the date is recorded and wrong.
  * @param kwt Weights of each shift from 1 to `max_shift` days, one column per
  *   kernel, from epidisttree_error_w().
  * @param kth Mixing weight of each kernel.
  * @param tref,tend First and last day of the window.
  * @param tobs Observation time.
  * @return Entry `j + max_shift + 1` is the evidence for the true date `y + j`,
  *   for `j` from `-max_shift` to `max_shift`.
  * @ingroup epidisttree
  */
vector epidisttree_kernel_ev(int y, real c, matrix kwt, vector kth, int tref,
                            int tend, int tobs) {
  int max_shift = rows(kwt);
  int nk = cols(kwt);
  vector[2 * max_shift + 1] out = rep_vector(0, 2 * max_shift + 1);
  if (max_shift == 0 || y < tref || y > tend) {
    return out;
  }
  // A run of shifts that starts at 1 is a running sum from the small end, and
  // one that ends at `max_shift` is a running sum from the large end, so each
  // is a lookup that keeps the precision of small weights. Any other run is
  // summed directly.
  matrix[max_shift, nk] head;
  matrix[max_shift, nk] tail;
  for (m in 1:nk) {
    head[1, m] = kwt[1, m];
    tail[max_shift, m] = kwt[max_shift, m];
    for (k in 2:max_shift) {
      head[k, m] = head[k - 1, m] + kwt[k, m];
      tail[max_shift + 1 - k, m] = tail[max_shift + 2 - k, m]
                                   + kwt[max_shift + 1 - k, m];
    }
  }
  for (j in -max_shift:max_shift) {
    int u = y + j;
    if (j == 0 || u > tobs) {
      continue;
    }
    // The shifts that keep a wrong date in the window, below and above u.
    int a1 = max(1, u - tend);
    int b1 = min(max_shift, u - tref);
    int a2 = max(1, tref - u);
    int b2 = min(max_shift, tend - u);
    for (m in 1:nk) {
      real z = 0;
      if (b1 >= a1) {
        z += a1 == 1 ? head[b1, m]
                     : (b1 == max_shift ? tail[a1, m] : sum(kwt[a1:b1, m]));
      }
      if (b2 >= a2) {
        z += a2 == 1 ? head[b2, m]
                     : (b2 == max_shift ? tail[a2, m] : sum(kwt[a2:b2, m]));
      }
      out[j + max_shift + 1] += c * kth[m] * kwt[abs(j), m] / z;
    }
  }
  return out;
}

/**
  * Evidence of a kernel error that the window and observation time do not cut
  *
  * epidisttree_kernel_ev() for a date the window and the observation time
  * leave every shift of every true date (epidisttree_kernel_uncut()), per
  * unit probability of a recorded wrong date. It is the same for every such
  * date, so it is built once per stratum.
  *
  * @param kwt,kth As in epidisttree_kernel_ev().
  * @return Entry `j + max_shift + 1` is the evidence for a true date `j` days
  *   from the record, for `j` from `-max_shift` to `max_shift`.
  * @ingroup epidisttree
  */
vector epidisttree_kernel_k0(matrix kwt, vector kth) {
  int max_shift = rows(kwt);
  vector[2 * max_shift + 1] out = rep_vector(0, 2 * max_shift + 1);
  for (m in 1:cols(kwt)) {
    // Uncut, both runs of epidisttree_kernel_ev() span all `max_shift` shifts.
    real z = 2 * sum(kwt[:, m]);
    for (j in 1:max_shift) {
      real v = kth[m] * kwt[j, m] / z;
      out[max_shift + 1 - j] += v;
      out[max_shift + 1 + j] += v;
    }
  }
  return out;
}

/**
  * Whether the window and the observation time cut a date's kernel
  *
  * A true date within `max_shift` days of a record at `y` has all its shifts in
  * the window when the window holds `2 max_shift` days either side of `y`, and
  * has happened when it is no later than `tobs`.
  *
  * @param y Recorded date.
  * @param max_shift Largest shift.
  * @param tref,tend First and last day of the window.
  * @param tobs Observation time.
  * @return 1 if epidisttree_kernel_ev() is epidisttree_kernel_k0() times the
  *   probability of a recorded wrong date.
  * @ingroup epidisttree
  */
int epidisttree_kernel_uncut(int y, int max_shift, int tref, int tend,
                            int tobs) {
  return y - 2 * max_shift >= tref && y + 2 * max_shift <= tend
         && y + max_shift <= tobs;
}

/**
  * Log evidence an event's record gives about its true date on the grid
  *
  * @param n Grid length.
  * @param lo First grid day.
  * @param date Recorded date, or the first day of a recorded range.
  * @param last Last day of the recorded range, `date` for a single date.
  * @param obs Whether the date is recorded.
  * @param log_kept Log probability a happened event is recorded.
  * @param log_err Log probability of a given erroneous date.
  * @param log_ok Log probability of recording the true date.
  * @param log_miss Log probability a happened event is not recorded.
  * @return Log evidence for each grid day.
  * @ingroup epidisttree
  */
vector epidisttree_evidence(int n, int lo, int date, int last, int obs,
                           real log_kept, real log_err, real log_ok,
                           real log_miss) {
  if (!obs) {
    return rep_vector(log_miss, n);
  }
  vector[n] ev = rep_vector(log_kept + log_err, n);
  int from = max(date, lo);
  int to = min(last, lo + n - 1);
  if (to >= from) {
    ev[(from - lo + 1):(to - lo + 1)]
      = rep_vector(log_kept + log_ok, to - from + 1);
  }
  return ev;
}

/**
  * Whether an event puts the individual in the line list
  *
  * @param e,r,entry The event, the root and the entry event (0 for the
  *   root).
  * @return 1 for the entry event, or the root when there is none, 0
  *   otherwise.
  * @ingroup epidisttree
  */
int epidisttree_is_entry(int e, int r, int entry) {
  return e == (entry > 0 ? entry : r);
}

/**
  * The latest day a wrong record of an event can come from
  *
  * No event after the last contact is recorded, so a wrong record comes from
  * an event on or before `tcens`. The entry event puts the individual in the
  * line list, so it is seen by definition and its wrong record only needs
  * the event to have happened by `tobs`.
  *
  * @param e,r,entry The event, the root and the entry event (0 for the
  *   root).
  * @param tobs,tcens Observation and censoring times.
  * @return `tobs` for the entry event, `tcens` otherwise.
  * @ingroup epidisttree
  */
int epidisttree_wrong_limit(int e, int r, int entry, int tobs, int tcens) {
  return epidisttree_is_entry(e, r, entry) ? tobs : tcens;
}

/**
  * Take away the wrong dates of a record from the days after a limit
  *
  * A recorded event's evidence is that of a right date at the record plus
  * that of a wrong date on every day. After `tw` only the right date is
  * left, on the days of the record.
  *
  * @param ev Log evidence of a recorded event on the grid.
  * @param lo First grid day.
  * @param date,last First and last day of the recorded date.
  * @param tw Latest day a wrong record can come from.
  * @param log_right Log probability the event is recorded with the right
  *   date.
  * @return `ev`, with only the right date after `tw`.
  * @ingroup epidisttree
  */
vector epidisttree_limit_ev(vector ev, int lo, int date, int last, int tw,
                           real log_right) {
  int n = num_elements(ev);
  vector[n] out = ev;
  for (j in max(1, tw - lo + 2):n) {
    int t = lo + j - 1;
    out[j] = t >= date && t <= last ? log_right : negative_infinity();
  }
  return out;
}

/**
  * Days a wrong date of an event can fall on
  *
  * A row with a last contact before its observation time records no date
  * after the last contact, so the wrong date of an event other than the
  * entry event falls on a day from `tref` up to `tcens`. The entry event
  * puts the person in the line list, so its wrong date can fall on any day
  * of the window, as can every wrong date of a row with no last contact.
  *
  * @param e,r,entry The event, the root and the entry event (0 for the
  *   root).
  * @param ewin Days of the row's window from `tref`.
  * @param tref,tobs,tcens First day of the window, observation time and
  *   censoring time.
  * @return `ewin` for the entry event or an uncensored row, otherwise the
  *   days from `tref` to `tcens`, at least 1.
  * @ingroup epidisttree
  */
int epidisttree_event_win(int e, int r, int entry, int ewin, int tref,
                         int tobs, int tcens) {
  if (tcens >= tobs || epidisttree_is_entry(e, r, entry)) {
    return ewin;
  }
  return max(1, min(ewin, tcens - tref + 1));
}

/**
  * epidisttree_event_win() for every event
  *
  * @param E Number of events.
  * @param r,entry,ewin,tref,tobs,tcens As in epidisttree_event_win().
  * @return The days a wrong date of each event can fall on.
  * @ingroup epidisttree
  */
array[] int epidisttree_event_wins(int E, int r, int entry, int ewin,
                                  int tref, int tobs, int tcens) {
  array[E] int ew;
  for (e in 1:E) {
    ew[e] = epidisttree_event_win(e, r, entry, ewin, tref, tobs, tcens);
  }
  return ew;
}

/**
  * Log probability that a recorded date is a given uniform wrong date
  *
  * @param perror Probability a recorded date is wrong, for each event.
  * @param pu Mixing weight of the uniform error family.
  * @param ew Days a wrong date of each event can fall on.
  * @return The log probability for each event.
  * @ingroup epidisttree
  */
vector epidisttree_log_err(vector perror, real pu, array[] int ew) {
  return log(perror) + log(pu) - log(to_vector(ew));
}

/**
  * Log probability of a recorded date given that it is the true one
  *
  * The date is right, or is a uniform wrong date that falls on the true one.
  *
  * @param perror Probability a recorded date is wrong, for each event.
  * @param log_err Output of epidisttree_log_err().
  * @return The log probability for each event.
  * @ingroup epidisttree
  */
vector epidisttree_log_ok(vector perror, vector log_err) {
  int E = num_elements(perror);
  vector[E] out;
  for (e in 1:E) {
    out[e] = log_sum_exp(log1m(perror[e]), log_err[e]);
  }
  return out;
}

/**
  * Evidence of each event when every recorded date is wrong
  *
  * @param obs Output of epidisttree_recorded().
  * @param active Whether each event is in the pathway.
  * @param pmiss Probability a happened event is unrecorded, for each event.
  * @param log_err Output of epidisttree_log_err().
  * @return The probability of each event's record, or of having none, and 1
  *   for an event outside the pathway.
  * @ingroup epidisttree
  */
vector epidisttree_all_wrong(array[] int obs, array[] int active,
                            vector pmiss, vector log_err) {
  int E = size(obs);
  vector[E] b = rep_vector(1, E);
  for (e in 1:E) {
    if (active[e]) {
      b[e] = exp(obs[e] ? log1m(pmiss[e]) + log_err[e] : log(pmiss[e]));
    }
  }
  return b;
}

/**
  * Take away the evidence of unrecorded days after the censoring time
  *
  * An unrecorded event after the censoring time may or may not have
  * happened and would not be recorded, so it carries no evidence.
  *
  * @param ev Log evidence of an unrecorded event on the grid.
  * @param lo First grid day.
  * @param tcens Censoring time.
  * @return `ev`, with 0 (log 1) on the days after `tcens`.
  * @ingroup epidisttree
  */
vector epidisttree_censor_ev(vector ev, int lo, int tcens) {
  int n = num_elements(ev);
  vector[n] out = ev;
  int from = tcens - lo + 2;
  if (from <= n) {
    out[max(1, from):n] = rep_vector(0, n - max(1, from) + 1);
  }
  return out;
}

/**
  * Add mass near a recorded date to a log function on the grid
  *
  * @param lf Log values on the grid.
  * @param lo First grid day.
  * @param a Day of the first entry of `m`.
  * @param m Mass to add, such as the output of epidisttree_kernel_ev().
  * @return `lf` with `m` added on the grid days it covers.
  * @ingroup epidisttree
  */
vector epidisttree_add_near(vector lf, int lo, int a, vector m) {
  vector[num_elements(lf)] out = lf;
  for (j in 1:num_elements(m)) {
    int idx = a + j - lo;
    // A mass of 0 is skipped, as its log would give a NaN gradient.
    if (idx >= 1 && idx <= num_elements(lf) && m[j] > 0) {
      out[idx] = log_sum_exp(out[idx], log(m[j]));
    }
  }
  return out;
}

/**
  * Log message from a recorded leaf on chosen grid days
  *
  * @param msg Message to fill in.
  * @param from,to Grid days to compute.
  * @param lo First grid day.
  * @param date,last First and last day of the leaf's recorded date.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param perror Error probability.
  * @param log_kept,log_err As in epidisttree_evidence().
  * @return `msg` with days `from` to `to` filled in.
  * @ingroup epidisttree
  */
vector epidisttree_leaf_fill(vector msg, int from, int to, int lo, int date,
                            int last, vector pmf, vector cdf, int D, int tlim,
                            real perror, real log_kept, real log_err) {
  vector[num_elements(msg)] out = msg;
  real p_err = exp(log_err);
  for (j in from:to) {
    int t = lo + j - 1;
    real fc = epidisttree_dcdf(cdf, tlim - t, D);
    real fo = last == date
              ? epidisttree_dpmf(pmf, date - t, D)
              : epidisttree_pmf_range(pmf, date - t, last - t, D);
    out[j] = log_kept
             + epidisttree_log((1 - perror) * fo + p_err * fc);
  }
  return out;
}

/**
  * Log message from a leaf event to its parent, in closed form
  *
  * The message is constant except within a delay of the leaf's recorded
  * date or of the observation time, so only those days are computed.
  *
  * @param n Grid length.
  * @param lo First grid day.
  * @param date,last First and last day of the leaf's recorded date.
  * @param obs Whether the leaf is recorded.
  * @param pending Whether an unrecorded leaf may not have happened by the
  *   observation time. An individual is only in the line list if their
  *   entry event has happened by then, so an unrecorded entry event is
  *   missing rather than not yet happened, and takes 0.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param perror,pmiss Error and missingness probabilities.
  * @param log_kept,log_err As in epidisttree_evidence().
  * @param tcens Censoring time of an unrecorded leaf, at most `tlim`.
  * @return Log message for each parent grid day.
  * @ingroup epidisttree
  */
vector epidisttree_leaf_msg(int n, int lo, int date, int last, int obs,
                           int pending, vector pmf, vector cdf, int D, int tlim,
                           real perror, real pmiss, real log_kept, real log_err,
                           int tcens) {
  // Days whose children may fall after the observation time.
  int near_t = max(1, tlim - D + 3 - lo);
  if (!obs) {
    // The recording of an unrecorded event is censored at `tcens`. The
    // entry event must still have happened by `tlim`.
    int near_u = max(1, tcens - D + 3 - lo);
    vector[n] msg = rep_vector(log(pmiss), n);
    for (j in near_u:n) {
      real fc = epidisttree_dcdf(cdf, tcens - lo - j + 1, D);
      real later = pending
                   ? epidisttree_dccdf(pmf, cdf, tcens - lo - j + 1, D)
                   : epidisttree_dcdf(cdf, tlim - lo - j + 1, D) - fc;
      msg[j] = epidisttree_log(pmiss * fc + later);
    }
    return msg;
  }
  vector[n] msg = epidisttree_leaf_fill(
    rep_vector(log_kept + log_err, n),
    max(1, date - D + 2 - lo), min(n, last - lo + 1), lo, date, last, pmf,
    cdf, D, tlim, perror, log_kept, log_err
  );
  if (near_t <= n) {
    msg = epidisttree_leaf_fill(
      msg, near_t, n, lo, date, last, pmf, cdf, D, tlim, perror, log_kept,
      log_err
    );
  }
  return msg;
}

/**
  * Daily pmf of a sum of delays, truncated to its first days
  *
  * Each output day is a dot product of a slice of `a` with the reversed
  * pmf, as in convolve_with_rev_pmf() in EpiNow2 v1.9.0 (MIT licence,
  * inst/stan/functions/convolve.stan,
  * https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan).
  * The code is written afresh, not copied.
  *
  * @param a A function of the days from 0, such as the pmf of a delay.
  * @param pmf Delay pmf over 0 to D - 1 days. Trailing zeros are skipped.
  * @param L Number of days to return.
  * @return For each day x from 0 to L - 1, sum_d pmf[d] * a[x - d], with
  *   `a` taken as 0 outside its days.
  * @ingroup epidisttree
  */
vector epidisttree_convolve_fwd(vector a, vector pmf, int L) {
  int na = num_elements(a);
  int D = num_elements(pmf);
  // Trailing zeros of the pmf, such as a delay shorter than the longest,
  // add nothing, so they are left out of the sums.
  while (D > 1 && pmf[D] == 0) {
    D -= 1;
  }
  vector[D] rpmf = reverse(pmf[1:D]);
  vector[L] out;
  for (x in 0:(L - 1)) {
    // Delays d0 to d1 reach day x from a day of `a`.
    int d0 = max(0, x - na + 1);
    int d1 = min(x, D - 1);
    if (d1 < d0) {
      out[x + 1] = 0;
    } else {
      out[x + 1] = dot_product(
        a[(x - d1 + 1):(x - d0 + 1)], rpmf[(D - d1):(D - d0)]
      );
    }
  }
  return out;
}

/**
  * A function of the days from 0 smoothed by the evidence of local errors
  *
  * For a delay pmf `f`, entry `x + 1` is the sum over `j` of `kap(j)`
  * times `f(x - max_shift + j)`: the message to the parent of an event recorded
  * on day `y`, from its local errors, when the parent falls
  * `x - max_shift` days before `y`.
  *
  * @param kap Output of epidisttree_kernel_ev().
  * @param f The function, such as a delay pmf.
  * @return Entries for `x` from 0 to `num_elements(f) - 1 + 2 max_shift`, the
  *   same length however many trailing zeros `f` has.
  * @ingroup epidisttree
  */
vector epidisttree_smooth(vector kap, vector f) {
  int nk = num_elements(kap);
  int n = num_elements(f) + nk - 1;
  // Trailing zeros of `f`, such as a pmf past its delay's maximum, add
  // nothing, so they are left out of the sums.
  int nf = num_elements(f);
  while (nf > 1 && f[nf] == 0) {
    nf -= 1;
  }
  return append_row(
    epidisttree_convolve_fwd(reverse(kap), f[1:nf], nf + nk - 1),
    rep_vector(0, n - nf - nk + 1)
  );
}

/**
  * Add the evidence of a kernel error on a date known to a range of days
  *
  * A wrong record of a range is evidence of a kernel error at the mean over
  * the range's days, so each day adds its evidence with `c` divided by the
  * number of days. A range of one day adds epidisttree_kernel_ev() as it is.
  *
  * @param ev Log evidence on the grid.
  * @param lo First grid day.
  * @param first,last First and last day of the range.
  * @param max_shift Largest shift of a local error.
  * @param c Probability the date is recorded and wrong.
  * @param kwt,kth,tref,tend,tobs As in epidisttree_kernel_ev().
  * @return `ev` with the kernel evidence added.
  * @ingroup epidisttree
  */
vector epidisttree_add_kernel_range(vector ev, int lo, int first, int last,
                                   int max_shift, real c, matrix kwt,
                                   vector kth, int tref, int tend, int tobs) {
  vector[num_elements(ev)] out = ev;
  real cw = c / (last - first + 1);
  for (y in first:last) {
    out = epidisttree_add_near(
      out, lo, y - max_shift,
      epidisttree_kernel_ev(y, cw, kwt[1:max_shift], kth, tref, tend, tobs)
    );
  }
  return out;
}

/**
  * Log message from a leaf event to its parent, with kernel errors
  *
  * epidisttree_leaf_msg() with the message of a kernel error, at the mean
  * over the days of a range, as in epidisttree_add_kernel_range().
  *
  * @param n,lo,date,last,obs,pending,pmf,cdf,D,tlim,perror,pmiss,log_kept As in
  *   epidisttree_leaf_msg().
  * @param log_err,tcens As in epidisttree_leaf_msg().
  * @param max_shift Largest shift of a local error, 0 for an unrecorded leaf
  *   and without local errors.
  * @param kwt,kth,tref,tend As in epidisttree_kernel_ev().
  * @return Log message for each parent grid day.
  * @ingroup epidisttree
  */
vector epidisttree_leaf_msg_kernel(int n, int lo, int date, int last, int obs,
                                  int pending, vector pmf, vector cdf, int D,
                                  int tlim, real perror, real pmiss,
                                  real log_kept, real log_err, int max_shift,
                                  matrix kwt, vector kth, int tref, int tend,
                                  int tcens) {
  vector[n] msg = epidisttree_leaf_msg(
    n, lo, date, last, obs, pending, pmf, cdf, D, tlim, perror, pmiss, log_kept,
    log_err, tcens
  );
  if (max_shift == 0) {
    return msg;
  }
  real cw = exp(log_kept) * perror / (last - date + 1);
  for (y in date:last) {
    vector[2 * max_shift + 1] kap = epidisttree_kernel_ev(
      y, cw, kwt[1:max_shift], kth, tref, tend, tlim
    );
    msg = epidisttree_add_near(
      msg, lo, y - D + 1 - max_shift, reverse(epidisttree_smooth(kap, pmf))
    );
  }
  return msg;
}

/**
  * Log evidence of an event's record on the grid, with its limits and errors
  *
  * epidisttree_evidence() with no evidence of an unrecorded event after its
  * censoring time, no wrong record of an event after the last day one can
  * come from, and the evidence of a kernel error.
  *
  * @param n,lo,date,last,obs,log_kept,log_err,log_ok,log_miss As in
  *   epidisttree_evidence().
  * @param perror Error probability.
  * @param tw Last day an event with a wrong record can fall on, from
  *   epidisttree_wrong_limit().
  * @param tobs,tcens Observation time, and censoring time of an unrecorded
  *   event.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @param kwt,kth,tref,tend As in epidisttree_kernel_ev().
  * @return Log evidence for each grid day.
  * @ingroup epidisttree
  */
vector epidisttree_event_ev(int n, int lo, int date, int last, int obs,
                           real log_kept, real log_err, real log_ok,
                           real log_miss, real perror, int tw, int tobs,
                           int tcens, int max_shift, matrix kwt, vector kth,
                           int tref, int tend) {
  vector[n] ev = epidisttree_evidence(
    n, lo, date, last, obs, log_kept, log_err, log_ok, log_miss
  );
  if (!obs) {
    return epidisttree_censor_ev(ev, lo, tcens);
  }
  if (tw < tobs) {
    ev = epidisttree_limit_ev(
      ev, lo, date, last, tw, log_kept + log1m(perror)
    );
  }
  if (max_shift > 0) {
    ev = epidisttree_add_kernel_range(
      ev, lo, date, last, max_shift, exp(log_kept) * perror, kwt, kth, tref,
      tend, tw
    );
  }
  return ev;
}

/**
  * Log probability the entry event happens by the observation time
  *
  * Averages, over the root prior, the probability that the delays on the
  * path from the root to the entry event sum to no more than the days from
  * the root to the observation time. The same for every individual sharing
  * delays and a pathway.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay The pathway's parent event and delay into each event.
  * @param entry Entry event, 0 for the root.
  * @param reach Latest an event can fall after the root, in days: the
  *   longest sum along a path of the maximum delays less one.
  * @param win Number of days the root event can fall on, ending at the
  *   observation time.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param D Maximum delay.
  * @return The log probability. When the entry event is the root this is 0,
  *   or under a root curve the log mass of the window up to the observation
  *   time.
  * @ingroup epidisttree
  */
real epidisttree_entry_lnorm(array[] vector pmf, array[] int parent,
                            array[] int pdelay, int entry, int reach,
                            int win, real pgrowth, int root_prior, vector lq,
                            int D) {
  // Under a root curve the window can extend past this observation time,
  // so the days up to it may hold less than all of the mass.
  real lmass = root_prior == 2 ? log_sum_exp(lq[1:win]) : 0;
  if (entry == 0 || parent[entry] == 0) {
    return lmass;
  }
  int L = reach + 1;
  vector[L] path = rep_vector(0, L);
  path[1] = 1;
  int len = 1;
  int e = entry;
  while (parent[e] > 0) {
    path = epidisttree_convolve_fwd(path, pmf[pdelay[e]], L);
    // The path's delays sum to at most `reach` days.
    len = min(len + D - 1, L);
    e = parent[e];
  }
  vector[L] cdf = cumulative_sum(path);
  vector[win] lw = epidisttree_root_lw_back(win, pgrowth, root_prior, lq);
  real p_pending = 0;
  for (u in 0:(min(win, len) - 1)) {
    p_pending += exp(lw[u + 1]) * (1 - cdf[u + 1]);
  }
  if (root_prior != 2) {
    return log1m(p_pending);
  }
  return log_diff_exp(lmass, epidisttree_log(p_pending));
}

/**
  * Root message when every recorded date is wrong
  *
  * The upward pass of the likelihood on days before the observation time
  * rather than on calendar days, for a root after every recorded date or
  * with nothing recorded. h[e, x + 1] is the probability of what is
  * recorded at or below event e given that e falls x days before the
  * observation time. A happened event contributes `b`: pmiss if unrecorded,
  * or the probability of a wrong recorded date. After the observation time
  * nothing below e has happened, so h is 0 there if a recorded or entry
  * event is at or below e and 1 otherwise. Past the pathway's reach every
  * event has happened and h at the root no longer changes.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param b Weight of each event that has happened.
  * @param pending Whether each event may not have happened: 0 for a recorded or
  *   entry event, 1 otherwise.
  * @param L Number of days to compute.
  * @param D Maximum delay.
  * @return h at the root for 0 to L - 1 days before the observation time.
  * @ingroup epidisttree
  */
vector epidisttree_all_wrong_root(array[] vector pmf, array[] int parent,
                                 array[] int pdelay, array[] int order,
                                 vector b, vector pending, int L, int D) {
  return epidisttree_all_wrong_root_nodes(
    pmf, rep_array(rep_matrix(0, 0, 0), 0, 0), rep_vector(0, 0),
    rep_array(0, size(parent)), parent, pdelay, order, b, pending, L, D
  );
}

/**
  * Probability of entry with no date recorded
  *
  * The root message of epidisttree_all_wrong_root() with every date unrecorded,
  * averaged over the root prior.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param entry Entry event, 0 for the root.
  * @param reach Latest an event can fall after the root, in days: the
  *   longest sum along a path of the maximum delays less one.
  * @param win Number of days the root event can fall on, ending at the
  *   observation time.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param pmiss Missingness probability of each event.
  * @param D Maximum delay.
  * @return The probability, averaged over the root prior.
  * @ingroup epidisttree
  */
real epidisttree_none_recorded(array[] vector pmf, array[] int parent,
                              array[] int pdelay, array[] int order,
                              int entry, int reach, int win, real pgrowth,
                              int root_prior, vector lq, vector pmiss, int D) {
  int E = size(parent);
  int L = min(win, reach + 1);
  vector[E] pending;
  for (e in 1:E) {
    pending[e] = e != entry;
  }
  vector[L] hr = epidisttree_all_wrong_root(
    pmf, parent, pdelay, order, pmiss, pending, L, D
  );
  vector[win] w = exp(epidisttree_root_lw_back(win, pgrowth, root_prior, lq));
  real total = dot_product(w[1:L], hr);
  // The root's h is constant beyond the last day computed.
  if (win > L) {
    total += sum(w[(L + 1):win]) * hr[L];
  }
  return total;
}

/**
  * Log probability that an individual is in the line list
  *
  * An individual is in the line list only if their entry event has
  * happened by the observation time and at least one of their dates is
  * recorded. Its probability is that of entry, from
  * epidisttree_entry_lnorm(), less that of entry with nothing recorded, from
  * epidisttree_none_recorded(). The same for every individual sharing
  * parameters, a pathway and a root window. Both are built from the daily
  * pmfs, whether or not the model integrates over nodes of the day.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param entry Entry event, 0 for the root.
  * @param reach Latest an event can fall after the root, in days: the
  *   longest sum along a path of the maximum delays less one.
  * @param win Number of days the root event can fall on, ending at the
  *   observation time.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param pmiss Missingness probability of each event.
  * @param D Maximum delay.
  * @return The log probability.
  * @ingroup epidisttree
  */
real epidisttree_cond_lnorm(array[] vector pmf, array[] int parent,
                           array[] int pdelay, array[] int order, int entry,
                           int reach, int win, real pgrowth, int root_prior,
                           vector lq, vector pmiss, int D) {
  real lentry = epidisttree_entry_lnorm(
    pmf, parent, pdelay, entry, reach, win, pgrowth, root_prior, lq, D
  );
  return log_diff_exp(lentry, epidisttree_log(epidisttree_none_recorded(
    pmf, parent, pdelay, order, entry, reach, win, pgrowth, root_prior, lq,
    pmiss, D
  )));
}

/**
  * Log probability that an individual is in a line list when every event
  * has happened
  *
  * With an infinite observation time every event has happened, so an
  * individual is in the line list if at least one date is recorded.
  *
  * @param pmiss Missingness probability of each event.
  * @param active Whether each event is in the pathway.
  * @return The log probability.
  * @ingroup epidisttree
  */
real epidisttree_inf_lnorm(vector pmiss, array[] int active) {
  real none = 1;
  for (e in 1:num_elements(pmiss)) {
    if (active[e]) {
      none *= pmiss[e];
    }
  }
  return log1m(none);
}

/**
  * Convolve a belief over a child's date into its parent's date
  *
  * One dot product per day. This follows convolve_with_rev_pmf() in
  * EpiNow2 v1.9.0 (MIT licence, inst/stan/functions/convolve.stan,
  * https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan),
  * which computes each output day as a dot product of a slice of the
  * input with a reversed pmf. That function convolves forward in time
  * (infections to reports). Here the message runs backward, from a
  * child's date to its parent's, so each parent day takes the forward
  * pmf against the child belief from that day on and no reversal is
  * needed. The code is written afresh, not copied.
  *
  * @param b Belief over the child's date (natural scale).
  * @param pmf Delay pmf over 0 to D - 1 days. Trailing zeros are skipped.
  * @return For each parent day p, sum_d pmf[d] * b[p + d].
  * @ingroup epidisttree
  */
vector epidisttree_convolve(vector b, vector pmf) {
  int n = num_elements(b);
  int D = num_elements(pmf);
  // Trailing zeros of the pmf, such as a delay shorter than the longest,
  // add nothing, so they are left out of the sums.
  while (D > 1 && pmf[D] == 0) {
    D -= 1;
  }
  vector[n] conv;
  for (j in 1:n) {
    int len = min(D, n - j + 1);
    conv[j] = dot_product(b[j:(j + len - 1)], pmf[1:len]);
  }
  return conv;
}

/**
  * Log message from an inner event to its parent
  *
  * An inner event with nothing recorded below it may also fall after the
  * grid, where it and its subtree are unrecorded with probability one; that
  * mass is added in closed form.
  *
  * @param bel Log belief over the event's date: its evidence plus the
  *   messages from its children.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param sub_obs Whether anything at or below the event is recorded.
  * @return Log message for each parent grid day.
  * @ingroup epidisttree
  */
vector epidisttree_inner_msg(vector bel, vector pmf, vector cdf, int D,
                            int sub_obs) {
  int n = num_elements(bel);
  real m = max(bel);
  if (is_inf(m)) {
    // No day on the grid is possible, so the event can only fall after it.
    if (sub_obs) {
      return rep_vector(negative_infinity(), n);
    }
    m = 0;
  }
  vector[n] conv = epidisttree_convolve(exp(bel - m), pmf);
  if (!sub_obs) {
    for (j in 1:n) {
      conv[j] += exp(-m) * epidisttree_dccdf(pmf, cdf, n - j, D);
    }
  }
  vector[n] out;
  for (j in 1:n) {
    out[j] = epidisttree_log(conv[j]) + m;
  }
  return out;
}

/**
  * Messages to the root on the grid
  *
  * The upward pass of epidisttree_grid_ll() on its grid. The grid runs from
  * the pathway's reach plus its depth before the earliest recorded date that
  * sets it (epidisttree_grid_records()) to the latest, and on to the
  * observation time. A message on a day depends only on later days of the
  * grid, so the start of a row's root window only cuts it. The root's own
  * evidence is left out, so without local errors every row of a stratum
  * with the same pathway, dates below the root relative to their earliest
  * and grid end shares it.
  *
  * @param dates,uppers,g,tobs,pmf,cdf,perror,pu,kwt,kth,pmiss,active,parent
  *   As in epidisttree_grid_ll().
  * @param pdelay,order,depth,reach,D,entry,tcens As in epidisttree_grid_ll().
  * @param tref,win First day and number of days a wrong date can fall on,
  *   the `ewin` of epidisttree_grid_ll(). A uniform wrong date falls on any of
  *   them, and a kernel is cut to them.
  * @return The log of the root's children's messages, from the first grid
  *   day to the last root day of the grid. Empty if nothing sets the grid.
  * @ingroup epidisttree
  */
vector epidisttree_grid_msgs(array[] int dates, array[] int uppers, int g,
                            int tobs,
                            array[] vector pmf, array[] vector cdf,
                            vector perror, real pu, matrix kwt, vector kth,
                            vector pmiss, array[,] int active,
                            array[,] int parent, array[,] int pdelay,
                            array[,] int order, array[] int depth,
                            array[] int reach, int D, int entry, int tref,
                            int win, int tcens) {
  return epidisttree_quad_msgs(
    dates, uppers, g, tobs, pmf, cdf, rep_array(rep_matrix(0, 0, 0), 0, 0),
    rep_vector(0, 0), perror, pu, kwt, kth, pmiss, active, parent, pdelay,
    order, depth, reach, D, entry, tref, win, tcens
  );
}

/**
  * Events whose time is integrated over its place in the day
  *
  * An event shares its time between the delay into it and the delays out of it
  * if it has a parent and children, or is a root with two children. It is
  * integrated over its time within the day when it is unrecorded and has
  * recorded dates on two sides of it: outside its subtree and under each child.
  * A recorded event, and one with records on one side only, keeps the daily
  * messages.
  *
  * @param obs Output of epidisttree_recorded().
  * @param active,parent,order Pathway tree structure.
  * @return 1 for each such event, 0 otherwise.
  * @ingroup epidisttree
  */
array[] int epidisttree_within_day(array[] int obs, array[] int active,
                                  array[] int parent, array[] int order) {
  int E = size(obs);
  array[E] int n_children = rep_array(0, E);
  array[E] int below = obs;
  array[E] int sides = rep_array(0, E);
  for (i in 1:E) {
    int e = order[E - i + 1];
    if (e > 0 && parent[e] > 0) {
      n_children[parent[e]] += 1;
      below[parent[e]] += below[e];
      sides[parent[e]] += below[e] > 0;
    }
  }
  int total = sum(obs);
  array[E] int out = rep_array(0, E);
  for (e in 1:E) {
    if (active[e] == 1 && !obs[e]
        && ((parent[e] > 0 && n_children[e] >= 1)
            || (parent[e] == 0 && n_children[e] >= 2))) {
      out[e] = sides[e] + (total - below[e] > 0) >= 2;
    }
  }
  return out;
}

/**
  * Log message from an event at the nodes of its day to its parent
  *
  * @param bel The log belief over the event's date at each node.
  * @param kern The delay's probabilities of each lag and node, one column
  *   per node of the event.
  * @return The log message to the parent's day.
  * @ingroup epidisttree
  */
vector epidisttree_node_msg(array[] vector bel, matrix kern) {
  int n = num_elements(bel[1]);
  real m = max(bel[1]);
  for (j in 2:size(bel)) {
    m = fmax(m, max(bel[j]));
  }
  if (is_inf(m)) {
    return rep_vector(negative_infinity(), n);
  }
  vector[n] conv = rep_vector(0, n);
  for (j in 1:size(bel)) {
    conv += epidisttree_convolve(exp(bel[j] - m), kern[:, j]);
  }
  vector[n] out;
  for (j in 1:n) {
    out[j] = epidisttree_log(conv[j]) + m;
  }
  return out;
}

/**
  * Whether an event is a given event or below it
  *
  * @param v,e The event and the event it may be below.
  * @param g Pathway.
  * @param parent Parent of each event, by pathway, 0 for the root.
  * @return 1 if `v` is `e` or below it, 0 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_in_subtree(int v, int e, int g, array[,] int parent) {
  int a = v;
  while (a > 0) {
    if (a == e) {
      return 1;
    }
    a = parent[g, a];
  }
  return 0;
}

/**
  * Log of the root's weighted sum over its nodes
  *
  * @param bel The log belief at each node of the root.
  * @param wroot The weights of the nodes.
  * @return The log of the weighted sum, on each day.
  * @ingroup epidisttree
  */
vector epidisttree_node_root(array[] vector bel, vector wroot) {
  int n = num_elements(bel[1]);
  int Q = size(bel);
  vector[n] top = rep_vector(0, n);
  real m = max(bel[1]);
  for (j in 2:Q) {
    m = fmax(m, max(bel[j]));
  }
  for (j in 1:Q) {
    top += wroot[j] * exp(bel[j] - m);
  }
  vector[n] out;
  for (j in 1:n) {
    out[j] = epidisttree_log(top[j]) + m;
  }
  return out;
}

/**
  * Upward pass on the grid with events at the nodes of their day
  *
  * The loop of epidisttree_quad_msgs(), over every event or only those of one
  * child of the root and below it.
  *
  * @param dates,uppers,g,tobs,pmf,cdf,kern,perror,pu,kwt,kth,pmiss,parent
  *   As in epidisttree_quad_msgs().
  * @param pdelay,order,D,entry,tref,win,tcens As in epidisttree_quad_msgs().
  * @param max_shift Largest shift of a local error, as in epidisttree_grid().
  * @param lo,n First day and length of the grid.
  * @param obs,sc,sub Output of epidisttree_recorded(),
  *   epidisttree_within_day() and epidisttree_subtrees() for the row.
  * @param only A child of the root, to pass only its subtree, or 0 for
  *   every event.
  * @return The log message into the root on each day: one vector per node
  *   of the root if it is at its nodes, and one vector otherwise.
  * @ingroup epidisttree
  */
array[] vector epidisttree_quad_pass(array[] int dates, array[] int uppers,
                                    int g, int tobs, array[] vector pmf,
                                    array[] vector cdf, array[,] matrix kern,
                                    vector perror, real pu, matrix kwt,
                                    vector kth, vector pmiss,
                                    array[,] int parent, array[,] int pdelay,
                                    array[,] int order, int D, int entry,
                                    int tref, int win, int max_shift, int lo,
                                    int n, array[] int obs, array[] int sc,
                                    array[,] int sub, int only, int tcens) {
  int E = size(dates);
  int Q = size(kern) > 0 ? cols(kern[1, 1]) : 0;
  int r = order[g, 1];
  // The days of its window, and the last of them, for each event.
  array[E] int ew = epidisttree_event_wins(
    E, r, entry, win, tref, tobs, tcens
  );
  array[E] int tend_e;
  for (e in 1:E) {
    tend_e[e] = tref + ew[e] - 1;
  }
  vector[E] log_err = epidisttree_log_err(perror, pu, ew);
  vector[E] log_ok = epidisttree_log_ok(perror, log_err);
  vector[E] log_kept = log1m(pmiss);
  vector[E] log_miss = log(pmiss);
  array[E] vector[n] incoming;
  array[E, Q] vector[n] at_node;
  for (e in 1:E) {
    incoming[e] = rep_vector(0, n);
    for (j in 1:Q) {
      at_node[e, j] = rep_vector(0, n);
    }
  }
  for (i in 1:E) {
    int e = order[g, E - i + 1];
    if (e == 0 || parent[g, e] == 0
        || (only > 0 && !epidisttree_in_subtree(e, only, g, parent))) {
      continue;
    }
    int p = parent[g, e];
    int k = pdelay[g, e];
    int ke = obs[e] ? max_shift : 0;
    // A recorded event's wrong record comes from an event by this day.
    int tw = obs[e] ? epidisttree_wrong_limit(e, r, entry, tobs, tcens) : tobs;
    // The evidence on the days of an event with children. A leaf's is in its
    // message.
    vector[sub[1, e] ? n : 0] ev;
    if (sub[1, e]) {
      ev = epidisttree_event_ev(
        n, lo, dates[e], uppers[e], obs[e], log_kept[e], log_err[e], log_ok[e],
        log_miss[e], perror[e], tw, tobs, tcens, ke, kwt, kth, tref, tend_e[e]
      );
    }
    if (sc[e]) {
      // The event is at its nodes, so its belief and message are too.
      array[Q] vector[n] bel;
      for (j in 1:Q) {
        bel[j] = at_node[e, j] + ev;
      }
      if (sc[p]) {
        for (i2 in 1:Q) {
          at_node[p, i2] += epidisttree_node_msg(bel, kern[k, 1 + Q + i2]);
        }
      } else {
        incoming[p] += epidisttree_node_msg(bel, kern[k, 1]);
      }
    } else if (sc[p]) {
      for (i2 in 1:Q) {
        vector[D] pm_i = kern[k, 1 + i2][:, 1];
        vector[D] cd_i = cumulative_sum(pm_i);
        if (sub[1, e]) {
          at_node[p, i2] += epidisttree_inner_msg(
            incoming[e] + ev, pm_i, cd_i, D, sub[2, e]
          );
        } else {
          at_node[p, i2] += epidisttree_leaf_msg_kernel(
            n, lo, dates[e], uppers[e], obs[e], e != entry, pm_i, cd_i, D, tw,
            perror[e], pmiss[e], log_kept[e], log_err[e], ke, kwt, kth, tref,
            tend_e[e], tcens
          );
        }
      }
    } else if (sub[1, e]) {
      incoming[p] += epidisttree_inner_msg(
        incoming[e] + ev, pmf[k], cdf[k], D, sub[2, e]
      );
    } else {
      incoming[p] += epidisttree_leaf_msg_kernel(
        n, lo, dates[e], uppers[e], obs[e], e != entry, pmf[k], cdf[k], D, tw,
        perror[e], pmiss[e], log_kept[e], log_err[e], ke, kwt, kth, tref,
        tend_e[e], tcens
      );
    }
  }
  if (sc[r]) {
    return at_node[r];
  }
  return {incoming[r]};
}

/**
  * Messages to the root on the grid, with events at the nodes of their day
  *
  * epidisttree_grid_msgs() with the time within the day integrated over
  * Gauss-Legendre nodes for the events of epidisttree_within_day(). Their
  * messages have one entry per node and day. The delay into a node, and out of
  * it, is that of epidisttree_node_kernel(). The other events keep the daily
  * pmfs. A within-day root sums its nodes here, as its evidence does not depend
  * on its time within the day.
  *
  * @param dates,uppers,g,tobs,pmf,cdf,perror,pu,kwt,kth,pmiss,active,parent
  *   As in epidisttree_grid_msgs().
  * @param pdelay,order,depth,reach,D,entry,tref,win,tcens
  *   As in epidisttree_grid_msgs().
  * @param kern For each delay, the kernels from epidisttree_node_kernel():
  *   column 1 for a parent that is not at its nodes and a child at them,
  *   then for each node of the parent the child's day, and then the
  *   child's nodes.
  * @param wroot The weights of the root's nodes. Without nodes it and `kern`
  *   are empty, and every event keeps the daily pmfs.
  * @return As epidisttree_grid_msgs().
  * @ingroup epidisttree
  */
vector epidisttree_quad_msgs(array[] int dates, array[] int uppers, int g,
                            int tobs,
                            array[] vector pmf, array[] vector cdf,
                            array[,] matrix kern, vector wroot,
                            vector perror, real pu, matrix kwt, vector kth,
                            vector pmiss, array[,] int active,
                            array[,] int parent, array[,] int pdelay,
                            array[,] int order, array[] int depth,
                            array[] int reach, int D, int entry, int tref,
                            int win, int tcens) {
  int E = size(dates);
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  array[E] int sc = rep_array(0, E);
  if (num_elements(wroot) > 0) {
    sc = epidisttree_within_day(obs, active[g], parent[g], order[g]);
  }
  int max_shift = epidisttree_error_max_shift(perror, pu, kwt, win);
  int r = order[g, 1];
  array[3] int bounds = epidisttree_msgs_grid(
    dates, uppers, obs, r, reach[g] + depth[g], tobs, tref, win, tcens,
    max_shift
  );
  if (bounds[2] < bounds[1]) {
    return rep_vector(0, 0);
  }
  int lo = bounds[1];
  int n = bounds[3] - lo + 1;
  array[2, E] int sub = epidisttree_subtrees(obs, parent[g], order[g], entry);
  array[sc[r] ? num_elements(wroot) : 1] vector[n] top_msgs
    = epidisttree_quad_pass(
    dates, uppers, g, tobs, pmf, cdf, kern, perror, pu, kwt, kth, pmiss,
    parent,
    pdelay, order, D, entry, tref, win, max_shift, lo, n, obs, sc, sub, 0, tcens
  );
  vector[n] top = top_msgs[1];
  if (sc[r]) {
    top = epidisttree_node_root(top_msgs, wroot);
  }
  return top[1:(bounds[2] - lo + 1)];
}

/**
  * Add the event not having happened to its message to its parent
  *
  * @param msg Message by the days from the parent to the observation time, 0
  *   for the first, of the event having happened.
  * @param pmf Daily pmf of the delay into the event.
  * @param pending Probability of what is recorded at or below the event when
  *   it has not happened.
  * @return The message with that probability added on each day.
  * @ingroup epidisttree
  */
vector epidisttree_add_pending(vector msg, vector pmf, real pending) {
  int D = num_elements(pmf);
  vector[num_elements(msg)] out = msg;
  vector[D] later = epidisttree_tail(pmf);
  for (x in 1:num_elements(msg)) {
    out[x] += pending * later[min(x, D)];
  }
  return out;
}

/**
  * Root message when every recorded date is wrong, with events at nodes
  *
  * epidisttree_all_wrong_root() with the time within the day of the events of
  * epidisttree_within_day() integrated over the nodes. The delays into and out
  * of such an event are those of epidisttree_node_kernel(), and the event
  * has happened by the observation time when its day has.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param kern,wroot As in epidisttree_quad_msgs().
  * @param sc Whether each event is at its nodes.
  * @param parent,pdelay,order,b,pending,L,D As in epidisttree_all_wrong_root().
  * @return h at the root for 0 to L - 1 days before the observation time.
  * @ingroup epidisttree
  */
vector epidisttree_all_wrong_root_nodes(array[] vector pmf,
                                       array[,] matrix kern, vector wroot,
                                       array[] int sc, array[] int parent,
                                       array[] int pdelay, array[] int order,
                                       vector b, vector pending, int L, int D) {
  int E = size(parent);
  int Q = num_elements(wroot);
  array[E] vector[L] h;
  array[E, Q] vector[L] hn;
  vector[E] after = pending;
  for (e in 1:E) {
    h[e] = rep_vector(b[e], L);
    for (j in 1:Q) {
      hn[e, j] = rep_vector(b[e], L);
    }
  }
  for (i in 1:E) {
    int e = order[E - i + 1];
    if (e == 0 || parent[e] == 0) {
      continue;
    }
    int p = parent[e];
    int k = pdelay[e];
    if (sc[e]) {
      for (i2 in 1:(sc[p] ? Q : 1)) {
        matrix[D, Q] kk = sc[p] ? kern[k, 1 + Q + i2] : kern[k, 1];
        vector[L] msg = rep_vector(0, L);
        for (j in 1:Q) {
          msg += epidisttree_convolve_fwd(hn[e, j], kk[:, j], L);
        }
        msg = epidisttree_add_pending(msg, kk * rep_vector(1, Q), after[e]);
        if (sc[p]) {
          hn[p, i2] = hn[p, i2] .* msg;
        } else {
          h[p] = h[p] .* msg;
        }
      }
    } else if (sc[p]) {
      for (i2 in 1:Q) {
        vector[D] pk = kern[k, 1 + i2][:, 1];
        hn[p, i2] = hn[p, i2] .* epidisttree_add_pending(
          epidisttree_convolve_fwd(h[e], pk, L), pk, after[e]
        );
      }
    } else {
      h[p] = h[p] .* epidisttree_add_pending(
        epidisttree_convolve_fwd(h[e], pmf[k], L), pmf[k], after[e]
      );
    }
    after[p] *= after[e];
  }
  int r = order[1];
  if (sc[r]) {
    vector[L] top = rep_vector(0, L);
    for (j in 1:Q) {
      top += wroot[j] * hn[r, j];
    }
    return top;
  }
  return h[r];
}

/**
  * Message to the root of a grid row when every recorded date is wrong, with
  * events at nodes
  *
  * epidisttree_grid_tail() for rows with an event of
  * epidisttree_within_day(). Without nodes no event is at them.
  *
  * @param dates,g,pmf,perror,pu,pmiss,win,active,parent,pdelay,order,L,D,entry
  *   As in epidisttree_grid_tail().
  * @param kern,wroot As in epidisttree_quad_msgs().
  * @return As epidisttree_all_wrong_root_nodes().
  * @ingroup epidisttree
  */
vector epidisttree_quad_tail(array[] int dates, int g, array[] vector pmf,
                            array[,] matrix kern, vector wroot,
                            vector perror, real pu, vector pmiss, int win,
                            array[,] int active, array[,] int parent,
                            array[,] int pdelay, array[,] int order, int L,
                            int D, int entry) {
  int E = size(dates);
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  array[E] int sc = rep_array(0, E);
  if (num_elements(wroot) > 0) {
    sc = epidisttree_within_day(obs, active[g], parent[g], order[g]);
  }
  vector[E] b = epidisttree_all_wrong(
    obs, active[g], pmiss,
    epidisttree_log_err(perror, pu, rep_array(win, E))
  );
  vector[E] pending = rep_vector(0, E);
  for (e in 1:E) {
    pending[e] = active[g, e] && !obs[e] && e != entry;
  }
  b[order[g, 1]] = 1;
  return epidisttree_all_wrong_root_nodes(
    pmf, kern, wroot, sc, parent[g], pdelay[g], order[g], b, pending, L, D
  );
}

/**
  * Log-likelihood of one individual's recorded dates from a shared grid
  *
  * The grid messages of epidisttree_grid_msgs() and the root message of
  * epidisttree_grid_tail() can be given, so rows that share them only add
  * their root's evidence and sum over their own root window. A recorded root
  * date off the grid adds the one day on which it is right.
  *
  * @param dates Recorded dates relative to the earliest,
  *   epidisttree_missing_date() if missing. For a date known only to a range
  *   of days, the first day.
  * @param uppers The last day of each recorded date, equal to `dates` for a
  *   single date. The true date is a day of the range if the record is
  *   right.
  * @param g Pathway index.
  * @param tobs Observation time relative to the same anchor.
  * @param tref,win First day and number of days of the root window.
  * @param ewin Number of days from `tref` a wrong date can fall on. It is
  *   `win` unless the row is not censored, when wrong dates can fall
  *   after the last possible root.
  * @param pmf,cdf Daily pmf of each delay over 0 to D - 1 days, and its
  *   cumulative sum.
  * @param perror Probability a recorded date is wrong, for each event.
  * @param pu Mixing weight of the uniform error family, 1 without kernels.
  * @param kwt,kth Weights of each shift of each error kernel, one column per
  *   kernel and no rows without one, and their mixing weights, as in
  *   epidisttree_kernel_ev().
  * @param pmiss Probability a happened event is unrecorded, for each event.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param cw Running sums of the root curve's weights from the window's
  *   first day, starting at 0. Used when `root_prior` is 2.
  * @param active,parent,pdelay,order,depth Pathway tree structure.
  * @param reach Latest an event can fall after the root, by pathway, in
  *   days: the longest sum along a path of the maximum delays less one.
  * @param D Maximum delay.
  * @param entry Event that puts an individual in the line list, 0 for the
  *   root. An unrecorded entry event must have happened by `tobs`. The
  *   normalisation by the probability of entry is in
  *   epidisttree_entry_lnorm().
  * @param msgs,moff A vector holding epidisttree_grid_msgs() for the row from
  *   position `moff + 1`, or an empty vector to build them here.
  * @param hr epidisttree_grid_tail() for the row's recorded pattern, or an
  *   empty vector to build it here.
  * @param tcens Last contact time, at most `tobs`. An unrecorded event after
  *   it carries no evidence, and a wrong record of an event other than the
  *   entry event comes from an event on or before it. It is `tobs` for a row
  *   with no last contact.
  * @return The log-likelihood.
  * @ingroup epidisttree
  */
real epidisttree_grid_ll(array[] int dates, array[] int uppers, int g, int tobs,
                        int tref, int win, int ewin, array[] vector pmf,
                        array[] vector cdf, vector perror, real pu, matrix kwt,
                        vector kth, vector pmiss, real pgrowth, int root_prior,
                        vector lq, vector cw, array[,] int active,
                        array[,] int parent, array[,] int pdelay,
                        array[,] int order, array[] int depth,
                        array[] int reach, int D, int entry, vector msgs,
                        int moff, vector hr, int tcens) {
  int E = size(dates);
  int r = order[g, 1];
  int wstart = tref;
  int wlast = wstart + win - 1;
  int wend = min(wlast, tobs);
  int L = reach[g] + 1;
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  int max_shift = epidisttree_error_max_shift(perror, pu, kwt, ewin);
  array[E] int gobs = epidisttree_grid_records(obs, r, max_shift);
  int full = epidisttree_full_row(tcens, tobs, dates, uppers, obs);
  array[3] int bounds = full
    ? epidisttree_full_grid(reach[g] + depth[g], tobs, wstart, wend)
    : epidisttree_grid(
    dates, gobs, reach[g] + depth[g], tobs, wstart, wend, max_shift
  );
  int lo = bounds[1];
  int rhi = bounds[2];
  // With nothing to set the grid every day is off it.
  if (rhi < lo) {
    lo = wstart;
    rhi = wstart - 1;
  }
  real lnorm = epidisttree_root_lnorm(pgrowth, win);
  // Roots off the grid are too far from every record for a kernel error.
  // The days of its window for each event, as in epidisttree_grid_msgs().
  array[E] int ew = epidisttree_event_wins(
    E, r, entry, ewin, tref, tobs, tcens
  );
  vector[E] log_err = epidisttree_log_err(perror, pu, ew);
  real log_kept = log1m(pmiss[r]);
  real log_ok = log_sum_exp(log1m(perror[r]), log_err[r]);
  real grid_ll = negative_infinity();
  if (rhi >= lo) {
    int n = rhi - lo + 1;
    // The shared grid starts before any root window can.
    int o = full ? 0 : lo - epidisttree_shared_grid(
      dates, obs, r, reach[g] + depth[g], tobs, max_shift
    )[1];
    vector[n] m = num_elements(msgs) > 0
                    ? msgs[(moff + o + 1):(moff + o + n)]
                    : epidisttree_grid_msgs(
                      dates, uppers, g, tobs, pmf, cdf, perror, pu, kwt, kth,
                      pmiss, active, parent, pdelay, order, depth, reach, D,
                      entry, tref, ewin, tcens
                    )[(o + 1):(o + n)];
    vector[n] ev_r = epidisttree_event_ev(
      n, lo, dates[r], uppers[r], obs[r], log_kept, log_err[r], log_ok,
      log(pmiss[r]), perror[r],
      epidisttree_wrong_limit(r, r, entry, tobs, tcens), tobs, tcens, max_shift,
      kwt, kth, tref, tref + ew[r] - 1
    );
    grid_ll = epidisttree_log_sum_exp(
      m + ev_r
      + epidisttree_root_lw(lo, n, tref, win, pgrowth, root_prior, lnorm, lq)
    );
  }
  // Roots off the grid make every date below the root wrong. Before it
  // every event has happened, so each contributes a constant.
  vector[E] b = epidisttree_all_wrong(obs, active[g], pmiss, log_err);
  real br = b[r];
  b[r] = 1;
  real c_root_children = prod(b);
  // A recorded root date off the grid is the one day it is right.
  int t0 = dates[r];
  int fix = obs[r] && t0 >= wstart && t0 <= wend && (t0 < lo || t0 > rhi);
  int after = max(rhi, wstart - 1);
  vector[L] h;
  if ((wend > after && tobs - wend < L - 1)
      || (fix && tobs - t0 < L - 1)) {
    h = num_elements(hr) > 0
          ? hr
          : epidisttree_grid_tail(
            dates, g, pmf, perror, pu, pmiss, ewin, active, parent, pdelay,
            order, L, D, entry
          );
  }
  real off = 0;
  int early = min(lo - 1, wend);
  if (early >= wstart) {
    off += br * c_root_children * epidisttree_root_wsum(
      wstart, early, tref, win, pgrowth, root_prior, lnorm, cw
    );
  }
  // After it, events near the observation time may not have happened yet.
  if (wend > after) {
    // Far enough before the observation time every event has happened.
    if (tobs - wend >= L - 1) {
      off += br * c_root_children * epidisttree_root_wsum(
        after + 1, wend, tref, win, pgrowth, root_prior, lnorm, cw
      );
    } else {
      // Days at least L - 1 before the observation time take its last value.
      int d1 = min(wend, tobs - L + 1);
      if (d1 > after) {
        off += br * h[L] * epidisttree_root_wsum(
          after + 1, d1, tref, win, pgrowth, root_prior, lnorm, cw
        );
      }
      int d0 = max(after, d1) + 1;
      if (d0 <= wend) {
        int n = wend - d0 + 1;
        off += br * dot_product(
          exp(epidisttree_root_lw(
            d0, n, tref, win, pgrowth, root_prior, lnorm, lq
          )),
          reverse(h[(tobs - wend + 1):(tobs - d0 + 1)])
        );
      }
    }
  }
  if (fix) {
    real k0 = tobs - t0 >= L - 1 ? c_root_children : h[tobs - t0 + 1];
    off += (exp(log_kept + log_ok) - br) * k0
           * exp(epidisttree_root_lw(
             t0, 1, tref, win, pgrowth, root_prior, lnorm, lq
           )[1]);
  }
  return epidisttree_log_sum_exp([grid_ll, epidisttree_log(off)]');
}

/**
  * Coefficients of the evidence of a row with a last contact
  *
  * epidisttree_cf_kinds() with the days a wrong date can fall on set by
  * epidisttree_event_win().
  *
  * @param perror,pu,pmiss As in epidisttree_cf_kinds().
  * @param win Days of the row's window.
  * @param entry,root The entry event and the root, 0 for none.
  * @param tref,tobs,tcens First day of the window, observation time and
  *   last contact time.
  * @return The coefficients, as in epidisttree_cf_kinds().
  * @ingroup epidisttree
  */
matrix epidisttree_cf_cens(vector perror, real pu, vector pmiss, int win,
                          int entry, int root, int tref, int tobs,
                          int tcens) {
  int E = num_elements(pmiss);
  matrix[4, 3 * E] cf = rep_matrix(0, 4, 3 * E);
  for (e in 1:E) {
    real kept = 1 - pmiss[e];
    int ew = epidisttree_event_win(e, root, entry, win, tref, tobs, tcens);
    real err = perror[e] * pu / ew;
    cf[2, e] = pmiss[e];
    cf[3, e] = e != entry;
    cf[1, E + e] = kept * (1 - perror[e]);
    for (kind in 1:2) {
      cf[2, kind * E + e] = kept * err;
      cf[4, kind * E + e] = pu < 1 ? kept * perror[e] : 0;
    }
  }
  return cf;
}

/**
  * Coefficients of the evidence each kind of record gives
  *
  * The evidence about an event's true date `t` is
  * `A 1(t = date) + B 1(t <= T) + C 1(t > T)`, with `T` the observation time,
  * plus that of a kernel error near the record (epidisttree_kernel_ev()).
  * Expanding it puts each true date at its record or leaves it free before or
  * after `T`, which is what makes the closed form possible. The coefficients
  * depend only on the parameters and on the kind of record, so they are built
  * once per stratum.
  *
  * @param perror Error probability of each event.
  * @param pu Mixing weight of the uniform error family.
  * @param pmiss Missingness probability of each event.
  * @param win Number of days in the root window, over which a uniform
  *   wrong date falls.
  * @param entry Entry event, 0 for the root.
  * @return Rows `A`, `B`, `C` and the probability a date is recorded and
  *   wrong, when an error kernel can explain it (0 otherwise). Column
  *   `kind * E + e` is for event `e`
  *   with a record of kind 0 (unrecorded), 1 (recorded by `T`) or 2
  *   (recorded after `T`). The row indices built in R give each event's
  *   column, so a column above `E` means a recorded date.
  * @ingroup epidisttree
  */
matrix epidisttree_cf_kinds(vector perror, real pu, vector pmiss, int win,
                           int entry) {
  // With no last contact every event's window is `win`.
  return epidisttree_cf_cens(perror, pu, pmiss, win, entry, 0, 0, 0, 0);
}

/**
  * Message from a leaf to its parent on one day, in closed form
  *
  * `A f(d - u) + B F(T - u) + C (1 - F(T - u))` for a leaf recorded on day
  * `d`, where `f` and `F` are the delay pmf and CDF.
  *
  * @param u Parent date.
  * @param x Leaf event.
  * @param dates,uppers First and last day of each recorded date.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of epidisttree_cf_kinds().
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param ks The leaf's pmf smoothed by its local errors
  *   (epidisttree_smooth()), used when `max_shift` is above 0 and it is
  *   recorded.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @return The message.
  * @ingroup epidisttree
  */
real epidisttree_leaf_at(int u, int x, array[] int dates, array[] int uppers,
                        array[,] int cfcol, int ri, matrix cf, vector pmf,
                        vector cdf, int D, int tlim, vector ks, int max_shift) {
  // The bounds checks of epidisttree_dcdf() and epidisttree_dpmf() are
  // inline so a constant or zero term adds no autodiff node. Every row runs
  // this, and calls to the shared functions would add about 2% to the Ebola
  // gradient.
  int y = tlim - u;
  real b = cf[2, cfcol[ri, x]];
  real c = cf[3, cfcol[ri, x]];
  real out;
  if (y >= D - 1) {
    out = b;
  } else if (y < 0) {
    out = c;
  } else {
    out = b * cdf[y + 1] + c * epidisttree_dccdf(pmf, cdf, y, D);
  }
  if (cfcol[ri, x] > size(dates)) {
    int z = uppers[x] - u;
    int w = uppers[x] - dates[x];
    if (w == 0 && z >= 0 && z < D) {
      out += cf[1, cfcol[ri, x]] * pmf[z + 1];
    }
    if ((max_shift > 0 || w > 0) && z + max_shift >= 0
        && z + max_shift < D + w + 2 * max_shift) {
      out += ks[z + max_shift + 1];
    }
  }
  // A CDF that rounds above 1 can make the message slightly negative. Not
  // fmax(), which would turn a NaN into 0 and hide it.
  return out < 0 ? 0 : out;
}

/**
  * Message from an event with one leaf below it to its parent, on one day
  *
  * The event `h` is at its record or free. Free, the sum over its date is the
  * pmf or CDF of the two delays in sequence: `A_h f_h(d_h - s) m_x(d_h) + B_h
  * [A_x f_hx(d_x - s) + B_x F_hx(T - s) + C_x (F_h(T - s) - F_hx(T - s))] + C_h
  * C_x (1 - F_h(T - s))`.
  *
  * @param s Parent date.
  * @param h The event.
  * @param x Its leaf.
  * @param dates,uppers First and last day of each recorded date.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of epidisttree_cf_kinds().
  * @param pmf_h,cdf_h Pmf and CDF of the delay into `h`.
  * @param conv,cconv Pmf and CDF of the two delays in sequence, over 0 to
  *   2 D - 2 days.
  * @param m_at_record Message from the leaf to `h` on its recorded date.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param ks_h Pmf of the delay into `h` smoothed by the local errors of
  *   `h`, each weighted by the leaf's message on that day.
  * @param ks2_x Pmf of the two delays in sequence smoothed by the local
  *   errors of `x`.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @return The message.
  * @ingroup epidisttree
  */
real epidisttree_path_at(int s, int h, int x, array[] int dates,
                        array[] int uppers, array[,] int cfcol, int ri,
                        matrix cf, vector pmf_h, vector cdf_h, vector conv,
                        vector cconv, real m_at_record, int D, int tlim,
                        vector ks_h, vector ks2_x, int max_shift) {
  // Bounds checks inline, as in epidisttree_leaf_at().
  int L = 2 * D - 1;
  int y = tlim - s;
  real f_h = epidisttree_dcdf(cdf_h, y, D);
  real f_hx = epidisttree_dcdf(cconv, y, L);
  real c_x = cf[3, cfcol[ri, x]];
  real free = cf[2, cfcol[ri, x]] * f_hx + c_x * (f_h - f_hx);
  if (cfcol[ri, x] > size(dates)) {
    int z = uppers[x] - s;
    int w = uppers[x] - dates[x];
    if (w == 0 && z >= 0 && z < L) {
      free += cf[1, cfcol[ri, x]] * conv[z + 1];
    }
    if ((max_shift > 0 || w > 0) && z + max_shift >= 0
        && z + max_shift < L + w + 2 * max_shift) {
      free += ks2_x[z + max_shift + 1];
    }
  }
  real out = cf[2, cfcol[ri, h]] * free
             + cf[3, cfcol[ri, h]] * c_x
               * epidisttree_dccdf(pmf_h, cdf_h, y, D);
  if (cfcol[ri, h] > size(dates)) {
    int z = uppers[h] - s;
    int w = uppers[h] - dates[h];
    if (w == 0 && z >= 0 && z < D) {
      out += cf[1, cfcol[ri, h]] * pmf_h[z + 1] * m_at_record;
    }
    if ((max_shift > 0 || w > 0) && z + max_shift >= 0
        && z + max_shift < D + w + 2 * max_shift) {
      out += ks_h[z + max_shift + 1];
    }
  }
  // CDFs that round above 1 or out of order can make it slightly negative.
  return out < 0 ? 0 : out;
}

/**
  * Message from the leaf below a child of the root on the child's record
  *
  * @param e The child of the root.
  * @param g Pathway.
  * @param below,pdelay Leaf below each child of the root, and delay into
  *   each event, by pathway.
  * @param dates,uppers First and last day of each recorded date.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of epidisttree_cf_kinds().
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param ks,max_shift Each event's pmf smoothed by its local errors, and the
  *   largest shift, as in epidisttree_root_msg().
  * @return The message, 0 if `e` has no leaf below it or is not recorded on a
  *   single day.
  * @ingroup epidisttree
  */
real epidisttree_m_at_record(int e, int g, array[,] int below,
                            array[,] int pdelay, array[] int dates,
                            array[] int uppers, array[,] int cfcol, int ri,
                            matrix cf, array[] vector pmf, array[] vector cdf,
                            int D, int tlim, array[] vector ks, int max_shift) {
  int x = below[g, e];
  if (x == 0 || cfcol[ri, e] <= size(dates) || uppers[e] > dates[e]) {
    return 0;
  }
  int k = pdelay[g, x];
  return epidisttree_leaf_at(
    dates[e], x, dates, uppers, cfcol, ri, cf, pmf[k], cdf[k], D, tlim, ks[x],
    max_shift
  );
}

/**
  * Product of the closed-form messages to the root on one day
  *
  * @param s Root date.
  * @param g Pathway.
  * @param root_children Children of the root by pathway, padded with 0.
  * @param below Leaf below each child of the root by pathway, 0 for none.
  * @param pair Index into `conv` of each event with a leaf below it, by
  *   pathway.
  * @param pdelay Delay into each event by pathway.
  * @param dates,uppers First and last day of each recorded date.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of epidisttree_cf_kinds().
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param conv,cconv Pmfs and CDFs of pairs of delays in sequence.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param ks,ks2 For each recorded event, its local errors smoothed by the
  *   delay pmf into it, or for an event with a leaf below it by that pmf
  *   times the leaf's message (`ks`), and for a leaf below a child of the
  *   root by the pmf of the two delays in sequence (`ks2`). See
  *   epidisttree_closed_ll(). Used when `max_shift` is above 0.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @param use Whether each child of the root, by position in `root_children`,
  *   is in the product.
  * @return The product of the messages.
  * @ingroup epidisttree
  */
real epidisttree_root_msg(int s, int g, array[,] int root_children,
                         array[,] int below, array[,] int pair,
                         array[,] int pdelay, array[] int dates,
                         array[] int uppers, array[,] int cfcol, int ri,
                         matrix cf, array[] vector pmf, array[] vector cdf,
                         array[] vector conv, array[] vector cconv, int D,
                         int tlim, array[] vector ks, array[] vector ks2,
                         int max_shift, array[] int use) {
  real out = 1;
  for (j in 1:size(dates)) {
    int e = root_children[g, j];
    if (e == 0) {
      break;
    }
    if (!use[j]) {
      continue;
    }
    int k = pdelay[g, e];
    int x = below[g, e];
    if (x == 0) {
      out *= epidisttree_leaf_at(
        s, e, dates, uppers, cfcol, ri, cf, pmf[k], cdf[k], D, tlim, ks[e],
        max_shift
      );
    } else {
      out *= epidisttree_path_at(
        s, e, x, dates, uppers, cfcol, ri, cf, pmf[k], cdf[k], conv[pair[g, e]],
        cconv[pair[g, e]],
        epidisttree_m_at_record(
          e, g, below, pdelay, dates, uppers, cfcol, ri, cf, pmf, cdf, D, tlim,
          ks, max_shift
        ),
        D, tlim, ks[e], ks2[x], max_shift
      );
    }
  }
  return out;
}

/**
  * A tabulated function on a run of days, read backwards
  *
  * Entry `j` is `f` at `i0 - j + 1`, counted from 0. Below 0 it is `lo`,
  * and from `len` on it is `hi`. Slices rather than a loop, so a run of
  * days costs one node of the autodiff tree rather than one per day.
  *
  * @param f The function, from 0.
  * @param i0 Index of the first entry.
  * @param n Number of entries.
  * @param lo,hi Values below 0 and from `len` on.
  * @param len First index at which the value is `hi`.
  * @return The `n` values.
  * @ingroup epidisttree
  */
vector epidisttree_rev_seg(vector f, int i0, int n, real lo, real hi,
                          int len) {
  int top = min(i0, len - 1);
  int bottom = max(i0 - n + 1, 0);
  int n_hi = min(n, max(0, i0 - len + 1));
  int n_mid = max(0, top - bottom + 1);
  vector[n] out;
  if (n_hi > 0) {
    out[1:n_hi] = rep_vector(hi, n_hi);
  }
  if (n_mid > 0) {
    out[(n_hi + 1):(n_hi + n_mid)] = reverse(f[(bottom + 1):(top + 1)]);
  }
  if (n_hi + n_mid < n) {
    out[(n_hi + n_mid + 1):n] = rep_vector(lo, n - n_hi - n_mid);
  }
  return out;
}

/**
  * Whether a tabulated function read backwards is constant on a run of days
  *
  * @param i0,n,len As in epidisttree_rev_seg().
  * @return 0 if every entry is below 0, 1 if every entry is from `len` on,
  *   and -1 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_seg_kind(int i0, int n, int len) {
  if (i0 - n + 1 >= len) {
    return 1;
  }
  if (i0 < 0) {
    return 0;
  }
  return -1;
}

/**
  * Message from a child of the root without its recorded-date terms
  *
  * The terms of a child's message to the root that are not at a record (see
  * epidisttree_root_child_coef()), by the number of days `u` the root falls
  * before the observation time. They depend only on which events are recorded,
  * so they are the same for every row of a stratum with that pathway and
  * pattern.
  *
  * @param e The child of the root.
  * @param x The leaf below it, 0 if it is a leaf.
  * @param g,pair,pdelay,cfcol,ri,cf,cdf,cconv,D As in epidisttree_root_msg().
  * @param ccdf epidisttree_tail() of each delay's pmf.
  * @return Entry `u + 1` for `u` from 0 to `2 D - 3`. From `D - 1` days for
  *   a leaf, and from `2 D - 2` days otherwise, the terms are constant: `B`
  *   of the child, times `B` of its leaf if it has one.
  * @ingroup epidisttree
  */
vector epidisttree_root_child_free(int e, int x, int g, array[,] int pair,
                                  array[,] int pdelay, array[,] int cfcol,
                                  int ri, matrix cf, array[] vector cdf,
                                  array[] vector ccdf, array[] vector cconv,
                                  int D) {
  int L = 2 * D - 1;
  int k = pdelay[g, e];
  real b_e = cf[2, cfcol[ri, e]];
  real c_e = cf[3, cfcol[ri, e]];
  // The child has happened, or is still to happen when it can be. Written in
  // the upper tail only then, as each form keeps its precision where the
  // other loses it.
  vector[L - 1] m_e = rep_vector(b_e, L - 1);
  if (D > 1) {
    if (c_e > 0) {
      m_e[1:(D - 1)] = b_e + (c_e - b_e) * ccdf[k][1:(D - 1)];
    } else {
      m_e[1:(D - 1)] = b_e * cdf[k][1:(D - 1)];
    }
  }
  if (x == 0) {
    return m_e;
  }
  real b_x = cf[2, cfcol[ri, x]];
  real c_x = cf[3, cfcol[ri, x]];
  return c_x * m_e + b_e * (b_x - c_x) * cconv[pair[g, e]][1:(L - 1)];
}

/**
  * Product of the closed-form messages to the root on a run of days
  *
  * epidisttree_root_msg() on each of `n` days from `a`, as vectors. Unlike it,
  * a message is not floored at 0, so the caller floors the sum. A CDF that is 0
  * or 1 on every day of the run, as every CDF is outside real time, and a pmf
  * that is 0 on every day, are folded into constants, so the run costs a vector
  * only for the terms that vary on it. The terms that are not at a record can
  * be looked up in `kfree`.
  *
  * @param a First root date.
  * @param n Number of days.
  * @param g,root_children,below,pair,pdelay,dates,uppers,cfcol,ri,cf,pmf,cdf
  *   As in epidisttree_root_msg().
  * @param conv,cconv,D,tlim As in epidisttree_root_msg().
  * @param kfree epidisttree_root_child_free() of each child of the root, or
  *   empty to compute the terms here.
  * @param ks,ks2,max_shift As in epidisttree_root_msg().
  * @param use As in epidisttree_root_msg().
  * @return The product of the messages on each day.
  * @ingroup epidisttree
  */
vector epidisttree_root_msg_cached(int a, int n, int g,
                                  array[,] int root_children,
                                  array[,] int below, array[,] int pair,
                                  array[,] int pdelay, array[] int dates,
                                  array[] int uppers, array[,] int cfcol,
                                  int ri, matrix cf, array[] vector pmf,
                                  array[] vector cdf, array[] vector conv,
                                  array[] vector cconv, int D, int tlim,
                                  array[] vector kfree, array[] vector ks,
                                  array[] vector ks2, int max_shift,
                                  array[] int use) {
  int E = size(dates);
  int cached = size(kfree) > 0;
  int L = 2 * D - 1;
  // The product is `scale` times `out`, with `out` used only once a message
  // varies over the run.
  real scale = 1;
  int has_scale = 0;
  int has_out = 0;
  vector[n] out;
  for (j in 1:E) {
    int e = root_children[g, j];
    if (e == 0) {
      break;
    }
    if (!use[j]) {
      continue;
    }
    int k = pdelay[g, e];
    int x = below[g, e];
    int fk = epidisttree_seg_kind(tlim - a, n, D - 1);
    int w_e = uppers[e] - dates[e];
    int at_record_e = cfcol[ri, e] > E && w_e == 0
                && epidisttree_seg_kind(dates[e] - a, n, D) < 0;
    int near_e = cfcol[ri, e] > E && (max_shift > 0 || w_e > 0)
                 && epidisttree_seg_kind(
                   uppers[e] + max_shift - a, n, D + w_e + 2 * max_shift
                 ) < 0;
    // The message is `m0` plus `mv` where `has_mv`.
    real m0;
    // Whether `m0` is added to `mv`, so a zero costs no vector.
    int add_m0 = 1;
    int has_mv = 0;
    vector[n] mv;
    if (x == 0) {
      real b = cf[2, cfcol[ri, e]];
      real c = cf[3, cfcol[ri, e]];
      if (fk >= 0) {
        m0 = c + (b - c) * fk;
      } else if (cached) {
        m0 = 0;
        add_m0 = 0;
        mv = epidisttree_rev_seg(kfree[j], tlim - a, n, c, b, D - 1);
        has_mv = 1;
      } else {
        m0 = 0;
        add_m0 = 0;
        mv = b * epidisttree_rev_seg(cdf[k], tlim - a, n, 0, 1, D - 1)
             + c * epidisttree_rev_seg(
               epidisttree_tail(pmf[k]), tlim - a, n, 1, 0, D - 1
             );
        has_mv = 1;
      }
      if (at_record_e) {
        vector[n] t = cf[1, cfcol[ri, e]]
                      * epidisttree_pmf_lag(pmf[k], D, dates[e], a, n);
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
      if (near_e) {
        vector[n] t = epidisttree_rev_seg(
          ks[e], uppers[e] + max_shift - a, n, 0, 0, D + w_e + 2 * max_shift
        );
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
    } else {
      int p = pair[g, e];
      int fxk = epidisttree_seg_kind(tlim - a, n, L - 1);
      int w_x = uppers[x] - dates[x];
      int at_record_x = cfcol[ri, x] > E && w_x == 0
                  && epidisttree_seg_kind(dates[x] - a, n, L) < 0;
      real b_e = cf[2, cfcol[ri, e]];
      real c_e = cf[3, cfcol[ri, e]];
      real b_x = cf[2, cfcol[ri, x]];
      real c_x = cf[3, cfcol[ri, x]];
      if (fk >= 0 && fxk >= 0) {
        m0 = b_e * (b_x * fxk + c_x * (fk - fxk)) + c_e * c_x * (1 - fk);
      } else if (cached) {
        m0 = 0;
        add_m0 = 0;
        mv = epidisttree_rev_seg(
          kfree[j], tlim - a, n, c_e * c_x, b_e * b_x, L - 1
        );
        has_mv = 1;
      } else {
        vector[n] f_e = epidisttree_rev_seg(cdf[k], tlim - a, n, 0, 1, D - 1);
        vector[n] f_ex = epidisttree_rev_seg(
          cconv[p], tlim - a, n, 0, 1, L - 1
        );
        m0 = 0;
        add_m0 = 0;
        mv = b_e * (b_x * f_ex + c_x * (f_e - f_ex))
             + c_e * c_x * epidisttree_rev_seg(
               epidisttree_tail(pmf[k]), tlim - a, n, 1, 0, D - 1
             );
        has_mv = 1;
      }
      if (at_record_x) {
        vector[n] t = b_e * cf[1, cfcol[ri, x]]
                      * epidisttree_pmf_lag(conv[p], L, dates[x], a, n);
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
      if (at_record_e) {
        vector[n] t = cf[1, cfcol[ri, e]] * epidisttree_m_at_record(
          e, g, below, pdelay, dates, uppers, cfcol, ri, cf, pmf, cdf, D, tlim,
          ks, max_shift
        ) * epidisttree_pmf_lag(pmf[k], D, dates[e], a, n);
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
      if (cfcol[ri, x] > E && (max_shift > 0 || w_x > 0)
          && epidisttree_seg_kind(
            uppers[x] + max_shift - a, n, L + w_x + 2 * max_shift
          ) < 0) {
        vector[n] t = b_e * epidisttree_rev_seg(
          ks2[x], uppers[x] + max_shift - a, n, 0, 0, L + w_x + 2 * max_shift
        );
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
      if (near_e) {
        vector[n] t = epidisttree_rev_seg(
          ks[e], uppers[e] + max_shift - a, n, 0, 0, D + w_e + 2 * max_shift
        );
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
    }
    if (!has_mv) {
      scale *= m0;
      has_scale = 1;
    } else if (has_out) {
      if (add_m0) {
        mv += m0;
      }
      out = out .* mv;
    } else {
      out = add_m0 ? mv + m0 : mv;
      has_out = 1;
    }
  }
  if (!has_out) {
    return rep_vector(scale, n);
  }
  return has_scale ? scale * out : out;
}

/**
  * Likelihood of the all-wrong roots of a pathway the closed form applies to
  *
  * All-wrong roots make every recorded date wrong, so their likelihood depends
  * only on which events are recorded. It is the same for every row of a stratum
  * with that pathway and pattern. Entry `u` is the likelihood of the roots on
  * the last `u` days before the observation time `T`, so a row reads the entry
  * for its number of days. The root window must end at `T`, as
  * as_epidist_tree_model() builds it.
  *
  * A root after every recorded date leaves no date at its record, so its
  * message is the product of the terms of each child that are not at a record
  * (epidisttree_root_child_free()). This needs no convolution of the delays,
  * unlike epidisttree_all_wrong_root().
  *
  * @param kfree epidisttree_root_child_free() of each child of the root.
  * @param b_root `B` coefficient of the root.
  * @param reach Latest an event can fall after the root, in days.
  * @param win Number of days the root can fall on, ending at `T`.
  * @param pgrowth,root_prior,lq As in epidisttree_grid_ll().
  * @return The prior-weighted likelihood of the roots on the last 1 to
  *   `reach` days before `T`.
  * @ingroup epidisttree
  */
vector epidisttree_all_wrong_tail_closed(array[] vector kfree, real b_root,
                                        int reach, int win, real pgrowth,
                                        int root_prior, vector lq) {
  int n = min(reach, win);
  vector[reach] out = rep_vector(0, reach);
  if (n < 1) {
    return out;
  }
  vector[n] hr = rep_vector(b_root, n);
  for (j in 1:size(kfree)) {
    hr = hr .* kfree[j][1:n];
  }
  vector[win] lw = epidisttree_root_lw_back(win, pgrowth, root_prior, lq);
  out[1:n] = cumulative_sum(exp(lw[1:n]) .* hr);
  // The root cannot fall before the window.
  if (n < reach) {
    out[(n + 1):reach] = rep_vector(out[n], reach - n);
  }
  return out;
}

/**
  * Total weight of the root prior over a run of days
  *
  * The sum of exp(epidisttree_root_lw()) from `a` to `b`, without a vector
  * of daily weights.
  *
  * @param a,b First and last day, within the root window.
  * @param tref,win,root_prior,lnorm As in epidisttree_root_lw().
  * @param pgrowth Growth rate of the root prior, 0 unless it grows.
  * @param cw Running sums of the root curve's weights from the window's
  *   first day, starting at 0. Used when `root_prior` is 2.
  * @return The sum of the prior weights from `a` to `b`.
  * @ingroup epidisttree
  */
real epidisttree_root_wsum(int a, int b, int tref, int win, real pgrowth,
                          int root_prior, real lnorm, vector cw) {
  if (root_prior == 2) {
    // The curve's window starts on `tref` and has no weight outside it.
    int W = num_elements(cw) - 1;
    int a1 = max(a, tref) - tref + 1;
    int b1 = min(b - tref + 1, W);
    return b1 < a1 ? 0 : cw[b1 + 1] - cw[a1];
  }
  if (b < a) {
    return 0;
  }
  if (root_prior == 0) {
    return (b - a + 1.0) / win;
  }
  return exp(
    pgrowth * (a - tref - win + 1) - lnorm
    + epidisttree_root_lnorm(-pgrowth, b - a + 1)
  );
}

/**
  * Whether a closed-form basis function is a pmf rather than a CDF
  *
  * Basis functions are numbered delay pmfs `1:K`, delay CDFs `K + 1:K`,
  * pair pmfs `2K + 1:P` and pair CDFs `2K + P + 1:P`.
  *
  * @param b Basis function.
  * @param K Number of delays.
  * @param P Number of pairs of delays in sequence.
  * @return 1 for a pmf, 0 for a CDF.
  * @ingroup epidisttree
  */
int epidisttree_is_pmf(int b, int K, int P) {
  return b <= K || (b > 2 * K && b <= 2 * K + P);
}

/**
  * Number of days a closed-form basis function is tabulated over
  *
  * @param b Basis function, numbered as in epidisttree_is_pmf().
  * @param K Number of delays.
  * @param D Maximum delay.
  * @return D for a single delay, 2 D - 1 for a pair.
  * @ingroup epidisttree
  */
int epidisttree_basis_len(int b, int K, int D) {
  return b <= 2 * K ? D : 2 * D - 1;
}

/**
  * The delays a closed-form basis function is built from
  *
  * @param b Basis function, numbered as in epidisttree_is_pmf().
  * @param K Number of delays.
  * @param pairs The two delays of each pair.
  * @return The two delays of a pair, or a single delay twice.
  * @ingroup epidisttree
  */
array[] int epidisttree_basis_delays(int b, int K, array[,] int pairs) {
  if (b <= 2 * K) {
    return rep_array((b - 1) % K + 1, 2);
  }
  return pairs[(b - 2 * K - 1) % size(pairs) + 1];
}

/**
  * Number of days a closed-form basis function varies over
  *
  * A pmf is zero, and a CDF constant, past its delay's own maximum, or the
  * sum of the two maxima less one for a pair.
  *
  * @param b Basis function, numbered as in epidisttree_is_pmf().
  * @param K Number of delays.
  * @param Dk Maximum of each delay.
  * @param pairs The two delays of each pair.
  * @return The number of days.
  * @ingroup epidisttree
  */
int epidisttree_basis_support(int b, int K, array[] int Dk,
                             array[,] int pairs) {
  array[2] int k = epidisttree_basis_delays(b, K, pairs);
  return b <= 2 * K ? Dk[k[1]] : Dk[k[1]] + Dk[k[2]] - 1;
}

/**
  * A closed-form basis function
  *
  * @param b Basis function, numbered as in epidisttree_is_pmf().
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param conv,cconv Pmfs and CDFs of pairs of delays in sequence.
  * @return The tabulated function.
  * @ingroup epidisttree
  */
vector epidisttree_basis(int b, array[] vector pmf, array[] vector cdf,
                        array[] vector conv, array[] vector cconv) {
  int K = size(pmf);
  int P = size(conv);
  if (b <= K) {
    return pmf[b];
  }
  if (b <= 2 * K) {
    return cdf[b - K];
  }
  if (b <= 2 * K + P) {
    return conv[b - 2 * K];
  }
  return cconv[b - 2 * K - P];
}

/**
  * Growth-weighted lag table of a pmf against another basis function
  *
  * `out[delta + a] = sum_u exp(-rho u) phi(u) psi(u + delta)` for lags
  * `delta` from `1 - a` to `b - 1`, where `a` and `b` are the lengths of
  * `phi` and `psi`. A CDF `psi` is 0 below 0 and 1 from its last day on.
  * The sum over the root's date of the product of a pmf term and another
  * term is one entry. Only the first `ae` days of `phi` and `be` days of
  * `psi` vary, so the sums run over those, and each entry is as over the
  * full lengths.
  *
  * @param phi A pmf, zero from day `ae` on.
  * @param psi A pmf, zero from day `be` on, or a CDF, constant from day
  *   `be - 1` on.
  * @param psi_cdf Whether `psi` is a CDF.
  * @param rho Growth rate of the root prior, 0 for a flat prior.
  * @param n_out Length of the padded output.
  * @param ae,be Number of days `phi` and `psi` vary over
  *   (epidisttree_basis_support()).
  * @return The table, padded with zeros.
  * @ingroup epidisttree
  */
vector epidisttree_lag_table(vector phi, vector psi, int psi_cdf, real rho,
                            int n_out, int ae, int be) {
  int a = num_elements(phi);
  int b = num_elements(psi);
  vector[ae] wphi = phi[1:ae] .* exp(-rho * linspaced_vector(ae, 0, ae - 1));
  // The weighted mass of `phi` from each day on, and none past `ae`.
  vector[ae + 1] above = append_row(
    reverse(cumulative_sum(reverse(wphi))), 0
  );
  int top = psi_cdf ? be - 2 : be - 1;
  vector[n_out] out = rep_vector(0, n_out);
  for (j in 1:(a + b - 1)) {
    int delta = j - a;
    int u0 = max(0, -delta);
    int u1 = min(ae - 1, top - delta);
    if (u0 <= u1) {
      out[j] = dot_product(
        wphi[(u0 + 1):(u1 + 1)], psi[(u0 + delta + 1):(u1 + delta + 1)]
      );
    }
    if (psi_cdf) {
      // `psi` holds its last value from day `be - 1` and is 1 from `b - 1`.
      int c1 = min(ae, max(0, be - 1 - delta));
      int c0 = min(ae, max(0, b - 1 - delta));
      if (c1 < c0) {
        out[j] += psi[be] * (above[c1 + 1] - above[c0 + 1]);
      }
      out[j] += above[c0 + 1];
    }
  }
  return out;
}

/**
  * Growth-weighted upper tail sums of a CDF or a product of two CDFs
  *
  * `out[u0 + 1] = sum_{u = u0}^{L - 1} exp(-rho u) g(u)` for `u0` from 0 to
  * `L`, where `g` is the CDF or product and equals 1 from day `L` on.
  *
  * @param g1,g2 CDFs.
  * @param has2 Whether to multiply by `g2`.
  * @param rho Growth rate of the root prior, 0 for a flat prior.
  * @param n_out Length of the padded output.
  * @return The table, padded with zeros.
  * @ingroup epidisttree
  */
vector epidisttree_tail_table(vector g1, vector g2, int has2, real rho,
                             int n_out) {
  int n1 = num_elements(g1);
  int n2 = has2 ? num_elements(g2) : 0;
  int lg = max(n1, n2) - 1;
  vector[n_out] out = rep_vector(0, n_out);
  for (i in 1:lg) {
    int u = lg - i;
    real g = u >= n1 - 1 ? 1 : g1[u + 1];
    if (has2 && u < n2 - 1) {
      g *= g2[u + 1];
    }
    out[u + 1] = out[u + 2] + exp(-rho * u) * g;
  }
  return out;
}

/**
  * Sum over the root's date of the product of two message terms
  *
  * Each term is a basis function of the root date `t`, a pmf at
  * `offset - t` or a CDF at `tobs - t`, or a constant (basis 0). The root
  * prior weights each day by `exp(rho (t - tend) - lnorm)`. With growth
  * that weight is applied on the log scale, as `exp(rho (t - tend))` and
  * `exp(lnorm)` can each overflow when their ratio does not. A pmf term
  * is zero outside the root's range, so its sum is a lag table entry or
  * its mass. Two CDF terms, or one and a constant, sum to a tail table
  * entry over the root's range. Two constants sum to the prior's weight on
  * that range. Without growth every weight is `1 / win`, so a pmf term is
  * a table entry over `win`.
  *
  * @param b1,o1 Basis function and offset of the first term.
  * @param b2,o2 Basis function and offset of the second term.
  * @param lo,tc First and last day the root can take.
  * @param tend Last day of the root window, which a growing prior is
  *   relative to.
  * @param rho Growth rate.
  * @param root_prior 1 if the root prior grows at rate `rho`, 0 if it is
  *   flat.
  * @param lnorm Log normalising constant of the root prior.
  * @param tab Output of epidisttree_tables() for the stratum.
  * @param lagid,tailid Index of each combination in the lag and tail
  *   tables.
  * @param K,P Numbers of delays and of pairs of delays.
  * @param D Maximum delay.
  * @return The prior-weighted sum.
  * @ingroup epidisttree
  */
real epidisttree_term_sum(int b1, int o1, int b2, int o2, int lo, int tc,
                         int tend, real rho, int root_prior, real lnorm,
                         array[] vector tab, array[,] int lagid,
                         array[,] int tailid, int K, int P, int D) {
  if (b1 == 0 && b2 == 0) {
    if (root_prior == 0) {
      return (tc - lo + 1) * exp(-lnorm);
    }
    return exp(
      rho * (lo - tend) - lnorm + epidisttree_root_lnorm(-rho, tc - lo + 1)
    );
  }
  int p1 = b1 > 0 && epidisttree_is_pmf(b1, K, P);
  int p2 = b2 > 0 && epidisttree_is_pmf(b2, K, P);
  int n_tab = size(tab);
  if (p1 || p2) {
    int phi = b1;
    int psi = b2;
    int o_phi = o1;
    int o_psi = o2;
    if (!p1 || (p2 && b2 < b1)) {
      phi = b2;
      psi = b1;
      o_phi = o2;
      o_psi = o1;
    }
    real value;
    if (psi == 0) {
      value = tab[n_tab, phi];
    } else {
      int a = epidisttree_basis_len(phi, K, D);
      int delta = o_psi - o_phi;
      if (delta < 1 - a) {
        return 0;
      }
      if (delta > epidisttree_basis_len(psi, K, D) - 1) {
        if (epidisttree_is_pmf(psi, K, P)) {
          return 0;
        }
        value = tab[n_tab, phi];
      } else {
        value = tab[lagid[phi, psi], delta + a];
      }
    }
    if (root_prior == 0) {
      return value * exp(-lnorm);
    }
    return exp(rho * (o_phi - tend) - lnorm) * value;
  }
  int g1 = b1 == 0 ? b2 : (b2 == 0 ? b1 : min(b1, b2));
  int g2 = b1 == 0 || b2 == 0 ? 0 : max(b1, b2);
  int tobs = b1 == 0 ? o2 : o1;
  int lg = max(
    epidisttree_basis_len(g1, K, D),
    g2 > 0 ? epidisttree_basis_len(g2, K, D) : 0
  ) - 1;
  int u0 = tobs - tc;
  int u1 = tobs - lo;
  int id = tailid[g1, g2 + 1];
  real s = 0;
  if (u0 < lg) {
    s = tab[id, u0 + 1] - tab[id, min(u1 + 1, lg) + 1];
  }
  // Days from `a` on, where the CDFs are one, sum in closed form.
  int a = max(u0, lg);
  if (root_prior == 0) {
    return (s + max(u1 - a + 1, 0)) * exp(-lnorm);
  }
  real lw = rho * (tobs - tend) - lnorm;
  real out = exp(lw) * s;
  if (a <= u1) {
    out += exp(lw - rho * a + epidisttree_root_lnorm(rho, u1 - a + 1));
  }
  return out;
}

/**
  * Coefficient of one term of a message to the root
  *
  * A leaf `e` gives `A f(d_e - t) + (B - C) F(T - t) + C`. An event `e`
  * with leaf `x` below it gives
  * `A_e m_x(d_e) f_e(d_e - t) + B_e A_x f_ex(d_x - t) +
  * B_e (B_x - C_x) F_ex(T - t) + (B_e - C_e) C_x F_e(T - t) + C_e C_x`.
  * Far from the observation time every CDF is one and folds into the
  * constant. The
  * basis function and offset of each term are in the row indices built in
  * R.
  *
  * @param j Term, 1 to 5 in the order above.
  * @param e The child of the root.
  * @param x The leaf below it, 0 if it is a leaf.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of epidisttree_cf_kinds().
  * @param m_at_record Message from `x` to `e` on `e`'s recorded date.
  * @param pending Whether the row is pending.
  * @return The coefficient.
  * @ingroup epidisttree
  */
real epidisttree_root_child_coef(int j, int e, int x, array[,] int cfcol,
                                int ri, matrix cf, real m_at_record,
                                int pending) {
  real b_e = cf[2, cfcol[ri, e]];
  real c_e = cf[3, cfcol[ri, e]];
  if (x == 0) {
    if (j == 1) {
      return cf[1, cfcol[ri, e]];
    }
    if (j == 2) {
      return b_e - c_e;
    }
    return pending ? c_e : b_e;
  }
  if (j == 1) {
    return cf[1, cfcol[ri, e]] * m_at_record;
  }
  real b_x = cf[2, cfcol[ri, x]];
  real c_x = cf[3, cfcol[ri, x]];
  if (j == 2) {
    return b_e * cf[1, cfcol[ri, x]];
  }
  if (j == 3) {
    return b_e * (b_x - c_x);
  }
  if (j == 4) {
    return (b_e - c_e) * c_x;
  }
  return pending ? c_e * c_x : b_e * b_x;
}

/**
  * Sum over a free root's date with at most two children, from tables
  *
  * Expands the product of the children's messages into pairs of terms and
  * sums each with epidisttree_term_sum(), so the cost does not grow with the
  * maximum delay. The basis function and offset of each term come from the
  * row indices built in R.
  *
  * @param g Pathway.
  * @param n_root_children Number of children of the root, at most 2.
  * @param root_children,below Children of the root and the leaf below each, by
  *   pathway.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param basis,term_offset Basis function and offset of each term of each
  *   child's message, by row, built in R.
  * @param cf Output of epidisttree_cf_kinds().
  * @param m1,m2 epidisttree_m_at_record() of each child.
  * @param pending Whether the row is pending.
  * @param lo,tc First and last day the root can take.
  * @param tend Last day of the root window, which a growing prior is
  *   relative to.
  * @param rho,root_prior As in epidisttree_term_sum().
  * @param lnorm Log normalising constant of the root prior.
  * @param tab,lagid,tailid As in epidisttree_term_sum().
  * @param K,P Numbers of delays and of pairs of delays.
  * @param D Maximum delay.
  * @return The prior-weighted sum of the product of the messages.
  * @ingroup epidisttree
  */
real epidisttree_free_table(int g, int n_root_children,
                           array[,] int root_children, array[,] int below,
                           array[,] int cfcol, array[,,] int basis,
                           array[,,] int term_offset, int ri, matrix cf,
                           real m1, real m2, int pending, int lo, int tc,
                           int tend, real rho, int root_prior, real lnorm,
                           array[] vector tab, array[,] int lagid,
                           array[,] int tailid, int K, int P, int D) {
  if (n_root_children == 0) {
    return epidisttree_term_sum(
      0, 0, 0, 0, lo, tc, tend, rho, root_prior, lnorm, tab, lagid, tailid, K,
      P, D
    );
  }
  int e1 = root_children[g, 1];
  int x1 = below[g, e1];
  real s = 0;
  if (n_root_children == 1) {
    for (j in 1:5) {
      int b = basis[ri, 1, j];
      if (b >= 0) {
        s += epidisttree_root_child_coef(j, e1, x1, cfcol, ri, cf, m1, pending)
             * epidisttree_term_sum(
               b, term_offset[ri, 1, j], 0, 0, lo, tc, tend, rho, root_prior,
               lnorm, tab, lagid, tailid, K, P, D
             );
      }
    }
    return s < 0 ? 0 : s;
  }
  int e2 = root_children[g, 2];
  int x2 = below[g, e2];
  for (j in 1:5) {
    int b1 = basis[ri, 1, j];
    if (b1 < 0) {
      continue;
    }
    real inner = 0;
    for (i in 1:5) {
      int b2 = basis[ri, 2, i];
      if (b2 >= 0) {
        inner += epidisttree_root_child_coef(
          i, e2, x2, cfcol, ri, cf, m2, pending
        )
                 * epidisttree_term_sum(
                   b1, term_offset[ri, 1, j], b2, term_offset[ri, 2, i], lo,
                   tc, tend, rho, root_prior, lnorm, tab, lagid, tailid, K, P,
                   D
                 );
      }
    }
    s += epidisttree_root_child_coef(
      j, e1, x1, cfcol, ri, cf, m1, pending
    ) * inner;
  }
  // Signed coefficients such as B - C can cancel to slightly below zero.
  return s < 0 ? 0 : s;
}

/**
  * Largest shift of the local errors of a closed-form row
  *
  * A kernel moves a recorded date by up to its reach, and by less than the
  * window.
  *
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row. Above the number of events means a recorded date.
  * @param E Number of events.
  * @param cf Output of epidisttree_cf_kinds().
  * @param kwt Weights of each shift of each error kernel.
  * @param ewin As in epidisttree_grid_ll().
  * @return The shift, 0 when no recorded date can have a kernel error.
  * @ingroup epidisttree
  */
int epidisttree_row_max_shift(array[,] int cfcol, int ri, int E, matrix cf,
                             matrix kwt, int ewin) {
  int max_shift = 0;
  for (e in 1:E) {
    if (cfcol[ri, e] > E && cf[4, cfcol[ri, e]] > 0) {
      int nr = rows(kwt);
      max_shift = nr < ewin - 1 ? nr : ewin - 1;
    }
  }
  return max_shift;
}

/**
  * Kernel evidence on the true dates near a date known to a range of days
  *
  * The evidence epidisttree_add_kernel_range() adds, as probabilities. When
  * nothing cuts the kernel at either end of the range, nothing cuts it on a
  * day between them, and every day has the stratum's kernel.
  *
  * @param first,last First and last day of the range.
  * @param c Probability the date is recorded and wrong.
  * @param max_shift Largest shift of a local error, at least 1.
  * @param k0 The stratum's kernel (epidisttree_kernel_k0()), or an empty
  *   vector to build each day's here.
  * @param kwt,kth,tref,tend,tobs As in epidisttree_kernel_ev().
  * @return Entry `j` is the evidence for the true date `first - max_shift + j -
  *   1`, up to `max_shift` days after the range.
  * @ingroup epidisttree
  */
vector epidisttree_kernel_range(int first, int last, real c, int max_shift,
                               vector k0, matrix kwt, vector kth, int tref,
                               int tend, int tobs) {
  int n = last - first + 1;
  int whole = num_elements(k0) == 2 * max_shift + 1
              && epidisttree_kernel_uncut(first, max_shift, tref, tend, tobs)
              && epidisttree_kernel_uncut(last, max_shift, tref, tend, tobs);
  // The first day's kernel starts the sum, so a single date adds nothing to it.
  vector[n + 2 * max_shift] out;
  out[1:(2 * max_shift + 1)] = whole
    ? c / n * k0
    : epidisttree_kernel_ev(first, c / n, kwt, kth, tref, tend, tobs);
  if (n > 1) {
    out[(2 * max_shift + 2):(n + 2 * max_shift)] = rep_vector(0, n - 1);
  }
  for (j in 2:n) {
    out[j:(j + 2 * max_shift)] += whole
      ? c / n * k0
      : epidisttree_kernel_ev(first + j - 1, c / n, kwt, kth, tref, tend, tobs);
  }
  return out;
}

/**
  * Evidence on the true dates near a record
  *
  * A date known to a range of days may be right on any of them. A kernel
  * error spreads it over the days either side too.
  *
  * @param first,last First and last day of the record.
  * @param a Coefficient of a right date (row `A` of epidisttree_cf_kinds()).
  * @param c Probability the date is recorded and wrong.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @param k0,kwt,kth,tref,tend,tobs As in epidisttree_kernel_range().
  * @return Entry `j` is the evidence for the true date `first - max_shift + j -
  *   1`, up to `max_shift` days after the record. A record of one day holds
  *   only its kernel, as its right date is a term of its own.
  * @ingroup epidisttree
  */
vector epidisttree_near_ev(int first, int last, real a, real c, int max_shift,
                          vector k0, matrix kwt, vector kth, int tref, int tend,
                          int tobs) {
  int n = last - first + 1;
  vector[n + 2 * max_shift] out;
  if (max_shift > 0) {
    out = epidisttree_kernel_range(
      first, last, c, max_shift, k0, kwt, kth, tref, tend, tobs
    );
  } else {
    out = rep_vector(0, n);
  }
  if (n > 1) {
    out[(max_shift + 1):(max_shift + n)] += rep_vector(a, n);
  }
  return out;
}

/**
  * Evidence near the records of the children of the root and their leaves
  *
  * The evidence of epidisttree_near_ev() for each record with a kernel error
  * or known to a range of days, smoothed by the pmf into it, for the
  * messages from the children of the root. A child with a leaf below it
  * weighs each day it may truly fall on by the leaf's message on that day,
  * which holds the leaf's own range.
  *
  * @param g,n_root_children,root_children,below,pair,pdelay,dates,uppers,cfcol
  *   As in epidisttree_closed_ll().
  * @param ri,cf,pmf,cdf,conv,D As in epidisttree_closed_ll().
  * @param tref,tend First and last day a wrong date can fall on.
  * @param tobs Observation time.
  * @param max_shift Largest shift, 0 without local errors.
  * @param extra Days after the first of the longest range below the root,
  *   from epidisttree_range_days().
  * @param wk,kth The weights of the first `max_shift` shifts of each error
  *   kernel and the kernels' mixing weights.
  * @param k0,sk,sk2 As in epidisttree_closed_ll(). An empty `k0` builds
  *   every kernel here.
  * @return The `ks` of epidisttree_root_msg() for each event, then its
  *   `ks2`, each padded to `2 D - 1 + extra + 2 max_shift` values.
  * @ingroup epidisttree
  */
array[] vector epidisttree_closed_near(int g, int n_root_children,
                                      array[,] int root_children,
                                      array[,] int below, array[,] int pair,
                                      array[,] int pdelay, array[] int dates,
                                      array[] int uppers, array[,] int cfcol,
                                      int ri, matrix cf, array[] vector pmf,
                                      array[] vector cdf, array[] vector conv,
                                      int D, int tref, int tend, int tobs,
                                      int max_shift, int extra, matrix wk,
                                      vector kth, vector k0, array[] vector sk,
                                      array[] vector sk2) {
  int E = size(dates);
  int L = 2 * D - 1 + extra + 2 * max_shift;
  array[2 * E] vector[L] out = rep_array(rep_vector(0, L), 2 * E);
  int tabled = max_shift > 0 && num_elements(k0) == 2 * max_shift + 1;
  for (j in 1:n_root_children) {
    int e = root_children[g, j];
    int x = below[g, e];
    int w_x = x > 0 ? uppers[x] - dates[x] : 0;
    int w_e = uppers[e] - dates[e];
    if (x > 0 && cfcol[ri, x] > E && (max_shift > 0 || w_x > 0)) {
      int n = D + w_x + 2 * max_shift;
      int n2 = n + D - 1;
      real c = cf[4, cfcol[ri, x]];
      // The stratum's smoothed pmfs are for a record of one day.
      if (tabled && w_x == 0
          && epidisttree_kernel_uncut(dates[x], max_shift, tref, tend, tobs)) {
        out[x][1:n] = c * sk[pdelay[g, x]];
        out[E + x][1:n2] = c * sk2[pair[g, e]];
      } else {
        vector[w_x + 1 + 2 * max_shift] kap = epidisttree_near_ev(
          dates[x], uppers[x], cf[1, cfcol[ri, x]], c, max_shift, k0, wk, kth,
          tref, tend, tobs
        );
        out[x][1:n] = epidisttree_smooth(kap, pmf[pdelay[g, x]]);
        out[E + x][1:n2] = epidisttree_smooth(kap, conv[pair[g, e]]);
      }
    }
    if (cfcol[ri, e] > E && (max_shift > 0 || w_e > 0)) {
      int n = D + w_e + 2 * max_shift;
      real c = cf[4, cfcol[ri, e]];
      if (tabled && w_e == 0 && x == 0
          && epidisttree_kernel_uncut(dates[e], max_shift, tref, tend, tobs)) {
        out[e][1:n] = c * sk[pdelay[g, e]];
      } else {
        vector[w_e + 1 + 2 * max_shift] kap = epidisttree_near_ev(
          dates[e], uppers[e], cf[1, cfcol[ri, e]], c, max_shift, k0, wk, kth,
          tref, tend, tobs
        );
        for (i in 1:(x > 0 ? num_elements(kap) : 0)) {
          if (kap[i] > 0) {
            int kx = pdelay[g, x];
            kap[i] *= epidisttree_leaf_at(
              dates[e] - max_shift + i - 1, x, dates, uppers, cfcol, ri, cf,
              pmf[kx], cdf[kx], D, tobs, out[x], max_shift
            );
          }
        }
        out[e][1:n] = epidisttree_smooth(kap, pmf[pdelay[g, e]]);
      }
    }
  }
  return out;
}

/**
  * Log-likelihood of one individual's recorded dates, in closed form
  *
  * The same likelihood as epidisttree_grid_ll() for trees of depth one or two
  * in which every event below the root has at most one child. Each event's
  * evidence is expanded into a date at its record and a free date before or
  * after the observation time (epidisttree_cf_kinds()), so the sum over every
  * date below the root takes a few lookups in delay pmfs and CDFs and in those
  * of pairs of delays in sequence, built once per stratum. A root at its record
  * takes one more lookup per child, or one of the row's messages where the
  * root's date is summed day by day. For a free root with at most two children,
  * each pair of message terms sums over the root's date to one entry of a table
  * built once per stratum (epidisttree_free_table()). With more children the
  * root's date is summed day by day where the messages vary
  * (epidisttree_free_shared()). The root falls anywhere in its window, up to
  * `tcut`, as a wrong date lets it fall far from every record. Where the window
  * starts less than the pathway's reach plus its depth days before the earliest
  * recorded date, the root's date is summed day by day. Everything that depends
  * only on the row's dates (which dates are recorded, the root's days and the
  * terms of each message) is in row indices built once in R.
  *
  * A date may be known only to a range of days. The messages do not depend
  * on the root's own record, so a range there only sets the root's days that
  * are summed as right. A range below the root is part of the messages, as
  * the sum over its days (epidisttree_closed_near()), and its width is part of
  * the row's pattern. A row with a range is summed day by day, as the tables
  * hold single dates.
  *
  * @param dates Recorded dates relative to the earliest,
  *   epidisttree_missing_date() if missing. The first day of a range.
  * @param uppers Last day of each recorded date, as `dates`.
  * @param extra Days after the first of the longest range below the root, from
  *   epidisttree_range_days(). The caller finds it only for a row with a
  *   range.
  * @param g Pathway index.
  * @param tobs Observation time relative to the same anchor,
  *   epidisttree_inf_time() for none.
  * @param tcut Last day of the root's window summed here. A row whose events
  *   have all occurred sums its roots up to its reach before its observation
  *   time here, with no observation time, and the later roots in `tail`.
  * @param tref,win First day and number of days of the root window.
  * @param ewin As in epidisttree_grid_ll().
  * @param cfcol Evidence coefficient column of each event by row, built
  *   in R. Above the number of events means a recorded date.
  * @param root The earliest and the latest recorded date by row, built in
  *   R.
  * @param basis,term_offset As in epidisttree_free_table().
  * @param ri The row.
  * @param cf Output of epidisttree_cf_kinds() for the stratum.
  * @param pmf,cdf Daily pmf of each delay over 0 to D - 1 days and its
  *   cumulative sum.
  * @param conv,cconv Pmf and CDF of each pair of delays in sequence.
  * @param tab Output of epidisttree_tables() for the stratum.
  * @param rho,root_prior,lnorm,lq As in epidisttree_root_lw().
  * @param wq,cw The root curve's weights over its window and their running
  *   sums, starting at 0. Used when `root_prior` is 2.
  * @param pending Whether the row is pending.
  * @param order,depth Pathway tree structure.
  * @param reach As in epidisttree_grid_ll().
  * @param root_children,below Children of the root and the leaf below each, by
  *   pathway.
  * @param pair,pdelay As in epidisttree_root_msg().
  * @param lagid,tailid Index of each combination of basis functions in the
  *   lag and tail tables of `tab`.
  * @param tail Likelihood of the roots after `tcut`, added to the sum.
  * @param kfree As in epidisttree_root_msg_cached().
  * @param kwt,kth As in epidisttree_grid_ll(). A kernel's evidence, smoothed by
  *   the pmfs each message is built from, is tabulated only for a row that
  *   builds its own messages.
  * @param k0,sk,sk2 The stratum's kernel (epidisttree_kernel_k0()), and each
  *   delay's pmf and each pair's pmf smoothed by it (epidisttree_smooth()),
  *   used for records whose kernel is not cut (epidisttree_kernel_uncut()).
  *   With an empty `k0` every record's kernel is built here.
  * @param D Maximum delay.
  * @param msgs,moff A vector holding epidisttree_closed_msgs() for the row's
  *   pattern from position `moff + 1`, or an empty vector to build them
  *   here.
  * @return The log-likelihood, before normalising by the probability of
  *   entry. An impossible row gives -inf.
  * @ingroup epidisttree
  */
real epidisttree_closed_ll(array[] int dates, array[] int uppers, int extra,
                          int g, int tobs, int tcut, int tref, int win,
                          int ewin, array[,] int cfcol, array[,] int root,
                          array[,,] int basis, array[,,] int term_offset,
                          int ri, matrix cf, array[] vector pmf,
                          array[] vector cdf, array[] vector conv,
                          array[] vector cconv, array[] vector tab, real rho,
                          int root_prior, real lnorm, vector lq, vector wq,
                          vector cw, int pending, array[,] int order,
                          array[] int depth, array[] int reach,
                          array[,] int root_children, array[,] int below,
                          array[,] int pair, array[,] int pdelay,
                          array[,] int lagid, array[,] int tailid, real tail,
                          array[] vector kfree, matrix kwt, vector kth,
                          vector k0, array[] vector sk, array[] vector sk2,
                          int D, vector msgs, int moff) {
  int E = size(dates);
  int K = size(pmf);
  int P = size(conv);
  // The root can fall on any day of its window, up to `tcut`. A wrong date
  // lets it fall far from every record.
  int wstart = tref;
  int tc = min(wstart + win - 1, tcut);
  int min_obs = root[ri, 1];
  int r = order[g, 1];
  int n_root_children = 0;
  while (n_root_children < E && root_children[g, n_root_children + 1] > 0) {
    n_root_children += 1;
  }
  // Wrong dates fall within the error range, which runs past the root
  // window when the row is not censored.
  int tend = tref + ewin - 1;
  // A kernel moves a recorded date by up to its reach, and by less than the
  // window.
  int max_shift = epidisttree_row_max_shift(cfcol, ri, E, cf, kwt, ewin);
  // rstan rejects the slice `kwt[1:0]`, so slice only when a kernel applies.
  matrix[max_shift, cols(kwt)] wk;
  if (max_shift > 0) {
    wk = kwt[1:max_shift];
  }
  // A kernel the window and observation time do not cut is the stratum's
  // kernel, and the stratum's smoothed pmfs, times the record's probability.
  int tabled = num_elements(k0) == 2 * max_shift + 1;
  // The messages depend only on the row's pattern, so they may be shared.
  // A kernel moves the days on which they vary by up to its reach.
  int root_last = uppers[r];
  int by_day = epidisttree_closed_window(
    tref, win, tcut, min_obs, root[ri, 2], reach[g], depth[g], n_root_children,
    root_prior, max_shift, extra > 0 || root_last > dates[r]
  );
  array[2, 2] int iv = {{1, 0}, {1, 0}};
  if (by_day) {
    iv = epidisttree_row_runs(
      dates, uppers, cfcol, ri, r, max_shift, tobs, reach[g], pending, tcut
    );
  }
  int shared = num_elements(msgs) > 0;
  int build = by_day && !shared;
  vector[build ? epidisttree_msgs_size(iv, root_prior) : 0] own;
  // A row with a kernel or a range is always summed day by day, so only its
  // messages need the pmfs smoothed by the evidence near its records.
  int near_rec = build && (max_shift > 0 || extra > 0);
  array[E] vector[near_rec ? 2 * D - 1 + extra + 2 * max_shift : 0] ks;
  array[E] vector[near_rec ? 2 * D - 1 + extra + 2 * max_shift : 0] ks2;
  if (near_rec) {
    array[2 * E] vector[2 * D - 1 + extra + 2 * max_shift] kt
      = epidisttree_closed_near(
        g, n_root_children, root_children, below, pair, pdelay, dates, uppers,
        cfcol, ri, cf, pmf, cdf, conv, D, tref, tend, tobs, max_shift, extra,
        wk, kth, tabled ? k0 : rep_vector(0, 0), sk, sk2
      );
    for (e in 1:E) {
      ks[e] = kt[e];
      ks2[e] = kt[E + e];
    }
  }
  if (build) {
    own = epidisttree_closed_msgs(
      iv, g, root_children, below, pair, pdelay, dates, uppers, cfcol, ri, cf,
      pmf, cdf, conv, cconv, D, tobs, kfree, rho, root_prior, ks, ks2,
      max_shift, rep_vector(0, 0), rep_array(0, E, 3)
    );
  }
  real lik = 0;
  // The root's recorded days that it can fall on.
  int right_lo = max(dates[r], wstart);
  int right_hi = min(root_last, tc);
  if (cfcol[ri, r] > E && right_lo <= right_hi) {
    if (root_last > dates[r]) {
      lik = epidisttree_free_shared(
        right_lo, right_hi, iv, shared ? msgs : own, shared ? moff : 0, tref,
        win, rho, root_prior, lnorm, wq, cw
      );
    } else if (by_day) {
      // The message on the root's day is among the row's messages.
      lik = epidisttree_weighted_msg(
        dates[r], iv, shared ? msgs : own, shared ? moff : 0, tref, win, rho,
        root_prior, lnorm, lq, wq
      );
    } else {
      // A root curve is always summed day by day.
      lik = exp(epidisttree_root_lw(
              dates[r], 1, tref, win, rho, root_prior, lnorm, lq
            )[1])
            * epidisttree_root_msg(
              dates[r], g, root_children, below, pair, pdelay, dates, uppers,
              cfcol, ri, cf, pmf, cdf, conv, cconv, D, tobs, ks, ks2, max_shift,
              rep_array(1, E)
            );
    }
    lik *= cf[1, cfcol[ri, r]];
  }
  // A root recorded with a kernel error truly falls near its record.
  if (max_shift > 0 && cfcol[ri, r] > E) {
    vector[root_last - dates[r] + 1 + 2 * max_shift] kap
      = epidisttree_kernel_range(
        dates[r], root_last, cf[4, cfcol[ri, r]], max_shift, k0, wk, kth, tref,
        tend, tobs
      );
    // The root's days within the kernel and the window, as one run.
    int a = max(dates[r] - max_shift, wstart);
    int b = min(root_last + max_shift, tc);
    // Days with no kernel weight add nothing, whatever their message.
    for (t in a:b) {
      real k = kap[t - dates[r] + max_shift + 1];
      if (k > 0) {
        lik += k * epidisttree_weighted_msg(
          t, iv, shared ? msgs : own, shared ? moff : 0, tref, win, rho,
          root_prior, lnorm, lq, wq
        );
      }
    }
  }
  real free;
  if (!by_day) {
    real m1 = 0;
    real m2 = 0;
    if (n_root_children > 0) {
      m1 = epidisttree_m_at_record(
        root_children[g, 1], g, below, pdelay, dates, uppers, cfcol, ri, cf,
        pmf, cdf, D, tobs, ks, max_shift
      );
    }
    if (n_root_children > 1) {
      m2 = epidisttree_m_at_record(
        root_children[g, 2], g, below, pdelay, dates, uppers, cfcol, ri, cf,
        pmf, cdf, D, tobs, ks, max_shift
      );
    }
    free = epidisttree_free_table(
      g, n_root_children, root_children, below, cfcol, basis, term_offset, ri,
      cf, m1, m2, pending, wstart, tc, tref + win - 1, rho, root_prior, lnorm,
      tab, lagid, tailid, K, P, D
    );
  } else {
    free = epidisttree_free_shared(
      wstart, tc, iv, shared ? msgs : own, shared ? moff : 0, tref, win, rho,
      root_prior, lnorm, wq, cw
    );
  }
  return epidisttree_log(lik + cf[2, cfcol[ri, r]] * free + tail);
}

/**
  * A delay's pmf at the lags from a run of days to a date
  *
  * @param pmf The pmf over 0 to `len - 1` days.
  * @param len The number of days the pmf covers.
  * @param date The date.
  * @param s0,n The first of the days and their number.
  * @return Entry `i` is the pmf at `date - (s0 + i - 1)` days, 0 outside
  *   its days.
  * @ingroup epidisttree
  */
vector epidisttree_pmf_lag(vector pmf, int len, int date, int s0, int n) {
  return epidisttree_rev_seg(pmf, date - s0, n, 0, 0, len);
}

/**
  * Probability two delays in sequence end before a time, the first by an
  * earlier time
  *
  * Entry `a + 1` is the probability that the first delay is at most `a`
  * days and the two together at most `a + delta` days, for the root `a`
  * days before a censoring time and `delta` days before the observation
  * time. It is what an unrecorded event that is censored at the last
  * contact adds to the message from a leaf below it that is censored at the
  * observation time.
  *
  * @param pmf_h Pmf of the first delay.
  * @param cdf_x CDF of the second delay.
  * @param delta Days from the censoring time to the observation time, at
  *   least 1. A longer one than `D - 1` days gives the same entries.
  * @param D Maximum delay.
  * @return The entries for 0 to `2 D - 2` days.
  * @ingroup epidisttree
  */
vector epidisttree_partial_table(vector pmf_h, vector cdf_x, int delta,
                                int D) {
  int L = 2 * D - 1;
  vector[L] out;
  // The second CDF, 1 from `D - 1` days.
  vector[D - 1 + L + delta] fx = append_row(
    cdf_x[1:(D - 1)], rep_vector(1, L + delta)
  );
  for (a in 0:(L - 1)) {
    int j = min(a, D - 1);
    out[a + 1] = dot_product(
      pmf_h[1:(j + 1)], reverse(fx[(a + delta - j + 1):(a + delta + 1)])
    );
  }
  return out;
}

/**
  * Number the gaps between last contact and observation that rows have
  *
  * Tables that depend on the gap are kept only for the gaps in the data, so
  * rows without a last contact before their observation time need none.
  *
  * @param tobs,tcens Observation and censoring times of each row.
  * @param D Maximum delay.
  * @return Entry `d + 1` numbers the gap of `d` days, with `d` at most
  *   `D - 1`, from 1 in the order the rows have them. It is 0 for a gap no
  *   row has.
  * @ingroup epidisttree
  */
array[] int epidisttree_cens_slots(array[] int tobs, array[] int tcens,
                                  int D) {
  array[D] int slot = rep_array(0, D);
  int n = 0;
  for (i in 1:size(tobs)) {
    if (tcens[i] < tobs[i]) {
      int d = min(tobs[i] - tcens[i], D - 1) + 1;
      if (slot[d] == 0) {
        n += 1;
        slot[d] = n;
      }
    }
  }
  return slot;
}

/**
  * Where a child of the root's message tables are kept
  *
  * A message's tables (epidisttree_cens_tab()) depend on the pathway, the
  * child, and whether the child and its leaf are recorded. With a leaf
  * below an unrecorded child, or below a recorded child whose wrong record
  * stops at `tcens` while the leaf's reaches `tobs`, they also depend on the
  * days from the last contact to the observation time.
  *
  * @param g,j,e,x,p The pathway, the position of the child among the root's
  *   children, the child, its leaf and the index of their pair in `conv`.
  * @param cfcol,ri,E Evidence coefficient column of each event by row, the
  *   row and the number of events.
  * @param slot Number of the row's days from `tcens` to `tobs`, from
  *   epidisttree_cens_slots().
  * @param entry Entry event, 0 for the root.
  * @return 1 if the tables are among those that depend on `slot` and 0
  *   otherwise, then the three indices into the array that holds them.
  * @ingroup epidisttree
  */
array[] int epidisttree_cens_key(int g, int j, int e, int x, int p,
                                array[,] int cfcol, int ri, int E, int slot,
                                int entry) {
  int rec_e = cfcol[ri, e] > E;
  int rec_x = x > 0 && cfcol[ri, x] > E;
  if (x > 0 && (!rec_e || (e != entry && (x == entry || !rec_x)))) {
    return {1, p, 1 + rec_e + 2 * rec_x + 4 * (x == entry), slot};
  }
  return {0, g, j, 1 + 2 * rec_e + rec_x};
}

/**
  * The tables of a child of the root's message, with a last contact
  *
  * The message of epidisttree_cens_msg() is `Gc(tcens - s) + GT(tobs - s)` plus
  * the terms at a record, where `Gc` and `GT` depend on the delays and on which
  * of the child and its leaf are recorded, and not on the row's dates. `GT`
  * includes the constant terms, as `tobs - s` is never below 0. When neither
  * the child nor its leaf is recorded or the entry event, all of the message
  * is in `Gc`, from the probability that the child is still to happen at
  * `tcens`, and `Gc` is 1 for a root after `tcens`. The wrong
  * record of an event other than the entry event comes from an event by
  * `tcens`, so it is in `Gc`.
  *
  * @param e,x,g,p The child of the root, the leaf below it (0 for none), the
  *   pathway and the pair of delays.
  * @param pdelay,cfcol,ri,cf,pmf,cdf,cconv As in epidisttree_root_msg().
  * @param ccdf epidisttree_tail() of each delay's pmf.
  * @param dcap Days from `tcens` to `tobs`, at most `D - 1`. Used for a
  *   leaf below a child that is unrecorded or whose wrong record stops at
  *   `tcens` while the leaf's reaches `tobs`.
  * @param entry Entry event, 0 for the root.
  * @param D Maximum delay.
  * @return A matrix with `Gc` and `GT` in its columns, at 0 to `2 D - 1`
  *   days, from which the last row is the value for any longer.
  * @ingroup epidisttree
  */
matrix epidisttree_cens_tab(int e, int x, int g, int p, array[,] int pdelay,
                           array[,] int cfcol, int ri, matrix cf,
                           array[] vector pmf, array[] vector cdf,
                           array[] vector ccdf, array[] vector cconv, int dcap,
                           int entry, int D) {
  int E = cols(cf) %/% 3;
  int L = 2 * D - 1;
  int k = pdelay[g, e];
  int ce = cfcol[ri, e];
  int rec_e = ce > E;
  // A recorded event's coefficient is a factor of its terms that
  // epidisttree_cens_msg() applies, as it depends on the row's window. So
  // `b_e` and `b_x` are only used for events that are not recorded.
  real b_e = cf[2, ce];
  real c_e = cf[3, ce];
  // The CDFs from 0 to `2 D - 1` days.
  vector[L + 1] f_h = append_row(cdf[k][1:(D - 1)], rep_vector(1, L + 2 - D));
  vector[L + 1] s_h = append_row(ccdf[k], rep_vector(0, L + 1 - D));
  matrix[L + 1, 2] out = rep_matrix(0, L + 1, 2);
  // The wrong record of an event is limited by `tcens`, but not an entry
  // event's, which is limited by `tobs`.
  int lim_e = e == entry;
  if (x == 0) {
    if (rec_e) {
      out[:, lim_e ? 2 : 1] = f_h;
    } else {
      if (lim_e) {
        out[:, 1] = (b_e - 1) * f_h;
        out[:, 2] = f_h;
      } else {
        out[:, 1] = b_e + (1 - b_e) * s_h;
      }
    }
    return out;
  }
  int cx = cfcol[ri, x];
  int rec_x = cx > E;
  real b_x = cf[2, cx];
  real c_x = cf[3, cx];
  vector[L + 1] f_hx = append_row(cconv[p][1:(L - 1)], rep_vector(1, 2));
  int lim_x = x == entry;
  vector[L + 1] q = append_row(
    epidisttree_partial_table(pmf[k], cdf[pdelay[g, x]], dcap, D), 1
  );
  if (rec_e) {
    if (rec_x) {
      // The wrong records of both, each up to its own limit.
      out[:, lim_e && lim_x ? 2 : 1] = !lim_e && lim_x ? q : f_hx;
    } else {
      out[:, 1] = (b_x - 1) * f_hx;
      if (lim_e) {
        out[:, 2] = (1 - c_x) * f_hx + c_x * f_h;
      } else {
        out[:, 1] += (1 - c_x) * q + c_x * f_h;
      }
    }
    return out;
  }
  if (rec_x && !lim_x) {
    out[:, 1] = b_e * f_hx;
  } else if (rec_x) {
    out[:, 1] = (b_e - 1) * q;
    out[:, 2] = f_hx;
  } else if (!lim_e && !lim_x) {
    out[:, 1] = b_e * (b_x - 1) * f_hx + b_e + (1 - b_e) * s_h;
  } else {
    out[:, 1] = b_e * (b_x - 1) * f_hx + (1 - c_x) * (b_e - 1) * q
                + c_x * (b_e - 1) * f_h;
    out[:, 2] = (1 - c_x) * f_hx + c_x * (1 - c_e) * f_h + c_e * c_x;
  }
  return out;
}

/**
  * Message from a child of the root on each of a run of root days, with a
  * last contact before the observation time
  *
  * The same message as epidisttree_root_msg(), for a row whose unrecorded
  * events are censored at a time `tcens` before its observation time `tobs` and
  * whose recorded dates are all on or before `tcens`. An unrecorded event has
  * evidence `pmiss` up to `tcens`, 1 from there to `tobs` and `C` after it, and
  * a recorded event keeps its date at the record and its wrong date up to
  * `tcens`, or up to `tobs` for the entry event. Summing a date that has a leaf
  * below it with a limit other than the leaf's needs the partial table of
  * epidisttree_partial_table(), which epidisttree_cens_tab() builds into the
  * tables.
  *
  * @param e,x,g,p The child of the root, the leaf below it (0 for none), the
  *   pathway and the pair of delays.
  * @param pdelay,dates,cfcol,ri,cf,pmf,cdf,conv As in
  *   epidisttree_root_msg().
  * @param tab The tables of the child from epidisttree_cens_tab().
  * @param s0,n The first root day and their number.
  * @param tobs,tcens Observation time and censoring time.
  * @param entry Entry event, 0 for the root.
  * @param D Maximum delay.
  * @return The message on each day.
  * @ingroup epidisttree
  */
vector epidisttree_cens_msg(int e, int x, int g, int p, array[,] int pdelay,
                           array[] int dates, array[,] int cfcol, int ri,
                           matrix cf, array[] vector pmf, array[] vector cdf,
                           array[] vector conv, matrix tab, int s0, int n,
                           int tobs, int tcens, int entry, int D) {
  int E = size(dates);
  int L = 2 * D - 1;
  int k = pdelay[g, e];
  int ce = cfcol[ri, e];
  int rec_e = ce > E;
  int cx = x > 0 ? cfcol[ri, x] : 0;
  int rec_x = cx > E;
  vector[n] m = epidisttree_rev_seg(
    tab[:, 2], tobs - s0, n, 0, tab[L + 1, 2], L
  );
  int free = !rec_e && !rec_x && e != entry && (x == 0 || x != entry);
  m += epidisttree_rev_seg(tab[:, 1], tcens - s0, n, free, tab[L + 1, 1], L);
  // The tables hold the terms of a recorded event without its coefficient.
  m *= (rec_e ? cf[2, ce] : 1) * (rec_x ? cf[2, cx] : 1);
  if (rec_e) {
    real a_e = cf[1, ce];
    if (x == 0) {
      m += a_e * epidisttree_pmf_lag(pmf[k], D, dates[e], s0, n);
    } else {
      // The leaf's message on the child's recorded date.
      int kx = pdelay[g, x];
      real m_x;
      if (rec_x) {
        m_x = cf[2, cx]
              * epidisttree_dcdf(
                cdf[kx], (x == entry ? tobs : tcens) - dates[e], D
              )
              + cf[1, cx]
                * epidisttree_dpmf(pmf[kx], dates[x] - dates[e], D);
      } else {
        int d_c = tcens - dates[e];
        real f_c = epidisttree_dcdf(cdf[kx], d_c, D);
        real later = x == entry
                     ? epidisttree_dcdf(cdf[kx], tobs - dates[e], D) - f_c
                     : epidisttree_dccdf(pmf[kx], cdf[kx], d_c, D);
        m_x = cf[2, cx] * f_c + later;
      }
      m += a_e * m_x * epidisttree_pmf_lag(pmf[k], D, dates[e], s0, n);
      if (rec_x) {
        m += cf[2, ce] * cf[1, cx]
             * epidisttree_pmf_lag(conv[p], L, dates[x], s0, n);
      }
    }
  } else if (rec_x) {
    m += cf[1, cx] * cf[2, ce]
         * epidisttree_pmf_lag(conv[p], L, dates[x], s0, n);
  }
  return m;
}

/**
  * Log-likelihood of one individual's recorded dates, in closed form, with
  * a last contact before the observation time
  *
  * The same likelihood as epidisttree_grid_ll() with `tcens` below `tobs` for
  * the pathways epidisttree_closed_ll() covers, with no error kernels and no
  * recorded date after `tcens`. It sums the root's date day by day over
  * its window up to the observation time, with each child's message from
  * epidisttree_cens_msg(), so the cost is that of one pass over the root
  * window with a few slices of tables for each child.
  *
  * @param dates,g,tobs,tref,win,cfcol,ri,cf,pmf,cdf,conv,order,root_children
  *   As in epidisttree_closed_ll().
  * @param below,pair,pdelay,D As in epidisttree_closed_ll().
  * @param tcens Censoring time of the unrecorded events, before `tobs`.
  * @param entry Entry event, 0 for the root.
  * @param tab0,tabd The tables of each child of the root
  *   (epidisttree_cens_tab()), held by epidisttree_cens_key(), which
  *   indexes `tabd` by `slot`.
  * @param slot As in epidisttree_cens_key().
  * @param rho,root_prior,lnorm,lq,wq As in epidisttree_closed_ll().
  * @return The log-likelihood, before normalising by the probability of
  *   entry. An impossible row gives -inf.
  * @ingroup epidisttree
  */
real epidisttree_cens_ll(array[] int dates, int g, int tobs, int tcens,
                        int tref, int win, array[,] int cfcol, int ri,
                        matrix cf, array[] vector pmf, array[] vector cdf,
                        array[] vector conv, array[,,] matrix tab0,
                        array[,,] matrix tabd, int slot, real rho,
                        int root_prior, real lnorm, vector lq, vector wq,
                        array[,] int order, array[,] int root_children,
                        array[,] int below, array[,] int pair,
                        array[,] int pdelay, int entry, int D) {
  int E = size(dates);
  int r = order[g, 1];
  int s1 = min(tref + win - 1, tobs);
  int n = s1 - tref + 1;
  if (n < 1) {
    return negative_infinity();
  }
  vector[n] prod = root_prior == 2
                     ? wq[1:n]
                     : exp(epidisttree_root_lw(
                         tref, n, tref, win, rho, root_prior, lnorm, lq
                       ));
  int cr = cfcol[ri, r];
  if (cr > E) {
    // A recorded root is wrong with its error probability on any day up to
    // its limit, `tobs` for the entry event and `tcens` for the others.
    vector[n] ev = rep_vector(cf[2, cr], n);
    if (entry > 0 && tcens < s1) {
      ev[max(1, tcens - tref + 2):n] = rep_vector(
        0, n - max(1, tcens - tref + 2) + 1
      );
    }
    if (dates[r] >= tref && dates[r] <= s1) {
      ev[dates[r] - tref + 1] += cf[1, cr];
    }
    prod .*= ev;
  } else {
    int n_c = max(0, min(n, tcens - tref + 1));
    if (n_c > 0) {
      prod[1:n_c] = prod[1:n_c] * cf[2, cr];
    }
  }
  for (j in 1:E) {
    int e = root_children[g, j];
    if (e == 0) {
      break;
    }
    int x = below[g, e];
    int p = pair[g, e];
    array[4] int ck = epidisttree_cens_key(
      g, j, e, x, p, cfcol, ri, E, slot, entry
    );
    vector[n] m = epidisttree_cens_msg(
      e, x, g, p, pdelay, dates, cfcol, ri, cf, pmf, cdf, conv,
      ck[1] ? tabd[ck[2], ck[3], ck[4]] : tab0[ck[2], ck[3], ck[4]], tref, n,
      tobs, tcens, entry, D
    );
    // As in epidisttree_closed_ll(), a CDF that rounds above 1 can make a
    // message slightly negative.
    for (i in 1:n) {
      prod[i] *= m[i] < 0 ? 0 : m[i];
    }
  }
  return epidisttree_log(sum(prod));
}

/**
  * Whether every delay of a closed-form basis function is used
  *
  * @param b Basis function, numbered as in epidisttree_is_pmf(), or 0 for a
  *   constant.
  * @param used Whether each delay is used.
  * @param pairs The two delays of each pair.
  * @return 1 if every delay the basis function is built from is used.
  * @ingroup epidisttree
  */
int epidisttree_basis_used(int b, array[] int used, array[,] int pairs) {
  if (b == 0) {
    return 1;
  }
  array[2] int k = epidisttree_basis_delays(b, size(used), pairs);
  return used[k[1]] && used[k[2]];
}

/**
  * Delays used by a set of pathways
  *
  * @param gused Whether each pathway is used.
  * @param active,pdelay Pathway tree structure.
  * @param K Number of delays.
  * @return 1 for each delay into an event of a used pathway, 0 otherwise.
  * @ingroup epidisttree
  */
array[] int epidisttree_paths_delays(array[] int gused, array[,] int active,
                                    array[,] int pdelay, int K) {
  array[K] int out = rep_array(0, K);
  for (h in 1:size(gused)) {
    if (gused[h]) {
      for (e in 1:size(active[h])) {
        if (active[h, e] && pdelay[h, e] > 0) {
          out[pdelay[h, e]] = 1;
        }
      }
    }
  }
  return out;
}

/**
  * Last step at which a closed-form basis function changed
  *
  * @param b Basis function, numbered as in epidisttree_is_pmf(), or 0 for a
  *   constant.
  * @param kstep Step at which each delay's pmf was last built.
  * @param pairs The two delays of each pair.
  * @return The latest step of the delays it is built from, 0 for a
  *   constant.
  * @ingroup epidisttree
  */
int epidisttree_basis_step(int b, array[] int kstep, array[,] int pairs) {
  if (b == 0) {
    return 0;
  }
  array[2] int k = epidisttree_basis_delays(b, size(kstep), pairs);
  return max(kstep[k[1]], kstep[k[2]]);
}

/**
  * Closed-form tables to build again
  *
  * A table is built again when every delay it uses is used by the stratum
  * and one of them changed since the table was last built.
  *
  * @param lags,tails Basis function pairs of the lag and tail tables.
  * @param used Whether each delay is used by the stratum.
  * @param pairs The two delays of each pair.
  * @param kstep Step at which each delay's pmf was last built.
  * @param tstep Step at which each table was last built.
  * @return 1 for each table to build again, lag tables first.
  * @ingroup epidisttree
  */
array[] int epidisttree_tables_todo(array[,] int lags, array[,] int tails,
                                   array[] int used, array[,] int pairs,
                                   array[] int kstep, array[] int tstep) {
  int NL = size(lags);
  int NR = size(tails);
  array[NL + NR] int out;
  for (l in 1:(NL + NR)) {
    array[2] int b = l <= NL ? lags[l] : tails[l - NL];
    out[l] = epidisttree_basis_used(b[1], used, pairs)
             && epidisttree_basis_used(b[2], used, pairs)
             && tstep[l] < max(
               epidisttree_basis_step(b[1], kstep, pairs),
               epidisttree_basis_step(b[2], kstep, pairs)
             );
  }
  return out;
}

/**
  * Closed-form tables for one stratum
  *
  * @param tab The tables as last built.
  * @param todo Which lag and tail tables to build again (see
  *   epidisttree_tables_todo()). The others are kept.
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param conv,cconv Pmfs and CDFs of pairs of delays in sequence.
  * @param lags Basis function pairs to build lag tables for.
  * @param tails Basis function pairs (second 0 for one) to build tail
  *   tables for.
  * @param rho Growth rate of the root prior, 0 for a flat prior.
  * @param D Maximum delay.
  * @param Dk Maximum of each delay.
  * @param used Whether each delay is used by the stratum.
  * @param pairs The two delays of each pair.
  * @return The lag tables, then the tail tables, each padded to 4 D - 3
  *   days, then a vector whose first entries are the growth-weighted mass
  *   of each pmf basis function (0 for CDFs).
  * @ingroup epidisttree
  */
array[] vector epidisttree_tables(array[] vector tab, array[] int todo,
                                 array[] vector pmf, array[] vector cdf,
                                 array[] vector conv, array[] vector cconv,
                                 array[,] int lags, array[,] int tails,
                                 real rho, int D, array[] int Dk,
                                 array[] int used, array[,] int pairs) {
  int K = size(pmf);
  int P = size(conv);
  int NL = size(lags);
  int NR = size(tails);
  int n_out = max(4 * D - 3, 2 * K + 2 * P);
  array[NL + NR + 1] vector[n_out] out = tab;
  for (l in 1:NL) {
    if (!todo[l]) {
      continue;
    }
    out[l] = epidisttree_lag_table(
      epidisttree_basis(lags[l, 1], pmf, cdf, conv, cconv),
      epidisttree_basis(lags[l, 2], pmf, cdf, conv, cconv),
      !epidisttree_is_pmf(lags[l, 2], K, P), rho, n_out,
      epidisttree_basis_support(lags[l, 1], K, Dk, pairs),
      epidisttree_basis_support(lags[l, 2], K, Dk, pairs)
    );
  }
  for (q in 1:NR) {
    if (!todo[NL + q]) {
      continue;
    }
    vector[epidisttree_basis_len(tails[q, 1], K, D)] g1 = epidisttree_basis(
      tails[q, 1], pmf, cdf, conv, cconv
    );
    if (tails[q, 2] > 0) {
      out[NL + q] = epidisttree_tail_table(
        g1, epidisttree_basis(tails[q, 2], pmf, cdf, conv, cconv), 1, rho,
        n_out
      );
    } else {
      out[NL + q] = epidisttree_tail_table(g1, g1, 0, rho, n_out);
    }
  }
  out[NL + NR + 1] = rep_vector(0, n_out);
  for (b in 1:(2 * K + 2 * P)) {
    if (epidisttree_is_pmf(b, K, P) && epidisttree_basis_used(b, used, pairs)) {
      vector[epidisttree_basis_len(b, K, D)] f = epidisttree_basis(
        b, pmf, cdf, conv, cconv
      );
      int n = num_elements(f);
      out[NL + NR + 1, b] = dot_product(
        f, exp(-rho * linspaced_vector(n, 0, n - 1))
      );
    }
  }
  return out;
}

/**
  * Daily pmf and CDF of two delays in sequence
  *
  * @param p1,p2 Delay pmfs, each up to its own maximum delay.
  * @param L Number of days to return, at least the sum of their lengths
  *   less one.
  * @return Two vectors over 0 to L - 1 days: the pmf of the sum and its
  *   cumulative sum.
  * @ingroup epidisttree
  */
array[] vector epidisttree_pair_pmf(vector p1, vector p2, int L) {
  int n = num_elements(p1) + num_elements(p2) - 1;
  array[2] vector[L] out;
  out[1] = rep_vector(0, L);
  out[1][1:n] = epidisttree_convolve_fwd(p1, p2, n);
  out[2] = cumulative_sum(out[1]);
  return out;
}
