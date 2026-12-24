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
real epidisttree_latent_root_logdens(real t, int win, real growth,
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
  * Place the time of the root across the times it is allowed
  *
  * The root's own density is that of the root distribution, so the root is
  * placed with the quantile of the distribution over the allowed times, and
  * the density of the root is the probability of those times. This is the
  * same density as placing it linearly and adding the density of the root
  * at its time, which with a root curve jumps at each midnight. The sampler
  * cannot see a jump in the gradient, and takes very short steps.
  *
  * The probability is worked out from the first allowed time, as a difference
  * of the distribution function would round to 0 where the root is unlikely.
  *
  * @param pos Position in the allowed times, from 0 to 1.
  * @param tlo,thi The times the row allows.
  * @param win,growth,wq As in epidisttree_latent_root_logdens().
  * @return The time, and the log of the probability of the allowed times,
  *   which is negative infinity when none is allowed.
  * @ingroup epidisttree
  */
vector epidisttree_latent_root_place(real pos, real tlo, real thi, int win,
                                     real growth, vector wq) {
  vector[2] out = [0, negative_infinity()]';
  real lo = fmax(tlo, 0);
  real hi = fmin(thi, win);
  if (hi <= lo) {
    return out;
  }
  if (rows(wq) == 0 && growth == 0) {
    out[1] = lo + (hi - lo) * pos;
    out[2] = log(hi - lo) - log(win);
    return out;
  }
  if (rows(wq) == 0) {
    real rise = expm1(growth * (hi - lo));
    out[1] = lo + log1p(pos * rise) / growth;
    out[2] = growth * lo + log(abs(rise)) - log(abs(expm1(growth * win)));
    return out;
  }
  // The days that hold the first and last allowed times, counted from 1.
  int from = 1;
  while (from < win && lo >= from) {
    from += 1;
  }
  int to = from;
  while (to < win && hi > to) {
    to += 1;
  }
  vector[to - from + 1] mass = wq[from:to];
  if (from == to) {
    mass[1] *= hi - lo;
  } else {
    mass[1] *= from - lo;
    mass[to - from + 1] *= hi - (to - 1);
  }
  real total = sum(mass);
  if (total <= 0) {
    return out;
  }
  real left = pos * total;
  int day = from;
  while (day < to && left >= mass[day - from + 1]) {
    left -= mass[day - from + 1];
    day += 1;
  }
  out[1] = (day == from ? lo : day - 1) + left / wq[day];
  out[2] = log(total);
  return out;
}

/**
  * Quantile of a delay truncated at its maximum
  *
  * A family with a closed form quantile gives it directly. Any other is found
  * with the delay's own density and distribution function, so that it works
  * for every family, by Newton steps on the log odds of the distribution
  * function against the log of the lag, where it changes slowly, from the
  * family's starting point. The steps are limited in size, and one that goes
  * too far to tell the distribution function from 1 is halved. The result is
  * differentiated through the steps, which end when they are below 1e-6 or
  * after 60 of them, so the derivative is that of the solution. A lag below
  * exp(-20) days is given as that.
  *
  * @param k,i Delay and row.
  * @param lP Log of the probability, below 0.
  * @param lnorm Log probability the delay is below its maximum.
  * @param D Maximum delay, which bounds the lag.
  * @return The lag below which the truncated delay has that probability.
  * @ingroup epidisttree
  */
real epidisttree_latent_quantile(int k, int i, edt_dpars_decl, real lP,
                                  real lnorm, int D) {
  // Rounding can take the log of a probability near 1 above 0.
  real lp = fmin(lP + lnorm, -1e-15);
  real odds = lp - log1m_exp(lp);
  real ymax = log(D);
  real y = fmin(ymax, fmax(-20, epidisttree_delay_logq_k(
    k, i, edt_dpars_pack, lp
  )));
  if (epidisttree_delay_logq_exact_k(k)) {
    return exp(y);
  }
  // The last lag where the distribution function is below 1.
  real last = -20;
  for (step in 1:60) {
    real lcdf = epidisttree_delay_lcdf_k(k, i, edt_dpars_pack, exp(y));
    if (lcdf >= 0) {
      // The step went to where the distribution function rounds to 1, and
      // log1m_exp() has no finite derivative there. Go half of the way back,
      // or by the longest step from a first guess that is too far.
      y = fmax(y - 3, 0.5 * (y + last));
      continue;
    }
    real lccdf = log1m_exp(lcdf);
    real ldens = epidisttree_delay_lpdf_k(k, i, edt_dpars_pack, exp(y));
    real move = (lcdf - lccdf - odds) / exp(ldens + y - lcdf - lccdf);
    last = y;
    y = fmin(ymax, fmax(-20, y - fmax(-3, fmin(3, move))));
    if (abs(y - last) < 1e-6) {
      break;
    }
  }
  return exp(y);
}

/**
  * Probability density of a wrong record of a date, given the true day
  *
  * A wrong date is uniform over the days a wrong date can fall on, with
  * weight `pu`, or near the true day with the weight of each error kernel,
  * as in epidisttree_kernel_ev(). A kernel gives each day other than the
  * true one a weight that falls with its distance from it, normalised over
  * the days a wrong date can fall on. A date known to a range of days is
  * wrong at the mean over its days.
  *
  * @param y0,y1 First and last day of the record.
  * @param s True day.
  * @param ewin Days a wrong date can fall on.
  * @param pu,kth,kwt,max_shift Mixing weight of the uniform family, of each
  *   kernel and the weights of each shift from 1 to `max_shift` days, as in
  *   epidisttree_error_kwt(). `max_shift` is 1 or more.
  * @param kcs Cumulative sums of `kwt` down each column, with a first row
  *   of 0.
  * @return The probability of the record on each of its days, per unit
  *   probability that the date is wrong.
  * @ingroup epidisttree
  */
real epidisttree_latent_kdens(int y0, int y1, int s, int ewin, real pu,
                             vector kth, matrix kwt, matrix kcs,
                             int max_shift) {
  real out = pu / ewin;
  int a1 = max(1, s - (ewin - 1));
  int b1 = min(max_shift, s);
  int b2 = min(max_shift, ewin - 1 - s);
  for (m in 1:cols(kwt)) {
    real z = (b1 >= a1 ? kcs[b1 + 1, m] - kcs[a1, m] : 0)
             + (b2 >= 1 ? kcs[b2 + 1, m] : 0);
    real near = 0;
    for (y in y0:y1) {
      int d = abs(y - s);
      if (d >= 1 && d <= max_shift) {
        near += kwt[d, m];
      }
    }
    if (near > 0) {
      out += kth[m] * near / (z * (y1 - y0 + 1));
    }
  }
  return out;
}

/**
  * Place the time of a wrong date across the times it allows
  *
  * With no uniform family a wrong date has density only near its record,
  * on days other than a single day record's own, so the time is placed over
  * those days. Otherwise it is placed linearly over the whole range.
  *
  * @param pos Position in the allowed times, from 0 to 1.
  * @param tlo,thi The times the branch allows, with `thi` after `tlo`.
  * @param y0,y1 First and last day of the record.
  * @param pu,max_shift As in epidisttree_latent_kdens().
  * @return The time, and the log of the length that it was placed over,
  *   which is negative infinity when none is allowed.
  * @ingroup epidisttree
  */
vector epidisttree_latent_place(real pos, real tlo, real thi, int y0, int y1,
                               real pu, int max_shift) {
  vector[2] out;
  if (pu > 0 || max_shift == 0) {
    out[1] = tlo + (thi - tlo) * pos;
    out[2] = log(thi - tlo);
    return out;
  }
  real lo1 = fmax(tlo, y0 - max_shift);
  real hi1 = fmin(thi, y1 + max_shift + 1);
  if (y0 == y1) {
    hi1 = fmin(thi, y0);
    real lo2 = fmax(tlo, y0 + 1);
    real hi2 = fmin(thi, y0 + max_shift + 1);
    real l1 = fmax(0, hi1 - lo1);
    real l2 = fmax(0, hi2 - lo2);
    if (l1 + l2 <= 0) {
      out[1] = 0;
      out[2] = negative_infinity();
      return out;
    }
    real x = pos * (l1 + l2);
    out[1] = x < l1 ? lo1 + x : lo2 + (x - l1);
    out[2] = log(l1 + l2);
    return out;
  }
  out[1] = lo1 + (hi1 - lo1) * pos;
  out[2] = hi1 > lo1 ? log(hi1 - lo1) : negative_infinity();
  return out;
}

/**
  * Whether an event is the entry event or one before it on the pathway
  *
  * @param e The event.
  * @param entry The event that puts a row in the line list, 0 for the root.
  * @param parent Parent of each event.
  * @return 1 if the entry event is `e` or follows from it, 0 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_latent_leads(int e, int entry, array[] int parent) {
  int up = entry;
  while (up > 0) {
    if (up == e) {
      return 1;
    }
    up = parent[up];
  }
  return 0;
}

/**
  * The lag that a delay is longer than with a given probability
  *
  * Found by Newton steps on the log of the delay's upper tail against the
  * log of the lag, from the start of the range that holds it. The result is
  * differentiated through the steps, as in epidisttree_latent_quantile().
  *
  * @param k,i Delay and row.
  * @param lS Log of the probability that the delay is longer.
  * @param lo,hi The range of lags in days that holds it, `lo` above 0.
  * @return The lag.
  * @ingroup epidisttree
  */
real epidisttree_latent_upper_quantile(int k, int i, edt_dpars_decl, real lS,
                                       real lo, real hi) {
  real ymax = log(hi);
  real y = log(lo);
  real last = y;
  for (step in 1:60) {
    real lccdf = epidisttree_delay_lccdf_k(k, i, edt_dpars_pack, exp(y));
    if (is_inf(lccdf)) {
      // The step went to where the upper tail rounds to 0.
      y = 0.5 * (y + last);
      continue;
    }
    real ldens = epidisttree_delay_lpdf_k(k, i, edt_dpars_pack, exp(y));
    last = y;
    y = fmin(ymax, y + (lccdf - lS) / exp(ldens + y - lccdf));
    if (abs(y - last) < 1e-8) {
      break;
    }
  }
  return exp(y);
}

/**
  * Place an event after its parent through the quantile of its delay
  *
  * The delay is truncated to a range of lags. Its density cancels with the
  * Jacobian, which leaves the probability of the range. It is worked out on
  * the log scale, so a range in the lower tail of the delay keeps its value.
  * One that starts where the delay's upper tail is below 1e-4 is worked out
  * from the upper tail. There a difference of the distribution function loses
  * its precision, and rounds to 0 for a delay much longer than usual.
  *
  * @param k,i Delay and row.
  * @param pos Position in the range, in (0, 1).
  * @param lo,hi The range of lags in days. `lo` can be below 0.
  * @param D,lnorm Maximum delay and the log of its probability.
  * @return The lag, and the log probability of the range, negative infinity
  *   if it is too small to be told from 0.
  * @ingroup epidisttree
  */
vector epidisttree_latent_delay_place(int k, int i, edt_dpars_decl, real pos,
                                      real lo, real hi, int D, real lnorm) {
  vector[2] out = [0, negative_infinity()]';
  if (hi <= 0 || hi <= lo || lo >= D) {
    return out;
  }
  real lcdf_lo = lo > 0
    ? epidisttree_delay_lcdf_k(k, i, edt_dpars_pack, lo) : negative_infinity();
  if (lcdf_lo > log1m(1e-4)) {
    real top = fmin(hi, D);
    real sl = epidisttree_delay_lccdf_k(k, i, edt_dpars_pack, lo);
    real sh = epidisttree_delay_lccdf_k(k, i, edt_dpars_pack, top);
    // Rounding leaves no digits in the differences below of larger logs.
    if (sl < -1e6 || sl - sh <= 1e-12) {
      return out;
    }
    out[1] = epidisttree_latent_upper_quantile(
      k, i, edt_dpars_pack, log_sum_exp(log1m(pos) + sl, log(pos) + sh), lo,
      top
    );
    out[2] = log_diff_exp(sl, sh) - lnorm;
    return out;
  }
  real lh = hi >= D
    ? 0 : epidisttree_delay_lcdf_k(k, i, edt_dpars_pack, hi) - lnorm;
  if (is_inf(lh)) {
    return out;
  }
  real lP = lh + log(pos);
  out[2] = lh;
  if (lo > 0) {
    real ll = lcdf_lo - lnorm;
    if (lh - ll <= 1e-12) {
      out[2] = negative_infinity();
      return out;
    }
    if (!is_inf(ll)) {
      out[2] = log_diff_exp(lh, ll);
      lP = log_sum_exp(ll, out[2] + log(pos));
    }
  }
  out[1] = epidisttree_latent_quantile(k, i, edt_dpars_pack, lP, lnorm, D);
  return out;
}

/**
  * The nearest event above one with a correct date, and the last before it
  *
  * @param e The event.
  * @param b,rec,parent As in epidisttree_latent_branch().
  * @return The nearest event above `e` with a correct date, 0 if there is
  *   none, and the highest event between them, 0 if there is none.
  * @ingroup epidisttree
  */
array[] int epidisttree_latent_above(int e, array[] int b, array[] int rec,
                                     array[] int parent) {
  int top = 0;
  int up = parent[e];
  while (up > 0 && !(rec[up] && b[up] == 0)) {
    top = up;
    up = parent[up];
  }
  return {up, top};
}

/**
  * Whether a correct date can be at the same time as an earlier one
  *
  * The delays between two events can only all be 0 if the recorded days of
  * the two overlap. An event with a correct date between them has its own
  * time, so only pairs with none between them count. They are an event and
  * the nearest above it, or two events below one with no correct date.
  *
  * @param e An event with a correct date.
  * @param b,day,last,rec,parent,order As in epidisttree_latent_branch().
  * @return 1 if it can, 0 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_latent_meets(int e, array[] int b, array[] int day,
                             array[] int last, array[] int rec,
                             array[] int parent, array[] int order) {
  array[2] int above = epidisttree_latent_above(e, b, rec, parent);
  if (above[1] > 0 && day[e] <= last[above[1]]) {
    return 1;
  }
  if (above[2] == 0) {
    return 0;
  }
  for (a in order) {
    if (a == e || a == 0) {
      break;
    }
    if (rec[a] && b[a] == 0 && day[e] <= last[a] && day[a] <= last[e]) {
      if (epidisttree_latent_above(a, b, rec, parent)[2] == above[2]) {
        return 1;
      }
    }
  }
  return 0;
}

/**
  * Log density of one row for one branch of each of its events
  *
  * Every event of the pathway has a time. The record of an event is one of
  * two cases, and the probabilities of the two are the only sum, as Stan has
  * no discrete parameters.
  * - A recorded date is correct, and the time is in the recorded day, or it
  *   is wrong, and the time is anywhere that its parent, its recorded
  *   children and the end of the record allow.
  * - An unrecorded event happened before `tcl` and was missed, or is after
  *   `tcl`, whether it has happened by `tend` or not.
  * The range of a time that is not in a recorded day is cut by its parent, the
  * end of the record and the recorded days of its children. An unrecorded
  * event is placed from its parent through the quantile of its delay,
  * truncated to the range, at the probability `u` or `w` across it. The
  * delay's density cancels in the change of variables, so its term is the
  * probability of the range. The root, which has no parent, is placed in the
  * same way through the quantile of its own distribution, by
  * epidisttree_latent_root_place(), when it is unrecorded, wrong or known to
  * a range of days. A wrong date of any other event, which the data say
  * little about, and that of a root with an error kernel, are placed
  * linearly across their ranges, with the range's width as the Jacobian and
  * the delay's or the root's density at the time. A correct date is placed
  * linearly in its recorded days and has the density of its delay at its
  * lag. That density can be infinite at a lag of 0, so a correct date
  * that can be at the same time as an earlier one, by
  * epidisttree_latent_meets(), is placed in its day from its parent, as an
  * unrecorded event is. The probability of being in the line list is a
  * constant of the stratum, not a function of the times, and is not part of
  * this density.
  *
  * @param b The branch of each event, 0 for a correct date or a missed
  *   event, and 1 for a wrong date or an event not yet happened.
  * @param day,rec Recorded day of each event and whether it is recorded.
  * @param last Last day of each recorded date, `day` for a single day.
  * @param u,w Position of each event across the range of its branch.
  * @param parent,pdelay,order Parent and delay of each event, and the
  *   events in an order with each parent first and 0 after the last.
  * @param Dk,lnorm Maximum delay of each delay and its log normaliser.
  * @param win,ewin Days of the root window, and over which a wrong date
  *   is spread.
  * @param growth,wq Growth rate or root curve.
  * @param pe,pm Probability each event's date is wrong or missed.
  * @param tend Time the record is seen.
  * @param tcl The first day after the last contact, at most `tend`. An
  *   unrecorded event after it is not recorded, however it happened.
  * @param entry The event that puts a row in the line list, 0 for the root.
  * @param pu,kth,kwt,kcs,max_shift The error families, as in
  *   epidisttree_latent_kdens().
  * @return The log density, negative infinity where the branches are not
  *   possible.
  * @ingroup epidisttree
  */
real epidisttree_latent_branch(array[] int b, array[] int day,
                                array[] int last, array[] int rec,
                                vector u, vector w,
                                array[] int parent, array[] int pdelay,
                                array[] int order, int i, edt_dpars_decl,
                                array[] int Dk, vector lnorm, int win,
                                int ewin, real growth, vector wq,
                                vector pe, vector pm, int tend, int tcl,
                                int entry, real pu, vector kth,
                                matrix kwt, matrix kcs, int max_shift) {
  int E = size(parent);
  vector[E] t = rep_vector(0, E);
  real lp = 0;
  // The first and last time of each correct date, which are the same for one
  // that does not depend on its parent's time.
  vector[E] first = rep_vector(0, E);
  vector[E] end = rep_vector(0, E);
  array[E] int meets = rep_array(0, E);
  // The log density of a root with a correct date.
  real root_lp = 0;
  for (e in order) {
    if (e == 0) {
      break;
    }
    if (rec[e] && b[e] == 0) {
      meets[e] = epidisttree_latent_meets(e, b, day, last, rec, parent, order);
      if (meets[e]) {
        first[e] = day[e];
        end[e] = min(last[e] + 1, tend);
      } else if (parent[e] == 0 && last[e] > day[e]) {
        vector[2] at = epidisttree_latent_root_place(
          u[e], day[e], min(last[e] + 1, tend), win, growth, wq
        );
        if (is_inf(at[2])) {
          return negative_infinity();
        }
        first[e] = at[1];
        end[e] = first[e];
        root_lp = at[2];
      } else {
        first[e] = day[e] + (last[e] + 1 - day[e]) * u[e];
        end[e] = first[e];
        if (parent[e] == 0) {
          root_lp = epidisttree_latent_root_logdens(
            first[e], win, growth, wq
          );
        }
      }
    }
  }
  for (idx in 1:E) {
    int e = order[idx];
    if (e == 0) {
      break;
    }
    int p = parent[e];
    int k = p > 0 ? pdelay[e] : 0;
    // A wrong record of any event but the entry event, or the root with no
    // entry event, comes from a day on or before the last contact, so its
    // window of days ends there.
    int limited = !(e == entry || (entry == 0 && p == 0)) && tcl < tend;
    int ew = limited ? max(1, min(ewin, tcl)) : ewin;
    int kwe = max_shift > 0 ? min(max_shift, ew - 1) : 0;
    // A case with probability 0 adds nothing, and is skipped so that no log
    // of 0 enters the density.
    if (rec[e] ? (b[e] == 0 ? pe[e] >= 1 : pe[e] <= 0) || pm[e] >= 1
               : b[e] == 0 && pm[e] <= 0) {
      return negative_infinity();
    }
    if (meets[e]) {
      vector[2] at = epidisttree_latent_delay_place(
        k, i, edt_dpars_pack, u[e], first[e] - t[p], end[e] - t[p], Dk[k],
        lnorm[k]
      );
      if (is_inf(at[2])) {
        return negative_infinity();
      }
      t[e] = t[p] + at[1];
      lp += at[2] + log1m(pe[e]) + log1m(pm[e]);
    } else if (rec[e] && b[e] == 0) {
      // A date known to a range of days has its time anywhere in the range.
      t[e] = first[e];
      if (t[e] >= tend || t[e] < 0) {
        return negative_infinity();
      }
      lp += p > 0 ? log(last[e] + 1 - day[e]) : root_lp;
      lp += log1m(pe[e]) + log1m(pm[e]);
    } else {
      // The times that the branch and the recorded children allow.
      real tlo = p > 0 ? t[p] : 0;
      real thi = p > 0 ? t[p] + Dk[k] : win;
      if (rec[e]) {
        // A wrong record is of an event that happened by the last contact,
        // as no later event is recorded. The entry event, or the root with
        // no entry event, puts the row in the line list, so it only needs
        // to have happened by the end of the record.
        thi = fmin(thi, limited ? tcl : tend);
      } else if (b[e] == 0) {
        thi = fmin(thi, tcl);
      } else {
        // Only a time after the last contact is left. The root and the events
        // up to the entry event have happened by the end of the record.
        tlo = fmax(tlo, tcl);
        if (p == 0 || epidisttree_latent_leads(e, entry, parent)) {
          thi = fmin(thi, tend);
        }
      }
      // This event is placed before every event below it with a correct date,
      // and within the longest delays of it. One with another correct date
      // between them is after that date, so it adds nothing.
      // Bounds from the days alone leave times after a descendant, which
      // have no density and make the posterior a thin region.
      for (c in 1:E) {
        if (c != e && rec[c] && b[c] == 0) {
          int a = c;
          real span = 0;
          int below = 0;
          while (a > 0) {
            if (a == e) {
              below = 1;
              break;
            }
            if (parent[a] == 0 || (a != c && rec[a] && b[a] == 0)) {
              break;
            }
            span += Dk[pdelay[a]];
            a = parent[a];
          }
          if (below) {
            tlo = fmax(tlo, first[c] - span);
            thi = fmin(thi, end[c]);
          }
        }
      }
      real pos = b[e] == 1 ? w[e] : u[e];
      if (p == 0) {
        if (thi <= tlo) {
          return negative_infinity();
        }
        if (rec[e] && kwe > 0) {
          // The weight of an error kernel changes with the day.
          vector[2] at = epidisttree_latent_place(
            pos, tlo, thi, day[e], last[e], pu, kwe
          );
          t[e] = at[1];
          lp += at[2];
          lp += epidisttree_latent_root_logdens(t[e], win, growth, wq);
        } else {
          vector[2] at = epidisttree_latent_root_place(
            pos, tlo, thi, win, growth, wq
          );
          t[e] = at[1];
          lp += at[2];
        }
      } else {
        if (rec[e]) {
          // A wrong date has little information on its time, and is placed
          // linearly across its range.
          if (thi <= tlo) {
            return negative_infinity();
          }
          vector[2] at = epidisttree_latent_place(
            pos, tlo, thi, day[e], last[e], pu, kwe
          );
          t[e] = at[1];
          lp += at[2];
          real x = t[e] - t[p];
          if (x <= 0 || x >= Dk[k]) {
            return negative_infinity();
          }
          lp += epidisttree_delay_lpdf_k(k, i, edt_dpars_pack, x) - lnorm[k];
        } else {
          vector[2] at = epidisttree_latent_delay_place(
            k, i, edt_dpars_pack, pos, tlo - t[p], thi - t[p], Dk[k], lnorm[k]
          );
          if (is_inf(at[2])) {
            return negative_infinity();
          }
          t[e] = t[p] + at[1];
          lp += at[2];
        }
      }
      if (rec[e]) {
        // The record of a wrong date, by the day of the time placed.
        real kd = pu / ew;
        if (kwe > 0 && t[e] >= day[e] - kwe && t[e] < last[e] + kwe + 1) {
          for (s in max(0, day[e] - kwe):(last[e] + kwe)) {
            if (t[e] >= s && t[e] < s + 1) {
              kd = epidisttree_latent_kdens(
                day[e], last[e], s, ew, pu, kth, kwt, kcs, kwe
              );
              break;
            }
          }
        }
        if (kd <= 0) {
          return negative_infinity();
        }
        lp += log(pe[e]) + log(kd) + log1m(pm[e]);
      } else if (b[e] == 0) {
        lp += log(pm[e]);
      }
    }
    if (p > 0 && rec[e] && b[e] == 0 && !meets[e]) {
      real x = t[e] - t[p];
      if (x <= 0 || x >= Dk[k]) {
        return negative_infinity();
      }
      profile("samp_edge") {
        lp += epidisttree_delay_lpdf_k(k, i, edt_dpars_pack, x) - lnorm[k];
      }
    }
  }
  return lp;
}

/**
  * Log density of one row, summed over the branch of each event
  *
  * @param active Whether each event is on the pathway.
  * @param entry The event that puts a row in the line list, 0 for the root.
  *   It and the events before it have happened by the end of the record, so
  *   an unrecorded one was missed, or happened after the last contact.
  * @param pu,kth,kwt,kcs,max_shift As in epidisttree_latent_branch().
  * @inheritParams epidisttree_latent_branch
  * @return The log of the sum of the densities of every branch.
  * @ingroup epidisttree
  */
real epidisttree_latent_row_ll(array[] int day, array[] int last,
                            array[] int rec, vector u, vector w,
                            array[] int active, array[] int parent,
                            array[] int pdelay, array[] int order, int i,
                            edt_dpars_decl, array[] int Dk, vector lnorm,
                            int win, int ewin, real growth, vector wq,
                            vector pe, vector pm, int tend, int tcl,
                            int entry, real pu, vector kth, matrix kwt,
                            matrix kcs, int max_shift) {
  int E = size(parent);
  array[E] int act = rep_array(0, E);
  int na = 0;
  // The parent does not tell which events are on the pathway, as it is 0 for
  // the root and for every event off the pathway.
  for (e in 1:E) {
    if (active[e]) {
      na += 1;
      act[na] = e;
    }
  }
  // The entry event and the events before it have happened by `tend`.
  array[E] int happened = rep_array(0, E);
  if (entry > 0 && parent[entry] > 0) {
    int up = entry;
    while (up > 0) {
      happened[up] = 1;
      up = parent[up];
    }
  }
  vector[to_int(2^na)] lps;
  for (s in 0:(to_int(2^na) - 1)) {
    array[E] int b = rep_array(0, E);
    int rest = s;
    int possible = 1;
    for (j in 1:na) {
      b[act[j]] = rest % 2;
      rest = rest %/% 2;
      if (b[act[j]] == 1 && !rec[act[j]] && happened[act[j]] && tcl >= tend) {
        possible = 0;
      }
    }
    lps[s + 1] = possible
      ? epidisttree_latent_branch(
          b, day, last, rec, u, w, parent, pdelay, order, i, edt_dpars_pack,
          Dk, lnorm, win, ewin, growth, wq, pe, pm, tend, tcl, entry, pu, kth,
          kwt, kcs, max_shift
        )
      : negative_infinity();
  }
  return epidisttree_log_sum_exp(lps);
}

/**
  * Log-likelihood of a slice of rows with a time for every event
  *
  * Each row's events have times from the parameters `u` and `wt`. The
  * density is that of the times and the row's record, from
  * epidisttree_latent_row_ll(), over the probability that the pathway is in the
  * line list, which does not depend on the times and is computed from
  * epidisttree_latent_no_record(). A row with more than one possible pathway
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
  * @param uppers Last day of each recorded date of every row.
  * @param primary_params Empty, as the primary distribution has no parameters.
  * @param u,wt Each row's position of each event in the range of its branch.
  * @return The log-likelihood of the slice.
  * @ingroup epidisttree
  */
real tree_lpmf(array[] int y, edt_dpars_decl,
               array[] int g, array[] int tobs, array[] int tcens,
               array[] int tref, array[] int win, array[] int ewin,
               edt_dates_decl,
               array[] int curve, data array[] real w, array[] int paths,
               data array[,,] int tree, array[] int Dk, int start,
               data int error_reach, data int entry,
               data array[,] int uppers, array[] real primary_params,
               matrix u, matrix wt edt_lq_decl) {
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
  // The lags between nodes, built again only when the parameters change and
  // a row needs them.
  int held = 0;
  int lagged = 0;
  vector[size(Dk)] lnorm;
  // The probability of no record, by pathway, root window, last day and
  // root curve, for the parameters of the lags. Rows on different curves can
  // share those, as `lroot` is not one of them.
  int nk = 0;
  array[N * G, 4] int seen;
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
  array[G] int reach;
  for (h in 1:G) {
    reach[h] = epidisttree_latent_reach(
      tree[h, 2], tree[h, 3], tree[h, 4], Dk
    );
    for (e in 1:E) {
      if (tree[h, 2, e] > 0) {
        int k = tree[h, 3, e];
        int n_children = 0;
        for (c in 1:E) {
          n_children += tree[h, 2, c] == e;
        }
        if (n_children > 0) {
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
      lnorm = epidisttree_latent_lnorm(i, edt_dpars_pack, Dk);
      held = i;
      lagged = 0;
      nk = 0;
      nt = 0;
    }
    array[E] int rec;
    array[E] int day = rep_array(0, E);
    array[E] int last = rep_array(0, E);
    for (e in 1:E) {
      rec[e] = dates[e, n] != epidisttree_missing_date();
      if (rec[e]) {
        day[e] = dates[e, n] - tref[n];
        last[e] = uppers[i, e] - tref[n];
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
    matrix[NE, 2] error_params = epidisttree_error_params(
      i, edt_dpars_pack, error_theta_dp, error_size_dp
    );
    real pu = epidisttree_error_pu(error_params[:, 1], error_kind);
    vector[NK] kth = epidisttree_error_kth(error_params[:, 1], error_kind);
    matrix[error_reach, NK] kwt
      = epidisttree_error_kwt(error_kind, error_params[:, 2], error_reach);
    int max_shift = epidisttree_error_max_shift(pe, pu, kwt, ewin[n]);
    matrix[max_shift + 1, NK] kcs = rep_matrix(0, max_shift + 1, NK);
    for (m in 1:NK) {
      for (j in 1:max_shift) {
        kcs[j + 1, m] = kcs[j, m] + kwt[j, m];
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
        lc[h] = epidisttree_latent_row_ll(
          day, last, rec, u[n]', wt[n]', tree[h, 1], tree[h, 2], tree[h, 3],
          tree[h, 4], i,
          edt_dpars_pack, Dk, lnorm, win[n], ewin[n], growth, wq, pe, pm,
          tend, min(tcens[n] - tref[n] + 1, tend), entry, pu, kth, kwt, kcs,
          max_shift
        );
      }
      // Being in the line list is not conditioned on the censoring. When every
      // event must have happened by the end of the record, it depends on the
      // missing dates only. A root curve can go on past the row's window, and
      // the root is then not sure to be in it.
      if (tend >= win[n] + reach[h] && (!curved || rows(lqs) <= win[n])) {
        nc[h] = log1m_exp(epidisttree_latent_all_missed(tree[h, 4], pm));
        continue;
      }
      int at = epidisttree_latent_find(seen, nk, {h, win[n], tend, curve[n]});
      if (at == 0) {
        nk += 1;
        at = nk;
        seen[at] = {h, win[n], tend, curve[n]};
        if (!lagged) {
          profile("lat_lags") {
            lag = epidisttree_latent_lags(
              i, edt_dpars_pack, Dk, lagmax, lnorm
            );
          }
          lagged = 1;
        }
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
        lnone[at] = epidisttree_latent_no_record(
          tree[h, 2], tree[h, 3], tree[h, 4], Dk, lag, tails, win[n], growth,
          pm, wq, entry, tend
        );
        lent[at] = 0;
        if (entry > 0 && tree[h, 2, entry] > 0) {
          lent[at] = epidisttree_latent_no_record(
            tree[h, 2], tree[h, 3], tree[h, 4], Dk, lag, tails, win[n],
            growth, rep_vector(1, E), wq, entry, tend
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
    vector[G] lpp = epidisttree_log_ppath(i, edt_dpars_pack, ppath_dp);
    tgt += w[n] * (
      epidisttree_log_sum_exp(lpp + lc) - log_sum_exp(lpp + nc)
    );
  }
  return tgt;
}
