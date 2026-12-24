// generated with brms 2.24.1
functions {
  // code chunks used from epidisttree 0.1.0

  // Stan functions from primarycensored version 1.6.0.1000
real expgrowth_cdf(real x, real xmin, real xmax, real r) {
  if (x < xmin) {
    return 0;
  }
  if (x > xmax) {
    return 1;
  }
  if (abs(r) < 1e-10) {
    return (x - xmin) / (xmax - xmin);
  }
  return (exp(r * x) - exp(r * xmin)) / (exp(r * xmax) - exp(r * xmin));
}
real expgrowth_lcdf(real x, real xmin, real xmax, real r) {
  if (x < xmin) {
    return negative_infinity();
  }
  if (x > xmax) {
    return 0;
  }
  return log(expgrowth_cdf(x | xmin, xmax, r));
}
real expgrowth_lpdf(real x, real xmin, real xmax, real r) {
  if (x < xmin || x > xmax) {
    return negative_infinity();
  }
  if (abs(r) < 1e-10) {
    return -log(xmax - xmin);
  }
  return log(abs(r)) + r * x -
    log(abs(exp(r * xmax) - exp(r * xmin)));
}
vector primary_lcdf_vec(vector p, int primary_id,
                        array[] real primary_params, data real pwindow) {
  int N = num_elements(p);
  vector[N] out;
  for (i in 1:N) {
    out[i] = primary_lcdf(p[i] | primary_id, primary_params, pwindow);
  }
  return out;
}
real discretestep_lcdf(
  data real d, vector boundaries, vector pmf,
  int primary_id, array[] real primary_params, data real pwindow
) {
  int K = num_elements(pmf);
  // Integration support in u = d - p for p in [0, pwindow]. It is not
  // clipped at 0 so boundaries that start below zero (delays with negative
  // support) are handled; for non-negative boundaries the per-bin clip to
  // [boundaries[k], boundaries[k + 1]] below gives the same result.
  real u_min = d - pwindow;
  real u_max = d;

  // Structural-zero short-circuit. Below `boundaries[2]` F_step is zero
  // and the bin-1 contribution carries `cum_before = 0`, so the integral
  // collapses to 0. Returning `negative_infinity()` directly keeps
  // `log(0)` off the autodiff tape so downstream `log_diff_exp(a, -inf)`
  // evaluates cleanly with a zero gradient w.r.t. `pmf`.
  if (u_max <= boundaries[2]) return negative_infinity();

  // Sub-interval endpoints in u-space, clipped to [u_min, u_max].
  vector[K] lo = fmax(u_min, head(boundaries, K));
  vector[K] hi = fmin(u_max, tail(boundaries, K));

  // F_step is right-continuous and on [b_k, b_{k+1}) takes the value
  // sum_{j < k} pmf[j] (mass before bin k). cumulative_sum(pmf) gives
  // the mass through and including bin k, so we shift right by one.
  vector[K] cum_before;
  cum_before[1] = 0;
  if (K > 1) cum_before[2:K] = head(cumulative_sum(pmf), K - 1);

  // 0/1 mask drops bins with `hi <= lo` from the reduction without a
  // branch in the inner expression. Built on `data`-level inputs.
  vector[K] active;
  for (k in 1:K) active[k] = hi[k] > lo[k] ? 1 : 0;

  // F_primary at lo/hi via two vectorised calls; one masked subtraction
  // gives the per-bin difference for the dot product.
  vector[K] f_lo = primary_lcdf_vec(d - lo, primary_id, primary_params,
                                    pwindow);
  vector[K] f_hi = primary_lcdf_vec(d - hi, primary_id, primary_params,
                                    pwindow);
  vector[K] f_diff = (exp(f_lo) - exp(f_hi)) .* active;

  real integral = dot_product(cum_before, f_diff);

  // Tail region [boundaries[K+1], u_max]: F_step = 1, contributing
  // F_primary(d - tail_start) - F_primary(d - u_max).
  real tail_start = fmax(boundaries[K + 1], u_min);
  if (tail_start < u_max) {
    real fp_tail = exp(primary_lcdf(d - tail_start | primary_id,
                                    primary_params, pwindow));
    real fp_end = exp(primary_lcdf(d - u_max | primary_id,
                                   primary_params, pwindow));
    integral += fp_tail - fp_end;
  }

  return log(integral);
}
vector hazards_to_pmf(vector hazards) {
  int K = num_elements(hazards);
  vector[K] log_surv;
  log_surv[1] = 0;
  if (K > 1) {
    log_surv[2:K] = cumulative_sum(log1m(hazards[1:(K - 1)]));
  }
  return hazards .* exp(log_surv);
}
real discretehazard_lcdf(
  data real d, vector boundaries, vector hazards,
  int primary_id, array[] real primary_params, data real pwindow
) {
  return discretestep_lcdf(
    d | boundaries, hazards_to_pmf(hazards), primary_id, primary_params,
    pwindow
  );
}
real pstep_lcdf(real t, vector boundaries, vector pmf) {
  int K = num_elements(pmf);
  if (t < boundaries[2]) return negative_infinity();
  if (t >= boundaries[K + 1]) return 0;
  // Right-continuous CDF with jumps at the right edges
  // boundaries[2], ..., boundaries[K + 1]. F(t) = cum_pmf[k] for
  // t in [boundaries[k + 1], boundaries[k + 2]); equivalently the
  // largest k with boundaries[k + 1] <= t. Boundary-on-jump cases
  // (t == boundaries[k + 1]) advance k, matching R's
  // `findInterval(left.open = FALSE)`.
  int k = 1;
  while (k < K && boundaries[k + 2] <= t) k += 1;
  return log(cumulative_sum(pmf)[k]);
}
real phazard_lcdf(real t, vector boundaries, vector hazards) {
  return pstep_lcdf(t | boundaries, hazards_to_pmf(hazards));
}
int check_uniform_terms_params(int dist_id, array[] real params) {
  if (dist_id == 16) return params[1] > 1;
  if (dist_id == 19 || dist_id == 22) return params[1] > 2;
  if (dist_id == 29) return params[2] >= 0.01;
  return 1;
}
int check_for_uniform_terms(int dist_id, int primary_id) {
  if (primary_id != 1) return 0;
  return dist_id == 1 || dist_id == 2 || dist_id == 3 || dist_id == 4 ||
    dist_id == 5 || dist_id == 9 || dist_id == 13 || dist_id == 16 ||
    dist_id == 18 || dist_id == 19 || dist_id == 21 || dist_id == 22 ||
    dist_id == 29;
}
int check_for_analytical(int dist_id, int primary_id) {
  // Delays with uniform primary terms and a Uniform primary, see
  // check_for_uniform_terms()
  if (check_for_uniform_terms(dist_id, primary_id)) return 1;
  // Keep this primary list in sync with `primary_lcdf`; see the note above.
  if (dist_id == 26 || dist_id == 27 || dist_id == 28) {
    return primary_id == 1 || primary_id == 2 || primary_id == 3;
  }
  return 0; // No analytical solution for other combinations
}
int check_for_analytical_params(int dist_id, array[] real params,
                                int primary_id, array[] real primary_params,
                                data real pwindow) {
  if (check_for_exptilt(dist_id, primary_id)) {
    return check_for_tilt_transform(dist_id, -primary_params[1], params);
  }
  if (check_for_tlogis(dist_id, primary_id)) {
    return check_for_tlogis_params(dist_id, params, primary_params, pwindow);
  }
  if (check_for_gumbel(dist_id, primary_id)) {
    return check_for_gumbel_params(
      dist_id, params, primary_params[1], primary_params[2]
    );
  }
  return check_for_analytical(dist_id, primary_id) &&
    check_uniform_terms_params(dist_id, params);
}
int check_for_cpp_uniform(int dist_id) {
  return dist_id == 1 || dist_id == 2 || dist_id == 3 || dist_id == 4 ||
    dist_id == 5 || dist_id == 13 || dist_id == 16 || dist_id == 18 ||
    dist_id == 19 || dist_id == 21 || dist_id == 22 || dist_id == 29;
}
real primarycensored_uniform_lcdf_from_terms(vector terms_d, vector terms_q,
                                             data real pwindow) {
  real log_A = log_sum_exp(terms_d[1], terms_q[2]);
  real log_B = log_sum_exp(terms_q[1], terms_d[2]);
  // Deep enough into the lower tail every term underflows together. Both
  // are then `-inf` and `log_diff_exp` would give NaN, so return the limit
  // directly.
  if (log_A == negative_infinity() && log_B == negative_infinity()) {
    return negative_infinity();
  }
  real log_cdf = log_diff_exp(log_A, log_B) - log(pwindow);
  // Rounding can put the upper tail a few ulp above 1. Not fmin, which
  // would turn a NaN into 0.
  return log_cdf > 0 ? 0 : log_cdf;
}
vector primarycensored_gamma_uniform_terms(real t,
                                           array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[1];
  real rate = params[2];
  real log_rate = gamma_log_rate(rate);
  // log E where E = k * theta = shape / rate is the mean of the delay
  real log_E = log(shape) - log_rate;
  real log_t = log(t);
  real log_y = log_t + log_rate;
  real log_F_T_kp1 = gamma_lcdf_logx(log_y, shape + 1);
  real log_lead = shape * log_y - exp(log_y) - lgamma(shape + 1);
  return [
    log_t + log_sum_exp(log_F_T_kp1, log_lead),
    log_E + log_F_T_kp1
  ]';
}
vector primarycensored_lognormal_uniform_terms(real t,
                                               array[] real params) {
  real mu = params[1];
  real sigma = params[2];
  real mu_sigma2 = mu + square(sigma);
  // log E where E = exp(mu + sigma^2/2) is the mean of the delay
  real log_E = mu + 0.5 * square(sigma);
  real log_t_F_T = lognormal_lcdf_underflows(t, mu, sigma)
                   ? negative_infinity()
                   : log(t) + lognormal_lcdf(t | mu, sigma);
  real log_E_tF_T = lognormal_lcdf_underflows(t, mu_sigma2, sigma)
                    ? negative_infinity()
                    : log_E + lognormal_lcdf(t | mu_sigma2, sigma);
  return [log_t_F_T, log_E_tF_T]';
}
real log_weibull_g(real t, real shape, real scale) {
  real x = pow(t * inv(scale), shape);
  real a = 1 + inv(shape);
  // gamma_lcdf(x | a, 1) is log(gamma_p(a, x)), but reverse-mode gamma_p()
  // returns zero gradients for x / a > 10
  // (https://github.com/stan-dev/math/issues/2006). gamma_lcdf() has the
  // same value and computes its own gradients without that cutoff.
  return gamma_lcdf(x | a, 1) + lgamma(a);
}
vector primarycensored_weibull_uniform_terms(real t,
                                             array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[1];
  real scale = params[2];
  return [
    log(t) + weibull_lcdf(t | shape, scale),
    log(scale) + log_weibull_g(t, shape, scale)
  ]';
}
vector primarycensored_gengamma_uniform_terms(real t,
                                              array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[1];
  real scale = params[2];
  real k = params[3];
  real k_shift = k + inv(shape);
  real log_E = log(scale) + lgamma(k_shift) - lgamma(k);
  return [
    log(t) + gengamma_lcdf(t | shape, scale, k),
    log_E + gengamma_lcdf(t | shape, scale, k_shift)
  ]';
}
real loglogistic_ratio_small(real a, real log_A, real tol) {
  real A = exp(log_A);
  real B = A / (1 + A);
  real weight = exp(-a * log1p(A));
  real total = weight / (a + 1);
  for (m in 0:5000) {
    weight *= B * (a + m) / (m + 1);
    real term = weight / (a + m + 2);
    total += term;
    if (term <= tol * total) break;
  }
  return total;
}
real loglogistic_partial_at_one(real a) {
  if (a <= 0) return 0.5;
  return 0.5 * (a * (digamma((a + 1) / 2) - digamma(a / 2)) - 1);
}
real loglogistic_tau_integral(real a, real tau, real tol) {
  real shift = 2 * a * tau;
  real tau_sq = square(tau);
  real previous = 0;
  real current = 1;
  real total = 1;
  for (j in 0:5000) {
    real following = (shift * current + (j - 1) * tau_sq * previous)
                     / (j + 1);
    previous = current;
    current = following;
    total += current / (j + 2);
    if (current <= tol * total) break;
  }
  return 0.5 * tau * total;
}
real loglogistic_tail_term(real a, int m, real log_A, real shrink) {
  real ell = log_A - log(3);
  real x = a - m - 1;
  real z = x * ell;
  if (abs(z) < 1) {
    // Series for (1 - exp(-z)) / z, to keep its derivative in a
    real exprel = abs(z) < 1e-2
                  ? 1 - z / 2 + square(z) / 6 - z * square(z) / 24
                    + square(square(z)) / 120 - z * square(square(z)) / 720
                  : -expm1(-z) / z;
    return exp(-(m + 1) * log_A) * ell * exprel;
  }
  return (exp(-(m + 1) * log_A)
          - shrink * pow(3.0, -(m + 1))) / x;
}
real loglogistic_ratio_large(real a, real log_A, real tol) {
  // M_a(3) / 3^a, the integral up to the start of the tail series
  real at_start = (loglogistic_partial_at_one(a)
                   + loglogistic_tau_integral(a, 0.5, tol))
                  * exp(-a * log(3));
  real shrink = exp(-a * (log_A - log(3)));
  real total = shrink * at_start;
  // Every term is proportional to log(A / 3) close to A = 3, so the stop is
  // scaled by it. Otherwise the series stops after one term there and its
  // derivative in log(A) is wrong.
  real stop = tol * fmin(log_A - log(3), 1);
  for (m in 0:200) {
    real term = (m + 1) * loglogistic_tail_term(a, m, log_A, shrink);
    total += m % 2 == 0 ? term : -term;
    if (abs(term) <= stop * abs(total)) break;
  }
  return (1 + exp(-log_A)) * total;
}
real loglogistic_moment_ratio(real a, real log_A, real tol) {
  if (log_A <= 0) {
    return loglogistic_ratio_small(a, log_A, tol);
  }
  if (log_A > log(3)) {
    return loglogistic_ratio_large(a, log_A, tol);
  }
  // 1 < A <= 3
  real A = exp(log_A);
  real tau = (A - 1) / (A + 1);
  return (loglogistic_partial_at_one(a) + loglogistic_tau_integral(a, tau, tol))
         * (1 + A) / A * exp(-a * log_A);
}
real loglogistic_log_tf(real t, array[] real params) {
  if (t <= 0) return negative_infinity();
  return log(t) - log1p_exp(-params[2] * (log(t) - log(params[1])));
}
vector primarycensored_loglogistic_uniform_terms(real t,
                                                 array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[2];
  real log_ratio = shape * (log(t) - log(params[1]));
  real log_t_F_T = loglogistic_log_tf(t, params);
  return [
    log_t_F_T,
    log_t_F_T + log(loglogistic_moment_ratio(1 / shape, log_ratio, 1e-16))
  ]';
}
vector primarycensored_exponential_uniform_terms(real t,
                                                 array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real rate = params[1];
  real x = rate * t;
  real log_x_shortfall;
  if (x < 0.1) {
    // x - 1 + exp(-x) = x^2 / 2 * sum_k 2 (-x)^k / (k + 2)!
    real term = 1;
    real series = 1;
    for (k in 1:10) {
      term *= -x / (k + 2);
      series += term;
    }
    log_x_shortfall = 2 * log(x) - log2() + log(series);
  } else {
    log_x_shortfall = log_diff_exp(log(x), log1m_exp(-x));
  }
  return [log_x_shortfall - log(rate), negative_infinity()]';
}
vector primarycensored_normal_uniform_terms(real t, array[] real params) {
  real mu = params[1];
  real sigma = params[2];
  real z = (t - mu) / sigma;
  real log_g;
  if (z < -10) {
    // z * Phi(z) and phi(z) cancel, so use the asymptotic series
    real y = inv(square(z));
    real term = 1;
    real series = 1;
    for (k in 1:20) {
      term *= -(2 * k + 1) * y;
      series += term;
    }
    log_g = std_normal_lpdf(z) + log(y) + log(series);
  } else {
    // erfc has an exact autodiff derivative, unlike std_normal_lcdf
    log_g = log(exp(std_normal_lpdf(z)) + z * 0.5 * erfc(-z / sqrt2()));
  }
  return [log(sigma) + log_g, negative_infinity()]';
}
vector primarycensored_beta_uniform_terms(real t, array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real a = params[1];
  real b = params[2];
  real log_E = log(a) - log(a + b);
  if (t >= 1) {
    return [log(t), log_E]';
  }
  return [
    log(t) + beta_lcdf(t | a, b),
    log_E + beta_lcdf(t | a + 1, b)
  ]';
}
real primarycensored_inv_gamma_lcdf(real y, real alpha, real beta) {
  real x = beta / y;
  // Both need about 9 sqrt(alpha) terms at worst, near x = alpha + 1
  real max_terms = 20 * sqrt(alpha) + 200;
  if (x > alpha + 1) {
    // Within 1e-9 of an integer the fraction terminates, or nearly so, at
    // i = round(alpha). Its value has then converged but its shape gradient
    // has not, so the loop runs 50 terms past alpha before it stops.
    int near_int = abs(alpha - round(alpha)) < 1e-9;
    if (near_int) max_terms += alpha + 50;
    real b = x + 1 - alpha;
    // Modified Lentz starts c at infinity and floors |c| and |d| at 1e-300
    // to avoid dividing by zero
    real c = 1e300;
    real d = inv(b);
    real h = d;
    int converged = 0;
    int i = 0;
    while (!converged) {
      i += 1;
      if (i > max_terms) {
        reject("primarycensored_inv_gamma_lcdf: continued fraction did not ",
               "converge for x = ", x, " and alpha = ", alpha);
      }
      real an = -i * (i - alpha);
      b += 2;
      d = an * d + b;
      d = inv(abs(d) < 1e-300 ? 1e-300 : d);
      c = b + an / c;
      c = abs(c) < 1e-300 ? 1e-300 : c;
      h *= d * c;
      // An update within 1e-15 of 1 leaves h unchanged in double precision
      converged = abs(d * c - 1) < 1e-15 && (!near_int || i > alpha + 50);
    }
    return (alpha - 1) * log(x) - x - lgamma(alpha) + log(x) + log(h);
  }
  real term = 1;
  real series = 1;
  int n = 0;
  // A term below 1e-17 of the sum leaves it unchanged in double precision
  while (term >= 1e-17 * series) {
    n += 1;
    if (n > max_terms) {
      reject("primarycensored_inv_gamma_lcdf: series did not converge for ",
             "x = ", x, " and alpha = ", alpha);
    }
    term *= x / (alpha + n);
    series += term;
  }
  return log1m_exp(alpha * log(x) - x - lgamma(alpha + 1) + log(series));
}
vector primarycensored_invgamma_uniform_terms(real t, array[] real params) {
  real alpha = params[1];
  real beta = params[2];
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real log_E = log(beta) - log(alpha - 1);
  return [
    log(t) + primarycensored_inv_gamma_lcdf(t | alpha, beta),
    log_E + primarycensored_inv_gamma_lcdf(t | alpha - 1, beta)
  ]';
}
vector primarycensored_pareto_uniform_terms(real t, array[] real params) {
  real y_min = params[1];
  real alpha = params[2];
  if (t <= y_min) {
    return rep_vector(negative_infinity(), 2);
  }
  real L = log(t) - log(y_min);
  real e = alpha - 1;
  real log_G_over_y_min;
  if (L * fmax(1, abs(e)) < 0.1) {
    // sum_{n >= 2} L^n / n! * (1 + (-1)^n e^(n - 1))
    real power = L;
    real e_power = 1;
    real g = 0;
    for (n in 2:14) {
      power *= L / n;
      e_power *= e;
      g += power * (1 + (n % 2 == 0 ? e_power : -e_power));
    }
    log_G_over_y_min = log(g);
  } else {
    real u = -e * L;
    // expm1(u) / u, with a series near 0 so the derivative is finite
    real expm1_over_u = abs(u) < 1e-4
      ? 1 + u * (0.5 + u * (inv(6) + u * inv(24))) : expm1(u) / u;
    log_G_over_y_min = log(expm1(L) - L * expm1_over_u);
  }
  return [log(y_min) + log_G_over_y_min, negative_infinity()]';
}
vector primarycensored_uniform_terms(real t, data int dist_id,
                                     array[] real params) {
  if (dist_id == 2) {
    return primarycensored_gamma_uniform_terms(t, params);
  } else if (dist_id == 1) {
    return primarycensored_lognormal_uniform_terms(t, params);
  } else if (dist_id == 3) {
    return primarycensored_weibull_uniform_terms(t, params);
  } else if (dist_id == 5) {
    return primarycensored_gengamma_uniform_terms(t, params);
  } else if (dist_id == 4) {
    return primarycensored_exponential_uniform_terms(t, params);
  } else if (dist_id == 18) {
    return primarycensored_normal_uniform_terms(t, params);
  } else if (dist_id == 16) {
    return primarycensored_invgamma_uniform_terms(t, params);
  } else if (dist_id == 13) {
    // Gamma with shape nu / 2 and rate 1 / 2
    return primarycensored_gamma_uniform_terms(t, {params[1] / 2, 0.5});
  } else if (dist_id == 19) {
    // Inverse gamma with shape nu / 2 and scale 1 / 2
    return primarycensored_invgamma_uniform_terms(
      t, {params[1] / 2, 0.5}
    );
  } else if (dist_id == 22) {
    // Inverse gamma with shape nu / 2 and scale nu * s^2 / 2
    return primarycensored_invgamma_uniform_terms(
      t, {params[1] / 2, params[1] * square(params[2]) / 2}
    );
  } else if (dist_id == 21) {
    return primarycensored_pareto_uniform_terms(t, params);
  } else if (dist_id == 9) {
    return primarycensored_beta_uniform_terms(t, params);
  } else if (dist_id == 29) {
    return primarycensored_loglogistic_uniform_terms(t, params);
  }
  reject("Invalid distribution identifier: ", dist_id);
}
real loglogistic_log_error_scale(real x) {
  if (x == negative_infinity()) return negative_infinity();
  return x + log1p(abs(x));
}
int loglogistic_window_ill_conditioned(real log_t_cdf_d, real log_t_cdf_q,
                                       real d, data real pwindow,
                                       real log_cdf) {
  if (is_nan(log_cdf)) return 1;
  if (log_t_cdf_d == negative_infinity()) return 0;
  real log_error = log(4e-16) - log(pwindow) + log_sum_exp(
    loglogistic_log_error_scale(log_t_cdf_d),
    loglogistic_log_error_scale(log_t_cdf_q)
  );
  real log_cdf_q = log_t_cdf_q == negative_infinity()
                   ? negative_infinity() : log_t_cdf_q - log(d - pwindow);
  real log_density = primarycensored_log_diff_exp(
    log_t_cdf_d - log(d), log_cdf_q
  ) - log(pwindow);
  real log_capped = fmin(log_cdf, 0);
  // log1m_exp(0) has an infinite derivative, which would make the gradient
  // NaN even though this check does not change the log CDF
  real log_tail = log_capped < 0 ? fmin(log_capped, log1m_exp(log_capped))
                                 : negative_infinity();
  real log_limit = log(1e-8) + log_tail;
  if (log_capped > -log2()) {
    log_limit = fmax(log_limit, log(1e-15));
  }
  log_limit = fmin(
    log_limit, fmax(log(1e-6) + log_density, log(1e-13) + log_tail)
  );
  return log_error > log_limit;
}
real primarycensored_loglogistic_lcdf(real y, real scale, real shape) {
  return -log1p_exp(-shape * (log(y) - log(scale)));
}
real primarycensored_loglogistic_lccdf(real y, real scale, real shape) {
  return -log1p_exp(shape * (log(y) - log(scale)));
}
vector loglogistic_numeric_ode(real x, vector y, array[] real theta,
                               array[] real x_r, array[] int x_i) {
  real u = x_r[1] - x;
  real log_delay;
  if (u <= 0) {
    log_delay = x_i[1] ? 0 : negative_infinity();
  } else if (x_i[1]) {
    log_delay = primarycensored_loglogistic_lccdf(u | theta[1], theta[2]);
  } else {
    log_delay = primarycensored_loglogistic_lcdf(u | theta[1], theta[2]);
  }
  return rep_vector(exp(log_delay - theta[3]), 1);
}
real loglogistic_numeric_lcdf(data real d, array[] real params,
                              data real pwindow) {
  if (d <= 0) return negative_infinity();
  real x_end = fmin(d, pwindow);
  real mid = d - 0.5 * pwindow;
  int use_survival = mid > 0
              && primarycensored_loglogistic_lcdf(mid | params[1], params[2])
                 > -log2();
  real log_scale = use_survival
                   ? 0
                   : primarycensored_loglogistic_lcdf(d | params[1], params[2]);
  real integral = ode_rk45_tol(
    loglogistic_numeric_ode, rep_vector(0.0, 1), 0.0, {x_end}, 1e-13, 1e-20,
    1000000, {params[1], params[2], log_scale}, {d}, {use_survival}
  )[1, 1];
  if (use_survival) {
    real survival = integral / pwindow;
    if (d < pwindow) {
      survival += 1 - d / pwindow;
    }
    return survival >= 1 ? negative_infinity() : log1m(survival);
  }
  return integral > 0 ? fmin(log(integral) + log_scale - log(pwindow), 0)
                      : negative_infinity();
}
real primarycensored_uniform_lcdf(data real d, data int dist_id,
                                  array[] real params, data real pwindow) {
  // Delays on the reals are not clipped at 0
  real q = dist_has_positive_support(dist_id) ? max({d - pwindow, 0.0})
                                              : d - pwindow;
  return primarycensored_uniform_lcdf_from_terms(
    primarycensored_uniform_terms(d, dist_id, params),
    primarycensored_uniform_terms(q, dist_id, params), pwindow
  );
}
real primarycensored_loglogistic_uniform_lcdf(data real d, real q,
                                              array[] real params,
                                              data real pwindow) {
  real log_cdf = primarycensored_uniform_lcdf(d | 29, params, pwindow);
  if (loglogistic_window_ill_conditioned(loglogistic_log_tf(d, params),
                                         loglogistic_log_tf(q, params),
                                         d, pwindow, log_cdf)) {
    return loglogistic_numeric_lcdf(d | params, pwindow);
  }
  return fmin(log_cdf, 0);
}
real primarycensored_analytical_lcdf_raw(data real d, int dist_id,
                                         array[] real params,
                                         data real pwindow,
                                         int primary_id,
                                         array[] real primary_params) {
  if (check_for_exptilt(dist_id, primary_id)) {
    return primarycensored_exptilt_lcdf(
      d | dist_id, params, pwindow, primary_params[1]
    );
  }
  if (check_for_tlogis(dist_id, primary_id)) {
    return primarycensored_tlogis_lcdf(
      d | dist_id, params, pwindow, primary_params[1], primary_params[2]
    );
  }
  if (check_for_gumbel(dist_id, primary_id)) {
    if (!check_for_gumbel_params(
          dist_id, params, primary_params[1], primary_params[2])) {
      reject(
        "The truncated Gumbel solution does not apply for mu ",
        primary_params[1], " and beta ", primary_params[2],
        ". Use the numerical path, see check_for_analytical_params()."
      );
    }
    return primarycensored_gumbel_lcdf(
      d | dist_id, params, pwindow, primary_params[1], primary_params[2]
    );
  }
  // Delays on the reals are not clipped at 0
  real q = dist_has_positive_support(dist_id) ? max({d - pwindow, 0.0})
                                              : d - pwindow;

  if (dist_id == 29 && primary_id == 1) {
    return primarycensored_loglogistic_uniform_lcdf(d | q, params, pwindow);
  }
  if (primary_id == 1 && check_for_cpp_uniform(dist_id)) {
    return primarycensored_uniform_lcdf(d | dist_id, params, pwindow);
  } else if (check_for_uniform_terms(dist_id, primary_id)) {
    // The Beta CDF is exactly 1 once the window is above its support
    if (dist_id == 9 && q >= 1) return 0;
    return primarycensored_uniform_lcdf_from_terms(
      primarycensored_uniform_terms(d, dist_id, params),
      primarycensored_uniform_terms(q, dist_id, params), pwindow
    );
  } else if (dist_id == 26) {
    // params = [boundaries (K+1), pmf (K)]; length 2*K + 1.
    int K = (size(params) - 1) %/% 2;
    return discretestep_lcdf(
      d | to_vector(segment(params, 1, K + 1)),
          to_vector(segment(params, K + 2, K)),
          primary_id, primary_params, pwindow
    );
  } else if (dist_id == 27 || dist_id == 28) {
    // params = [boundaries (K+1), hazards (K)]; length 2*K + 1. The last
    // hazard must equal 1. RW (27) and RE (28) only differ in their
    // prior so they share this likelihood dispatch.
    int K = (size(params) - 1) %/% 2;
    return discretehazard_lcdf(
      d | to_vector(segment(params, 1, K + 1)),
          to_vector(segment(params, K + 2, K)),
          primary_id, primary_params, pwindow
    );
  }
  return negative_infinity();
}
real primarycensored_analytical_cdf(data real d, int dist_id,
                                          array[] real params,
                                          data real pwindow, data real L,
                                          data real D, int primary_id,
                                          array[] real primary_params) {
  return exp(primarycensored_analytical_lcdf(d | dist_id, params, pwindow, L, D, primary_id, primary_params));
}
real primarycensored_analytical_lcdf(data real d, int dist_id,
                                           array[] real params,
                                           data real pwindow, data real L,
                                           data real D, int primary_id,
                                           array[] real primary_params) {
  if (d <= L) return negative_infinity();
  if (d >= D) return 0;

  real result = primarycensored_analytical_lcdf_raw(
    d, dist_id, params, pwindow, primary_id, primary_params
  );

  // Apply truncation normalization. Skip when F(L) = 0 makes it a no-op
  // (positive support, L <= 0), as in primarycensored_cdf().
  if (!is_inf(D) || L > 0 ||
      (!is_inf(L) && !dist_has_positive_support(dist_id))) {
    vector[2] bounds = primarycensored_truncation_bounds(
      L, D, dist_id, params, pwindow, primary_id, primary_params
    );
    real log_cdf_L = bounds[1];
    real log_cdf_D = bounds[2];

    real log_normalizer = primarycensored_log_normalizer(log_cdf_D, log_cdf_L, L);
    result = primarycensored_apply_truncation(result, log_cdf_L, log_normalizer, L);
  }

  return result;
}
int check_for_analytical_vectorized(int dist_id, int primary_id,
                                    data real pwindow) {
  return (check_for_uniform_terms(dist_id, primary_id)
          || check_for_exptilt(dist_id, primary_id)
          || check_for_gumbel(dist_id, primary_id)) &&
    pwindow >= 1 && floor(pwindow) == pwindow;
}
vector primarycensored_uniform_terms_lcdf_vectorized(data int start,
                                                     data int n,
                                                     data int dist_id,
                                                     array[] real params,
                                                     data real pwindow) {
  int pw = to_int(pwindow);
  vector[n] log_cdfs;
  int first = dist_has_positive_support(dist_id) ? max(start - pw, 0)
                                                 : start - pw;
  // terms[t - first + 1] holds the terms at delay t
  array[n - first + 1] vector[2] terms;
  for (t in first:n) {
    terms[t - first + 1] = primarycensored_uniform_terms(t, dist_id, params);
  }
  for (d in start:n) {
    int q = dist_has_positive_support(dist_id) ? max(d - pw, 0) : d - pw;
    log_cdfs[d] = (dist_id == 9 && q >= 1) ? 0
      : primarycensored_uniform_lcdf_from_terms(
          terms[d - first + 1], terms[q - first + 1], pwindow
        );
  }
  return log_cdfs;
}
vector primarycensored_uniform_lcdf_vectorized(data int start, data int n,
                                               data int dist_id,
                                               array[] real params,
                                               data real pwindow) {
  return primarycensored_uniform_terms_lcdf_vectorized(
    start, n, dist_id, params, pwindow
  );
}
vector primarycensored_loglogistic_uniform_lcdf_vectorized(
  data int start, data int n, array[] real params, data real pwindow
) {
  int pw = to_int(pwindow);
  vector[n] log_cdfs = primarycensored_uniform_lcdf_vectorized(
    start, n, 29, params, pwindow
  );
  int first = max(start - pw, 0);
  // log_t_cdf[t - first + 1] holds log(t F(t)) at delay t
  vector[n - first + 1] log_t_cdf;
  for (t in first:n) {
    log_t_cdf[t - first + 1] = loglogistic_log_tf(t, params);
  }
  // The numerical CDF can be out of order by its tolerance, which would make
  // the PMF NaN
  int previous_numerical = 0;
  for (d in start:n) {
    int numerical = loglogistic_window_ill_conditioned(
      log_t_cdf[d - first + 1], log_t_cdf[max(d - pw, 0) - first + 1], d,
      pwindow, log_cdfs[d]
    );
    if (numerical) {
      log_cdfs[d] = loglogistic_numeric_lcdf(d | params, pwindow);
    }
    log_cdfs[d] = fmin(log_cdfs[d], 0);
    if (d > start && (numerical || previous_numerical)) {
      log_cdfs[d] = fmax(log_cdfs[d], log_cdfs[d - 1]);
    }
    previous_numerical = numerical;
  }
  return log_cdfs;
}
vector primarycensored_analytical_lcdf_vectorized(
  data int start, data int n, data int dist_id, array[] real params,
  data real pwindow, data int primary_id, array[] real primary_params
) {
  if (check_for_exptilt(dist_id, primary_id)) {
    return primarycensored_exptilt_lcdf_vectorized(
      start, n, dist_id, params, to_int(pwindow), primary_params[1]
    );
  }
  if (check_for_gumbel(dist_id, primary_id)) {
    return primarycensored_gumbel_lcdf_vectorized(
      start, n, dist_id, params, pwindow, primary_params[1],
      primary_params[2]
    );
  }
  if (dist_id == 29) {
    return primarycensored_loglogistic_uniform_lcdf_vectorized(
      start, n, params, pwindow
    );
  }
  if (check_for_cpp_uniform(dist_id)) {
    return primarycensored_uniform_lcdf_vectorized(
      start, n, dist_id, params, pwindow
    );
  }
  return primarycensored_uniform_terms_lcdf_vectorized(
    start, n, dist_id, params, pwindow
  );
}
real primarycensored_log_diff_exp(real a, real b) {
  if (b == negative_infinity()) return a;
  if (a <= b) return negative_infinity();
  return log_diff_exp(a, b);
}
int check_for_tilt_transform(int dist_id, real xi, array[] real params) {
  if (dist_id == 4) return params[1] - xi > 0;
  if (dist_id == 2) return params[2] - xi > 0;
  if (dist_id == 18 || dist_id == 3 || dist_id == 5) return 1;
  if (dist_id == 29) {
    return !is_inf(params[1]) && params[1] > 0 && !is_inf(params[2])
           && check_uniform_terms_params(dist_id, params);
  }
  if (dist_id == 1) {
    // The quadrature takes a panel per 1.8 of sdlog
    real max_sdlog = 18;
    if (is_inf(params[1]) || is_nan(params[1]) || !(params[2] > 0)
        || params[2] > max_sdlog) {
      return 0;
    }
    if (xi >= 0) return 1;
    return log(-xi) + 2 * log(params[2]) + params[1] < 690;
  }
  return 0;
}
int check_for_exptilt(int dist_id, int primary_id) {
  return primary_id == 2
         && (dist_id == 1 || dist_id == 2 || dist_id == 3 || dist_id == 4
             || dist_id == 5 || dist_id == 18 || dist_id == 29);
}
vector primarycensored_gauss_legendre_nodes() {
  return [
    0.048307665687738324, 0.14447196158279649, 0.23928736225213706,
    0.33186860228212767, 0.42135127613063533, 0.50689990893222936,
    0.5877157572407623, 0.66304426693021523, 0.73218211874028971,
    0.79448379596794239, 0.84936761373256997, 0.89632115576605209,
    0.93490607593773967, 0.96476225558750639, 0.98561151154526838,
    0.99726386184948157
  ]';
}
vector primarycensored_gauss_legendre_log_weights() {
  return [
    -2.3377969318791947, -2.3471775191742132, -2.3661171972104831,
    -2.3949868407368724, -2.4343797887852916, -2.4851635920714812,
    -2.5485636934665021, -2.626297960160425, -2.7207977655059796,
    -2.8355865687925124, -2.9759677006607701, -3.1503787891021764,
    -3.3733722294882642, -3.6733185431605069, -4.1181622816923937,
    -4.9591900848988502
  ]';
}
real primarycensored_lognormal_tilt_one_panel(real a, real b, real mu,
                                              real sigma, real rho) {
  if (b <= a) return negative_infinity();
  real half = 0.5 * (b - a);
  real mid = 0.5 * (a + b);
  vector[16] nodes = primarycensored_gauss_legendre_nodes();
  vector[16] log_weights = primarycensored_gauss_legendre_log_weights();
  vector[32] terms;
  for (i in 1:16) {
    real z_up = mid + half * nodes[i];
    real z_down = mid - half * nodes[i];
    terms[i] = log_weights[i] - rho * exp(mu + sigma * z_up)
               - 0.5 * square(z_up);
    terms[16 + i] = log_weights[i] - rho * exp(mu + sigma * z_down)
                    - 0.5 * square(z_down);
  }
  return log_sum_exp(terms) + log(half) - 0.5 * log(2 * pi());
}
real primarycensored_lognormal_tilt_panel(real a, real b, real mu,
                                          real sigma, real rho) {
  if (b <= a) return negative_infinity();
  int n_panels = 1;
  while (n_panels * 1.8 < sigma) {
    n_panels += 1;
  }
  if (n_panels == 1) {
    return primarycensored_lognormal_tilt_one_panel(a, b, mu, sigma, rho);
  }
  real width = (b - a) / n_panels;
  vector[n_panels] panels;
  for (j in 1:n_panels) {
    panels[j] = primarycensored_lognormal_tilt_one_panel(
      a + (j - 1) * width, a + j * width, mu, sigma, rho
    );
  }
  return log_sum_exp(panels);
}
vector primarycensored_lognormal_tilt_bump(real mu, real sigma, real rho) {
  real w0 = lambert_w0(exp(log(rho) + 2 * log(sigma) + mu));
  real z0 = -w0 / sigma;
  real u0 = exp(mu - w0);
  real hi = fmin(
    z0 + sqrt(80 / (1 + w0)), fmax((log(u0 + 40 / rho) - mu) / sigma, -z0)
  );
  real lo = fmax(
    z0 - sqrt(80), -sqrt(square(z0) + 2 * w0 / square(sigma) + 80)
  );
  real log_total = log_sum_exp(
    primarycensored_lognormal_tilt_panel(lo, z0, mu, sigma, rho),
    primarycensored_lognormal_tilt_panel(z0, hi, mu, sigma, rho)
  );
  return [z0, lo, hi, log_total]';
}
vector log_tilt_transform_context(int dist_id, real xi, array[] real params) {
  if (dist_id == 1 && xi < 0
      && check_for_tilt_transform(dist_id, xi, params)) {
    return primarycensored_lognormal_tilt_bump(params[1], params[2], -xi);
  }
  return rep_vector(0, 4);
}
int primarycensored_exptilt_form(data real d, int dist_id, real rho,
                                 data real pwindow) {
  int positive = dist_has_positive_support(dist_id);
  if (abs(rho) * pwindow < (positive ? 1e-2 : 1e-3)
      && abs(rho) * (abs(d) + pwindow) < 0.1) {
    return 1;
  }
  if (positive && d < pwindow && abs(rho) * d < 5e-3) return 2;
  return 0;
}
int check_for_tilt_transform_at(int dist_id, real xi, array[] real params,
                                data real t, data real pwindow) {
  if (!check_for_tilt_transform(dist_id, xi, params)) return 0;
  if (dist_id == 1 && xi > 0 && t > 0) {
    if (xi * t + 9 * sqrt(xi * t) + 30 > 20000) return 0;
    return xi * t <= 60 || xi * pwindow > 2;
  }
  return 1;
}
real primarycensored_log_std_normal_cdf(real z) {
  if (z >= 0) return log(Phi(z));
  if (z > -37) return log(0.5 * erfc(-z / sqrt(2)));
  real inv_z2 = 1 / square(z);
  real series = 1 - inv_z2 * (1 - 3 * inv_z2 * (1 - 5 * inv_z2 * (
    1 - 7 * inv_z2 * (1 - 9 * inv_z2 * (1 - 11 * inv_z2 * (
      1 - 13 * inv_z2)))
  )));
  return std_normal_lpdf(z) - log(-z) + log(series);
}
vector primarycensored_moments_from_partial(real log_t, vector log_m) {
  real log_g1 = primarycensored_log_diff_exp(log_t + log_m[1], log_m[2]);
  real log_h = primarycensored_log_diff_exp(log_t + log_m[2], log_m[3]);
  real log_g2 = primarycensored_log_diff_exp(log_t + log_g1, log_h);
  real log_a = primarycensored_log_diff_exp(log_t + log_m[3], log_m[4]);
  real log_b = primarycensored_log_diff_exp(log_t + log_h, log_a);
  real log_g3 = primarycensored_log_diff_exp(log_t + log_g2, log_b);
  return [log_g1, log_g2, log_g3]';
}
vector primarycensored_gamma_tilt_moments(real t, real shape, real rate) {
  real log_t = log(t);
  vector[2] m01 = primarycensored_gamma_uniform_terms(t, {shape, rate});
  vector[2] m23 = primarycensored_gamma_uniform_terms(t, {shape + 2, rate})
                  + log(shape) + log1p(shape) - 2 * log(rate);
  return primarycensored_moments_from_partial(
    log_t, [m01[1] - log_t, m01[2], m23[1] - log_t, m23[2]]'
  );
}
vector primarycensored_stacy_tilt_moments(real t, real shape, real scale,
                                          real k) {
  real log_x = shape * (log(t) - log(scale));
  real k1 = k + 1 / shape;
  real k2 = k + 2 / shape;
  real k3 = k + 3 / shape;
  real log_k = lgamma(k);
  real log_t = log(t);
  real log_m0 = gamma_lcdf_logx(log_x, k);
  real log_m1 = log(scale) + lgamma(k1) - log_k
                + gamma_lcdf_logx(log_x, k1);
  real log_m2 = 2 * log(scale) + lgamma(k2) - log_k
                + gamma_lcdf_logx(log_x, k2);
  real log_m3 = 3 * log(scale) + lgamma(k3) - log_k
                + gamma_lcdf_logx(log_x, k3);
  return primarycensored_moments_from_partial(
    log_t, [log_m0, log_m1, log_m2, log_m3]'
  );
}
vector primarycensored_tilt_moments(real t, int dist_id,
                                    array[] real params) {
  if (dist_id == 2) {
    if (t <= 0) return rep_vector(negative_infinity(), 3);
    return primarycensored_gamma_tilt_moments(t, params[1], params[2]);
  } else if (dist_id == 4) {
    if (t <= 0) return rep_vector(negative_infinity(), 3);
    return primarycensored_gamma_tilt_moments(t, 1, params[1]);
  } else if (dist_id == 18) {
    real mu = params[1];
    real sigma = params[2];
    real z = (t - mu) / sigma;
    real log_phi = std_normal_lpdf(z);
    real log_Phi = primarycensored_log_std_normal_cdf(z);
    real log_g1;
    real log_g2;
    real log_g3;
    if (z > -1) {
      // The direct form has a derivative at z = 0, unlike the log form
      log_g1 = log(exp(log_phi) + z * exp(log_Phi));
      log_g2 = log((square(z) + 1) * exp(log_Phi) + z * exp(log_phi));
      log_g3 = log(
        (square(z) + 2) * exp(log_phi) + z * (square(z) + 3) * exp(log_Phi)
      );
    } else {
      // The terms have opposite signs, so the log form keeps the tail
      log_g1 = primarycensored_log_diff_exp(log_phi, log(-z) + log_Phi);
      log_g2 = primarycensored_log_diff_exp(
        log1p(square(z)) + log_Phi, log(-z) + log_phi
      );
      log_g3 = primarycensored_log_diff_exp(
        log(square(z) + 2) + log_phi, log(-z) + log(square(z) + 3) + log_Phi
      );
    }
    return [
      log(sigma) + log_g1, 2 * log(sigma) + log_g2, 3 * log(sigma) + log_g3
    ]';
  } else if (dist_id == 3 || dist_id == 5) {
    if (t <= 0) return rep_vector(negative_infinity(), 3);
    return primarycensored_stacy_tilt_moments(
      t, params[1], params[2], dist_id == 3 ? 1.0 : params[3]
    );
  } else if (dist_id == 29) {
    if (t <= 0) return rep_vector(negative_infinity(), 3);
    real log_t = log(t);
    real log_A = params[2] * (log_t - log(params[1]));
    real log_cdf = -log1p_exp(-log_A);
    vector[4] log_m;
    for (j in 0:3) {
      log_m[j + 1] = j * log_t + log_cdf
                     + log(loglogistic_moment_ratio(j / params[2], log_A,
                                                    1e-16));
    }
    return primarycensored_moments_from_partial(log_t, log_m);
  } else if (dist_id == 1) {
    if (t <= 0) return rep_vector(negative_infinity(), 3);
    real mu = params[1];
    real sigma = params[2];
    real log_t = log(t);
    real z = (log_t - mu) / sigma;
    vector[4] log_m;
    for (k in 0:3) {
      log_m[k + 1] = k * mu + 0.5 * square(k * sigma)
                     + primarycensored_log_std_normal_cdf(z - k * sigma);
    }
    return primarycensored_moments_from_partial(log_t, log_m);
  }
  reject("Invalid distribution identifier: ", dist_id);
}
vector primarycensored_lognormal_tilt_quadrature(real t, real mu,
                                                 real sigma, real rho,
                                                 vector bump) {
  real z = (log(t) - mu) / sigma;
  // The slope of the log integrand at t, positive left of the mode
  real slope = -rho * sigma * t - z;
  if (z < bump[1]) {
    real width = 80 / (slope + sqrt(square(slope) + 80));
    real log_lower = primarycensored_lognormal_tilt_panel(
      z - width, z, mu, sigma, rho
    );
    return [
      log_lower, primarycensored_log_diff_exp(bump[4], log_lower)
    ]';
  }
  real curvature = 1 + rho * square(sigma) * t;
  real width = 80 / (abs(slope) + sqrt(square(slope) + 80 * curvature));
  // The integrand is below exp(-40) of its value at t beyond the point where
  // the tilt alone has decayed by 40
  width = fmin(
    width, fmax(abs(z), (log(t + 40 / rho) - mu) / sigma) - z
  );
  real log_upper = primarycensored_lognormal_tilt_panel(
    z, z + width, mu, sigma, rho
  );
  return [primarycensored_log_diff_exp(bump[4], log_upper), log_upper]';
}
real primarycensored_lognormal_tilt_series(real t, real mu, real sigma,
                                           real xi) {
  real z = (log(t) - mu) / sigma;
  real log_xi_mu = log(xi) + mu;
  real log_factorial = 0;
  real total = primarycensored_log_std_normal_cdf(z);
  for (k in 1:20000) {
    log_factorial += log(k);
    real log_term = k * log_xi_mu + 0.5 * square(k * sigma) - log_factorial
                    + primarycensored_log_std_normal_cdf(z - k * sigma);
    total = log_sum_exp(total, log_term);
    if (k > xi * t && log_term < total - 41) return total;
  }
  return not_a_number();
}
vector primarycensored_lognormal_tilt_pair(real t, real mu, real sigma,
                                           real xi, vector bump) {
  if (xi == 0) {
    if (t <= 0) return [negative_infinity(), 0]';
    real z = (log(t) - mu) / sigma;
    return [
      primarycensored_log_std_normal_cdf(z),
      primarycensored_log_std_normal_cdf(-z)
    ]';
  }
  if (xi > 0) {
    if (t <= 0) return [negative_infinity(), positive_infinity()]';
    // Outside the vector literal, as the series can reject
    real log_lower = primarycensored_lognormal_tilt_series(t, mu, sigma, xi);
    return [log_lower, positive_infinity()]';
  }
  if (t <= 0) return [negative_infinity(), bump[4]]';
  return primarycensored_lognormal_tilt_quadrature(t, mu, sigma, -xi, bump);
}
int check_for_cpp_tilt(int dist_id, real xi) {
  return dist_id == 2 || dist_id == 3 || dist_id == 4 || dist_id == 5
         || dist_id == 18 || dist_id == 29 || (dist_id == 1 && xi >= 0);
}
vector gamma_lcdf_lccdf_logx(real log_x, real a) {
  if (!(a > 0) || is_inf(a)) {
    reject("gamma_lcdf_lccdf_logx: shape must be positive finite, found ", a);
  }
  real x = exp(log_x);
  if (!(x >= a + 1)) {
    real log_p = gamma_lcdf_logx(log_x, a);
    return [log_p, log1m_exp(log_p)]';
  }
  if (is_inf(x)) return [0, negative_infinity()]';
  real b = x + 1 - a;
  real c = 1e300;
  real d = 1 / b;
  real h = d;
  real delta = 1;
  // err bounds |delta - 1|. Flooring |i - a| at 1 keeps it above 0 at an
  // integer shape, where the fraction ends but its shape gradient does not.
  real err = 1;
  int i = 0;
  while (err >= 1e-15) {
    i += 1;
    real an = -i * (i - a);
    real d_prev = d;
    b += 2;
    d = an * d + b;
    if (abs(d) < 1e-300) d = 1e-300;
    c = b + an / c;
    if (abs(c) < 1e-300) c = 1e-300;
    d = 1 / d;
    err *= i * fmax(abs(i - a), 1) * abs(d * d_prev / delta);
    delta = d * c;
    h *= delta;
  }
  real log_q = a * log_x - x - lgamma(a) + log(h);
  return [log1m_exp(log_q), log_q]';
}
vector primarycensored_stacy_series(real t, real xi, real shape, real scale,
                                    real k) {
  real log_x = shape * (log(t) - log(scale));
  int alternating = xi < 0;
  real log_z = log(abs(xi)) + log(scale);
  real log_w = log(abs(xi)) + log(t);
  real w = exp(log_w);
  vector[2] unreliable = rep_vector(not_a_number(), 2);
  if (w >= 400) return unreliable;
  real log_k = lgamma(k);
  real log_pos = 0;
  real log_neg = negative_infinity();
  real log_first = 0;
  for (n in 0:400) {
    real s = k + n / shape;
    real log_term = n * log_z - lgamma(n + 1) + lgamma(s) - log_k
                    + gamma_lcdf_logx(log_x, s);
    if (n == 0) {
      log_first = log_term;
      log_pos = log_term;
    } else if (alternating && n % 2 == 1) {
      log_neg = log_sum_exp(log_neg, log_term);
    } else {
      log_pos = log_sum_exp(log_pos, log_term);
    }
    real log_abs = log_sum_exp(log_pos, log_neg);
    // The transform is at most the CDF for negative xi
    if (alternating && log_abs - log_first > log(1e5)) return unreliable;
    if (n + 1 > w
        && log_term + log_w - log(n + 1 - w) < log_abs + log(1e-17)) {
      if (log_pos <= log_neg) return unreliable;
      real log_sum = primarycensored_log_diff_exp(log_pos, log_neg);
      if (log_abs - log_sum > log(1e5)) return unreliable;
      return [log_sum, log_abs - log_sum]';
    }
  }
  return unreliable;
}
vector primarycensored_loglogistic_tilt_series(real t, real xi, real scale,
                                               real shape) {
  real log_A = shape * (log(t) - log(scale));
  real log_cdf = -log1p_exp(-log_A);
  int alternating = xi < 0;
  real log_w = log(abs(xi)) + log(t);
  real w = exp(log_w);
  vector[2] unreliable = rep_vector(not_a_number(), 2);
  if (w >= 400) return unreliable;
  real log_pos = 0;
  real log_neg = negative_infinity();
  for (n in 1:400) {
    real log_term = n * log_w - lgamma(n + 1)
                    + log(loglogistic_moment_ratio(n / shape, log_A, 1e-16));
    if (is_nan(log_term)) return unreliable;
    if (alternating && n % 2 == 1) {
      log_neg = log_sum_exp(log_neg, log_term);
    } else {
      log_pos = log_sum_exp(log_pos, log_term);
    }
    real log_abs = log_sum_exp(log_pos, log_neg);
    // The first term is 1, and the transform is at most the CDF for
    // negative xi
    if (alternating && log_abs > log(1e5)) return unreliable;
    if (n + 1 > w
        && log_term + log_w - log(n + 1 - w) < log_abs + log(1e-17)) {
      if (log_pos <= log_neg) return unreliable;
      real log_sum = primarycensored_log_diff_exp(log_pos, log_neg);
      if (log_abs - log_sum > log(1e5)) return unreliable;
      return [log_cdf + log_sum, log_abs - log_sum]';
    }
  }
  return unreliable;
}
vector primarycensored_tilt_pair(real t, int dist_id, real xi,
                                        array[] real params) {
  if (dist_id == 2) {
    real shape = params[1];
    real rate = params[2];
    real log_total = -shape * log1m(xi / rate);
    if (t <= 0) return [negative_infinity(), log_total, 0]';
    return append_row(
      log_total + gamma_lcdf_lccdf_logx(log(t) + log(rate - xi), shape), 0
    );
  } else if (dist_id == 4) {
    real rate = params[1];
    real tilted_rate = rate - xi;
    real log_total = -log1m(xi / rate);
    if (t <= 0) return [negative_infinity(), log_total, 0]';
    return [
      log_total + log1m_exp(-tilted_rate * t), log_total - tilted_rate * t, 0
    ]';
  } else if (dist_id == 18) {
    // The upper tail is the lower tail of the reflected normal
    real mu = params[1];
    real sigma = params[2];
    real z = (t - mu - xi * square(sigma)) / sigma;
    real log_total = xi * mu + 0.5 * square(xi * sigma);
    return [
      log_total + primarycensored_log_std_normal_cdf(z),
      log_total + primarycensored_log_std_normal_cdf(-z), 0
    ]';
  } else if (dist_id == 3 || dist_id == 5) {
    real shape = params[1];
    real scale = params[2];
    real k = dist_id == 3 ? 1.0 : params[3];
    if (xi == 0) {
      if (t <= 0) return [negative_infinity(), 0, 0]';
      return append_row(
        gamma_lcdf_lccdf_logx(shape * (log(t) - log(scale)), k), 0
      );
    }
    if (t <= 0) return [negative_infinity(), not_a_number(), 0]';
    vector[2] series = primarycensored_stacy_series(t, xi, shape, scale, k);
    return [series[1], not_a_number(), series[2]]';
  } else if (dist_id == 1 && xi >= 0) {
    vector[2] pair = primarycensored_lognormal_tilt_pair(
      t, params[1], params[2], xi, rep_vector(0, 4)
    );
    return append_row(pair, 0);
  } else if (dist_id == 29) {
    // The total diverges for xi > 0 and has no closed form for xi < 0
    real log_upper = xi > 0 ? positive_infinity() : not_a_number();
    if (t <= 0) {
      return [negative_infinity(), xi == 0 ? 0 : log_upper, 0]';
    }
    real log_A = params[2] * (log(t) - log(params[1]));
    if (xi == 0) return [-log1p_exp(-log_A), -log1p_exp(log_A), 0]';
    vector[2] series = primarycensored_loglogistic_tilt_series(
      t, xi, params[1], params[2]
    );
    return [series[1], log_upper, series[2]]';
  }
  reject("Invalid distribution identifier: ", dist_id);
}
vector log_tilt_transform_pair_shared(real t, int dist_id, real xi,
                                      array[] real params, vector context) {
  if (check_for_cpp_tilt(dist_id, xi)) {
    return primarycensored_tilt_pair(t, dist_id, xi, params);
  } else if (dist_id == 1) {
    vector[2] pair = primarycensored_lognormal_tilt_pair(
      t, params[1], params[2], xi, context
    );
    return append_row(pair, 0);
  }
  reject("Invalid distribution identifier: ", dist_id);
}
vector log_tilt_transform_pair(real t, int dist_id, real xi,
                               array[] real params) {
  return log_tilt_transform_pair_shared(
    t, dist_id, xi, params, log_tilt_transform_context(dist_id, xi, params)
  );
}
vector primarycensored_exptilt_terms(real t, int dist_id, real rho,
                                     array[] real params, vector context) {
  return append_row(
    log_tilt_transform_pair(t, dist_id, 0, params)[1:2],
    log_tilt_transform_pair_shared(t, dist_id, -rho, params, context)
  );
}
real primarycensored_tail_diff(real lower_d, real lower_q, real upper_d,
                               real upper_q) {
  if (is_nan(upper_d) || is_nan(upper_q)) {
    return primarycensored_log_diff_exp(lower_d, lower_q);
  }
  // NaN from terms that both underflow is a zero difference
  if (is_nan(lower_q - lower_d) || is_inf(upper_q)
      || lower_q - lower_d <= upper_d - upper_q) {
    return primarycensored_log_diff_exp(lower_d, lower_q);
  }
  return primarycensored_log_diff_exp(upper_q, upper_d);
}
real primarycensored_exptilt_lcdf_from_terms(vector terms_d, vector terms_q,
                                             data real d, real rho,
                                             data real pwindow) {
  if (is_nan(terms_d[3]) || is_nan(terms_q[3])) return not_a_number();
  real log_diff_f = primarycensored_tail_diff(
    terms_d[1], terms_q[1], terms_d[2], terms_q[2]
  );
  real log_diff_j = primarycensored_tail_diff(
    terms_d[3], terms_q[3], terms_d[4], terms_q[4]
  );
  real log_num;
  real log_den;
  if (rho > 0) {
    log_num = primarycensored_log_diff_exp(rho * d + log_diff_j, log_diff_f);
    log_den = log_diff_exp(rho * pwindow, 0);
  } else {
    log_num = primarycensored_log_diff_exp(log_diff_f, rho * d + log_diff_j);
    log_den = log1m_exp(rho * pwindow);
  }
  // log_sum_exp of two `-inf` has a NaN derivative
  if (terms_q[1] == negative_infinity() && log_num == negative_infinity()) {
    return negative_infinity();
  }
  // Rounding can put the log CDF above 0
  real result = fmin(log_sum_exp(terms_q[1], log_num - log_den), 0);
  int no_tail = is_nan(terms_d[4]) || is_nan(terms_q[4]);
  real log_size = rho * d + terms_d[3] + fmax(terms_d[5], terms_q[5]);
  if (no_tail && result > negative_infinity()
      && log_size - log_den > log(1e5)) {
    return not_a_number();
  }
  return result;
}
real primarycensored_exptilt_small_window_lcdf_from_terms(
  vector moments_d, vector moments_q, real rho, data real pwindow
) {
  real scale = moments_d[1];
  if (scale == negative_infinity()) return negative_infinity();
  real g1_q = exp(moments_q[1] - scale);
  real g2_d = exp(moments_d[2] - scale);
  real g2_q = exp(moments_q[2] - scale);
  real g3_d = exp(moments_d[3] - scale);
  real g3_q = exp(moments_q[3] - scale);
  real relative = (1 - g1_q)
                  + 0.5 * rho * (g2_d - pwindow - g2_q - pwindow * g1_q)
                  + square(rho) * ((g3_d - g3_q) / 6
                                   - pwindow * (g2_d + g2_q) / 4
                                   + square(pwindow) * (1 - g1_q) / 12);
  if (relative <= 0) return negative_infinity();
  return fmin(scale + log(relative) - log(pwindow), 0);
}
real primarycensored_exptilt_small_delay_lcdf_from_terms(
  vector moments_d, real rho, data real pwindow
) {
  if (moments_d[1] == negative_infinity()) return negative_infinity();
  real log_den = rho > 0 ? log_diff_exp(rho * pwindow, 0)
                         : log1m_exp(rho * pwindow);
  return fmin(
    moments_d[1] + log(abs(rho)) - log_den
    + log1p(0.5 * rho * exp(moments_d[2] - moments_d[1])
            + square(rho) * exp(moments_d[3] - moments_d[1]) / 6),
    0
  );
}
real primarycensored_exptilt_lcdf_shared(data real d, int dist_id,
                                         array[] real params,
                                         data real pwindow, real rho,
                                         vector context) {
  int positive = dist_has_positive_support(dist_id);
  if (positive && d <= 0) {
    return negative_infinity();
  }
  if (pwindow == 0) return dist_lcdf(d | params, dist_id);
  real q = d - pwindow;
  int form = primarycensored_exptilt_form(d, dist_id, rho, pwindow);
  if (form == 1) {
    return primarycensored_exptilt_small_window_lcdf_from_terms(
      primarycensored_tilt_moments(d, dist_id, params),
      primarycensored_tilt_moments(q, dist_id, params), rho, pwindow
    );
  }
  if (form == 2) {
    return primarycensored_exptilt_small_delay_lcdf_from_terms(
      primarycensored_tilt_moments(d, dist_id, params), rho, pwindow
    );
  }
  real log_cdf = not_a_number();
  if (check_for_tilt_transform_at(dist_id, -rho, params, d, pwindow)) {
    log_cdf = primarycensored_exptilt_lcdf_from_terms(
      primarycensored_exptilt_terms(d, dist_id, rho, params, context),
      primarycensored_exptilt_terms(q, dist_id, rho, params, context),
      d, rho, pwindow
    );
  }
  if (is_nan(log_cdf)) {
    return log(
      primarycensored_numeric_cdf(d | dist_id, params, pwindow, 2, {rho})
    );
  }
  return log_cdf;
}
real primarycensored_exptilt_lcdf(data real d, int dist_id,
                                  array[] real params, data real pwindow,
                                  real rho) {
  vector[4] context = rep_vector(0, 4);
  if (primarycensored_exptilt_form(d, dist_id, rho, pwindow) == 0) {
    context = log_tilt_transform_context(dist_id, -rho, params);
  }
  return primarycensored_exptilt_lcdf_shared(
    d, dist_id, params, pwindow, rho, context
  );
}
vector primarycensored_exptilt_lcdf_vectorized(data int start, data int n,
                                               data int dist_id,
                                               array[] real params,
                                               data int pw, real rho) {
  vector[n] log_cdfs;
  int d0 = start;
  while (d0 <= n && primarycensored_exptilt_form(d0, dist_id, rho, pw)) {
    log_cdfs[d0] = primarycensored_exptilt_lcdf(d0 | dist_id, params, pw, rho);
    d0 += 1;
  }
  if (d0 > n) return log_cdfs;
  vector[4] context = log_tilt_transform_context(dist_id, -rho, params);
  // The direct form applies up to n_ok, see check_for_tilt_transform_at()
  int n_ok = n;
  while (n_ok >= d0
         && !check_for_tilt_transform_at(dist_id, -rho, params, n_ok, pw)) {
    n_ok -= 1;
  }
  // terms[t - d0 + pw + 1] holds the terms at endpoint t
  int n_terms = n_ok < d0 ? 0 : n_ok - d0 + pw + 1;
  array[n_terms] vector[5] terms;
  for (i in 1:n_terms) {
    terms[i] = primarycensored_exptilt_terms(
      d0 - pw + i - 1, dist_id, rho, params, context
    );
  }
  // Offset of the ODE CDF from the analytical CDF at the delay before
  real shift = 0;
  int is_ode = d0 == start;
  for (d in d0:n) {
    log_cdfs[d] = not_a_number();
    if (d <= n_ok) {
      log_cdfs[d] = primarycensored_exptilt_lcdf_from_terms(
        terms[d - d0 + pw + 1], terms[d - d0 + 1], d, rho, pw
      );
    }
    if (is_nan(log_cdfs[d])) {
      if (!is_ode) {
        shift = exp(log_cdfs[d - 1]) - primarycensored_numeric_cdf(
          d - 1 | dist_id, params, pw, 2, {rho}
        );
      }
      real ode_cdf = primarycensored_numeric_cdf(
        d | dist_id, params, pw, 2, {rho}
      );
      // The ODE CDF increases, so only solver error makes this negative
      log_cdfs[d] = log(shift + ode_cdf > 0 ? shift + ode_cdf : ode_cdf);
      is_ode = 1;
    } else {
      is_ode = 0;
    }
  }
  return log_cdfs;
}
int check_for_gumbel(int dist_id, int primary_id) {
  return primary_id == 4 && dist_id == 18;
}
int gumbel_n_terms(real log_s0) {
  int n = 2;
  while (n < 200
         && n * log_s0 - lgamma(n + 1) - fmax(log_s0, 0) >= log(1e-18)) {
    n += 1;
  }
  return n;
}
int check_for_gumbel_params(int dist_id, array[] real params, real mu,
                            real beta) {
  if (!check_for_gumbel(dist_id, 4)) return 0;
  if (!(beta > 0) || is_inf(beta) || is_nan(mu) || is_inf(mu)) return 0;
  real log_s0 = mu / beta;
  if (log_s0 > log(15)) return 0;
  real xi = gumbel_n_terms(log_s0) / beta;
  real size = xi * abs(params[1]) + 0.5 * square(xi * params[2]);
  return log(machine_precision()) + log1p(size) + exp(log_s0)
         <= log(1e-7);
}
real gumbel_log_sum_exp(real a, real b) {
  if (a == negative_infinity()) return b;
  if (b == negative_infinity()) return a;
  return log_sum_exp(a, b);
}
real gumbel_delay_lcdf(real x, array[] real params, int dist_id) {
  if (dist_has_positive_support(dist_id) && x <= 0) {
    return negative_infinity();
  }
  if (dist_id == 1) {
    if (lognormal_lcdf_underflows(x, params[1], params[2])) {
      return negative_infinity();
    }
    return primarycensored_log_std_normal_cdf(
      (log(x) - params[1]) / params[2]
    );
  } else if (dist_id == 4) {
    return log1m_exp(-params[1] * x);
  } else if (dist_id == 18) {
    return primarycensored_log_std_normal_cdf((x - params[1]) / params[2]);
  } else if (dist_id == 3) {
    if (params[1] * (log(x) - log(params[2])) < -700) {
      return negative_infinity();
    }
  } else if (dist_id == 2 || dist_id == 13) {
    real log_f = dist_id == 2
      ? gamma_lcdf_logx(log(x) + gamma_log_rate(params[2]), params[1])
      : gamma_lcdf_logx(log(x) - log2(), params[1] / 2);
    return log_f < -700 ? negative_infinity() : log_f;
  } else if (dist_id == 16 || dist_id == 19 || dist_id == 22) {
    // Inverse gamma, with the shape and scale of each family
    real shape = dist_id == 16 ? params[1] : params[1] / 2;
    real scale = dist_id == 16 ? params[2]
                 : (dist_id == 19 ? 0.5 : params[1] * square(params[2]) / 2);
    real log_f = gamma_lcdf_lccdf_logx(log(scale) - log(x), shape)[2];
    return log_f < -700 ? negative_infinity() : log_f;
  } else if (dist_id == 9) {
    if (x >= 1) {
      return 0;
    }
    if (x < params[1] / (params[1] + params[2])
        && params[1] * log(x) - log(params[1]) - lbeta(params[1], params[2])
           < -700) {
      return negative_infinity();
    }
  }
  return dist_lcdf(x | params, dist_id);
}
real gumbel_numeric_delay(real u, data real d, data real pwindow, real mu,
                          real beta) {
  return (d - pwindow) + beta * log1p(u * exp(-(mu - pwindow) / beta));
}
vector gumbel_numeric_point(real tau, real lo, real hi, real a,
                            data real d, data real pwindow, real mu,
                            real beta) {
  real x = lo + (hi - lo) * tau;
  if (mu >= pwindow) {
    return [gumbel_numeric_delay(a - log1m(x), d, pwindow, mu, beta), 0]';
  }
  return [d - x, tgumbel_lpdf(x | 0, pwindow, mu, beta)]';
}
vector primarycensored_gumbel_ode(real tau, vector y, data real d,
                                  data real pwindow, int dist_id,
                                  array[] real params, real mu, real beta,
                                  real lo, real hi, real a,
                                  real log_shift) {
  vector[2] point = gumbel_numeric_point(
    tau, lo, hi, a, d, pwindow, mu, beta
  );
  return rep_vector(
    (hi - lo)
    * exp(gumbel_delay_lcdf(point[1] | params, dist_id) + point[2] - log_shift),
    1
  );
}
real gumbel_numeric_piece_lcdf(data real d, int dist_id, array[] real params,
                               data real pwindow, real mu, real beta, real a,
                               real c, real log_shift) {
  if (log_shift == negative_infinity()) {
    return negative_infinity();
  }
  vector[1] y0 = rep_vector(0.0, 1);
  real integral = ode_rk45_tol(
    primarycensored_gumbel_ode, y0, 0.0, {1.0}, 1e-10, 1e-14, 200000,
    d, pwindow, dist_id, params, mu, beta, 0.0, c, a, log_shift
  )[1, 1];
  if (!(integral > 0)) {
    return negative_infinity();
  }
  return -a + log_shift + log(integral);
}
real gumbel_numeric_spike_lcdf(data real d, int dist_id, array[] real params,
                               data real pwindow, real mu, real beta) {
  real log_delta = (mu - pwindow) / beta + log_diff_exp(pwindow / beta, 0);
  real a = 0;
  if (dist_has_positive_support(dist_id) && d < pwindow) {
    // The delay CDF is 0 for u below the kink, where d - z is 0
    real log_uk = (mu - pwindow) / beta
                  + log_diff_exp((pwindow - d) / beta, 0);
    // The CDF is below exp(-1000) beyond u of 1000
    if (log_uk >= log_delta || log_uk > log(1000)) {
      return negative_infinity();
    }
    a = exp(log_uk);
  }
  real top = exp(log_delta);
  // A piece of at most 36 ends within 2^-53 of 1 in the upper quantile.
  // The lengths are literals so that they are not differentiated.
  real log_total = negative_infinity();
  int finished = 0;
  for (k in 1:300) {
    int big = top - a > 48;
    int j = 0;
    int last = top - a <= 12;
    real len = last ? top - a : (big ? 36.0 : 12.0);
    real log_f_end = gumbel_delay_lcdf(
      gumbel_numeric_delay(a + len, d, pwindow, mu, beta) | params, dist_id
    );
    real log_f_mid = gumbel_delay_lcdf(
      gumbel_numeric_delay(a + len / 2, d, pwindow, mu, beta)
      | params, dist_id
    );
    for (i in 1:30) {
      if (!(log_f_end - log_f_mid > 3)) {
        break;
      }
      if (last) {
        // Continue with pieces that are at most half of what is left
        last = 0;
        while (12.0 / pow(2, j) > len / 2) {
          j += 1;
        }
      } else {
        j += 1;
      }
      len = (big ? 36.0 : 12.0) / pow(2, j);
      log_f_end = gumbel_delay_lcdf(
        gumbel_numeric_delay(a + len, d, pwindow, mu, beta) | params, dist_id
      );
      log_f_mid = gumbel_delay_lcdf(
        gumbel_numeric_delay(a + len / 2, d, pwindow, mu, beta)
        | params, dist_id
      );
    }
    // The lengths of the pieces before the last are passed as literals
    if (last) {
      log_total = gumbel_log_sum_exp(
        log_total,
        gumbel_numeric_piece_lcdf(
          d | dist_id, params, pwindow, mu, beta, a, -expm1(-(top - a)),
          log_f_end
        )
      );
    } else {
      log_total = gumbel_log_sum_exp(
        log_total,
        gumbel_numeric_piece_lcdf(
          d | dist_id, params, pwindow, mu, beta, a,
          -expm1(-((big ? 36.0 : 12.0) / pow(2, j))), log_f_end
        )
      );
    }
    a += len;
    // The CDF is below exp(-1000) beyond u of 1000
    if (log_total == negative_infinity() && a > 1000) {
      return negative_infinity();
    }
    real slope = 2 * (log_f_end - log_f_mid) / len;
    if (last || a >= top
        || (slope < 0.99
            && -a + log_f_end - log1m(slope) < log_total + log(1e-15))) {
      finished = 1;
      break;
    }
  }
  if (!finished) {
    reject(
      "The truncated Gumbel numerical integral did not finish for d ", d,
      ", pwindow ", pwindow, ", mu ", mu, " and beta ", beta,
      ". The log CDF is extremely small, below about -1000, so the delay ",
      "distribution and the window are far apart."
    );
  }
  return log_total - tgumbel_log1m_exp_neg_exp(log_delta);
}
vector gumbel_numeric_z_limits(data real d, int dist_id, data real pwindow,
                               real mu, real beta) {
  real log_sw = (mu - pwindow) / beta;
  real z_low = fmax(0, mu - beta * log(745 + exp(log_sw)));
  real z_high = fmin(pwindow, fmax(mu, 0) + 46 * beta);
  if (dist_has_positive_support(dist_id)) {
    z_high = fmin(z_high, d);
  }
  return [z_low, z_high]';
}
real gumbel_z_log_integrand(real z, data real d, int dist_id,
                            array[] real params, data real pwindow, real mu,
                            real beta) {
  return gumbel_delay_lcdf(d - z | params, dist_id)
         + tgumbel_lpdf(z | 0, pwindow, mu, beta);
}
real gumbel_numeric_z_half(data real d, int dist_id, array[] real params,
                           data real pwindow, real mu, real beta,
                           real z_from, real z_to, real log_shift) {
  vector[1] y0 = rep_vector(0.0, 1);
  return ode_rk45_tol(
    primarycensored_gumbel_ode, y0, 0.0, {1.0}, 1e-10, 1e-14, 200000,
    d, pwindow, dist_id, params, mu, beta, z_from, z_to, 0.0, log_shift
  )[1, 1];
}
real gumbel_numeric_z_lcdf(data real d, int dist_id, array[] real params,
                           data real pwindow, real mu, real beta) {
  vector[2] z_limits = gumbel_numeric_z_limits(d, dist_id, pwindow, mu, beta);
  if (!(z_limits[2] > z_limits[1])) {
    return negative_infinity();
  }
  real z_low = z_limits[1];
  real z_high = z_limits[2];
  real step = (z_high - z_low) / 16;
  real z_peak = z_low;
  real log_shift = gumbel_z_log_integrand(
    z_low, d, dist_id, params, pwindow, mu, beta
  );
  for (i in 1:16) {
    real z = z_low + step * i;
    real g = gumbel_z_log_integrand(z, d, dist_id, params, pwindow, mu, beta);
    if (g > log_shift) {
      log_shift = g;
      z_peak = z;
    }
  }
  if (log_shift == negative_infinity()) {
    return negative_infinity();
  }
  // Golden section search around the best grid point
  real inv_phi = 0.6180339887498949;
  real lo = fmax(z_low, z_peak - step);
  real hi = fmin(z_high, z_peak + step);
  real z1 = hi - inv_phi * (hi - lo);
  real z2 = lo + inv_phi * (hi - lo);
  real g1 = gumbel_z_log_integrand(z1, d, dist_id, params, pwindow, mu, beta);
  real g2 = gumbel_z_log_integrand(z2, d, dist_id, params, pwindow, mu, beta);
  for (i in 1:40) {
    if (g1 > g2) {
      hi = z2;
      z2 = z1;
      g2 = g1;
      z1 = hi - inv_phi * (hi - lo);
      g1 = gumbel_z_log_integrand(z1, d, dist_id, params, pwindow, mu, beta);
    } else {
      lo = z1;
      z1 = z2;
      g1 = g2;
      z2 = lo + inv_phi * (hi - lo);
      g2 = gumbel_z_log_integrand(z2, d, dist_id, params, pwindow, mu, beta);
    }
  }
  if (g1 > log_shift && g1 >= g2) {
    log_shift = g1;
    z_peak = z1;
  } else if (g2 > log_shift) {
    log_shift = g2;
    z_peak = z2;
  }
  real integral = 0;
  if (z_peak > z_low) {
    integral += -gumbel_numeric_z_half(
      d, dist_id, params, pwindow, mu, beta, z_peak, z_low, log_shift
    );
  }
  if (z_high > z_peak) {
    // An upper limit at the window end or d is passed as data, to keep it
    // out of the sensitivities, which are singular at d for a delay CDF
    // with an infinite slope at 0. Local variables would be parameters.
    if (z_high >= (dist_has_positive_support(dist_id) ? fmin(pwindow, d)
                                                       : pwindow)) {
      integral += gumbel_numeric_z_half(
        d, dist_id, params, pwindow, mu, beta, z_peak,
        dist_has_positive_support(dist_id) ? fmin(pwindow, d) : pwindow,
        log_shift
      );
    } else {
      integral += gumbel_numeric_z_half(
        d, dist_id, params, pwindow, mu, beta, z_peak, z_high, log_shift
      );
    }
  }
  if (!(integral > 0)) {
    return negative_infinity();
  }
  return log_shift + log(integral);
}
real primarycensored_gumbel_numeric_lcdf(data real d, int dist_id,
                                         array[] real params,
                                         data real pwindow, real mu,
                                         real beta) {
  if (dist_has_positive_support(dist_id) && d <= 0) {
    return negative_infinity();
  }
  real log_cdf = mu >= pwindow
    ? gumbel_numeric_spike_lcdf(d | dist_id, params, pwindow, mu, beta)
    : gumbel_numeric_z_lcdf(d | dist_id, params, pwindow, mu, beta);
  if (is_nan(log_cdf)) {
    return negative_infinity();
  }
  return fmin(log_cdf, 0);
}
real primarycensored_gumbel_numeric_cdf(data real d, int dist_id,
                                        array[] real params,
                                        data real pwindow, real mu,
                                        real beta) {
  return exp(primarycensored_gumbel_numeric_lcdf(
    d | dist_id, params, pwindow, mu, beta
  ));
}
int gumbel_series_accepted(vector fit) {
  return fit[2] <= 1e-8;
}
vector primarycensored_gumbel_terms(real t, int dist_id, real beta,
                                    int n_terms, array[] real params) {
  vector[2 * (n_terms + 1)] terms;
  real inv_beta = inv(beta);
  for (n in 0:n_terms) {
    terms[(2 * n + 1):(2 * n + 2)] = log_tilt_transform_pair(
      t, dist_id, n * inv_beta, params
    )[1:2];
  }
  return terms;
}
real gumbel_finite_abs(real x) {
  return is_inf(x) || is_nan(x) ? 0 : abs(x);
}
vector primarycensored_gumbel_lcdf_from_terms(vector terms_d, vector terms_q,
                                              data real d,
                                              data real pwindow, real mu,
                                              real beta, int n_terms) {
  real log_s0 = mu / beta;
  real log_c = -(d - mu) / beta;
  real log_f_q = terms_q[1];
  real log_delta0 = primarycensored_tail_diff(
    terms_d[1], terms_q[1], terms_d[2], terms_q[2]
  );
  // No delay mass in the window, so every term vanishes together
  if (log_delta0 == negative_infinity()) {
    return [log_f_q, 0]';
  }
  real log_pos = log1m_exp(-exp(log_s0)) + log_delta0;
  real log_neg = negative_infinity();
  real scale = 0;
  for (n in 1:n_terms) {
    int i = 2 * n + 1;
    real log_delta = primarycensored_tail_diff(
      terms_d[i], terms_q[i], terms_d[i + 1], terms_q[i + 1]
    );
    real log_a = n * log_c + log_delta - lgamma(n + 1);
    if (n % 2 == 1) {
      log_neg = gumbel_log_sum_exp(log_neg, log_a);
    } else {
      log_pos = gumbel_log_sum_exp(log_pos, log_a);
    }
    scale = fmax(
      scale,
      n * abs(log_c) + fmax(
        fmax(gumbel_finite_abs(terms_d[i]), gumbel_finite_abs(terms_d[i + 1])),
        fmax(gumbel_finite_abs(terms_q[i]), gumbel_finite_abs(terms_q[i + 1]))
      )
    );
  }
  real log_bracket = primarycensored_log_diff_exp(log_pos, log_neg);
  // log D = -s_w + log(1 - exp(-delta)), delta = s_w (exp(w / beta) - 1)
  real log_s_w = -(pwindow - mu) / beta;
  real log_d = -exp(log_s_w)
               + log1m_exp(-exp(log_s_w + log_diff_exp(pwindow / beta, 0)));
  real error;
  if (log_bracket == negative_infinity()) {
    error = positive_infinity();
  } else {
    int n_last = n_terms + 1;
    real log_rounding = log(machine_precision()) + log1p(scale)
                        + gumbel_log_sum_exp(log_pos, log_neg) - log_bracket;
    real log_trunc = log_delta0 + n_last * log_s0 - lgamma(n_last + 1)
                     - log1m(fmin(exp(log_s0) / (n_last + 1), 0.5))
                     - log_bracket;
    error = exp(log_rounding) + exp(log_trunc);
  }
  real log_cdf = gumbel_log_sum_exp(log_f_q, log_bracket - log_d);
  return [fmin(log_cdf, 0), error]';
}
real primarycensored_gumbel_lcdf(data real d, int dist_id,
                                 array[] real params, data real pwindow,
                                 real mu, real beta) {
  int n_terms = gumbel_n_terms(mu / beta);
  vector[2] fit = primarycensored_gumbel_lcdf_from_terms(
    primarycensored_gumbel_terms(d, dist_id, beta, n_terms, params),
    primarycensored_gumbel_terms(d - pwindow, dist_id, beta, n_terms, params),
    d, pwindow, mu, beta, n_terms
  );
  if (gumbel_series_accepted(fit)) {
    return fit[1];
  }
  return primarycensored_gumbel_numeric_lcdf(
    d | dist_id, params, pwindow, mu, beta
  );
}
vector primarycensored_gumbel_lcdf_vectorized(data int start, data int n,
                                              data int dist_id,
                                              array[] real params,
                                              data real pwindow, real mu,
                                              real beta) {
  int pw = to_int(pwindow);
  vector[n] log_cdfs;
  int n_terms = gumbel_n_terms(mu / beta);
  int first = start - pw;
  // gumbel_terms[t - first + 1] holds the terms at endpoint t
  array[n - first + 1] vector[2 * (n_terms + 1)] gumbel_terms;
  for (t in first:n) {
    gumbel_terms[t - first + 1] = primarycensored_gumbel_terms(
      t, dist_id, beta, n_terms, params
    );
  }
  for (d in start:n) {
    vector[2] fit = primarycensored_gumbel_lcdf_from_terms(
      gumbel_terms[d - first + 1], gumbel_terms[d - pw - first + 1], d,
      pwindow, mu, beta, n_terms
    );
    log_cdfs[d] = gumbel_series_accepted(fit)
                  ? fit[1]
                  : primarycensored_gumbel_numeric_lcdf(
                      d | dist_id, params, pwindow, mu, beta
                    );
  }
  return log_cdfs;
}
int dist_has_positive_support(data int dist_id) {
  if (dist_id == 1) return 1;   // Lognormal
  if (dist_id == 2) return 1;   // Gamma
  if (dist_id == 3) return 1;   // Weibull
  if (dist_id == 4) return 1;   // Exponential
  if (dist_id == 5) return 1;   // Generalised gamma
  if (dist_id == 9) return 1;   // Beta (support on [0, 1])
  if (dist_id == 13) return 1;  // Chi-square
  if (dist_id == 16) return 1;  // Inverse Gamma
  if (dist_id == 19) return 1;  // Inverse Chi-square
  if (dist_id == 21) return 1;  // Pareto
  if (dist_id == 22) return 1;  // Scaled inverse Chi-square
  if (dist_id == 29) return 1;  // Log-logistic
  return 0;
}
real primary_lcdf(real p, int primary_id, array[] real primary_params,
                  data real pwindow) {
  if (primary_id == 1) {
    // Uniform on [0, pwindow]: built-in uniform_lcdf matches the package
    // primary semantics over [0, pwindow].
    if (p <= 0) return negative_infinity();
    if (p >= pwindow) return 0;
    return uniform_lcdf(p | 0, pwindow);
  } else if (primary_id == 2) {
    return expgrowth_lcdf(p | 0, pwindow, primary_params[1]);
  } else if (primary_id == 3) {
    return tlogis_lcdf(p | 0, pwindow, primary_params[1], primary_params[2]);
  } else if (primary_id == 4) {
    return tgumbel_lcdf(p | 0, pwindow, primary_params[1], primary_params[2]);
  }
  reject("primary_lcdf: unsupported primary_id ", primary_id);
}
real gamma_lcdf_logx(real log_x, real a) {
  if (!(a > 0) || is_inf(a)) {
    reject("gamma_lcdf_logx: shape must be positive finite, found ", a);
  }
  real x = exp(log_x);
  if (!(x < 0.5 * (a + 1))) {
    return gamma_lcdf(x | a, 1);
  }
  // Each term is at most half the one before
  real term = 1;
  real total = 1;
  real n = a;
  while (term > 1e-16 * total) {
    n += 1;
    term *= x / n;
    total += term;
  }
  return a * log_x - x - lgamma(a + 1) + log(total);
}
real gamma_log_rate(real rate) {
  if (!(rate > 0) || is_inf(rate)) {
    reject("Gamma rate must be positive finite, found ", rate);
  }
  return log(rate);
}
int lognormal_lcdf_underflows(real y, real mu, real sigma) {
  if (y <= 0) {
    return 1;
  }
  return (log(y) - mu) / sigma < -38 ? 1 : 0;
}
real gengamma_lcdf(real y, real shape, real scale, real k) {
  if (y < 0) {
    reject("gengamma_lcdf: y must be non-negative, found y = ", y);
  }
  if (y == 0) {
    return negative_infinity();
  }
  return gamma_lcdf_logx(shape * (log(y) - log(scale)), k);
}
real dist_lcdf(real delay, array[] real params, int dist_id) {
  if (dist_has_positive_support(dist_id) && delay <= 0) {
    return negative_infinity();
  }

  // IDs match pcd_distributions$stan_id in R
  // Guarded so a lower-tail underflow cannot put a NaN partial on the tape.
  // The downstream `exp(-inf)` differentiates to 0.
  if (dist_id == 1) {
    return lognormal_lcdf_underflows(delay, params[1], params[2])
           ? negative_infinity()
           : lognormal_lcdf(delay | params[1], params[2]);
  }
  else if (dist_id == 2) {
    return gamma_lcdf_logx(log(delay) + gamma_log_rate(params[2]), params[1]);
  }
  else if (dist_id == 3) return weibull_lcdf(delay | params[1], params[2]);
  else if (dist_id == 4) return exponential_lcdf(delay | params[1]);
  else if (dist_id == 5) return gengamma_lcdf(delay | params[1], params[2], params[3]);
  else if (dist_id == 9) {
    // The Beta has support on [0, 1], and beta_lcdf rejects delay > 1
    return delay >= 1 ? 0 : beta_lcdf(delay | params[1], params[2]);
  }
  else if (dist_id == 12) return cauchy_lcdf(delay | params[1], params[2]);
  else if (dist_id == 13) return chi_square_lcdf(delay | params[1]);
  else if (dist_id == 15) return gumbel_lcdf(delay | params[1], params[2]);
  else if (dist_id == 16) return inv_gamma_lcdf(delay | params[1], params[2]);
  else if (dist_id == 17) return logistic_lcdf(delay | params[1], params[2]);
  else if (dist_id == 18) return normal_lcdf(delay | params[1], params[2]);
  else if (dist_id == 19) return inv_chi_square_lcdf(delay | params[1]);
  else if (dist_id == 20) return double_exponential_lcdf(delay | params[1], params[2]);
  else if (dist_id == 21) return pareto_lcdf(delay | params[1], params[2]);
  else if (dist_id == 22) return scaled_inv_chi_square_lcdf(delay | params[1], params[2]);
  else if (dist_id == 23) return student_t_lcdf(delay | params[1], params[2], params[3]);
  else if (dist_id == 24) return uniform_lcdf(delay | params[1], params[2]);
  else if (dist_id == 25) return von_mises_lcdf(delay | params[1], params[2]);
  else if (dist_id == 29) {
    return primarycensored_loglogistic_lcdf(delay | params[1], params[2]);
  }
  else if (dist_id == 26) {
    // Non-parametric step: params = [boundaries (K+1), pmf (K)].
    int K = (size(params) - 1) %/% 2;
    return pstep_lcdf(
      delay | to_vector(segment(params, 1, K + 1)),
              to_vector(segment(params, K + 2, K))
    );
  }
  else if (dist_id == 27 || dist_id == 28) {
    // Non-parametric discrete hazard: params = [boundaries (K+1),
    // hazards (K)] with hazards[K] = 1. RW (27) and RE (28) share the
    // same likelihood; they only differ in the prior.
    int K = (size(params) - 1) %/% 2;
    return phazard_lcdf(
      delay | to_vector(segment(params, 1, K + 1)),
              to_vector(segment(params, K + 2, K))
    );
  }
  else reject("Invalid distribution identifier: ", dist_id);
}
real primary_lpdf(real x, int primary_id, array[] real params, real xmin, real xmax) {
  // Implement switch for different primary distributions
  if (primary_id == 1) return uniform_lpdf(x | xmin, xmax);
  if (primary_id == 2) return expgrowth_lpdf(x | xmin, xmax, params[1]);
  if (primary_id == 3) {
    return tlogis_lpdf(x | xmin, xmax, params[1], params[2]);
  }
  if (primary_id == 4) {
    return tgumbel_lpdf(x | xmin, xmax, params[1], params[2]);
  }
  // Add more primary distributions as needed
  reject("Invalid primary distribution identifier");
}
vector primarycensored_ode(real t, vector y, array[] real theta,
                            array[] real x_r, array[] int x_i) {
  real d = x_r[1];
  int dist_id = x_i[1];
  int primary_id = x_i[2];
  real pwindow = x_r[2];
  int dist_params_len = x_i[3];
  int primary_params_len = x_i[4];

  // Extract distribution parameters
  array[dist_params_len] real params;
  if (dist_params_len) {
    params = theta[1:dist_params_len];
  }
  array[primary_params_len] real primary_params;
  if (primary_params_len) {
    int primary_loc = num_elements(theta);
    primary_params = theta[primary_loc - primary_params_len + 1:primary_loc];
  }

  real log_cdf = dist_lcdf(t | params, dist_id);
  real log_primary_pdf = primary_lpdf(d - t | primary_id, primary_params, 0, pwindow);

  return rep_vector(exp(log_cdf + log_primary_pdf), 1);
}
int check_for_tlogis(int dist_id, int primary_id) {
  return primary_id == 3 && (dist_id == 2 || dist_id == 4 || dist_id == 18);
}
real tlogis_log_bound(int n0, int M, real log_lo, real log_hi) {
  if (M == 0) return n0 * log_hi;
  if (n0 == 0) return M * (log1m_exp(log_lo) - log2());
  real log_x = fmin(fmax(log(1.0 * n0 / (n0 + M)), log_lo), log_hi);
  return M * (log1m_exp(log_x) - log2()) + n0 * log_x;
}
array[] int tlogis_series_terms(real log_lo, real log_hi, real log_tol) {
  if (is_inf(log_tol) || is_nan(log_tol)) return {-1, -1};
  for (k in 1:64) {
    int taper = to_int(floor(0.35 * k));
    if (tlogis_log_bound(k, 0, log_lo, log_hi) <= log_tol) return {k, 0};
    if (tlogis_log_bound(taper, k - taper, log_lo, log_hi) <= log_tol) {
      return {taper, k - taper};
    }
    if (tlogis_log_bound(0, k, log_lo, log_hi) <= log_tol) return {0, k};
  }
  return {-1, -1};
}
array[] int tlogis_plan(real location, real scale, data real pwindow,
                        real log_mass) {
  real log_tol = log(1e-10) + log_mass;
  array[2] int pos = {0, 0};
  array[2] int neg = {0, 0};
  int pos_form = 0;
  if (location < 0) {
    pos_form = 1;
    pos = tlogis_series_terms(
      (location - pwindow) / scale, location / scale, log_tol
    );
    if (pos[1] < 0) return {0, 0, 0, 0, 0, 0};
  } else {
    if (location < pwindow) {
      pos_form = 2;
      pos = tlogis_series_terms(-(pwindow - location) / scale, 0, log_tol);
      if (pos[1] < 0) return {0, 0, 0, 0, 0, 0};
    }
    if (location > 0) {
      neg = tlogis_series_terms(
        -location / scale, fmin(0, (pwindow - location) / scale), log_tol
      );
      if (neg[1] < 0) return {0, 0, 0, 0, 0, 0};
    }
  }
  return {1, pos_form, pos[1], pos[2], neg[1], neg[2]};
}
int tlogis_is_valid(real location, real scale, data real pwindow) {
  if (!(pwindow > 0) || is_inf(pwindow)) return 0;
  return scale > 0 && !is_inf(scale) && !is_nan(location)
         && !is_inf(location);
}
int tlogis_n_pos(array[] int plan) {
  if (plan[2] == 0) return 0;
  return plan[3] + plan[4] - (plan[2] == 2 ? 1 : 0);
}
int tlogis_n_neg(array[] int plan) {
  return plan[5] + plan[6];
}
int tlogis_plan_applies(int dist_id, array[] real params, real scale,
                        array[] int plan) {
  if (plan[1] == 0) return 0;
  if (tlogis_n_pos(plan) > 0
      && !check_for_tilt_transform(
        dist_id, tlogis_n_pos(plan) / scale, params
      )) {
    return 0;
  }
  if (tlogis_n_neg(plan) > 0
      && !check_for_tilt_transform(
        dist_id, -tlogis_n_neg(plan) / scale, params
      )) {
    return 0;
  }
  return 1;
}
int check_for_tlogis_params(int dist_id, array[] real params,
                            array[] real primary_params,
                            data real pwindow) {
  real location = primary_params[1];
  real scale = primary_params[2];
  if (!tlogis_is_valid(location, scale, pwindow)) return 0;
  real log_mass = tlogis_log_mass(0, pwindow, location, scale);
  return tlogis_plan_applies(
    dist_id, params, scale, tlogis_plan(location, scale, pwindow, log_mass)
  );
}
vector tlogis_weights(int n0, int M) {
  vector[n0 + M] weights = rep_vector(1, n0 + M);
  real tail = 0;
  // The upper tail from the top, so that small weights keep their precision
  for (i in 1:M) {
    int top = M - i + 1;
    tail += exp(lchoose(M, top) - M * log2());
    weights[n0 + top] = tail;
  }
  return weights;
}
matrix primarycensored_tlogis_terms(real t, int dist_id, array[] real params,
                                    real scale, int n_pos, int n_neg,
                                    int use_pos, int use_neg) {
  matrix[2, 1 + n_pos + n_neg] terms = rep_matrix(0, 2, 1 + n_pos + n_neg);
  terms[, 1] = log_tilt_transform_pair(t, dist_id, 0, params)[1:2];
  if (use_pos) {
    for (n in 1:n_pos) {
      terms[, 1 + n] = log_tilt_transform_pair(
        t, dist_id, n / scale, params
      )[1:2];
    }
  }
  if (use_neg) {
    for (n in 1:n_neg) {
      terms[, 1 + n_pos + n] = log_tilt_transform_pair(
        t, dist_id, -n / scale, params
      )[1:2];
    }
  }
  return terms;
}
real tlogis_terms_diff(matrix terms_hi, matrix terms_lo, int column) {
  return primarycensored_tail_diff(
    terms_hi[1, column], terms_lo[1, column],
    terms_hi[2, column], terms_lo[2, column]
  );
}
real tlogis_weighted_sum(vector log_c, vector weights, real log_scale) {
  int n = rows(weights);
  real total = 0;
  for (i in 1:n) {
    total += (i % 2 == 1 ? 1 : -1) * weights[i] * exp(log_c[i] - log_scale);
  }
  return total;
}
vector tlogis_part_before_window(matrix terms_a, matrix terms_d,
                                 data real d, real location, real scale,
                                 vector weights) {
  int n = rows(weights);
  real log_df = tlogis_terms_diff(terms_d, terms_a, 1);
  vector[n] log_c;
  for (k in 1:n) {
    log_c[k] = k * location / scale + primarycensored_log_diff_exp(
      log_df, -k * d / scale + tlogis_terms_diff(terms_d, terms_a, 1 + k)
    );
  }
  real log_scale = max(log_c);
  if (is_inf(log_scale)) return [0, 0]';
  return [log_scale, tlogis_weighted_sum(log_c, weights, log_scale)]';
}
vector tlogis_part_above_location(matrix terms_a, matrix terms_u,
                                  data real d, real location, real scale,
                                  vector weights) {
  int n = rows(weights);
  real log_df = tlogis_terms_diff(terms_u, terms_a, 1);
  vector[n] log_c;
  for (k in 0:(n - 1)) {
    log_c[k + 1] = (k == 0 ? log_df
                           : tlogis_terms_diff(terms_u, terms_a, 1 + k))
                   - k * (d - location) / scale;
  }
  // The constant term of the series, L(0) times the mass of the delay
  real log_constant = log_inv_logit(-location / scale) + log_df;
  real log_scale = fmax(max(log_c), log_constant);
  if (is_inf(log_scale)) return [0, 0]';
  return [
    log_scale,
    tlogis_weighted_sum(log_c, weights, log_scale)
    - exp(log_constant - log_scale)
  ]';
}
vector tlogis_part_below_location(matrix terms_u, matrix terms_d, int n_pos,
                                  data real d, real location, real scale,
                                  vector weights) {
  int n = rows(weights);
  real log_df = tlogis_terms_diff(terms_d, terms_u, 1);
  vector[n] log_c;
  for (k in 1:n) {
    log_c[k] = -k * location / scale + primarycensored_log_diff_exp(
      k * d / scale + tlogis_terms_diff(terms_d, terms_u, 1 + n_pos + k),
      log_df
    );
  }
  real log_scale = max(log_c);
  if (is_inf(log_scale)) return [0, 0]';
  return [log_scale, tlogis_weighted_sum(log_c, weights, log_scale)]';
}
real primarycensored_tlogis_lcdf_from_terms(
  matrix terms_a, matrix terms_u, matrix terms_d, data real d, real location,
  real scale, real log_mass, array[] int plan, vector w_pos, vector w_neg
) {
  real log_phi = negative_infinity();
  if (plan[2] == 1) {
    vector[2] part = tlogis_part_before_window(
      terms_a, terms_d, d, location, scale, w_pos
    );
    if (part[2] > 0) log_phi = part[1] + log(part[2]);
  } else if (plan[2] == 2) {
    vector[2] part = tlogis_part_above_location(
      terms_a, terms_u, d, location, scale, w_pos
    );
    if (part[2] > 0) log_phi = part[1] + log(part[2]);
  }
  if (tlogis_n_neg(plan) > 0) {
    vector[2] part = tlogis_part_below_location(
      terms_u, terms_d, tlogis_n_pos(plan), d, location, scale, w_neg
    );
    if (part[2] > 0) log_phi = log_sum_exp(log_phi, part[1] + log(part[2]));
  }
  real log_f_a = terms_a[1, 1];
  // Deep enough into the lower tail every term underflows together. Both
  // are then `-inf` and log_sum_exp would differentiate to NaN.
  if (log_f_a == negative_infinity() && log_phi == negative_infinity()) {
    return negative_infinity();
  }
  // The CDF is at most 1. Rounding can put the log CDF a little above 0.
  return fmin(log_sum_exp(log_f_a, log_phi - log_mass), 0);
}
int tlogis_is_small_delay(int dist_id, data real d, data real pwindow,
                          real scale) {
  return dist_has_positive_support(dist_id) && d > 0 && d < pwindow
         && d < 1e-4 * scale;
}
real primarycensored_tlogis_small_delay_lcdf(data real d, int dist_id,
                                             array[] real params,
                                             real location, real scale,
                                             real log_mass) {
  vector[3] moments = primarycensored_tilt_moments(d, dist_id, params);
  if (moments[1] == negative_infinity()) return negative_infinity();
  real log_l1 = log_inv_logit(-location / scale)
                + log_inv_logit(location / scale) - log(scale);
  real ratio = (1 - 2 * inv_logit(-location / scale)) / scale;
  return fmin(
    moments[1] + log_l1 - log_mass
    + log1p(0.5 * ratio * exp(moments[2] - moments[1])),
    0
  );
}
real primarycensored_tlogis_lcdf(data real d, int dist_id,
                                 array[] real params, data real pwindow,
                                 real location, real scale) {
  if (dist_has_positive_support(dist_id) && d <= 0) {
    return negative_infinity();
  }
  if (!tlogis_is_valid(location, scale, pwindow)) {
    reject("The truncated logistic solution needs a finite location, ",
           "and a positive finite scale and window.");
  }
  real log_mass = tlogis_log_mass(0, pwindow, location, scale);
  array[6] int plan = tlogis_plan(location, scale, pwindow, log_mass);
  if (!tlogis_plan_applies(dist_id, params, scale, plan)) {
    reject(
      "The truncated logistic solution does not apply for location ",
      location, ", scale ", scale, " and window ", pwindow,
      ". Use the numerical path, see check_for_analytical_params()."
    );
  }
  if (tlogis_is_small_delay(dist_id, d, pwindow, scale)) {
    return primarycensored_tlogis_small_delay_lcdf(
      d | dist_id, params, location, scale, log_mass
    );
  }
  int n_pos = tlogis_n_pos(plan);
  int n_neg = tlogis_n_neg(plan);
  int has_pos = plan[2] > 0;
  int has_neg = n_neg > 0;
  vector[plan[3] + plan[4]] w_pos = tlogis_weights(plan[3], plan[4]);
  vector[plan[5] + plan[6]] w_neg = tlogis_weights(plan[5], plan[6]);
  real a = d - pwindow;
  // The split point is d for a location at most 0 and a at least pwindow
  int u_is_d = location <= 0;
  int u_is_a = location >= pwindow;
  matrix[2, 1 + n_pos + n_neg] terms_a = primarycensored_tlogis_terms(
    a, dist_id, params, scale, n_pos, n_neg, has_pos, has_neg && u_is_a
  );
  matrix[2, 1 + n_pos + n_neg] terms_d = primarycensored_tlogis_terms(
    d, dist_id, params, scale, n_pos, n_neg, has_pos && u_is_d, has_neg
  );
  if (u_is_d) {
    return primarycensored_tlogis_lcdf_from_terms(
      terms_a, terms_d, terms_d, d, location, scale, log_mass, plan, w_pos,
      w_neg
    );
  } else if (u_is_a) {
    return primarycensored_tlogis_lcdf_from_terms(
      terms_a, terms_a, terms_d, d, location, scale, log_mass, plan, w_pos,
      w_neg
    );
  }
  return primarycensored_tlogis_lcdf_from_terms(
    terms_a,
    primarycensored_tlogis_terms(
      d - location, dist_id, params, scale, n_pos, n_neg, has_pos, has_neg
    ),
    terms_d, d, location, scale, log_mass, plan, w_pos, w_neg
  );
}
int check_for_tlogis_vectorized(int dist_id, int primary_id,
                                data real pwindow) {
  return check_for_tlogis(dist_id, primary_id)
         && pwindow >= 1 && floor(pwindow) == pwindow;
}
vector primarycensored_tlogis_lcdf_vectorized(data int start, data int n,
                                              data int dist_id,
                                              array[] real params,
                                              data real pwindow,
                                              real location, real scale) {
  int pw = to_int(pwindow);
  int positive = dist_has_positive_support(dist_id);
  vector[n] log_cdfs;
  real log_mass = tlogis_log_mass(0, pwindow, location, scale);
  array[6] int plan = tlogis_plan(location, scale, pwindow, log_mass);
  int n_pos = tlogis_n_pos(plan);
  int n_neg = tlogis_n_neg(plan);
  int has_pos = plan[2] > 0;
  int has_neg = n_neg > 0;
  // The integer split point, -1 for a location inside the window that is
  // not an integer
  int sp = -1;
  if (location <= 0) {
    sp = 0;
  } else if (location >= pwindow) {
    sp = pw;
  } else {
    for (i in 1:(pw - 1)) {
      if (location == i) sp = i;
    }
  }
  vector[plan[3] + plan[4]] w_pos = tlogis_weights(plan[3], plan[4]);
  vector[plan[5] + plan[6]] w_neg = tlogis_weights(plan[5], plan[6]);
  // Endpoints below 0 have the same terms as 0 for delays on the
  // non-negative reals, so they share the entry for 0
  int first = positive ? max(start - pw, 0) : start - pw;
  // terms[t - first + 1] holds the terms at endpoint t
  array[n - first + 1] matrix[2, 1 + n_pos + n_neg] terms;
  for (t in first:n) {
    terms[t - first + 1] = primarycensored_tlogis_terms(
      t, dist_id, params, scale, n_pos, n_neg, has_pos, has_neg
    );
  }
  for (d in start:n) {
    if (tlogis_is_small_delay(dist_id, d, pwindow, scale)) {
      log_cdfs[d] = primarycensored_tlogis_small_delay_lcdf(
        d | dist_id, params, location, scale, log_mass
      );
    } else {
      int a_index = (positive ? max(d - pw, 0) : d - pw) - first + 1;
      matrix[2, 1 + n_pos + n_neg] terms_u;
      if (sp >= 0) {
        terms_u = terms[(positive ? max(d - sp, 0) : d - sp) - first + 1];
      } else {
        terms_u = primarycensored_tlogis_terms(
          d - location, dist_id, params, scale, n_pos, n_neg, has_pos,
          has_neg
        );
      }
      log_cdfs[d] = primarycensored_tlogis_lcdf_from_terms(
        terms[a_index], terms_u, terms[d - first + 1], d, location, scale,
        log_mass, plan, w_pos, w_neg
      );
    }
  }
  return log_cdfs;
}
real primarycensored_log_cdf_diff(real log_cdf_upper, real log_cdf_lower) {
  if (log_cdf_upper <= log_cdf_lower) {
    return negative_infinity();
  }
  return log_diff_exp(log_cdf_upper, log_cdf_lower);
}
real primarycensored_log_normalizer(real log_cdf_D, real log_cdf_L, real L) {
  if (!is_inf(L)) {
    return log_diff_exp(log_cdf_D, log_cdf_L);
  } else {
    return log_cdf_D;
  }
}
real primarycensored_numeric_cdf(data real d, data int dist_id,
                                 array[] real params, data real pwindow,
                                 data int primary_id,
                                 array[] real primary_params) {
  if (primary_id == 4) {
    return primarycensored_gumbel_numeric_cdf(
      d | dist_id, params, pwindow, primary_params[1], primary_params[2]
    );
  }
  real lower_bound = dist_has_positive_support(dist_id)
                     ? fmax(d - pwindow, 0) : d - pwindow;
  int n_params = num_elements(params);
  int n_primary_params = num_elements(primary_params);
  array[n_params + n_primary_params] real theta = append_array(
    params, primary_params
  );
  array[4] int ids = {dist_id, primary_id, n_params, n_primary_params};

  vector[1] y = rep_vector(0.0, 1);
  if (primary_id != 3) {
    return ode_rk45(
      primarycensored_ode, y, lower_bound, {d}, theta, {d, pwindow}, ids
    )[1, 1];
  }
  // Solve in parts around a narrow truncated logistic density, with tighter
  // tolerances, so that the solver does not step over it
  vector[12] stops = append_row(
    tlogis_spike_times(d, pwindow, primary_params[1], primary_params[2]), d
  );
  real start = lower_bound;
  for (i in 1:12) {
    if (i < 12 && (stops[i] <= start || stops[i] >= d)) continue;
    y = ode_rk45_tol(
      primarycensored_ode, y, start, {stops[i]}, 1e-9, 1e-10, 1000000,
      theta, {d, pwindow}, ids
    )[1];
    start = stops[i];
  }
  return y[1];
}
real primarycensored_apply_truncation(real log_cdf, real log_cdf_L,
                                      real log_normalizer, real L) {
  if (!is_inf(L)) {
    return log_diff_exp(log_cdf, log_cdf_L) - log_normalizer;
  } else {
    return log_cdf - log_normalizer;
  }
}
vector primarycensored_truncation_bounds(
  data real L, data real D,
  data int dist_id, array[] real params, data real pwindow,
  data int primary_id, array[] real primary_params
) {
  vector[2] result;
  // Internal lower bound for the un-truncated distribution: 0 lets the
  // `d <= L` early-exit in primarycensored_lcdf return -inf for delays below
  // the natural support of positive-support distributions; -inf disables that
  // short-circuit so distributions with support on the reals are integrated.
  // Expression is inlined (rather than bound to a local) so Stan's data-flow
  // checker recognises it as data-only.

  // Get CDF at lower truncation point L
  if (is_inf(L)) {
    result[1] = negative_infinity();
  } else {
    result[1] = primarycensored_lcdf(
      L | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }

  // Get CDF at upper truncation point D
  if (is_inf(D)) {
    result[2] = 0;
  } else {
    result[2] = primarycensored_lcdf(
      D | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }

  return result;
}
real primarycensored_cdf(data real d, data int dist_id, array[] real params,
                               data real pwindow, data real L, data real D,
                               data int primary_id,
                               array[] real primary_params) {
  real result;
  if (d <= L) {
    return 0;
  }

  if (d >= D) {
    return 1;
  }

  // Check if an analytical solution exists and applies for these parameters
  if (check_for_analytical_params(dist_id, params, primary_id,
                                  primary_params, pwindow)) {
    // Use analytical solution
    result = primarycensored_analytical_cdf(
      d | dist_id, params, pwindow, L, D, primary_id, primary_params
    );
  } else {
    // Use numerical integration for other cases. For positive-support
    // delays the integral is 0 for d <= 0.
    if (dist_has_positive_support(dist_id) && d <= 0) {
      return 0;
    }
    result = primarycensored_numeric_cdf(
      d | dist_id, params, pwindow, primary_id, primary_params
    );

    // Apply truncation normalization on log scale for numerical stability.
    // Skip when F(L) = 0 makes it a no-op (positive support, L <= 0).
    if (!is_inf(D) || L > 0 ||
        (!is_inf(L) && !dist_has_positive_support(dist_id))) {
      real log_result = log(result);
      vector[2] bounds = primarycensored_truncation_bounds(
        L, D, dist_id, params, pwindow, primary_id, primary_params
      );
      real log_cdf_L = bounds[1];
      real log_cdf_D = bounds[2];

      real log_normalizer = primarycensored_log_normalizer(log_cdf_D, log_cdf_L, L);
      log_result = primarycensored_apply_truncation(
        log_result, log_cdf_L, log_normalizer, L
      );
      result = exp(log_result);
    }
  }

  return result;
}
real primarycensored_lcdf(data real d, data int dist_id, array[] real params,
                                data real pwindow, data real L, data real D,
                                data int primary_id,
                                array[] real primary_params) {
  real result;

  if (d <= L) {
    return negative_infinity();
  }

  if (d >= D) {
    return 0;
  }

  // Check if an analytical solution exists. The internal lower bound is 0 for
  // positive-support delays (lets the d <= L early-exit return -inf for d <= 0)
  // and -inf for distributions with support on the reals.
  if (check_for_analytical_params(dist_id, params, primary_id,
                                  primary_params, pwindow)) {
    result = primarycensored_analytical_lcdf(
      d | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  } else {
    // Use numerical integration
    if (primary_id == 4) {
      // The truncated Gumbel integral is on the log scale, so a CDF below
      // 1e-300 is not lost
      result = primarycensored_gumbel_numeric_lcdf(
        d | dist_id, params, pwindow, primary_params[1], primary_params[2]
      );
    } else {
      result = log(primarycensored_cdf(
        d | dist_id, params, pwindow,
        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
        positive_infinity(), primary_id, primary_params
      ));
    }
  }

  // Handle truncation normalization. Skip when F(L) = 0 makes it a no-op
  // (positive support, L <= 0) to avoid the cancelling log_diff_exp.
  if (!is_inf(D) || L > 0 ||
      (!is_inf(L) && !dist_has_positive_support(dist_id))) {
    vector[2] bounds = primarycensored_truncation_bounds(
      L, D, dist_id, params, pwindow, primary_id, primary_params
    );
    real log_cdf_L = bounds[1];
    real log_cdf_D = bounds[2];

    real log_normalizer = primarycensored_log_normalizer(log_cdf_D, log_cdf_L, L);
    result = primarycensored_apply_truncation(result, log_cdf_L, log_normalizer, L);
  }

  return result;
}
vector primarycensored_lcdf_vectorized(data int start, data int n,
                                       data int dist_id, array[] real params,
                                       data real pwindow, data int primary_id,
                                       array[] real primary_params) {
  if (check_for_analytical_vectorized(dist_id, primary_id, pwindow) &&
      check_for_analytical_params(dist_id, params, primary_id,
                                  primary_params, pwindow)) {
    return primarycensored_analytical_lcdf_vectorized(
      start, n, dist_id, params, pwindow, primary_id, primary_params
    );
  }
  if (check_for_tlogis_vectorized(dist_id, primary_id, pwindow)
      && check_for_analytical_params(dist_id, params, primary_id,
                                     primary_params, pwindow)) {
    return primarycensored_tlogis_lcdf_vectorized(
      start, n, dist_id, params, pwindow, primary_params[1],
      primary_params[2]
    );
  }
  vector[n] log_cdfs;
  // The internal lower bound below is 0 for positive-support delays and -inf
  // otherwise; it is inlined rather than bound to a local so Stan's type
  // checker treats it as data-only.
  for (d in start:n) {
    log_cdfs[d] = primarycensored_lcdf(
      d | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }
  return log_cdfs;
}
vector primarycensored_sone_lpmf_vectorized(
  data int max_delay, data real L, data real D, data int dist_id,
  array[] real params, data real pwindow,
  data int primary_id, array[] real primary_params
) {

  int upper_interval = max_delay + 1;
  vector[upper_interval] log_pmfs;
  vector[upper_interval] log_cdfs;
  real log_normalizer;

  // Check if D is at least max_delay + 1
  if (D < upper_interval) {
    reject("D must be at least max_delay + 1");
  }

  // Compute log CDFs (without truncation normalization).
  // Start from max(1, floor(L)) to avoid computing unused CDFs when L > 0;
  // for L <= 0 (including -inf) start at 1 since F(d) = 0 for d <= 0.
  int start_idx = (!is_inf(L) && L > 0) ? max(1, to_int(floor(L))) : 1;
  log_cdfs = primarycensored_lcdf_vectorized(
    start_idx, upper_interval, dist_id, params, pwindow, primary_id,
    primary_params
  );

  // Get CDF at lower truncation point L
  real log_cdf_L;
  if (is_inf(L)) {
    // No left truncation (L = -inf sentinel)
    log_cdf_L = negative_infinity();
  } else if (L >= 1 && L <= upper_interval && floor(L) == L) {
    // L is a positive integer within computed range, reuse cached value
    log_cdf_L = log_cdfs[to_int(L)];
  } else {
    // L is outside computed range or non-integer, compute directly
    log_cdf_L = primarycensored_lcdf(
      L | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }

  // Compute log normalizer: log(F(D) - F(L))
  real log_cdf_D;
  if (D > upper_interval) {
    if (is_inf(D)) {
      log_cdf_D = 0; // log(1) = 0 for infinite D
    } else {
      log_cdf_D = primarycensored_lcdf(
        D | dist_id, params, pwindow,
        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
        positive_infinity(), primary_id, primary_params
      );
    }
  } else {
    log_cdf_D = log_cdfs[upper_interval];
  }

  log_normalizer = primarycensored_log_normalizer(log_cdf_D, log_cdf_L, L);

  // Compute log PMFs: log((F(d) - F(d-1)) / (F(D) - F(L)))
  for (d in 1:upper_interval) {
    if (d <= L) {
      // Delay interval [d-1, d) is entirely at or below L
      log_pmfs[d] = negative_infinity();
    } else if (d - 1 < L) {
      // L falls within interval [d-1, d), so compute mass in [L, d)
      log_pmfs[d] = primarycensored_log_cdf_diff(log_cdfs[d], log_cdf_L)
                    - log_normalizer;
    } else if (d == 1 && dist_has_positive_support(dist_id)) {
      // First interval [0, 1) with L <= 0 and positive-support delay:
      // F(0) = 0, so PMF = F(1) / normalizer
      log_pmfs[d] = log_cdfs[d] - log_normalizer;
    } else if (d == 1) {
      // First interval [0, 1) with L <= 0 and real-support delay: F(0) is
      // non-zero in general, so compute it explicitly.
      real log_cdf_0 = primarycensored_lcdf(
        0.0 | dist_id, params, pwindow,
        negative_infinity(), positive_infinity(),
        primary_id, primary_params
      );
      log_pmfs[d] = primarycensored_log_cdf_diff(log_cdfs[d], log_cdf_0)
                    - log_normalizer;
    } else {
      // Standard case: PMF = (F(d) - F(d-1)) / normalizer
      log_pmfs[d] = primarycensored_log_cdf_diff(log_cdfs[d], log_cdfs[d-1])
                    - log_normalizer;
    }
  }

  return log_pmfs;
}
vector primarycensored_sone_pmf_vectorized(
  data int max_delay, data real L, data real D, data int dist_id,
  array[] real params, data real pwindow,
  data int primary_id,
  array[] real primary_params
) {
  return exp(
    primarycensored_sone_lpmf_vectorized(
      max_delay, L, D, dist_id, params, pwindow, primary_id, primary_params
    )
  );
}
real tgumbel_log_delta_window(real xmin, real xmax, real mu, real beta) {
  return -(xmax - mu) / beta + log_diff_exp((xmax - xmin) / beta, 0);
}
real tgumbel_log1m_exp_neg_exp(real x) {
  if (x < -37) {
    return x;
  }
  if (x > 700) {
    return 0;
  }
  return log1m_exp(-exp(x));
}
real tgumbel_lcdf(real x, real xmin, real xmax, real mu, real beta) {
  if (x <= xmin) {
    return negative_infinity();
  }
  if (x >= xmax) {
    return 0;
  }
  real log_delta_window = tgumbel_log_delta_window(xmin, xmax, mu, beta);
  real log_delta_lower = -(x - mu) / beta
                         + log_diff_exp((x - xmin) / beta, 0);
  real log_delta_upper = -(xmax - mu) / beta
                         + log_diff_exp((xmax - x) / beta, 0);
  real log_norm = tgumbel_log1m_exp_neg_exp(log_delta_window);
  return tgumbel_log1m_exp_neg_exp(log_delta_lower) - exp(log_delta_upper)
         - log_norm;
}
real tgumbel_log_norm(real xmin, real xmax, real mu, real beta) {
  return tgumbel_log1m_exp_neg_exp(
    tgumbel_log_delta_window(xmin, xmax, mu, beta)
  );
}
real tgumbel_lpdf(real x, real xmin, real xmax, real mu, real beta) {
  if (x < xmin || x > xmax) {
    return negative_infinity();
  }
  real log_s = -(x - mu) / beta;
  real exponent = 0;
  if (x < xmax) {
    exponent = exp(-(xmax - mu) / beta + log_diff_exp((xmax - x) / beta, 0));
  }
  return -log(beta) + log_s - exponent - tgumbel_log_norm(xmin, xmax, mu, beta);
}
real tlogis_log_mass(real lo, real hi, real location, real scale) {
  if (lo >= location) {
    return primarycensored_log_diff_exp(
      log_inv_logit(-(lo - location) / scale),
      log_inv_logit(-(hi - location) / scale)
    );
  }
  return primarycensored_log_diff_exp(
    log_inv_logit((hi - location) / scale),
    log_inv_logit((lo - location) / scale)
  );
}
real tlogis_lcdf(real x, real xmin, real xmax, real location, real scale) {
  if (x <= xmin) {
    return negative_infinity();
  }
  if (x >= xmax) {
    return 0;
  }
  return tlogis_log_mass(xmin, x, location, scale)
         - tlogis_log_mass(xmin, xmax, location, scale);
}
real tlogis_lpdf(real x, real xmin, real xmax, real location, real scale) {
  if (x < xmin || x > xmax) {
    return negative_infinity();
  }
  return logistic_lpdf(x | location, scale)
         - tlogis_log_mass(xmin, xmax, location, scale);
}
vector tlogis_spike_times(data real d, data real pwindow, real location,
                          real scale) {
  vector[11] multiples = [30, 12, 6, 3, 1.5, 0, -1.5, -3, -6, -12, -30]';
  return d - (fmin(fmax(location, 0), pwindow) + scale * multiples);
}
  /**
  * Observation time that stands for none
  * @ingroup epidisttree
  */
int epidisttree_inf_time() {
  return 1000000000;
}
/**
  * Value of a missing recorded date
  * @ingroup epidisttree
  */
int epidisttree_missing_date() {
  return -100000;
}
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
  * - The observation model (true dates on a tree of delays, a recorded date
  *   that is correct or uniformly wrong, missing dates) is that of
  *   chronofix by Ed Knock and Rebecca Nash (MIT licence,
  *   https://github.com/epic-ic/chronofix). chronofix samples the true
  *   dates and error indicators by MCMC. Here they are summed out instead,
  *   and right censoring and truncation by the observation time are new.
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
  * Distribution function of a delay at a lag
  *
  * With `day_level` the delay is primary event censored over the parent's
  * day, so the lag is from the start of the parent's day. Otherwise the
  * parent is at an exact time and it is the delay's own distribution
  * function. Both are 0 at lags of 0 or less.
  *
  * @param x Lag in days.
  * @param dist_id,params,primary_id,primary_params As in
  *   epidisttree_delay_pmf().
  * @param day_level Whether the parent's time within its day is integrated
  *   out by the primary event distribution.
  * @return The probability the delay is at most `x`.
  * @ingroup epidisttree
  */
real epidisttree_delay_cum(data real x, data int dist_id,
                          array[] real params, data int primary_id,
                          array[] real primary_params, data int day_level) {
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
  // The lags are built from data in place, as an argument that is a local
  // variable counts as depending on the parameters.
  for (l in 1:D) {
    for (j in 1:cols) {
      if (to_nodes) {
        // The weight of a child's node is its Gauss-Legendre weight over
        // the width of the interval.
        out[l, j] = 4 * (
          epidisttree_delay_cum(
            l - 1 + u[j] + glw[j] / 8 - (day_level ? 0 : from), dist_id,
            params, primary_id, primary_params, day_level
          ) - epidisttree_delay_cum(
            l - 1 + u[j] - glw[j] / 8 - (day_level ? 0 : from), dist_id,
            params, primary_id, primary_params, day_level
          )
        );
      }
    }
  }
  if (!to_nodes) {
    // Consecutive lags share an end of their interval, so each distribution
    // function is evaluated once.
    real prev = epidisttree_delay_cum(
      -(day_level ? 0 : from), dist_id, params, primary_id, primary_params,
      day_level
    );
    for (l in 1:D) {
      real cur = epidisttree_delay_cum(
        l - (day_level ? 0 : from), dist_id, params, primary_id,
        primary_params, day_level
      );
      out[l, 1] = cur - prev;
      prev = cur;
    }
  }
  return out / sum(out);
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
  * @param ks The pmf smoothed by the leaf's local errors
  *   (epidisttree_smooth()), used when `max_shift` is above 0.
  * @param max_shift Largest shift of a local error, 0 without local errors.
  * @param tcens Censoring time of an unrecorded leaf, at most `tlim`.
  * @return Log message for each parent grid day.
  * @ingroup epidisttree
  */
vector epidisttree_leaf_msg(int n, int lo, int date, int last, int obs,
                           int pending, vector pmf, vector cdf, int D, int tlim,
                           real perror, real pmiss, real log_kept, real log_err,
                           vector ks, int max_shift, int tcens) {
  // Days whose children may fall after the observation time.
  int near_t = max(1, tlim - D + 3 - lo);
  if (!obs) {
    // The recording of an unrecorded event is censored at `tcens`. The
    // entry event must still have happened by `tlim`.
    int near_u = max(1, tcens - D + 3 - lo);
    vector[n] msg = rep_vector(log(pmiss), n);
    for (j in near_u:n) {
      real fc = epidisttree_dcdf(cdf, tcens - lo - j + 1, D);
      real fo = pending ? 1 : epidisttree_dcdf(cdf, tlim - lo - j + 1, D);
      msg[j] = epidisttree_log(pmiss * fc + (fo - fc));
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
  if (max_shift > 0) {
    // Entry `x + 1` of `ks` is for a parent `x - max_shift` days before `date`.
    msg = epidisttree_add_near(msg, lo, date - D + 1 - max_shift, reverse(ks));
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
  * Log message from a recorded leaf known to a range of days, with kernel
  * errors
  *
  * epidisttree_leaf_msg() with the message of a kernel error at the mean
  * over the range's days, as in epidisttree_add_kernel_range().
  *
  * @param n,lo,pending,pmf,cdf,D,tlim,perror,pmiss,log_kept,log_err,tcens As in
  *   epidisttree_leaf_msg().
  * @param first,last First and last day of the range.
  * @param max_shift,kwt,kth,tref,tend As in epidisttree_kernel_ev(), with
  *   `max_shift` the largest shift.
  * @return Log message for each parent grid day.
  * @ingroup epidisttree
  */
vector epidisttree_leaf_msg_range(int n, int lo, int first, int last,
                                 int pending, vector pmf, vector cdf, int D,
                                 int tlim, real perror, real pmiss,
                                 real log_kept, real log_err, int max_shift,
                                 matrix kwt, vector kth, int tref, int tend,
                                 int tcens) {
  vector[n] msg = epidisttree_leaf_msg(
    n, lo, first, last, 1, pending, pmf, cdf, D, tlim, perror, pmiss, log_kept,
    log_err, pmf, 0, tcens
  );
  real cw = exp(log_kept) * perror / (last - first + 1);
  for (y in first:last) {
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
  int E = size(parent);
  array[E] vector[L] h;
  vector[E] after = pending;
  for (e in 1:E) {
    h[e] = rep_vector(b[e], L);
  }
  for (i in 1:E) {
    int e = order[E - i + 1];
    if (e == 0 || parent[e] == 0) {
      continue;
    }
    vector[D] pk = pmf[pdelay[e]];
    vector[D] ck = cumulative_sum(pk);
    vector[L] msg = epidisttree_convolve_fwd(h[e], pk, L);
    for (x in 0:(L - 1)) {
      msg[x + 1] += after[e] * (1 - ck[min(x, D - 1) + 1]);
    }
    h[parent[e]] = h[parent[e]] .* msg;
    after[parent[e]] *= after[e];
  }
  return h[order[1]];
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
  // Nothing is possible, so no day of the parent is either.
  if (is_inf(m)) {
    return rep_vector(negative_infinity(), n);
  }
  vector[n] conv = epidisttree_convolve(exp(bel - m), pmf);
  if (!sub_obs) {
    for (j in 1:n) {
      conv[j] += exp(-m) * (1 - epidisttree_dcdf(cdf, n - j, D));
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
  int E = size(dates);
  array[E] int obs = epidisttree_recorded(dates, active[g]);
  int max_shift = epidisttree_error_max_shift(perror, pu, kwt, win);
  int r = order[g, 1];
  // No root window cuts the grid, and roots run to the observation time.
  // A row censored before its observation time sums every root, as the
  // roots off the grid see the censoring time.
  array[3] int bounds = epidisttree_msgs_grid(
    dates, uppers, obs, r, reach[g] + depth[g], tobs, tref, win, tcens,
    max_shift
  );
  if (bounds[2] < bounds[1]) {
    return rep_vector(0, 0);
  }
  int lo = bounds[1];
  int n = bounds[3] - lo + 1;
  // An event that has happened by tobs gets no mass beyond the grid.
  array[2, E] int sub = epidisttree_subtrees(obs, parent[g], order[g], entry);
  // A uniform wrong date falls anywhere in the root window.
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
  for (e in 1:E) {
    incoming[e] = rep_vector(0, n);
  }
  for (i in 1:E) {
    int e = order[g, E - i + 1];
    if (e == 0 || parent[g, e] == 0) {
      continue;
    }
    int k = pdelay[g, e];
    int ke = obs[e] ? max_shift : 0;
    // A recorded event's wrong record comes from an event by this day.
    int tw = obs[e] ? epidisttree_wrong_limit(e, r, entry, tobs, tcens) : tobs;
    vector[2 * ke + 1] kap;
    if (ke > 0) {
      kap = epidisttree_kernel_ev(
        dates[e], exp(log_kept[e]) * perror[e], kwt[1:ke], kth, tref,
        tend_e[e], tw
      );
    }
    if (sub[1, e]) {
      vector[n] ev = epidisttree_evidence(
        n, lo, dates[e], uppers[e], obs[e], log_kept[e], log_err[e],
        log_ok[e], log_miss[e]
      );
      if (!obs[e]) {
        ev = epidisttree_censor_ev(ev, lo, tcens);
      } else if (tw < tobs) {
        ev = epidisttree_limit_ev(
          ev, lo, dates[e], uppers[e], tw, log_kept[e] + log1m(perror[e])
        );
      }
      if (ke > 0) {
        ev = epidisttree_add_kernel_range(
          ev, lo, dates[e], uppers[e], ke, exp(log_kept[e]) * perror[e], kwt,
          kth, tref, tend_e[e], tw
        );
      }
      incoming[parent[g, e]] += epidisttree_inner_msg(
        incoming[e] + ev, pmf[k], cdf[k], D, sub[2, e]
      );
    } else {
      incoming[parent[g, e]] += ke > 0 && uppers[e] > dates[e]
        ? epidisttree_leaf_msg_range(
          n, lo, dates[e], uppers[e], e != entry, pmf[k], cdf[k], D, tw,
          perror[e], pmiss[e], log_kept[e], log_err[e], ke, kwt, kth, tref,
          tend_e[e], tcens
        ) : epidisttree_leaf_msg(
        n, lo, dates[e], uppers[e], obs[e], e != entry, pmf[k], cdf[k], D,
        tw, perror[e], pmiss[e], log_kept[e], log_err[e],
        ke > 0 ? epidisttree_smooth(kap, pmf[k]) : pmf[k], ke, tcens
      );
    }
  }
  return incoming[r][1:(bounds[2] - lo + 1)];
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
  int Q = cols(kern[1, 1]);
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
    vector[2 * ke + 1] kap;
    if (ke > 0) {
      kap = epidisttree_kernel_ev(
        dates[e], exp(log_kept[e]) * perror[e], kwt[1:ke], kth, tref,
        tend_e[e], tw
      );
    }
    vector[n] ev = epidisttree_evidence(
      n, lo, dates[e], uppers[e], obs[e], log_kept[e], log_err[e], log_ok[e],
      log_miss[e]
    );
    if (!obs[e]) {
      ev = epidisttree_censor_ev(ev, lo, tcens);
    } else if (tw < tobs) {
      ev = epidisttree_limit_ev(
        ev, lo, dates[e], uppers[e], tw, log_kept[e] + log1m(perror[e])
      );
    }
    if (ke > 0) {
      ev = epidisttree_add_kernel_range(
        ev, lo, dates[e], uppers[e], ke, exp(log_kept[e]) * perror[e], kwt,
        kth, tref, tend_e[e], tw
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
          at_node[p, i2] += ke > 0 && uppers[e] > dates[e]
            ? epidisttree_leaf_msg_range(
              n, lo, dates[e], uppers[e], e != entry, pm_i, cd_i, D, tw,
              perror[e], pmiss[e], log_kept[e], log_err[e], ke, kwt, kth,
              tref, tend_e[e], tcens
            ) : epidisttree_leaf_msg(
            n, lo, dates[e], uppers[e], obs[e], e != entry, pm_i, cd_i, D,
            tw, perror[e], pmiss[e], log_kept[e], log_err[e],
            ke > 0 ? epidisttree_smooth(kap, pm_i) : pm_i, ke, tcens
          );
        }
      }
    } else if (sub[1, e]) {
      incoming[p] += epidisttree_inner_msg(
        incoming[e] + ev, pmf[k], cdf[k], D, sub[2, e]
      );
    } else {
      incoming[p] += ke > 0 && uppers[e] > dates[e]
        ? epidisttree_leaf_msg_range(
          n, lo, dates[e], uppers[e], e != entry, pmf[k], cdf[k], D, tw,
          perror[e], pmiss[e], log_kept[e], log_err[e], ke, kwt, kth, tref,
          tend_e[e], tcens
        ) : epidisttree_leaf_msg(
        n, lo, dates[e], uppers[e], obs[e], e != entry, pmf[k], cdf[k], D,
        tw, perror[e], pmiss[e], log_kept[e], log_err[e],
        ke > 0 ? epidisttree_smooth(kap, pmf[k]) : pmf[k], ke, tcens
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
  * @param wroot The weights of the root's nodes.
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
  array[E] int sc = epidisttree_within_day(obs, active[g], parent[g], order[g]);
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
        vector[D] ck = cumulative_sum(kk * rep_vector(1, Q));
        for (x in 0:(L - 1)) {
          msg[x + 1] += after[e] * (1 - ck[min(x, D - 1) + 1]);
        }
        if (sc[p]) {
          hn[p, i2] = hn[p, i2] .* msg;
        } else {
          h[p] = h[p] .* msg;
        }
      }
    } else if (sc[p]) {
      for (i2 in 1:Q) {
        vector[D] pk = kern[k, 1 + i2][:, 1];
        vector[D] ck = cumulative_sum(pk);
        vector[L] msg = epidisttree_convolve_fwd(h[e], pk, L);
        for (x in 0:(L - 1)) {
          msg[x + 1] += after[e] * (1 - ck[min(x, D - 1) + 1]);
        }
        hn[p, i2] = hn[p, i2] .* msg;
      }
    } else {
      vector[D] pk = pmf[k];
      vector[D] ck = cumulative_sum(pk);
      vector[L] msg = epidisttree_convolve_fwd(h[e], pk, L);
      for (x in 0:(L - 1)) {
        msg[x + 1] += after[e] * (1 - ck[min(x, D - 1) + 1]);
      }
      h[p] = h[p] .* msg;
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
  * epidisttree_within_day().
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
  array[E] int sc = epidisttree_within_day(obs, active[g], parent[g], order[g]);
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
    vector[n] ev_r = epidisttree_evidence(
      n, lo, dates[r], uppers[r], obs[r], log_kept, log_err[r], log_ok,
      log(pmiss[r])
    );
    int tw_r = epidisttree_wrong_limit(r, r, entry, tobs, tcens);
    if (!obs[r]) {
      ev_r = epidisttree_censor_ev(ev_r, lo, tcens);
    } else if (tw_r < tobs) {
      ev_r = epidisttree_limit_ev(
        ev_r, lo, dates[r], uppers[r], tw_r, log_kept + log1m(perror[r])
      );
    }
    if (obs[r] && max_shift > 0) {
      ev_r = epidisttree_add_kernel_range(
        ev_r, lo, dates[r], uppers[r], max_shift, exp(log_kept) * perror[r],
        kwt, kth, tref, tref + ew[r] - 1, tw_r
      );
    }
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
  // inline so a constant or zero term adds no autodiff node. This is on the
  // hot path of every row, and the shared functions made the Ebola gradient
  // about 2% slower.
  int y = tlim - u;
  real b = cf[2, cfcol[ri, x]];
  real c = cf[3, cfcol[ri, x]];
  real out;
  if (y >= D - 1) {
    out = b;
  } else if (y < 0) {
    out = c;
  } else {
    out = b * cdf[y + 1] + c * (1 - cdf[y + 1]);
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
             + cf[3, cfcol[ri, h]] * c_x * (1 - f_h);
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
  * @return Entry `u + 1` for `u` from 0 to `2 D - 3`. From `D - 1` days for
  *   a leaf, and from `2 D - 2` days otherwise, the terms are constant: `B`
  *   of the child, times `B` of its leaf if it has one.
  * @ingroup epidisttree
  */
vector epidisttree_root_child_free(int e, int x, int g, array[,] int pair,
                                  array[,] int pdelay, array[,] int cfcol,
                                  int ri, matrix cf, array[] vector cdf,
                                  array[] vector cconv, int D) {
  int L = 2 * D - 1;
  int k = pdelay[g, e];
  real b_e = cf[2, cfcol[ri, e]];
  real c_e = cf[3, cfcol[ri, e]];
  if (x == 0) {
    vector[L - 1] out = rep_vector(b_e, L - 1);
    if (D > 1) {
      out[1:(D - 1)] = c_e + (b_e - c_e) * cdf[k][1:(D - 1)];
    }
    return out;
  }
  int p = pair[g, e];
  real b_x = cf[2, cfcol[ri, x]];
  real c_x = cf[3, cfcol[ri, x]];
  vector[L - 1] f_e = rep_vector(1, L - 1);
  if (D > 1) {
    f_e[1:(D - 1)] = cdf[k][1:(D - 1)];
  }
  vector[L - 1] f_ex = cconv[p][1:(L - 1)];
  return c_e * c_x + (b_e - c_e) * c_x * f_e + b_e * (b_x - c_x) * f_ex;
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
        m0 = c;
        mv = (b - c) * epidisttree_rev_seg(cdf[k], tlim - a, n, 0, 1, D - 1);
        has_mv = 1;
      }
      if (at_record_e) {
        vector[n] t = cf[1, cfcol[ri, e]]
                      * epidisttree_rev_seg(pmf[k], dates[e] - a, n, 0, 0, D);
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
             + c_e * c_x * (1 - f_e);
        has_mv = 1;
      }
      if (at_record_x) {
        vector[n] t = b_e * cf[1, cfcol[ri, x]]
                      * epidisttree_rev_seg(conv[p], dates[x] - a, n, 0, 0, L);
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
      if (at_record_e) {
        vector[n] t = cf[1, cfcol[ri, e]] * epidisttree_m_at_record(
          e, g, below, pdelay, dates, uppers, cfcol, ri, cf, pmf, cdf, D, tlim,
          ks, max_shift
        ) * epidisttree_rev_seg(pmf[k], dates[e] - a, n, 0, 0, D);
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
  if (b <= 2 * K) {
    return Dk[(b - 1) % K + 1];
  }
  int p = (b - 2 * K - 1) % size(pairs) + 1;
  return Dk[pairs[p, 1]] + Dk[pairs[p, 2]] - 1;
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
    array[2] int span = epidisttree_below_root_span(
      dates, uppers, cfcol, ri, r
    );
    if (span[1] <= span[2]) {
      span = {span[1] - max_shift, span[2] + max_shift};
    }
    iv = epidisttree_msg_runs(span[1], span[2], tobs, reach[g], pending, tcut);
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
  * Probability two delays in sequence end before a time, the first by a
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
  * includes the constant terms, as `tobs - s` is never below 0. The wrong
  * record of an event other than the entry event comes from an event by
  * `tcens`, so it is in `Gc`.
  *
  * @param e,x,g,p The child of the root, the leaf below it (0 for none), the
  *   pathway and the pair of delays.
  * @param pdelay,cfcol,ri,cf,pmf,cdf,cconv As in epidisttree_root_msg().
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
                           array[] vector cconv, int dcap, int entry, int D) {
  int E = cols(cf) %/% 3;
  int L = 2 * D - 1;
  int k = pdelay[g, e];
  int ce = cfcol[ri, e];
  int rec_e = ce > E;
  // A recorded event's coefficient is a factor of its terms that
  // epidisttree_cens_msg() applies, as it depends on the row's window.
  real b_e = rec_e ? 1 : cf[2, ce];
  real c_e = cf[3, ce];
  // The CDFs from 0 to `2 D - 1` days.
  vector[L + 1] f_h = append_row(cdf[k][1:(D - 1)], rep_vector(1, L + 2 - D));
  matrix[L + 1, 2] out = rep_matrix(0, L + 1, 2);
  // The wrong record of an event is limited by `tcens`, but not an entry
  // event's, which is limited by `tobs`.
  int lim_e = e == entry;
  if (x == 0) {
    if (rec_e) {
      out[:, lim_e ? 2 : 1] = b_e * f_h;
    } else {
      out[:, 1] = (b_e - 1) * f_h;
      out[:, 2] = (1 - c_e) * f_h + c_e;
    }
    return out;
  }
  int cx = cfcol[ri, x];
  int rec_x = cx > E;
  real b_x = rec_x ? 1 : cf[2, cx];
  real c_x = cf[3, cx];
  vector[L + 1] f_hx = append_row(cconv[p][1:(L - 1)], rep_vector(1, 2));
  int lim_x = x == entry;
  vector[L + 1] q = append_row(
    epidisttree_partial_table(pmf[k], cdf[pdelay[g, x]], dcap, D), 1
  );
  if (rec_e) {
    if (rec_x) {
      // The wrong records of both, each up to its own limit.
      out[:, lim_e && lim_x ? 2 : 1]
        = b_e * b_x * (!lim_e && lim_x ? q : f_hx);
    } else {
      out[:, 1] = b_e * (b_x - 1) * f_hx;
      if (lim_e) {
        out[:, 2] = b_e * ((1 - c_x) * f_hx + c_x * f_h);
      } else {
        out[:, 1] += b_e * ((1 - c_x) * q + c_x * f_h);
      }
    }
    return out;
  }
  if (rec_x && !lim_x) {
    out[:, 1] = b_x * b_e * f_hx;
  } else if (rec_x) {
    out[:, 1] = b_x * (b_e - 1) * q;
    out[:, 2] = b_x * f_hx;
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
  m += epidisttree_rev_seg(tab[:, 1], tcens - s0, n, 0, tab[L + 1, 1], L);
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
        m_x = (cf[2, cx] - 1) * epidisttree_dcdf(cdf[kx], tcens - dates[e], D)
              + (1 - cf[3, cx]) * epidisttree_dcdf(cdf[kx], tobs - dates[e], D)
              + cf[3, cx];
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
  int K = size(used);
  int P = size(pairs);
  if (b == 0) {
    return 1;
  }
  if (b <= 2 * K) {
    return used[b <= K ? b : b - K];
  }
  int p = b <= 2 * K + P ? b - 2 * K : b - 2 * K - P;
  return used[pairs[p, 1]] && used[pairs[p, 2]];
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
  int K = size(kstep);
  int P = size(pairs);
  if (b == 0) {
    return 0;
  }
  if (b <= 2 * K) {
    return kstep[b <= K ? b : b - K];
  }
  int p = b <= 2 * K + P ? b - 2 * K : b - 2 * K - P;
  return max(kstep[pairs[p, 1]], kstep[pairs[p, 2]]);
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
  return rep_matrix(0, 0, 2);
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
real epidisttree_dpar(int j, int i, vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot) {
  if (j == 1) {
    return mu[i];
  }
  if (j == 2) {
    return sigma[i];
  }
  if (j == 3) {
    return muonsethosp[i];
  }
  if (j == 4) {
    return sigmaonsethosp[i];
  }
  if (j == 5) {
    return muhospdeath[i];
  }
  if (j == 6) {
    return sigmahospdeath[i];
  }
  if (j == 7) {
    return perror[i];
  }
  if (j == 8) {
    return pmiss[i];
  }
  if (j == 9) {
    return perroronset;
  }
  if (j == 10) {
    return perrorhosp;
  }
  if (j == 11) {
    return perrorreport;
  }
  if (j == 12) {
    return perrordeath;
  }
  if (j == 13) {
    return pmissonset;
  }
  if (j == 14) {
    return pmisshosp;
  }
  if (j == 15) {
    return pmissreport;
  }
  if (j == 16) {
    return pmissdeath;
  }
  if (j == 17) {
    return ppathhospital[i];
  }
  return lroot[i];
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
                             vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot) {
  int E = size(off);
  real p = epidisttree_dpar(j, i, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot);
  vector[E] out = rep_vector(p, E);
  for (e in 1:E) {
    if (off[e] > 0) {
      out[e] = inv_logit(
        logit(p) + epidisttree_dpar(off[e], i, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot)
      );
    }
  }
  return out;
}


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
vector epidisttree_delay_pmf_k(int k, int i, vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot, data int D,
                              array[] real primary_params) {
  if (k == 1) {
    return epidisttree_delay_pmf(D, 1, {mu[i], sigma[i]}, 1, primary_params);
  }
  if (k == 2) {
    return epidisttree_delay_pmf(D, 1, {muonsethosp[i], sigmaonsethosp[i]}, 1, primary_params);
  }
  return epidisttree_delay_pmf(D, 1, {muhospdeath[i], sigmahospdeath[i]}, 1, primary_params);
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
matrix epidisttree_delay_kernel_k(int k, int i, vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot, data int D,
                                 array[] real primary_params,
                                 data real from, data vector u,
                                 data vector glw, data int to_nodes) {
  if (k == 1) {
    return epidisttree_node_kernel(D, 1, {mu[i], sigma[i]}, 1, primary_params, from, u, glw, to_nodes);
  }
  if (k == 2) {
    return epidisttree_node_kernel(D, 1, {muonsethosp[i], sigmaonsethosp[i]}, 1, primary_params, from, u, glw, to_nodes);
  }
  return epidisttree_node_kernel(D, 1, {muhospdeath[i], sigmahospdeath[i]}, 1, primary_params, from, u, glw, to_nodes);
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
matrix epidisttree_error_params(int i, vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot,
                                data array[] int error_theta_dp,
                                data array[] int error_size_dp) {
  int NE = size(error_theta_dp);
  matrix[NE, 2] out;
  for (c in 1:NE) {
    out[c, 1] = error_theta_dp[c] > 0
                  ? epidisttree_dpar(error_theta_dp[c], i, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot)
                  : 0;
    out[c, 2] = error_size_dp[c] > 0
                  ? epidisttree_dpar(error_size_dp[c], i, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot)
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
vector epidisttree_row_mix(vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot, int start, array[,] int cmp,
                           array[,] int crow, array[] int unit,
                           array[] real w, vector lpc, vector lnc,
                           array[] int ppath_dp, int G, int u0) {
  int N = size(w);
  vector[N] tgt = rep_vector(0, N);
  for (i in 1:N) {
    int ri = start + i - 1;
    int n_u = cmp[ri, 4];
    if (n_u == 0) {
      continue;
    }
    if (!1) {
      int u = unit[cmp[ri, 3]] - u0 + 1;
      tgt[i] = w[i] * (lpc[u] - lnc[u]);
      continue;
    }
    vector[G] eta = rep_vector(0, G);
    for (h in 2:G) {
      eta[h] = epidisttree_dpar(ppath_dp[h - 1], i, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot);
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
vector tree_lpmf_impl(vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot, array[,] int dates,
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
    pe = epidisttree_event_prob(perror_dp, perror_off, r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot);
    pm = epidisttree_event_prob(pmiss_dp, pmiss_off, r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot);
    if (root_prior == 1) {
      rho = epidisttree_dpar(pgrowth_dp, r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot);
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
        r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, error_theta_dp, error_size_dp
      );
      pu = epidisttree_error_pu(ep[, 1], error_kind);
      kth = epidisttree_error_kth(ep[, 1], error_kind);
      kwt = epidisttree_error_kwt(error_kind, ep[, 2], error_reach);
    }
    cf = epidisttree_cf_kinds(pe, pu, pm, ewin[r], entry);
    // A root more than a kernel's reach after every record makes each record
    // a uniform error.
    int max_shift = pu < 1 ? error_reach : 0;
    {
      for (k in 1:K) {
        if (used[k] && spmf[s, k] != held[k]) {
          // Each delay is truncated at its own maximum.
          pmf[k][1:Dk[k]] = epidisttree_delay_pmf_k(
            k, r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, Dk[k], primary_params
          );
          cdf[k] = cumulative_sum(pmf[k]);
          held[k] = spmf[s, k];
          kstep[k] = step;
        }
      }
    }
    {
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
      {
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
      {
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
    {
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
    {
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
                  {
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
              {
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
            {
              lp = epidisttree_cens_ll(
                di, gc, tobs[i], tcens[i], tref[i], win[i], cfcol, ci, cfr,
                pmf, cdf, conv, ctab0, ctabd, slot, rho, root_prior, lwin,
                lq, wq, order, root_children, below, pair, pdelay, entry, D
              );
            }
          } else {
            int mp = cens ? 0 : mpat[ci, 1];
            if (within_day && kern_step != step) {
              {
                for (k in 1:K) {
                  if (!used[k] || spmf[s, k] == kern_held[k]) {
                    continue;
                  }
                  kern_held[k] = spmf[s, k];
                  if (kern_into[k]) {
                    kern[k, 1][1:Dk[k], :] = epidisttree_delay_kernel_k(
                      k, r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, Dk[k], primary_params, -1,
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
                        k, r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, Dk[k], primary_params,
                        epidisttree_quad_nodes()[j, 1],
                        epidisttree_quad_nodes()[:, 1],
                        epidisttree_quad_nodes()[:, 2], 0
                      );
                    if (kern_into[k]) {
                      kern[k, 1 + nq + j][1:Dk[k], :]
                        = epidisttree_delay_kernel_k(
                          k, r, mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, Dk[k], primary_params,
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
                  {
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
              {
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
    mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, start, cmp, crow, unit, w, lpc, lnc, ppath_dp, G, u0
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
vector tree_rows(array[] int y, vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot,
                     array[] int g, array[] int tobs, array[] int tcens,
                     array[] int tref, array[] int win, array[] int ewin,
                     array[] int d1, array[] int d2, array[] int d3, array[] int d4,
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
                     array[] real primary_params, matrix lq) {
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
    mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, {d1, d2, d3, d4}, g, tobs, tcens, tref, win, ewin, stratum,
    w, active, parent, pdelay, order, depth, reach, srange, spaths, spmf, D, Dk,
    NF, entry_reach[1], pairs, pair, closed, lags, tails, lagid, tailid, cfcol,
    root, term_basis, term_offset, crow, mpat, root_children, below, cmp,
    uppers, unit, {17}, start, primary_params, lq,
    2, 7, 8, {0, 0, 0, 0},
    {0, 0, 0, 0}, 0, {1}, {0},
    {0}, entry_reach[2]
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
real tree_lpmf(array[] int y, vector mu, vector sigma, vector muonsethosp, vector sigmaonsethosp, vector muhospdeath, vector sigmahospdeath, vector perror, vector pmiss, real perroronset, real perrorhosp, real perrorreport, real perrordeath, real pmissonset, real pmisshosp, real pmissreport, real pmissdeath, vector ppathhospital, vector lroot,
                     array[] int g, array[] int tobs, array[] int tcens,
                     array[] int tref, array[] int win, array[] int ewin,
                     array[] int d1, array[] int d2, array[] int d3, array[] int d4,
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
                     array[] real primary_params, matrix lq) {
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
    mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, {d1, d2, d3, d4}, g, tobs, tcens, tref, win, ewin, stratum,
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
    {17},
    start,
    primary_params,
    lq, 2, 7, 8,
    {0, 0, 0, 0}, {0, 0, 0, 0}, 0, {1},
    {0}, {0}, entry_reach[2]
  ));
}
}
data {
  int<lower=1> N;  // total number of observations
  array[N] int Y;  // response variable
  // data for custom real vectors
  array[N] real vreal1;
  // data for custom integer vectors
  array[N] int vint1;
  // data for custom integer vectors
  array[N] int vint2;
  // data for custom integer vectors
  array[N] int vint3;
  // data for custom integer vectors
  array[N] int vint4;
  // data for custom integer vectors
  array[N] int vint5;
  // data for custom integer vectors
  array[N] int vint6;
  // data for custom integer vectors
  array[N] int vint7;
  // data for custom integer vectors
  array[N] int vint8;
  // data for custom integer vectors
  array[N] int vint9;
  // data for custom integer vectors
  array[N] int vint10;
  // data for custom integer vectors
  array[N] int vint11;
  // data for custom integer vectors
  array[N] int vint12;
  // data for custom integer vectors
  array[N] int vint13;
  // data for custom integer vectors
  array[N] int vint14;
  // data for custom integer vectors
  array[N] int vint15;
  // data for custom integer vectors
  array[N] int vint16;
  // data for custom integer vectors
  array[N] int vint17;
  // data for custom integer vectors
  array[N] int vint18;
  // data for splines
  int Ks_lroot;  // number of linear effects
  matrix[N, Ks_lroot] Xs_lroot;  // design matrix for the linear effects
  int prior_only;  // should the likelihood be ignored?
  int edt_G;
  int edt_E;
  int edt_S;
  int edt_K;
  int edt_D;
  int edt_entry;
  int edt_error_reach;
  int edt_P;
  int edt_NL;
  int edt_NR;
  int edt_NB;
  int edt_NF;
  int edt_NC;
  int edt_NU;
  array[edt_G, 4, edt_E] int edt_tree;
  array[edt_G] int edt_depth;
  array[edt_G] int edt_reach;
  array[edt_K] int edt_Dk;
  array[3] int edt_entry_reach;
  array[edt_S, 3 + edt_G + edt_K] int edt_strata;
  array[edt_P, 2] int edt_pairs;
  array[edt_G, edt_E] int edt_pair;
  array[edt_G] int edt_closed;
  array[edt_NL, 2] int edt_lags;
  array[edt_NR, 2] int edt_tails;
  array[edt_NB, edt_NB] int edt_lagid;
  array[edt_NB, edt_NB + 1] int edt_tailid;
  array[edt_NC, 11 + edt_E] int edt_cix;
  array[edt_NC, 4, 5] int edt_basis;
  array[edt_NU, 7] int edt_crow;
  array[edt_G, 2, edt_E] int edt_kb;
  array[N, 4] int edt_cmp;
  array[N, edt_E] int edt_uppers;
  int edt_W;
  real edt_growth_sd_sroot_day_1;
  real edt_growth_sd_sroot_day_2;
  real edt_growth_sd_sroot_day_3;
  int edt_C;
  array[edt_C, edt_W] int edt_grid;
}
transformed data {
  array[0] real primary_params;
}
parameters {
  real Intercept;  // temporary intercept for centered predictors
  real Intercept_sigma;  // temporary intercept for centered predictors
  real Intercept_muonsethosp;  // temporary intercept for centered predictors
  real Intercept_sigmaonsethosp;  // temporary intercept for centered predictors
  real Intercept_muhospdeath;  // temporary intercept for centered predictors
  real Intercept_sigmahospdeath;  // temporary intercept for centered predictors
  real Intercept_perror;  // temporary intercept for centered predictors
  real Intercept_pmiss;  // temporary intercept for centered predictors
  real Intercept_ppathhospital;  // temporary intercept for centered predictors
  vector[Ks_lroot] bs_lroot;  // unpenalized spline coefficients
}
transformed parameters {
  real perroronset = 0;
  real perrorhosp = 0;
  real perrorreport = 0;
  real perrordeath = 0;
  real pmissonset = 0;
  real pmisshosp = 0;
  real pmissreport = 0;
  real pmissdeath = 0;
  real Intercept_lroot;  // temporary intercept for centered predictors
  // prior contributions to the log posterior
  real lprior = 0;
  real lprior_NA = 0;
  Intercept_lroot = 0;
  lprior_NA += normal_lpdf(Intercept | 1, 1);
  lprior_NA += normal_lpdf(Intercept_sigma | -0.7, 0.4);
  lprior_NA += normal_lpdf(Intercept_muonsethosp | 1, 1);
  lprior_NA += normal_lpdf(Intercept_sigmaonsethosp | -0.7, 0.4);
  lprior_NA += normal_lpdf(Intercept_muhospdeath | 1, 1);
  lprior_NA += normal_lpdf(Intercept_sigmahospdeath | -0.7, 0.4);
  lprior_NA += normal_lpdf(Intercept_perror | -3, 1);
  lprior_NA += normal_lpdf(Intercept_pmiss | -2, 1.5);
  lprior_NA += logistic_lpdf(Intercept_ppathhospital | 0, 1);
  lprior_NA += normal_lpdf(bs_lroot[1] | 0, edt_growth_sd_sroot_day_1);
  lprior_NA += normal_lpdf(bs_lroot[2] | 0, edt_growth_sd_sroot_day_2);
  lprior_NA += normal_lpdf(bs_lroot[3] | 0, edt_growth_sd_sroot_day_3);
  lprior += lprior_NA;
    matrix[edt_W, edt_C] edt_lq;
  {
    int edt_NW = edt_C * edt_W;
    array[edt_NW] int edt_rows = to_array_1d(edt_grid);
    vector[edt_NW] edt_lroot = rep_vector(0.0, edt_NW);
    edt_lroot += Intercept_lroot + Xs_lroot[edt_rows] * bs_lroot;
    for (c in 1:edt_C) {
      edt_lq[:, c] = log_softmax(
        edt_lroot[((c - 1) * edt_W + 1):(c * edt_W)]
      );
    }
  }
}
model {
  int start = 1;
  int end = N;
  // likelihood including constants
  if (!prior_only) {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] sigma = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] muonsethosp = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] sigmaonsethosp = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] muhospdeath = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] sigmahospdeath = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] perror = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] pmiss = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] ppathhospital = rep_vector(0.0, N);
    // initialize linear predictor term
    vector[N] lroot = rep_vector(0.0, N);
    mu += Intercept;
    sigma += Intercept_sigma;
    muonsethosp += Intercept_muonsethosp;
    sigmaonsethosp += Intercept_sigmaonsethosp;
    muhospdeath += Intercept_muhospdeath;
    sigmahospdeath += Intercept_sigmahospdeath;
    perror += Intercept_perror;
    pmiss += Intercept_pmiss;
    ppathhospital += Intercept_ppathhospital;
    lroot += Intercept_lroot + Xs_lroot * bs_lroot;
    sigma = exp(sigma);
    sigmaonsethosp = exp(sigmaonsethosp);
    sigmahospdeath = exp(sigmahospdeath);
    perror = inv_logit(perror);
    pmiss = inv_logit(pmiss);
    target += tree_lpmf(Y | mu, sigma, muonsethosp, sigmaonsethosp, muhospdeath, sigmahospdeath, perror, pmiss, perroronset, perrorhosp, perrorreport, perrordeath, pmissonset, pmisshosp, pmissreport, pmissdeath, ppathhospital, lroot, vint1[start:end], vint2[start:end], vint3[start:end], vint4[start:end], vint5[start:end], vint6[start:end], vint7[start:end], vint8[start:end], vint9[start:end], vint10[start:end], vint11[start:end], vreal1[start:end], edt_tree, edt_depth, edt_reach, edt_strata, edt_D, edt_Dk, edt_NF, edt_entry_reach, edt_pairs, edt_pair, edt_closed, edt_lags, edt_tails, edt_lagid, edt_tailid, edt_cix, edt_basis, edt_crow, edt_kb, edt_cmp, edt_uppers, start, primary_params, edt_lq);
  }
  // priors including constants
  target += lprior;
}
generated quantities {
  // actual population-level intercept
  real b_Intercept = Intercept;
  // actual population-level intercept
  real b_sigma_Intercept = Intercept_sigma;
  // actual population-level intercept
  real b_muonsethosp_Intercept = Intercept_muonsethosp;
  // actual population-level intercept
  real b_sigmaonsethosp_Intercept = Intercept_sigmaonsethosp;
  // actual population-level intercept
  real b_muhospdeath_Intercept = Intercept_muhospdeath;
  // actual population-level intercept
  real b_sigmahospdeath_Intercept = Intercept_sigmahospdeath;
  // actual population-level intercept
  real b_perror_Intercept = Intercept_perror;
  // actual population-level intercept
  real b_pmiss_Intercept = Intercept_pmiss;
  // actual population-level intercept
  real b_ppathhospital_Intercept = Intercept_ppathhospital;
  // actual population-level intercept
  real b_lroot_Intercept = Intercept_lroot;
}

