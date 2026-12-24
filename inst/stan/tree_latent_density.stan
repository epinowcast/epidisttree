/**
  * Log density of a generalised gamma delay in the Stacy form
  *
  * The density `shape * (x / scale)^(shape * k) * exp(-(x / scale)^shape) /
  * (x * Gamma(k))`, with the parameters that `primarycensored`'s
  * `gengamma_lcdf()` takes.
  *
  * @param x Lag in days, above 0.
  * @param shape,scale,k Parameters of the Stacy form.
  * @return The log density.
  * @ingroup epidisttree
  */
real epidisttree_gengamma_logdens(real x, real shape, real scale, real k) {
  real lz = log(x) - log(scale);
  return log(shape) - log(x) + shape * k * lz - exp(shape * lz) - lgamma(k);
}

/**
  * Log distribution function of a gamma with a rate of 1, from the log of `x`
  *
  * As `gamma_lcdf_logx()` in `primarycensored`, but with a finite gradient at
  * an `x` above about 708, where that of Stan's `gamma_lcdf()` is not a
  * number.
  *
  * There 1 minus the probability is at most `exp(-(x - a - a * log(x / a)))`
  * for an `x` above `a`. Below exp(-37) the probability is 1 in double
  * precision and its log is 0. Otherwise the shape is above about 480 and the
  * density is smooth, so the smaller tail is its integral by Gauss-Legendre
  * quadrature, from `x` to where the density has fallen by about exp(-37).
  * This is a standard way to compute the function for a large shape (Press
  * et al. 2007, Numerical Recipes, 3rd edition, section 6.2). With 20 nodes
  * the error is that of rounding, and the cost does not grow with the shape.
  *
  * @param log_x Log of the value.
  * @param a Shape.
  * @return The log probability of a value of at most `x`.
  * @ingroup epidisttree
  */
real epidisttree_gamma_logcdf_logx(real log_x, real a) {
  real x = exp(log_x);
  if (x <= 700) {
    return gamma_lcdf_logx(log_x, a);
  }
  if (x > a && x - a - a * (log_x - log(a)) > 37) {
    return 0;
  }
  vector[20] node = [
    0.003435700407452558, 0.0180140363610431, 0.04388278587433703,
    0.08044151408889061, 0.1268340467699246, 0.1819731596367425,
    0.2445664990245864, 0.3131469556422902, 0.3861070744291775,
    0.4617367394332513, 0.5382632605667487, 0.6138929255708225,
    0.6868530443577098, 0.7554335009754136, 0.8180268403632576,
    0.8731659532300754, 0.9195584859111094, 0.956117214125663,
    0.981985963638957, 0.9965642995925474
  ]';
  vector[20] weight = [
    0.008807003569576132, 0.02030071490019352, 0.03133602416705452,
    0.04163837078835233, 0.05096505990862024, 0.05909726598075914,
    0.06584431922458825, 0.07104805465919108, 0.07458649323630191,
    0.07637669356536299, 0.07637669356536299, 0.07458649323630187,
    0.07104805465919108, 0.06584431922458825, 0.05909726598075914,
    0.05096505990862024, 0.04163837078835238, 0.03133602416705452,
    0.02030071490019352, 0.008807003569576132
  ]';
  int above = x > a;
  // The log density falls by `slope * s + curve * s^2 / 2` at a distance `s`.
  real slope = abs(1 - (a - 1) / x);
  real curve = (a - 1) / square(x);
  real width = 74 / (slope + sqrt(square(slope) + 74 * curve));
  if (!above) {
    width = fmin(width, x);
  }
  vector[20] s = (above ? width : -width) * node;
  real tail = (a - 1) * log_x - x - lgamma(a) + log(width)
              + log(dot_product(weight, exp((a - 1) * log1p(s / x) - s)));
  return above ? log1m_exp(tail) : tail;
}

/**
  * Log distribution function of a gamma delay
  *
  * @param x Lag in days, above 0.
  * @param shape,rate Parameters of the gamma.
  * @return The log probability the delay is at most `x`.
  * @ingroup epidisttree
  */
real epidisttree_gamma_logcdf(real x, real shape, real rate) {
  return epidisttree_gamma_logcdf_logx(log(x) + log(rate), shape);
}

/**
  * Log distribution function of a generalised gamma delay in the Stacy form
  *
  * @param x,shape,scale,k As epidisttree_gengamma_logdens().
  * @return The log probability the delay is at most `x`.
  * @ingroup epidisttree
  */
real epidisttree_gengamma_logcdf(real x, real shape, real scale, real k) {
  return epidisttree_gamma_logcdf_logx(shape * (log(x) - log(scale)), k);
}

/**
  * Log distribution function of a Weibull delay
  *
  * As Stan's `weibull_lcdf()`, whose gradient is not a number in StanHeaders
  * 2.32 where the probability is below about 1e-16. Here the probability is
  * `1 - exp(-exp(lz))`, which is `exp(lz)` in double precision for an `lz`
  * below -37, and 1 for an `lz` above 4.
  *
  * @param x Lag in days, above 0.
  * @param shape,scale Parameters of the Weibull.
  * @return The log probability the delay is at most `x`.
  * @ingroup epidisttree
  */
real epidisttree_weibull_logcdf(real x, real shape, real scale) {
  real lz = shape * (log(x) - log(scale));
  if (lz > 4) {
    return 0;
  }
  return lz < -37 ? lz : log1m_exp(-exp(lz));
}

/**
  * Log of `-log(1 - P)`, from the log of the probability `P`
  *
  * The log of a Weibull's quantile, before its shape and scale. It is `lP` in
  * double precision for an `lP` below -37, where `log1m_exp()` rounds to 0.
  *
  * @param lP Log of the probability, below 0.
  * @return The log of `-log(1 - P)`.
  * @ingroup epidisttree
  */
real epidisttree_log_cumhaz(real lP) {
  return lP < -37 ? lP : log(-log1m_exp(lP));
}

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
  * Log probability that a delay is longer than a lag
  *
  * As epidisttree_delay_lcdf_k(), from the family's own upper tail, so it
  * keeps its precision where the distribution function is close to 1.
  *
  * @param x Lag in days, above 0.
  * @return The log probability the delay is above `x`.
  * @ingroup epidisttree
  */
real epidisttree_delay_lccdf_k(int k, int i, edt_dpars_decl, real x) {
edt_delay_lccdf_cases
}

/**
  * Log of the lag at the probability `P` of a delay, when it has a closed form
  *
  * Filled in by .edt_stan_lpmf() with one case per delay. A family with a
  * closed form quantile gives it, and one with an approximation gives a
  * starting point for the search in epidisttree_latent_quantile(). Any other
  * family gives 0, a lag of one day.
  *
  * @param k Delay.
  * @param i Row.
  * @param lP Log of the probability, below 0.
  * @return The log of the lag.
  * @ingroup epidisttree
  */
real epidisttree_delay_logq_k(int k, int i, edt_dpars_decl, real lP) {
edt_delay_logq_cases
}

/**
  * Whether the delay's log lag at a probability is exact
  *
  * @param k Delay.
  * @return 1 if epidisttree_delay_logq_k() is the quantile, 0 if it is a
  *   starting point.
  * @ingroup epidisttree
  */
int epidisttree_delay_logq_exact_k(int k) {
edt_delay_exact_cases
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
  * Whether two rows have the same distributional parameters
  *
  * The root curve is left out. It is read from the rows of the window, not
  * from those of individuals, so theirs can differ.
  *
  * @param i,j Rows.
  * @return 1 if every other distributional parameter is the same, 0 otherwise.
  * @ingroup epidisttree
  */
int epidisttree_same_dpars(int i, int j, edt_dpars_decl) {
  for (k in 1:edt_dpar_count) {
    if (k != edt_lroot_dp
        && epidisttree_dpar(k, i, edt_dpars_pack)
           != epidisttree_dpar(k, j, edt_dpars_pack)) {
      return 0;
    }
  }
  return 1;
}
