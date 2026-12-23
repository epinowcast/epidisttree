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
  * Log distribution function of a Weibull delay
  *
  * As Stan's `weibull_lcdf()`. In StanHeaders 2.32 the gradient of that
  * function is not a number where the probability is below about 1e-16, so
  * this can be `weibull_lcdf()` once a newer StanHeaders is the oldest
  * supported. Here the probability is `1 - exp(-exp(lz))`, which is `exp(lz)`
  * in double precision for an `lz` below -37, and 1 for an `lz` above 4.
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
