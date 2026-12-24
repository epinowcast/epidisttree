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
edt_quad_nodes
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
real epidisttree_dpar(int j, int i, edt_dpars_decl) {
edt_dpar_cases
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
                             edt_dpars_decl) {
  int E = size(off);
  real p = epidisttree_dpar(j, i, edt_dpars_pack);
  vector[E] out = rep_vector(p, E);
  for (e in 1:E) {
    if (off[e] > 0) {
      out[e] = inv_logit(
        logit(p) + epidisttree_dpar(off[e], i, edt_dpars_pack)
      );
    }
  }
  return out;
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
matrix epidisttree_error_params(int i, edt_dpars_decl,
                                data array[] int error_theta_dp,
                                data array[] int error_size_dp) {
  int NE = size(error_theta_dp);
  matrix[NE, 2] out;
  for (c in 1:NE) {
    out[c, 1] = error_theta_dp[c] > 0
                  ? epidisttree_dpar(error_theta_dp[c], i, edt_dpars_pack)
                  : 0;
    out[c, 2] = error_size_dp[c] > 0
                  ? epidisttree_dpar(error_size_dp[c], i, edt_dpars_pack)
                  : 0;
  }
  return out;
}

/**
  * The log probability of each pathway on one row
  *
  * From a softmax with the first pathway as reference.
  *
  * @param i Row.
  * @param ppath_dp Index of each `ppath` parameter among the distributional
  *   parameters.
  * @return The log probability of each pathway.
  * @ingroup epidisttree
  */
vector epidisttree_log_ppath(int i, edt_dpars_decl, array[] int ppath_dp) {
  int G = size(ppath_dp) + 1;
  vector[G] eta = rep_vector(0, G);
  for (h in 2:G) {
    eta[h] = epidisttree_dpar(ppath_dp[h - 1], i, edt_dpars_pack);
  }
  return log_softmax(eta);
}
