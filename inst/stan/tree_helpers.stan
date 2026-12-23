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
