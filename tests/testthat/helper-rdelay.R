# Draw daily delays from a mean and standard deviation
#
# The delay between the dates of two events, as the model reads it. The
# parent falls in its day as [.edt_rwithin()] draws, and the delay is
# continuous. Used to check the simulator against `primarycensored`.
#
# @param n Number of draws.
# @param family Delay family.
# @param mean,sd Mean and standard deviation, used when `dpars` is `NULL`.
# @param max_delay Delays are truncated to `0` to `max_delay - 1` days.
# @param pgrowth Exponential growth rate of the parent event within its day.
# @param dpars `NULL`, or a named list of the family's parameters in the
#   names of [epidist::epidist_family_dist()], which replaces `mean` and
#   `sd`.
# @return An integer-valued numeric vector of delays in days.
# @keywords internal
.edt_rdelay <- function(n, family, mean = NA, sd = NA, max_delay = Inf,
                        pgrowth = 0, dpars = NULL) {
  parent <- .edt_rwithin(n, pgrowth)
  dpars <- dpars %||% .edt_sim_dpars(family, mean, sd)
  child <- .edt_rchild(parent, family, dpars, max_delay)
  return(floor(child) - floor(parent))
}
