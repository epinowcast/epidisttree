# The default onset curve: which formulas are fitted, why, and how they are
# judged. Read by more.R and waves.R. Written before any fit of the versions
# below. A thin plate spline stays the default if one of its versions passes, a
# Gaussian process is next, and the others are for comparison.
#
# What was known before (good fits of all fits, on the lists of round 2):
# S s(root_day, k = 4) 4 of 16; P poly(root_day, 3) 14 of 16, both misses in
# November; N, natural spline, 9 of 9 so far. S fails with divergences where
# the bends are large and the slope small.
#
# Worked out without fitting:
# - The line and a bend of s(root_day, k = 4) correlate at 0.96 to 0.98 over
#   the days of the window. It is 0.43 to 0.68 for P and 0.27 to 0.32 for N.
#   It is the same with no rows of people, with `knots` on every day, with
#   m = c(2, 0) (0.97) and with t2() (0.97), which is the same smooth.
#   So m = c(2, 0) moves the line out of s() but does not remove the overlap.
# - The prior size of the bends jumps by up to 1.7 times between 295 and 303
#   people, as in issue 915. With the people's root_day spread over the window
#   and not all on day 0, the largest jump is 1.01, for any formula tried. That
#   is a change to the package and not to the formula, so it has no version.
# - root_day + s(root_day, k = 4, bs = "ts") has the line twice (correlation
#   1.00), so it is not fitted.
# - A diagonal metric cannot undo a correlation of 0.97, so it is not fitted.
# - A prior of 0.25 a day on an estimated sd was worse than normal(0, 1) on all
#   six lists of issue 822, so it is not fitted again. A fixed sd of that size
#   (V) has not been tried.
#
# Versions, all with the growth prior on any slope and otherwise no prior set
# here, unless it says so:
# Thin plate
# - V, S with the sd fixed at 0.25 / z. z is the largest growth per day of the
#   bends at an sd of 1, so growth has the scale of the prior of `pgrowth`.
#   It does not depend on the window or the number of people.
# - M, root_day + s(root_day, k = 4, m = c(2, 0)).
# - TS, s(root_day, k = 4, bs = "ts"). The slope shares the sd of the bends, so
#   the growth prior does not reach it.
# - K5, K6, K10, S with k of 5, 6 and 10.
# - A, S with adapt_delta 0.99.
# Gaussian process
# - GA, gp() alone, with the priors of G on lscale and sdgp. They give its
#   growth on a day an sd of 0.25. c = 5/2, as c = 3/4 loses most of the
#   average growth at long lscales (sd 0.02 for 0.23 on 24 days). k by the
#   same rule as G.
# - HA, gp() alone with k = 10, c = 5/4 and the priors of brms.
# - G and H, the same with a line, are fitted elsewhere.
# Other
# - CR, s(root_day, k = 4, bs = "cr"). PS, s(root_day, k = 5, bs = "ps").
#
# Rules, set now:
# - Round 1: day 70 used, seeds 201 and 202; day 70 omitted 201; list 18, 201
#   and 202; two waves 201. 4 chains of 1000 + 1000, adapt_delta 0.8 except A.
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   and there are no divergences. S and P are not fitted again.
# - Round 2 is for versions with at most one miss in round 1: the other 10 of
#   the 16 fits, with September and November. November is reported but not
#   counted, as its community pathways are not identified (issue 840).
# - A version passes if at most one of its 14 counted fits is a miss.
# - Round 3 is the latent model, for at most three versions that pass. Thin
#   plate first, then GP, then the rest, and within each the fewest gradients.
# - Medians that move by 0.3 posterior sd or more from P are reported.
# - Every fit is reported, and a miss is a miss. No formula, prior or setting
#   is changed after a fit to make it pass.
# - All fits of a round run on one node type.

#' @param W Days in the window.
#' @param sdata The Stan data of version S.
more_curves <- function(W, sdata) {
  lp <- function(...) set_prior(..., dpar = "lroot")
  day <- unique(cbind(sdata$Xs_lroot, sdata$Zs_lroot_1_1))
  stopifnot(nrow(day) == W)
  day <- day[order(day[, 1]), -1]
  z <- max(sqrt(rowSums(diff(day)^2)))
  k <- max(4, ceiling(1.75 * 2.5 * (W - 1) / 14))
  gp_alone <- eval(substitute(
    lf(lroot ~ gp(root_day, k = K, c = 5 / 2, scale = FALSE)), list(K = k)
  ))
  list(
    curve = list(
      V = lf(lroot ~ s(root_day, k = 4)),
      M = lf(lroot ~ root_day + s(root_day, k = 4, m = c(2, 0))),
      TS = lf(lroot ~ s(root_day, k = 4, bs = "ts")),
      K5 = lf(lroot ~ s(root_day, k = 5)),
      K6 = lf(lroot ~ s(root_day, k = 6)),
      K10 = lf(lroot ~ s(root_day, k = 10)),
      A = lf(lroot ~ s(root_day, k = 4)),
      GA = gp_alone,
      HA = lf(lroot ~ gp(root_day, k = 10, c = 5 / 4)),
      CR = lf(lroot ~ s(root_day, k = 4, bs = "cr")),
      PS = lf(lroot ~ s(root_day, k = 5, bs = "ps"))
    ),
    own = list(
      V = lp(sprintf("constant(%.10g)", 0.25 / z), class = "sds"),
      GA = c(
        lp("inv_gamma(3.793, 118.358)", class = "lscale", coef = "gproot_day"),
        lp("normal(0, 0.25 * lscale_lroot_1[1][1])", class = "sdgp")
      )
    ),
    slopes = c(
      V = 1, M = 1, TS = 0, K5 = 1, K6 = 1, K10 = 1, A = 1, GA = 0, HA = 0,
      CR = 1, PS = 1
    )
  )
}
