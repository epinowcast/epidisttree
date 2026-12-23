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
# - A thin plate spline of any number of people has the same prior on growth, to
#   rounding, once its sd is divided by the size of its basis (z below). This
#   holds for k = 4, for m = c(2, 0) and for m = c(2, 0) with k = 10, for 30 to
#   1000 people and windows of 24 to 269 days. For cr and ps it holds for 295
#   to 303 people (to 0.002) but not from 30 to 1000 (up to 0.20 of the sd).
# - With that prior, s(root_day, k) and root_day + s(root_day, k, m = c(2, 0))
#   are the same model. The slope column is straight in both, and the prior
#   covariance of growth agrees to 5e-13 for k of 4, 6 and 10. Only the scale of
#   the slope and sd differ. So MG is not fitted, as SG is the same model.
# - The marginal and latent models have the same prior on growth, to 8 digits,
#   on a flat, a finished and a growing list (curves-prior.R).
#
# Tried before: the prior of SG on the same formula was worse than normal(0, 1)
# in all six lists of issue 822, with divergences in every fit. SG is fitted
# again as these are other lists, and to compare it with MG10, V and A.
#
# Versions, all with the growth prior on any slope. "Growth sd" is the prior
# sds ~ normal(0, 0.25 / z), above 0. z is the largest sd of the smooth's growth
# per day at an sd of 1. It is worked out from the data of the fit, so growth
# has the scale of the prior of `pgrowth` whatever the window, rows or machine.
# Thin plate
# - SG, s(root_day, k = 4) with the growth sd.
# - MG, root_day + s(root_day, k = 4, m = c(2, 0)) with the growth sd. Not
#   fitted, see above.
# - MG10, MG with k = 10. The same model as SG with k = 10.
# - V, SG with the sd fixed at 0.25 / z. It shows if the estimated sd matters.
# - A, SG with adapt_delta 0.99.
# Not fitted: bs = "ts", as the growth prior does not reach its slope and its
# shape changes with the rows; and more k or m = c(2, 0) with brms' own prior
# on the sd, as that keeps the jumps of issue 915.
# Gaussian process
# - GA, gp() alone, with the priors of G on lscale and sdgp. They give its
#   growth on a day an sd of 0.25. c = 5/2, as c = 3/4 loses most of the
#   average growth at long lscales (sd 0.02 for 0.23 on 24 days). k by the
#   same rule as G.
# - HA, gp() alone with k = 10, c = 5/4 and the priors of brms.
# - G and H, the same with a line, are fitted elsewhere.
# Other, with the growth sd
# - CR, s(root_day, k = 4, bs = "cr"). PS, s(root_day, k = 5, bs = "ps").
#
# Rules, set now:
# - Round 1 is SG, MG10, V, A, GA, HA, CR and PS on: day 70 used, seeds 201 and 202; day 70 omitted 201; list 18, 201
#   and 202; two waves 201. 4 chains of 1000 + 1000, adapt_delta 0.8 except A.
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   and there are no divergences. S and P are not fitted again.
# - A fit stopped by its time limit is "not finished". It is listed apart from
#   the misses and does not count as good for round 2. Whether to run it again
#   for longer is decided if the version could still pass. Set while round 1
#   was in the queue.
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

# Round 1b, written while round 1 ran and before any of its results was read.
# The same 6 fits a version, settings and rules as round 1, so 18 fits.
# - TF, s(root_day, k = 4, fx = TRUE). A thin plate spline with no penalty, so
#   no sd to estimate. Its three terms each have the growth prior, and no other
#   prior is needed. The terms still overlap (correlation 0.96 to 0.97).
# - CF, s(root_day, k = 4, bs = "cr", fx = TRUE). The same curves as N, with
#   knots at the ends and thirds of the window. Overlap 0.51 to 0.58.
# - GF, G with its length scale fixed at 34 days, the median of its prior, so
#   sdgp ~ normal(0, 8.5), which is still a growth of 0.25 a day. k is from the
#   rule of G at 34 days. This was thought of after G had failed (1 good fit of
#   7), so it is a simpler model to report beside G and not in its place.
# On paper, with a log curve known to within 0.1 a day, GF recovers 0.83 of the
# swings in growth of the two waves, and a length scale of 10 days 0.92.

#' Largest sd of a smooth's growth per day at an sd of 1
#' @param sdata Stan data of a curve with one smooth and one slope.
growth_size <- function(sdata, W) {
  line <- sdata$Xs_lroot
  if (is.null(line) || ncol(line) == 0) {
    line <- sdata$X_lroot[, "root_day", drop = FALSE]
  }
  day <- unique(cbind(line, sdata$Zs_lroot_1_1))
  stopifnot(ncol(line) == 1, nrow(day) == W)
  max(sqrt(rowSums(diff(day[order(day[, 1]), -1])^2)))
}

#' @param W Days in the window.
#' @param get_data A function of a curve's formula that gives its Stan data.
more_curves <- function(W, get_data) {
  lp <- function(...) set_prior(..., dpar = "lroot")
  k <- max(4, ceiling(1.75 * 2.5 * (W - 1) / 14))
  curve <- list(
    SG = lf(lroot ~ s(root_day, k = 4)),
    MG = lf(lroot ~ root_day + s(root_day, k = 4, m = c(2, 0))),
    MG10 = lf(lroot ~ root_day + s(root_day, k = 10, m = c(2, 0))),
    V = lf(lroot ~ s(root_day, k = 4)),
    A = lf(lroot ~ s(root_day, k = 4)),
    CR = lf(lroot ~ s(root_day, k = 4, bs = "cr")),
    PS = lf(lroot ~ s(root_day, k = 5, bs = "ps"))
  )
  own <- lapply(setNames(nm = names(curve)), function(v) {
    x <- 0.25 / growth_size(get_data(curve[[v]]), W)
    lp(
      sprintf(if (v == "V") "constant(%.10g)" else "normal(0, %.10g)", x),
      class = "sds"
    )
  })
  curve$GA <- eval(substitute(
    lf(lroot ~ gp(root_day, k = K, c = 5 / 2, scale = FALSE)), list(K = k)
  ))
  curve$HA <- lf(lroot ~ gp(root_day, k = 10, c = 5 / 4))
  own$GA <- c(
    lp("inv_gamma(3.793, 118.358)", class = "lscale", coef = "gproot_day"),
    lp("normal(0, 0.25 * lscale_lroot_1[1][1])", class = "sdgp")
  )
  curve$TF <- lf(lroot ~ s(root_day, k = 4, fx = TRUE))
  curve$CF <- lf(lroot ~ s(root_day, k = 4, bs = "cr", fx = TRUE))
  curve$GF <- eval(substitute(
    lf(lroot ~ root_day + gp(root_day, k = K, c = 3 / 4, scale = FALSE)),
    list(K = max(4, ceiling(1.75 * 0.75 * (W - 1) / 34)))
  ))
  own$GF <- c(
    lp("constant(34)", class = "lscale", coef = "gproot_day"),
    lp("normal(0, 8.5)", class = "sdgp")
  )
  # How many terms of each have the growth prior.
  slopes <- setNames(rep(1, length(curve)), names(curve))
  slopes[c("GA", "HA")] <- 0
  slopes[c("TF", "CF")] <- 3
  list(curve = curve, own = own, slopes = slopes)
}
