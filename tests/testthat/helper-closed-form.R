# Coefficients of the evidence each event's record gives
#
# The evidence about an event's true date `t` is
# `A * 1(t = date) + B * 1(t <= T) + C * 1(t > T)`, with `T` the
# observation time.
#
# @inheritParams .edt_upward
# @param obs Whether each event is recorded.
# @param tlim Observation time.
# @return A list of draw by event matrices `A`, `B` and `C`.
# @keywords internal
.edt_evidence_coef <- function(dates, obs, pars, win, tlim, entry) {
  n_s <- NROW(pars$perror)
  n_e <- length(dates)
  pmiss <- .edt_event_matrix(pars$pmiss, n_s, n_e)
  kept <- 1 - pmiss
  pe <- .edt_event_matrix(pars$perror, n_s, n_e)
  ok <- obs & !is.na(dates) & dates <= tlim
  pinned <- kept * (1 - pe) * rep(ok, each = n_s)
  before <- kept * pe / win
  after <- matrix(0, n_s, n_e)
  un <- !obs
  before[, un] <- pmiss[, un]
  after[, un & seq_len(n_e) != entry] <- 1
  return(list(A = pinned, B = before, C = after))
}

# Message from a child of the root, in closed form
#
# For a leaf `x` with parent date `s`:
# `A_x f_x(d_x - s) + B_x F_x(T - s) + C_x (1 - F_x(T - s))`. For an event
# `h` with one leaf `x` below it, `h` is pinned to its record or free:
# `A_h f_h(d_h - s) m_x(d_h) + B_h [A_x f_hx(d_x - s) + B_x F_hx(T - s) +
# C_x (F_h(T - s) - F_hx(T - s))] + C_h C_x (1 - F_h(T - s))`, where `f`
# and `F` are delay pmfs and CDFs, `f_hx` and `F_hx` those of the sum of the
# two delays, and `m_x` the leaf's own message.
#
# @param e The child event.
# @param s Root dates.
# @param ctx Row context built by [.edt_closed()].
# @return A draw by root date matrix.
# @keywords internal
.edt_child_msg <- function(e, s, ctx) {
  leaf_msg <- function(x, u) {
    k <- ctx$pdelay[x]
    out <- ctx$cf$B[, x] * .edt_lookup(ctx$cdf[[k]], ctx$tlim - u, TRUE) +
      ctx$cf$C[, x] * (1 - .edt_lookup(ctx$cdf[[k]], ctx$tlim - u, TRUE))
    if (ctx$obs[x]) {
      out <- out + ctx$cf$A[, x] * .edt_lookup(ctx$pmf[[k]], ctx$dates[x] - u)
    }
    return(out)
  }
  x <- ctx$child[e]
  if (x == 0L) {
    return(leaf_msg(e, s))
  }
  kh <- ctx$pdelay[e]
  kx <- ctx$pdelay[x]
  f_hx <- .edt_conv_pmf(ctx$pmf[[kh]], ctx$pmf[[kx]])
  c_hx <- .edt_row_cumsum(f_hx)
  F_h <- .edt_lookup(ctx$cdf[[kh]], ctx$tlim - s, TRUE)
  F_hx <- .edt_lookup(c_hx, ctx$tlim - s, TRUE)
  cf <- ctx$cf
  free <- cf$B[, x] * F_hx + cf$C[, x] * (F_h - F_hx)
  if (ctx$obs[x]) {
    free <- free + cf$A[, x] * .edt_lookup(f_hx, ctx$dates[x] - s)
  }
  out <- cf$B[, e] * free + cf$C[, e] * cf$C[, x] * (1 - F_h)
  if (ctx$obs[e]) {
    out <- out + cf$A[, e] * as.vector(leaf_msg(x, ctx$dates[e])) *
      .edt_lookup(ctx$pmf[[kh]], ctx$dates[e] - s)
  }
  return(out)
}

# Total weight of the root prior over a run of days
#
# @inheritParams .edt_root_weight
# @param a,b First and last day.
# @return One total for each draw.
# @keywords internal
.edt_root_wsum <- function(a, b, tref, win, pars) {
  if (b < a) {
    return(rep(0, NROW(pars$perror)))
  }
  return(rowSums(.edt_root_weight(a:b, tref, win, pars)))
}

# Root days on which the closed-form messages vary
#
# Below every recorded date by more than the deepest path, and outside a
# path's length of the observation time, every message to the root is
# constant. Those runs are summed in closed form.
#
# @param lo,tc First and last day the root can take.
# @param min_obs,max_obs Earliest and latest recorded dates.
# @param tlim Observation time.
# @param reach Latest an event can fall after the root, from
#   [.edt_reach()].
# @param near Whether the observation time is close enough to censor.
# @return A list with `days`, the days to sum one by one, and `runs`, a
#   two-column matrix of first and last days of constant runs.
# @keywords internal
.edt_closed_days <- function(lo, tc, min_obs, max_obs, tlim, reach, near) {
  iv <- rbind(c(min_obs - reach, max_obs))
  if (near) iv <- rbind(iv, c(tlim - reach + 1L, tlim))
  iv[, 1] <- pmax(iv[, 1], lo)
  iv[, 2] <- pmin(iv[, 2], tc)
  iv <- iv[iv[, 1] <= iv[, 2], , drop = FALSE]
  days <- sort(unique(unlist(lapply(seq_len(nrow(iv)), function(i) {
    return(iv[i, 1]:iv[i, 2])
  }))))
  rest <- if (lo <= tc) setdiff(lo:tc, days) else integer(0)
  if (length(rest) == 0) {
    return(list(days = days, runs = matrix(0L, 0, 2)))
  }
  brk <- cumsum(c(1L, diff(rest) != 1L))
  runs <- unname(do.call(rbind, lapply(split(rest, brk), range)))
  return(list(days = days, runs = runs))
}

# Closed-form likelihood for one individual
#
# The same likelihood as [.edt_upward()], summed in closed form rather than
# on a daily grid. Each event's evidence is a mixture of a point mass at its
# recorded date and indicators of falling before or after the observation
# time (see [.edt_evidence_coef()]). Expanding that mixture pins each true
# date or leaves it free, and the sum over free dates below the root is a
# delay pmf, CDF or the pmf or CDF of two delays in sequence. Only the sum
# over the root's date remains. It runs over the days on which the messages
# vary, and over runs of constant messages in closed form. Applies to the
# pathways [.edt_closed_ok()] accepts.
#
# The model uses the Stan version, `epidisttree_closed_ll()`. This R version
# is the reference the tests check it and the brute-force sums against.
#
# @inheritParams .edt_upward
# @return The log-likelihood for each draw. An impossible row gives `-Inf`,
#   as in Stan.
# @keywords internal
.edt_closed <- function(dates, g, tobs, tref, win, pars, st, D, entry = 0L,
                        ewin = win, tcens = tobs) {
  obs <- st$active[g, ] == 1L & !is.na(dates)
  near <- !.edt_is_inf(tobs)
  min_obs <- min(dates[obs])
  max_obs <- max(dates[obs])
  # Under a root curve, or with an error kernel, the reference is the grid,
  # which the Stan closed form is checked against.
  if (!is.null(pars$lroot) || any(.edt_error_parts(pars) != "uniform") ||
    tcens < tobs) {
    return(.edt_upward(
      dates, g, tobs, tref, win, pars, st, D,
      entry = entry, ewin = ewin, tcens = tcens
    )$loglik)
  }
  # The root can fall on any day of its window, up to the observation time.
  # A wrong date lets it fall far from every record.
  lo <- tref
  tc <- min(lo + win - 1L, tobs)
  tlim <- if (near) tobs else .edt_inf_time
  ord <- st$order[g, st$order[g, ] > 0]
  r <- ord[1]
  parent <- st$parent[g, ]
  child <- integer(length(dates))
  for (e in ord[-1]) {
    if (parent[e] != r) child[parent[e]] <- e
  }
  ctx <- list(
    dates = dates, obs = obs, tlim = tlim, pdelay = st$pdelay[g, ],
    child = child, pmf = pars$pmf,
    cdf = lapply(pars$pmf, .edt_row_cumsum),
    cf = .edt_evidence_coef(dates, obs, pars, ewin, tlim, entry)
  )
  kids <- ord[parent[ord] == r]
  root_msg <- function(s) {
    out <- matrix(1, NROW(pars$perror), length(s))
    for (e in kids) out <- out * .edt_child_msg(e, s, ctx)
    return(out)
  }
  lik <- 0
  if (obs[r] && dates[r] <= tc && dates[r] >= lo) {
    lik <- ctx$cf$A[, r] *
      as.vector(.edt_root_weight(dates[r], tref, win, pars)) *
      as.vector(root_msg(dates[r]))
  }
  span <- .edt_closed_days(
    lo, tc, min_obs, max_obs, tlim,
    .edt_reach(st, D)[g], near
  )
  free <- rowSums(
    .edt_root_weight(span$days, tref, win, pars) * root_msg(span$days)
  )
  for (i in seq_len(nrow(span$runs))) {
    a <- span$runs[i, 1]
    free <- free + as.vector(root_msg(a)) *
      .edt_root_wsum(a, span$runs[i, 2], tref, win, pars)
  }
  lik <- lik + ctx$cf$B[, r] * free
  return(log(lik) - .edt_cond_lnorm(pars, g, entry, st, D, win, tobs))
}

# The row-index helpers take the list `.edt_row_index()` builds. These
# wrappers build it from the pieces a test varies.
edt_test_ctx <- function(dates, g, tobs, far, st, D, stratum, pairs,
                         curve = FALSE, late = rep(0L, nrow(dates)),
                         kw = 0L, tref = rep(0L, nrow(dates)),
                         ewin = rep(.edt_inf_time, nrow(dates)),
                         scoped = rep(0L, nrow(dates)), nodes = 1L) {
  return(list(
    dates = dates, g = g, tobs = tobs, far = far, st = st, D = D,
    pairs = pairs, stratum = stratum, curve = curve, late = late,
    kw = kw, tref = tref, ewin = ewin, scoped = scoped, nodes = nodes
  ))
}

edt_test_patterns <- function(dates, g, tobs, far, st, D,
                              pairs = .edt_pairs(st),
                              stratum = rep(1L, nrow(dates)), ...) {
  return(.edt_row_patterns(edt_test_ctx(
    dates, g, tobs, far, st, D, stratum, pairs, ...
  )))
}

edt_test_kid_tables <- function(dates, g, tobs, far, st, D, stratum,
                                pairs = .edt_pairs(st), ...) {
  return(.edt_row_kid_tables(edt_test_ctx(
    dates, g, tobs, far, st, D, stratum, pairs, ...
  )))
}
