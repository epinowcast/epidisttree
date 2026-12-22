#' Pointwise log-likelihood and posterior predictions of a `epidisttree` fit
#'
#' The `log_lik` and `posterior_predict` methods of the `epidisttree` custom
#' family, used by [brms::log_lik()], [loo::loo()],
#' [brms::posterior_predict()] and [brms::pp_check()].
#'
#' Rows of the fitted data are unique patterns of recorded dates and
#' covariates, and `n` is the number of individuals sharing each pattern.
#' As in `epidist`, the log-likelihood of a row is that of one individual
#' times `n`, so the row log-likelihoods sum to the log-likelihood the model
#' is fitted to. `loo` then leaves out one pattern at a time, which is the
#' same as leaving out one individual only when every `n` is one. The
#' log-likelihood comes from the Stan likelihood of the fit where it can be
#' run (see [.edt_stan_log_lik()]), and otherwise from [.edt_upward()], the R
#' version of it.
#'
#' The response of the model is the number of dates recorded for an
#' individual, so `posterior_predict` replicates it for one individual of
#' each pattern. A row with more than one possible pathway takes a pathway
#' for each draw from its posterior, as in [epidisttree_date_draws()], and
#' its log-likelihood is the mixture over its possible pathways (see
#' [.edt_mix_loglik()]). For each draw the true date of the root event is
#' drawn from its posterior given the recorded dates. The later true dates
#' are then simulated forward from the delays, as in
#' [simulate_epidisttree()]. An
#' event is recorded if it has happened by the observation time and is not
#' missing, which has probability `1 - pmiss`, or as in
#' [epidisttree_predicted_draws()] when `pmiss` is fixed without censoring.
#' As the likelihood is conditioned on at least one recorded date, so are
#' the replicates.
#'
#' @param i Row of the fitted data.
#' @param prep A `brmsprep` object.
#' @param ... Unused.
#' @return A vector with one value per draw.
#' @name epidisttree-predict
#' @keywords internal
NULL

#' @rdname epidisttree-predict
.edt_log_lik <- function(i, prep, ...) {
  cache <- .edt_cache_of(prep)
  if (i == prep$nobs) on.exit(.edt_cache_clear(cache))
  stan_ll <- .edt_stan_row_log_lik(i, prep, cache)
  if (!is.null(stan_ll)) {
    return(stan_ll)
  }
  # Rows of the root window, and rows of an individual under another
  # pathway, carry no individuals.
  if (prep$data$vreal1[i] == 0) {
    return(rep(0, prep$ndraws))
  }
  rw <- .edt_prep_row(i, prep, cache)
  lpp <- .edt_row_lpp(prep, i)
  if (!is.null(lpp)) {
    st <- rw$info$structure
    comps <- .edt_unit_comps(prep, i, cache)
    return(rw$n * .edt_mix_loglik(
      rw$dates, comps$pathway[comps$possible], lpp, rw$tobs, rw$tref,
      rw$win, .edt_pathway_pars(prep, comps, rw, cache, nodes = TRUE), st,
      rw$info$max_delay,
      entry = rw$entry, ewin = rw$ewin, tcens = rw$tcens, upper = rw$upper
    ))
  }
  up <- .edt_upward(
    rw$dates, rw$g, rw$tobs, rw$tref, rw$win,
    .edt_node_pars(rw$pars, prep, i, rw, rw$g, cache),
    rw$info$structure, rw$info$max_delay,
    entry = rw$entry, ewin = rw$ewin, tcens = rw$tcens, upper = rw$upper
  )
  return(rw$n * up$loglik)
}

#' The components of an individual
#' @param prep A `brmsprep` object.
#' @param i The row the individual is counted on.
#' @param cache An environment from [.edt_cache_of()], or `NULL`.
#' @return A data frame with each component's `pathway`, whether it is
#'   `possible`, and the `row` whose parameters it takes.
#' @keywords internal
.edt_unit_comps <- function(prep, i, cache = .edt_cache_of(prep)) {
  comp <- .edt_prep_components(prep, cache)
  cmp <- comp$cmp
  u <- comp$unit[seq(cmp[i, 3], length.out = cmp[i, 4])]
  return(data.frame(
    pathway = comp$crow[u, 1], possible = comp$crow[u, 2] == 1L,
    row = rep(seq_len(nrow(cmp)), cmp[, 2])[u]
  ))
}

#' The parameters of an individual under each pathway
#' @param prep A `brmsprep` object.
#' @param comps Output of [.edt_unit_comps()].
#' @param rw Output of [.edt_prep_row()] for the individual's row.
#' @param cache An environment of delay pmfs, as for [.edt_row_pars()].
#' @param nodes Whether to add the nodes of the time within the day (see
#'   [.edt_node_pars()]).
#' @return A list with the parameters under each pathway, those of the
#'   individual's own row for pathways without a component.
#' @keywords internal
.edt_pathway_pars <- function(prep, comps, rw, cache = .edt_cache_of(prep),
                              nodes = FALSE) {
  pars <- rep(list(rw$pars), length(rw$info$structure$pathways))
  for (j in seq_len(nrow(comps))) {
    pars[[comps$pathway[j]]] <- .edt_row_pars(prep, comps$row[j], cache)
  }
  if (nodes) {
    # The row of each pathway's parameters is its component's, or the
    # individual's own row without one.
    rows <- rep(rw$row, length(pars))
    rows[comps$pathway] <- comps$row
    for (k in seq_along(pars)) {
      pars[[k]] <- .edt_node_pars(pars[[k]], prep, rows[k], rw, k, cache)
    }
  }
  return(pars)
}

#' Log probability of each pathway for a row of a fit
#'
#' The softmax of `0` and the `ppath` parameters, by draw.
#' @param prep A `brmsprep` object.
#' @param i Row of the fitted data.
#' @return A draw by pathway matrix, or `NULL` when the pathway
#'   probabilities are not in the model.
#' @keywords internal
.edt_row_lpp <- function(prep, i) {
  ppath <- .edt_family_info(prep)$spec$ppath
  fixed <- vapply(ppath, function(dp) {
    return(.edt_fixed_dpar(prep$dpars[[dp]]))
  }, logical(1))
  if (length(ppath) == 0 || all(fixed)) {
    return(NULL)
  }
  eta <- cbind(0, vapply(ppath, function(dp) {
    return(.edt_get_dpar(prep, dp, i))
  }, numeric(prep$ndraws)))
  m <- apply(eta, 1, max)
  return(eta - (m + log(rowSums(exp(eta - m)))))
}

#' @rdname epidisttree-predict
.edt_posterior_predict <- function(i, prep, ...) {
  cache <- .edt_cache_of(prep)
  if (i == prep$nobs) on.exit(.edt_cache_clear(cache))
  if (prep$data$vreal1[i] == 0) {
    return(rep(prep$data$Y[i], prep$ndraws))
  }
  rw <- .edt_prep_row(i, prep, cache)
  info <- rw$info
  paths <- .edt_row_pathways(prep, i, rw, cache)
  set <- paths$set
  # Each draw replicates the pathway it takes from its posterior.
  counts <- vapply(set, function(k) {
    rep_dates <- .edt_replicate(
      rw$dates, k, rw$tobs, rw$tref, rw$win, paths$pars[[k]],
      info$structure, info$max_delay,
      entry = rw$entry, ewin = rw$ewin, tcens = rw$tcens, upper = rw$upper
    )
    return(as.integer(rowSums(!is.na(rep_dates))))
  }, integer(prep$ndraws))
  counts <- matrix(counts, nrow = prep$ndraws)
  if (length(set) == 1L) {
    return(counts[, 1])
  }
  ups <- .edt_pathway_ups(rw, paths)
  pick <- .edt_pick_pathway(set, ups, paths$lpp)
  return(counts[cbind(seq_len(prep$ndraws), pick)])
}

#' The possible pathways of an individual and its parameters under each
#' @inheritParams epidisttree-predict
#' @param rw Output of [.edt_prep_row()] for the individual's row.
#' @param cache An environment from [.edt_cache_of()], or `NULL`.
#' @return A list with the possible pathways `set`, the parameters under each
#'   pathway of the model `pars`, and `lpp`, from [.edt_row_lpp()].
#' @keywords internal
.edt_row_pathways <- function(prep, i, rw, cache = .edt_cache_of(prep)) {
  lpp <- .edt_row_lpp(prep, i)
  if (is.null(lpp)) {
    pars <- rep(list(rw$pars), length(rw$info$structure$pathways))
    return(list(set = rw$g, pars = pars, lpp = NULL))
  }
  comps <- .edt_unit_comps(prep, i, cache)
  return(list(
    set = comps$pathway[comps$possible],
    pars = .edt_pathway_pars(prep, comps, rw, cache), lpp = lpp
  ))
}

#' The upward pass of an individual under each possible pathway
#' @param rw Output of [.edt_prep_row()].
#' @param paths Output of [.edt_row_pathways()].
#' @return A list of the output of [.edt_upward()] for each pathway in
#'   `paths$set`.
#' @keywords internal
.edt_pathway_ups <- function(rw, paths) {
  return(lapply(paths$set, function(k) {
    return(.edt_upward(
      rw$dates, k, rw$tobs, rw$tref, rw$win, paths$pars[[k]],
      rw$info$structure, rw$info$max_delay,
      entry = rw$entry, ewin = rw$ewin, tcens = rw$tcens, upper = rw$upper
    ))
  }))
}

#' Expected number of recorded dates for `brms`
#'
#' The `posterior_epred` of the custom family: the expectation of the count
#' `posterior_predict` replicates, exact for every row. It is that of each
#' possible pathway (see [.edt_epred_row()]), averaged over the posterior of
#' the pathway given the row's dates.
#' @param prep A `brmsprep` object.
#' @return A matrix with one row per draw and one column per row of `prep`.
#' @keywords internal
.edt_posterior_epred <- function(prep) {
  cache <- .edt_cache_of(prep)
  on.exit(.edt_cache_clear(cache))
  out <- vapply(seq_len(prep$nobs), function(i) {
    if (prep$data$vreal1[i] == 0) {
      return(rep(as.numeric(prep$data$Y[i]), prep$ndraws))
    }
    rw <- .edt_prep_row(i, prep, cache)
    paths <- .edt_row_pathways(prep, i, rw, cache)
    each <- vapply(paths$set, function(k) {
      rw$g <- k
      rw$pars <- paths$pars[[k]]
      return(.edt_epred_row(rw))
    }, numeric(prep$ndraws))
    each <- matrix(each, nrow = prep$ndraws)
    if (length(paths$set) == 1L) {
      return(each[, 1])
    }
    ups <- .edt_pathway_ups(rw, paths)
    return(rowSums(each * .edt_pathway_weights(paths$set, ups, paths$lpp)))
  }, numeric(prep$ndraws))
  return(matrix(out, nrow = prep$ndraws))
}

#' Expected number of recorded dates of one row under its pathway
#'
#' `sum_e (1 - pmiss_e) J_e(x) / I(x)`, each part averaged over the root's
#' posterior, where the root falls `x` days before the observation time.
#' `J_e` is the probability that event `e` and the entry event have both
#' happened, and `I` the probability that the entry event has happened and
#' some date is recorded, from [.edt_none_recorded_root()]. Without an entry
#' event `J_e` is the cdf of the delays from the root to `e` and `I` is
#' `1 - h(x)`. With `pmiss` fixed and no censoring the likelihood takes the
#' recorded events as given, so the count is theirs.
#' @param rw One row, from [.edt_prep_row()].
#' @return A vector with one value per draw.
#' @keywords internal
.edt_epred_row <- function(rw) {
  st <- rw$info$structure
  pars <- rw$pars
  g <- rw$g
  n_s <- NROW(pars$perror)
  on <- which(st$active[g, ] == 1L)
  pmiss <- .edt_event_matrix(pars$pmiss, n_s, ncol(st$active))
  pmiss <- pmiss[, on, drop = FALSE]
  if (.edt_is_inf(rw$tobs) && .edt_is_inf(rw$tcens)) {
    if (isTRUE(pars$pmiss_fixed)) {
      return(rep(sum(!is.na(rw$dates[on])), n_s))
    }
    return(rowSums(1 - pmiss) / (1 - apply(pmiss, 1, prod)))
  }
  limits <- .edt_limits(rw$info$max_delay, st)
  up <- .edt_upward(
    rw$dates, g, rw$tobs, rw$tref, rw$win, pars, st, limits,
    entry = rw$entry, ewin = rw$ewin, tcens = rw$tcens, upper = rw$upper
  )
  w <- up$bel[[up$order[1]]]
  w[!is.finite(w)] <- 0
  w <- w / rowSums(w)
  x <- as.integer(rw$tobs - up$grid)
  L <- .edt_reach(st, limits)[g] + 1L
  kept <- 0
  r <- st$order[g, 1]
  for (j in seq_along(on)) {
    # An event the last contact limits is recorded only if it happened by
    # then, while the entry event has only to have happened by `tobs`.
    limited <- !(on[j] == rw$entry || (rw$entry == 0L && on[j] == r))
    if (limited && rw$tcens < rw$tobs) {
      xe <- as.integer(rw$tcens - up$grid)
      delta <- as.integer(min(rw$tobs - rw$tcens, L))
      happened <- .edt_lookup(
        .edt_joint_happened(pars, g, on[j], rw$entry, st, L, delta), xe,
        cdf = TRUE
      )
    } else {
      happened <- .edt_lookup(
        .edt_joint_happened(pars, g, on[j], rw$entry, st, L), x,
        cdf = TRUE
      )
    }
    kept <- kept + (1 - pmiss[, j]) * happened
  }
  # Entry into the line list needs the entry event and one recorded date.
  entered <- if (rw$entry == 0L) {
    matrix(as.numeric(x >= 0L), n_s, length(x), byrow = TRUE)
  } else {
    .edt_lookup(
      .edt_joint_happened(pars, g, rw$entry, rw$entry, st, L), x,
      cdf = TRUE
    )
  }
  if (rw$tcens < rw$tobs) {
    # Events the last contact limits are recorded only if they happened by it.
    ys <- sort(unique(pmax(x, 0L)))
    h <- .edt_none_recorded_days(
      pars, g, rw$entry, st, limits, ys, rw$tobs - rw$tcens
    )
    none <- h[, match(pmax(x, 0L), ys), drop = FALSE]
  } else {
    h <- .edt_none_recorded_root(pars, g, rw$entry, st, limits, L)
    # Before the root nothing has happened, and past the reach `h` is flat.
    none <- h[, pmin(pmax(x, 0L), L - 1L) + 1L, drop = FALSE]
  }
  none[, x < 0L] <- 0
  return(rowSums(w * kept) / rowSums(w * (entered - none)))
}

#' Probability that an event and the entry event have both happened
#'
#' Both events' times are the root's plus the sum of the delays on their
#' path. They share the path to their lowest common ancestor `a`, and then
#' each has its own delays from `a`. With the root `x` days before the
#' observation time the probability is `sum_t pa(t) Fe(x - t) Fn(x - t)`,
#' where `pa` is the pmf of the delays from the root to `a` and `Fe` and `Fn`
#' are the cdfs of the delays from `a` to the event and to the entry event.
#' It is the cdf of the event's own path when the entry event is the root or
#' above the event, and of the entry event's when the event is the root or
#' above it. Without an entry event (`entry` is `0`) it is the event's cdf.
#' @inheritParams .edt_upward
#' @param e The event.
#' @param delta Days the entry event's horizon is after the event's, for an
#'   event that must have happened by a last contact before `tobs`. The
#'   entry event's cdf is read `delta` days later, and the day is the event's.
#' @param L Number of days to compute, from `0` to `L - 1`. From the
#'   pathway's reach plus one day on every event has happened.
#' @return A draw by day matrix with the probability for each day the root
#'   falls before the observation time.
#' @keywords internal
.edt_joint_happened <- function(pars, g, e, entry, st, L, delta = 0L) {
  n_s <- NROW(pars$perror)
  chain <- function(v) {
    out <- v
    while (st$parent[g, v] > 0L) {
      v <- st$parent[g, v]
      out <- c(out, v)
    }
    return(out)
  }
  # Cdf from `0` of the delays into the events `from`, with no delays one.
  path_cdf <- function(events) {
    path <- matrix(1, n_s, 1L)
    for (v in events) {
      path <- .edt_conv_pmf(path, pars$pmf[[st$pdelay[g, v]]])
    }
    return(.edt_row_cumsum(path))
  }
  # The cdf of the path from `v` to `a`, over `L` days from 0.
  cdf_to <- function(events) {
    return(.edt_lookup(path_cdf(events), seq_len(L) - 1L, cdf = TRUE))
  }
  if (entry == 0L) {
    return(cdf_to(setdiff(chain(e), st$order[g, 1])))
  }
  up_e <- chain(e)
  up_n <- chain(entry)
  a <- up_e[up_e %in% up_n][1]
  below_e <- up_e[seq_len(match(a, up_e) - 1L)]
  below_n <- up_n[seq_len(match(a, up_n) - 1L)]
  common <- setdiff(up_e[match(a, up_e):length(up_e)], st$order[g, 1])
  both <- cdf_to(below_e) * .edt_lookup(
    path_cdf(below_n), seq_len(L) - 1L + delta,
    cdf = TRUE
  )
  # The pmf of the common path, from `0`, as the root's delays to `a`.
  pa <- matrix(1, n_s, 1L)
  for (v in common) {
    pa <- .edt_conv_pmf(pa, pars$pmf[[st$pdelay[g, v]]])
  }
  pa <- pa[, seq_len(min(ncol(pa), L)), drop = FALSE]
  out <- matrix(0, n_s, L)
  for (t in seq_len(ncol(pa)) - 1L) {
    idx <- (t + 1L):L
    out[, idx] <- out[, idx] + pa[, t + 1L] * both[, seq_len(L - t)]
  }
  return(out)
}

#' Replicate the recorded dates of one individual
#'
#' Draws the true root date from its posterior, simulates the later true
#' dates forward from the delays and records each event that has happened
#' by the observation time with probability `1 - pmiss`, or as in
#' [epidisttree_predicted_draws()] when `pmiss` is fixed without censoring.
#' A recorded date is wrong with probability `perror`, in which case it
#' is uniform over the `ewin` days ending at `err_end`. Draws with no
#' recorded date, or whose entry event is after the observation time, are
#' redrawn, up to `max_tries` times, so that every replicate is in the line
#' list.
#'
#' @inheritParams .edt_upward
#' @param max_tries Maximum number of times a draw is redrawn so that it is
#'   in the line list. Draws still outside it are kept.
#' @param err_end Last day, relative to the anchor, an erroneous date can
#'   take. Defaults to the last of the `ewin` days from `tref`.
#' @param copies Number of individuals with these recorded dates. Each is
#'   replicated independently for every draw.
#' @return A matrix of replicated recorded dates relative to the anchor,
#'   `NA` where unrecorded, with one row per copy and draw (draws vary
#'   fastest) and one column per event. Its `error` attribute is a logical
#'   matrix of the same shape, `TRUE` where the replicated date is wrong.
#' @keywords internal
.edt_replicate <- function(dates, g, tobs, tref, win, pars, st, D,
                           err_end = tref + ewin - 1L, entry = 0L,
                           max_tries = 100L, copies = 1L, ewin = win,
                           tcens = tobs, upper = dates) {
  up <- .edt_upward(
    dates, g, tobs, tref, win, pars, st, D, entry, ewin, tcens, upper
  )
  draws <- rep(seq_len(NROW(pars$perror)), copies)
  n_s <- length(draws)
  n_e <- length(dates)
  days <- up$grid
  r <- up$order[1]
  # The last contact limits every event but the entry event, or the root
  # without one: nothing else is recorded after it, and a wrong date of it
  # falls on a day up to it.
  limited <- !(seq_len(n_e) == entry | (entry == 0L & seq_len(n_e) == r))
  seen <- ifelse(limited, tcens, tobs)
  draw_true <- function(ss) {
    true <- matrix(NA_integer_, length(ss), n_e)
    true[, r] <- vapply(ss, function(s) {
      w <- up$bel[[r]][s, ]
      w[!is.finite(w)] <- 0
      return(days[sample.int(length(w), 1, prob = w)])
    }, integer(1))
    for (e in up$order[-1]) {
      pmf <- pars$pmf[[st$pdelay[g, e]]]
      lags <- vapply(ss, function(s) {
        return(sample.int(ncol(pmf), 1, prob = pmf[s, ]) - 1L)
      }, integer(1))
      true[, e] <- true[, st$parent[g, e]] + lags
    }
    return(true)
  }
  pmiss <- .edt_event_matrix(pars$pmiss, NROW(pars$perror), n_e)
  perror <- .edt_event_matrix(pars$perror, NROW(pars$perror), n_e)
  # Without censoring the likelihood takes which events are recorded as
  # given, so the replicates do too.
  keep_pattern <- isTRUE(pars$pmiss_fixed) && .edt_is_inf(tobs) &&
    .edt_is_inf(tcens)
  draw_recorded <- function(ss) {
    true <- draw_true(ss)
    happened <- !is.na(true) & true <= tobs & sweep(true, 2, seen, "<=")
    recorded <- if (keep_pattern) {
      happened & matrix(!is.na(dates), length(ss), n_e, byrow = TRUE)
    } else {
      happened &
        matrix(stats::runif(length(ss) * n_e) >= pmiss[ss, ], length(ss), n_e)
    }
    return(list(true = true, recorded = recorded))
  }
  # Only individuals whose entry event has happened and who have a recorded
  # date are in the line list.
  out_of_list <- function(x) {
    late <- if (entry > 0L) x$true[, entry] > tobs else FALSE
    return(late | rowSums(x$recorded) == 0)
  }
  x <- draw_recorded(draws)
  for (attempt in seq_len(max_tries)) {
    redo <- which(out_of_list(x))
    if (length(redo) == 0) break
    y <- draw_recorded(draws[redo])
    x$true[redo, ] <- y$true
    x$recorded[redo, ] <- y$recorded
  }
  recorded <- x$recorded
  error <- recorded &
    matrix(stats::runif(n_s * n_e) < perror[draws, , drop = FALSE], n_s, n_e)
  out <- ifelse(recorded, x$true, NA_integer_)
  n_err <- sum(error)
  if (n_err > 0) {
    cells <- which(error, arr.ind = TRUE)
    s <- draws[cells[, 1]]
    # Days a wrong date of each event falls on, from the first of the window.
    ew_e <- vapply(seq_len(n_e), function(e) {
      return(.edt_wrong_window(ewin, tref, tobs, tcens, limited[e]))
    }, numeric(1))
    ew <- ew_e[cells[, 2]]
    first <- err_end - ewin + 1L
    wrong <- if (all(ew == ewin)) {
      err_end - sample.int(ewin, n_err, replace = TRUE) + 1L
    } else {
      first + ceiling(stats::runif(n_err) * ew) - 1L
    }
    # Draws of each window length apart, as a kernel stays within its window.
    idx <- which(error)
    for (w in unique(ew)) {
      at <- which(ew == w)
      out[idx[at]] <- .edt_draw_wrong(
        wrong[at], out[idx[at]], first, first + w - 1L,
        .edt_error_parts(pars),
        .edt_error_theta(pars, NROW(pars$perror))[s[at], , drop = FALSE],
        rep_len(pars$errorscale, NROW(pars$perror))[s[at]],
        rep_len(pars$errorsd, NROW(pars$perror))[s[at]],
        min(pars$error_reach, w - 1L)
      )
    }
  }
  error[!recorded] <- NA
  attr(out, "error") <- error
  return(out)
}

#' Draw wrong dates from an error family
#'
#' Each wrong date takes an error family with the mixing weights `theta`.
#' A uniform wrong date keeps its draw from `wrong`. A kernel moves the true
#' date by `k` days, for `k` from `1` to `W` within `first` to `last`, as
#' in [.edt_kernel()].
#'
#' @param wrong Wrong dates drawn uniformly.
#' @param true True dates.
#' @param first,last First and last day a wrong date can take.
#' @param kinds The error families, as in [epidisttree_family()].
#' @param theta A date by family matrix of mixing weights.
#' @param errorscale,errorsd Kernel parameters, one per date. `NULL` when
#'   the kernel is not in `kinds`.
#' @param W Largest shift of a kernel.
#' @return Wrong dates, one per true date.
#' @keywords internal
.edt_draw_wrong <- function(wrong, true, first, last, kinds, theta,
                            errorscale, errorsd, W) {
  # No random numbers are drawn with uniform errors alone.
  if (identical(kinds, "uniform")) {
    return(wrong)
  }
  n <- length(true)
  part <- if (length(kinds) == 1L) {
    rep(1L, n)
  } else {
    vapply(seq_len(n), function(j) {
      return(sample.int(length(kinds), 1, prob = theta[j, ]))
    }, integer(1))
  }
  for (j in which(kinds[part] != "uniform")) {
    days <- (true[j] - W):(true[j] + W)
    k <- abs(days - true[j])
    lw <- if (kinds[part[j]] == "laplace") {
      -k / errorscale[j]
    } else {
      -k^2 / (2 * errorsd[j]^2)
    }
    w <- exp(lw) * (k >= 1 & days >= first & days <= last)
    # A one-day window leaves a kernel no day, and the likelihood gives the
    # kernel no weight there, so the date stays uniform.
    if (sum(w) > 0) {
      wrong[j] <- days[sample.int(length(days), 1, prob = w)]
    }
  }
  return(wrong)
}

#' The reach of a fit's error kernel
#' @param reach The `edt_error_reach` of the fit's Stan data, or `NULL`.
#' @param info The model settings, as from [.edt_family_info()].
#' @return `reach`, or the reach in `info` without it.
#' @keywords internal
.edt_error_or_default_reach <- function(reach, info) {
  if (is.null(reach)) {
    return(info$error_reach)
  }
  return(reach)
}

#' The inputs of one row of a `brmsprep` for the `epidisttree` likelihood
#'
#' @inheritParams epidisttree-predict
#' @param cache An environment of delay pmfs, as in [.edt_row_pars()].
#' @return A list with the recorded `dates` (relative to the anchor, `NA`
#'   where unrecorded), `g`, `tobs`, `tref`, `win`, the count `n`, the
#'   `entry` event index (`0` for the root), the
#'   parameters `pars` as used by [.edt_upward()] and the model `info`.
#' @keywords internal
.edt_prep_row <- function(i, prep, cache = .edt_cache_of(prep)) {
  info <- .edt_family_info(prep)
  cols <- .edt_vint_cols(info$structure)
  vint <- vapply(
    seq_along(cols), function(j) prep$data[[paste0("vint", j)]][i],
    numeric(1)
  )
  names(vint) <- cols
  dates <- unname(vint[paste0("edt_d", seq_along(info$structure$events))])
  dates[dates == .edt_missing_date] <- NA
  upper <- unname(vint[paste0("edt_u", seq_along(info$structure$events))])
  upper[upper == .edt_missing_date] <- NA
  return(list(
    dates = dates, upper = upper, g = vint[["edt_pathway"]],
    tobs = vint[["edt_tobs"]],
    tref = vint[["edt_tref"]], win = vint[["edt_win"]],
    ewin = vint[["edt_ewin"]], tcens = vint[["edt_tcens"]],
    n = prep$data$vreal1[i], row = i,
    entry = .edt_entry_index(info$entry, info$structure),
    pars = .edt_row_pars(prep, i, cache), info = info
  ))
}

#' The cache shared by the rows of a call
#'
#' The row methods are called once per row with the same `prep`, so the
#' delay pmfs of every row are built on the first row and found again by
#' the rows that follow. The cache is the environment `edt_cache` of `prep`
#' where the package prepares it, and otherwise the one held by the family
#' for `brms` calls, which pass the row methods nothing else. It holds the
#' pmfs of one `prep` only. It is emptied when its `prep` changes, see
#' [.edt_cache_sync()], and by the row methods after the last row.
#' @inheritParams epidisttree-predict
#' @return An environment, or `NULL` for a family without one, when each
#'   row builds its own pmfs.
#' @keywords internal
.edt_cache_of <- function(prep) {
  if (!is.null(prep$edt_cache)) {
    return(prep$edt_cache)
  }
  return(prep$family$edt_cache)
}

#' Empty a cache unless it holds the pmfs of this `prep`
#'
#' The parameters and data of `prep` are compared by value, which is quick for
#' the same object. Without covariates the parameters of two sets of rows can
#' be the same.
#' @param cache An environment from [.edt_cache_of()], or `NULL`.
#' @inheritParams epidisttree-predict
#' @return `cache`, invisibly.
#' @keywords internal
.edt_cache_sync <- function(cache, prep) {
  stamp <- list(prep$dpars, prep$data)
  if (is.null(cache) || identical(cache$stamp, stamp)) {
    return(invisible(cache))
  }
  .edt_cache_clear(cache)
  cache$stamp <- stamp
  return(invisible(cache))
}

#' Empty a cache
#' @param cache An environment from [.edt_cache_of()], or `NULL`.
#' @return `NULL`, invisibly.
#' @keywords internal
.edt_cache_clear <- function(cache) {
  if (!is.null(cache)) {
    rm(list = ls(cache, all.names = TRUE), envir = cache)
  }
  return(invisible(NULL))
}

#' A distributional parameter on every row
#' @inheritParams epidisttree-predict
#' @param dpar Parameter name.
#' @return A draws by rows matrix.
#' @keywords internal
.edt_dpar_rows <- function(prep, dpar) {
  x <- .edt_whole_dpar(prep, dpar)
  if (!is.matrix(x) || ncol(x) == 1L) {
    x <- matrix(x, prep$ndraws, prep$nobs)
  }
  return(x)
}

#' The delay pmf of one row
#'
#' The pmfs of every row are built together on the first row, one for each
#' set of rows with the same parameter draws, and kept in `cache`. Without a
#' cache the pmf of the row is built alone.
#' @inheritParams epidisttree-predict
#' @param k The delay.
#' @param cache An environment from [.edt_cache_of()], or `NULL`.
#' @return A draws by days matrix.
#' @keywords internal
.edt_delay_pmf <- function(prep, k, i, cache) {
  info <- .edt_family_info(prep)
  spec <- info$spec
  delay_dist <- info$delays$dist[k]
  max_delay <- info$max_delay
  with_pg <- "pgrowth" %in% spec$dpars
  if (is.null(cache)) {
    dp <- lapply(spec$delay[[k]], function(x) .edt_get_dpar(prep, x, i))
    pg <- if (with_pg) .edt_get_dpar(prep, "pgrowth", i)
    return(.edt_pmf(delay_dist, dp, max_delay[k], max(max_delay), pg))
  }
  .edt_cache_sync(cache, prep)
  strata <- cache$strata[k][[1]]
  if (is.null(strata)) {
    strata <- .edt_delay_strata(prep, k)
    cache$strata[[k]] <- strata
  }
  return(strata$pmf[[strata$index[i]]])
}

#' The delay pmfs of every row of a `prep`
#'
#' Rows with the same parameter draws share a pmf, as in the Stan code, so
#' the number of pmfs built is the number of distinct rows of parameters.
#' @inheritParams epidisttree-predict
#' @param k The delay.
#' @return A list with `index`, the pmf of each row, and `pmf`, a list of
#'   draws by days matrices.
#' @keywords internal
.edt_delay_strata <- function(prep, k) {
  info <- .edt_family_info(prep)
  spec <- info$spec
  max_delay <- info$max_delay
  nd <- prep$ndraws
  pars <- lapply(spec$delay[[k]], .edt_dpar_rows, prep = prep)
  if ("pgrowth" %in% spec$dpars) {
    pars <- c(pars, list(.edt_dpar_rows(prep, "pgrowth")))
  }
  hash <- vapply(seq_len(prep$nobs), function(i) {
    return(rlang::hash(lapply(pars, function(m) m[, i])))
  }, character(1))
  first <- which(!duplicated(hash))
  index <- match(hash, hash[first])
  # One call builds every pmf, each stratum a block of draws.
  stacked <- lapply(pars, function(m) as.numeric(m[, first]))
  n_dpar <- length(spec$delay[[k]])
  pmf <- .edt_pmf(
    info$delays$dist[k], stacked[seq_len(n_dpar)], max_delay[k],
    max(max_delay), if (length(stacked) > n_dpar) stacked[[n_dpar + 1L]]
  )
  return(list(
    index = index,
    pmf = lapply(seq_along(first), function(s) {
      return(pmf[(s - 1L) * nd + seq_len(nd), , drop = FALSE])
    })
  ))
}

#' The `epidisttree` parameters of one row
#'
#' @inheritParams epidisttree-predict
#' @param cache An environment of delay pmfs, from [.edt_cache_of()].
#' @return A list with `pmf`, `perror`, `pmiss` and `pgrowth` as used by
#'   [.edt_upward()]. `perror` and `pmiss` are draw by event matrices when
#'   an offset is not fixed at `0` (see [.edt_event_prob()]), and vectors
#'   of draws otherwise.
#' @keywords internal
.edt_row_pars <- function(prep, i, cache = .edt_cache_of(prep)) {
  info <- .edt_family_info(prep)
  spec <- info$spec
  delays <- info$delays
  max_delay <- info$max_delay
  pg <- if ("pgrowth" %in% spec$dpars) {
    .edt_get_dpar(prep, "pgrowth", i)
  }
  pmf <- lapply(seq_len(nrow(delays)), .edt_delay_pmf,
    prep = prep, i = i, cache = cache
  )
  perror <- .edt_event_prob(prep, "perror", spec$offsets$perror, i)
  n_s <- NROW(perror)
  err <- spec$error
  if (is.null(err)) err <- .edt_error_dpars("uniform")
  kinds <- .edt_error_or_uniform(info$error)
  size <- function(dp) {
    if (!dp %in% spec$dpars) {
      return(NULL)
    }
    return(.edt_get_dpar(prep, dp, i))
  }
  return(list(
    error_kinds = kinds,
    # Softmax of the mixing weights, with the first family as reference.
    errortheta = if (length(kinds) > 1L) {
      .edt_softmax_theta(vapply(err$theta[-1], function(dp) {
        return(.edt_get_dpar(prep, dp, i))
      }, numeric(n_s)))
    },
    errorscale = size("errorscale"),
    errorsd = size("errorsd"),
    # The fit's Stan data hold the reach set from its prior.
    error_reach = .edt_error_or_default_reach(prep$data$edt_error_reach, info),
    pmf = lapply(pmf, function(m) {
      return(m[rep_len(seq_len(nrow(m)), n_s), , drop = FALSE])
    }),
    perror = perror,
    pmiss = .edt_event_prob(prep, "pmiss", spec$offsets$pmiss, i),
    pmiss_fixed = .edt_pmiss_fixed(prep, spec$offsets$pmiss),
    pgrowth = pg,
    lroot = if ("lroot" %in% spec$dpars) {
      .edt_root_curve(prep, cache, i)
    } else if (!is.null(info$root_lq)) {
      matrix(info$root_lq, n_s, length(info$root_lq), byrow = TRUE)
    }
  ))
}

#' The log root curve of a row of a `brmsprep`
#'
#' The curve is the `lroot` distributional parameter on the rows that hold
#' the days of the row's root curve, which have an `edt_unit` of zero (see
#' [.edt_window_rows()]). It is normalised over the window for each draw.
#' @param prep A `brmsprep` object.
#' @param cache An environment that keeps each curve of the last `prep`, as
#'   rows of one curve share it.
#' @param i The row.
#' @return A draw by day matrix of the log root prior over the root window.
#' @keywords internal
.edt_root_curve <- function(prep, cache = .edt_cache_of(prep), i = 1L) {
  if (is.null(cache)) cache <- new.env()
  if (!identical(cache$lroot_prep, prep$dpars$lroot) ||
    !identical(cache$lroot_ndraws, prep$ndraws)) {
    cache$lroot <- list()
    cache$lroot_all <- NULL
    cache$lroot_prep <- prep$dpars$lroot
    cache$lroot_ndraws <- prep$ndraws
  }
  curves <- prep$data[[.edt_vint_name(prep, "edt_curve")]]
  key <- as.character(curves[i])
  if (!is.null(cache$lroot[[key]])) {
    return(cache$lroot[[key]])
  }
  days <- .edt_window_days(prep, curves[i])
  # brms evaluates some terms, such as Gaussian processes, on every row at
  # once, so the predictor is taken for every row and kept for all curves.
  if (is.null(cache$lroot_all)) {
    cache$lroot_all <- matrix(
      brms::get_dpar(prep, "lroot"),
      nrow = prep$ndraws
    )
  }
  lr <- cache$lroot_all[, days, drop = FALSE]
  mx <- apply(lr, 1, max)
  cache$lroot[[key]] <- lr - (mx + log(rowSums(exp(lr - mx))))
  return(cache$lroot[[key]])
}

#' Name of an integer row column in the data of a `brmsprep`
#' @param prep A `brmsprep` object.
#' @param col One of the columns in [.edt_vint_cols()].
#' @return The name `brms` gives it, such as `"vint1"`.
#' @keywords internal
.edt_vint_name <- function(prep, col) {
  cols <- .edt_vint_cols(.edt_family_info(prep)$structure)
  return(paste0("vint", match(col, cols)))
}

#' A probability of each event on one row of a `brmsprep`
#'
#' The shared probability, moved for each event by its offset on the logit
#' scale, as in the Stan code. Events whose offset is fixed at `0` take the
#' shared probability as it is.
#' @param prep A `brmsprep` object.
#' @param dpar The shared parameter, `"perror"` or `"pmiss"`.
#' @param offsets The offset parameter of each event, in event order.
#' @param i Row.
#' @return A vector of draws when every offset is fixed at `0`, and a draw
#'   by event matrix otherwise.
#' @keywords internal
.edt_event_prob <- function(prep, dpar, offsets, i) {
  p <- .edt_get_dpar(prep, dpar, i)
  free <- !vapply(offsets, .edt_zero_dpar, logical(1), prep = prep)
  if (!any(free)) {
    return(p)
  }
  out <- matrix(p, length(p), length(offsets))
  for (e in which(free)) {
    out[, e] <- stats::plogis(
      stats::qlogis(p) + .edt_get_dpar(prep, offsets[e], i)
    )
  }
  colnames(out) <- offsets
  return(out)
}

#' Whether a parameter of a `brmsprep` is fixed at zero
#'
#' `brms` keeps a parameter the formula fixes as its value, and one it
#' estimates as a list, as tested by [.edt_is_zero()].
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @return `TRUE` or `FALSE`. Errors if `prep` lacks the parameter.
#' @keywords internal
.edt_zero_dpar <- function(dpar, prep) {
  x <- prep$dpars[[dpar]]
  if (is.null(x)) {
    cli_abort("{.val {dpar}} is not in {.arg prep}.")
  }
  return(.edt_is_zero(x))
}

#' Whether a `brmsprep` fixes the missingness probability of every event
#'
#' True when `pmiss` is one fixed value and every per-event offset of it is
#' fixed at `0`.
#' @param prep A `brmsprep` object.
#' @param offsets The `pmiss` offset of each event.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_pmiss_fixed <- function(prep, offsets) {
  return(
    .edt_fixed_dpar(prep$dpars$pmiss) &&
      all(vapply(offsets, .edt_zero_dpar, logical(1), prep = prep))
  )
}

#' Whether a distributional parameter of a `brmsprep` is fixed
#'
#' `brms` gives a parameter the formula fixes as a plain vector, with one
#' value for each draw. A parameter with a formula is a list or a matrix
#' with a column for each row.
#' @param x One element of `prep$dpars`.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_fixed_dpar <- function(x) {
  return(is.numeric(x) && is.null(dim(x)))
}
