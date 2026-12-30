#' Name of the primary event distribution within a day
#'
#' The name in `epidist`'s primary event registry (see
#' [epidist::epidist_primary()]). A root curve is uniform within each day.
#' @param data An `epidisttree` model data set.
#' @return `"expgrowth"` or `"uniform"`.
#' @keywords internal
.edt_primary_name <- function(data) {
  if (identical(attr(data, "primary"), "expgrowth")) {
    return("expgrowth")
  }
  return("uniform")
}

#' The primary event distribution within a day, with its arguments
#'
#' @param growth Growth rates of an exponential growth primary event
#'   distribution, or `NULL` for a uniform one.
#' @return The entry of [epidist::epidist_primary()], with `values`, its
#'   arguments as a named list.
#' @keywords internal
.edt_primary <- function(growth = NULL) {
  growing <- !is.null(growth)
  primary <- epidist::epidist_primary(if (growing) "expgrowth" else "uniform")
  values <- if (growing) list(growth) else list()
  primary$values <- stats::setNames(values, primary$args)
  return(primary)
}

#' Daily delay pmfs for a set of draws
#'
#' @param family Delay family name.
#' @param dpars A list of vectors of the delay's parameters, in family order.
#' @param D Maximum delay. The pmf covers `0` to `D - 1` days.
#' @param width Number of days returned. Days from `D` on are zero.
#' @param pgrowth Optional vector of growth rates for an exponential growth
#'   primary event distribution.
#' @return A matrix with one row per draw and `width` columns.
#' @keywords internal
.edt_pmf <- function(family, dpars, D, width = D, pgrowth = NULL) {
  n <- length(dpars[[1]])
  delay_dist <- epidist::epidist_family_dist(family)
  pars_d <- delay_dist$args(stats::setNames(dpars, delay_dist$dpars))
  p_exact <- if (delay_dist$name == "gengamma") .edt_pgengamma else delay_dist$p
  below <- do.call(p_exact, c(list(rep(D, n)), pars_d, list(log.p = TRUE)))
  rare <- !is.na(below) & below < log(1e-100)
  pmf <- matrix(0, n, width)
  for (s in which(rare)) {
    pmf[s, seq_len(D)] <- .edt_log_scale_pmf(
      p_exact, lapply(pars_d, function(x) x[s]), D, pgrowth[s]
    )
  }
  if (all(rare)) {
    return(pmf)
  }
  each <- function(x) rep(x[!rare], each = D)
  primary <- .edt_primary(pgrowth)
  # The input checks draw random numbers, which would make the draws of a
  # call depend on how many pmfs it had already built.
  common <- do.call(primarycensored::dpcens, c(
    list(
      x = rep(0:(D - 1), sum(!rare)), pdist = delay_dist$p, pwindow = 1,
      swindow = 1, L = 0, D = D, dprimary = primary$ddist,
      primary_args = lapply(primary$values, each), check = FALSE
    ),
    lapply(pars_d, each)
  ))
  pmf[!rare, seq_len(D)] <- matrix(common, ncol = D, byrow = TRUE)
  return(pmf)
}

#' Daily delay pmf of a delay that is nearly always over its maximum
#'
#' The probability of a delay below `D` can be too small for a difference of
#' distribution functions, or for a number at all, though the pmf given that
#' the delay is below `D` is not. As in Stan, this works with logs.
#' @param p Distribution function of the delay, with a `log.p` argument.
#' @param args Named list of the parameters of `p`, one value each.
#' @inheritParams .edt_pmf
#' @param pgrowth Growth rate of the primary event, or `NULL`.
#' @return A vector of `D` probabilities.
#' @keywords internal
.edt_log_scale_pmf <- function(p, args, D, pgrowth = NULL) {
  nodes <- .edt_node_weights(20L, pgrowth)
  # The log probability of a delay below each day from each time in the day.
  lp <- outer(seq_len(D), nodes$u, function(d, u) {
    return(do.call(p, c(list(d - u), args, list(log.p = TRUE))))
  })
  lcdf <- .edt_row_log_sum_exp(sweep(lp, 2, log(nodes$w[1, ]), "+"))
  return(diff(c(0, exp(lcdf - lcdf[D]))))
}

#' One row of the data under one pathway, as the likelihood reads it
#'
#' Everything the likelihood of an individual depends on. [.edt_upward()] and
#' the functions that use its beliefs take this list. The row of an individual
#' with several possible pathways is repeated for each, with that pathway's
#' index and parameters (see [.edt_row_pathways()]).
#'
#' @param dates Integer vector of recorded dates relative to the anchor,
#'   `NA` where unrecorded.
#' @param g Index of the pathway.
#' @param tobs,tref,win Observation time, first day of the root window and
#'   number of days in it, as in the prepared data. `tobs` is `Inf`, or at
#'   least `.edt_inf_time`, for no censoring.
#' @param pars A list with `pmf` (a list of draw by day matrices, one per
#'   delay), `perror` and `pmiss` (each a vector of draws, or a draw by
#'   event matrix when they differ by event), `pgrowth`
#'   (`NULL` without a growth prior) and `lroot` (`NULL` without a root
#'   curve; otherwise a draw by day matrix of the log root prior over the
#'   root window, normalised over it).
#'   With `nodes` (see [.edt_node_pars()]) an event whose time within its
#'   day is shared by two or more delays and that is unrecorded between
#'   records is integrated over that time at the nodes, and its beliefs are
#'   a list with a matrix for each node.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param D Maximum delay, one for every delay or one per delay. Each pmf in
#'   `pars` covers the largest.
#' @param entry Index of the event that puts an individual in the line list,
#'   or `0` for the root. An unrecorded entry event must have happened by
#'   `tobs`. The likelihood is divided by the probability that it has and
#'   that at least one date is recorded (see [.edt_cond_lnorm()]).
#' @param ewin Number of days from `tref` a wrong date can fall on. It is
#'   `win` unless the row is not censored, when wrong dates can fall after
#'   the last possible root. With a last contact before `tobs`, the wrong
#'   date of every event but the entry event falls on a day up to `tcens`
#'   (see [.edt_wrong_window()]).
#' @param tcens Last contact time, on or before `tobs`. It is the last day
#'   an event of the row can be recorded. Events can happen after it, but
#'   they are not recorded. An unrecorded event after it may or may not have
#'   happened, so it carries no evidence beyond having happened, or not yet,
#'   by `tobs`. This holds for the root and the entry event too. The entry
#'   event must still have happened by `tobs`. Every recorded date except the
#'   entry event's is on or before it, so a wrong record of any other event
#'   comes from an event that happened by `tcens`. The entry event puts the
#'   row in the line list, so its wrong record needs only to come from `tobs`.
#'   A correct record, the root window and the normalising constant use
#'   `tobs`.
#' @param upper Integer vector of the last day of each recorded date, as
#'   `dates`. A date known only to a range of days has the range's last day
#'   here and its first in `dates`. Its true date is a day of the range, or
#'   the record is wrong. `dates` by default, a single day.
#' @param n Number of individuals with these dates.
#' @param row The row of the data that `pars` holds the parameters of.
#' @return A list with an element for each argument.
#' @keywords internal
.edt_row <- function(dates, g, tobs, tref, win, pars, st, D, entry = 0L,
                     ewin = win, tcens = tobs, upper = dates, n = 1,
                     row = 1L) {
  return(list(
    dates = dates, g = g, tobs = tobs, tref = tref, win = win, pars = pars,
    st = st, D = D, entry = entry, ewin = ewin, tcens = tcens, upper = upper,
    n = n, row = row
  ))
}

#' Upward pass of the `epidisttree` likelihood for one individual
#'
#' The likelihood of [.edt_messages()], given that the individual is in the
#' line list.
#' @param rw A row, from [.edt_row()].
#' @return The output of [.edt_messages()], with the log-likelihood per draw
#'   as `loglik` and the log normalising constant it was divided by as `lnorm`
#'   (see [.edt_cond_lnorm()]).
#' @keywords internal
.edt_upward <- function(rw) {
  up <- .edt_messages(rw)
  lnorm <- .edt_cond_lnorm(
    rw$pars, rw$g, rw$entry, rw$st, rw$D, rw$win, rw$tobs
  )
  return(c(list(loglik = up$ltotal - lnorm, lnorm = lnorm), up))
}

#' Beliefs about the true dates of one individual
#'
#' An R version of the messages of the Stan likelihood on a daily grid that
#' spans the whole root window, vectorised over draws. Every node, leaves
#' included, is convolved on the grid, which makes it an independent check of
#' the closed forms used in Stan. The beliefs it returns are used to sample
#' the true dates.
#'
#' @inheritParams .edt_upward
#' @return A list with the log of the unnormalised likelihood per draw as
#'   `ltotal`, the grid, the beliefs and `p_error`. That holds, for each
#'   recorded event, a draw by day matrix over the days of its record, with
#'   the probability that the record is wrong when the true date is that day.
#' @keywords internal
.edt_messages <- function(rw) {
  dates <- rw$dates
  upper <- rw$upper
  g <- rw$g
  tobs <- rw$tobs
  tref <- rw$tref
  win <- rw$win
  tcens <- rw$tcens
  entry <- rw$entry
  pars <- rw$pars
  st <- rw$st
  n_s <- NROW(pars$perror)
  obs <- st$active[g, ] == 1L & !is.na(dates)
  limits <- .edt_limits(rw$D, st)
  span <- .edt_path_limit(st, limits)[g]
  # The root can fall on any day of its window, up to the observation time.
  # A wrong date lets it fall far from every record.
  tc <- min(tref + win - 1L, tobs)
  lo <- min(tref, min(dates[obs]) - span)
  days <- lo:(max(tc, max(upper[obs])) + span)
  n <- length(days)
  pe <- .edt_event_matrix(pars$perror, n_s, length(dates))
  pmiss <- .edt_event_matrix(pars$pmiss, n_s, length(dates))
  evidence <- function(e) {
    kept <- 1 - pmiss[, e]
    if (obs[e]) {
      # A wrong record comes from an event that happened by the last contact
      # and is dated on a day up to it. The entry event is seen by
      # definition, so it only needs to have happened by `tobs`, and its
      # wrong date can be any day of the window.
      limited <- .edt_is_limited(e, entry, ord[1])
      seen <- if (limited) tcens else tobs
      ew <- .edt_wrong_window(rw$ewin, tref, tobs, tcens, limited)
      # A wrong record of a range is a wrong record of its mean day.
      wrong <- .edt_wrong(dates[e], days, tref, ew, pars)
      if (upper[e] > dates[e]) {
        for (y in (dates[e] + 1L):upper[e]) {
          wrong <- wrong + .edt_wrong(y, days, tref, ew, pars)
        }
        wrong <- wrong / (upper[e] - dates[e] + 1L)
      }
      ev <- kept * pe[, e] * wrong *
        matrix(as.numeric(days <= seen), n_s, n, byrow = TRUE)
      # An interval is right on each of its days.
      at <- which(days >= dates[e] & days <= upper[e])
      wrong_at <- ev[, at, drop = FALSE]
      right_at <- kept * (1 - pe[, e])
      ev[, at] <- wrong_at + right_at
      return(list(ev = ev, p_error = wrong_at / (wrong_at + right_at)))
    }
    # The recording of any unrecorded event is censored at `tcens`. The
    # entry event must still have happened by `tobs`.
    ev <- outer(pmiss[, e], as.numeric(days <= tcens)) +
      matrix(
        as.numeric(days > tcens & (days <= tobs | e != entry)),
        n_s, n,
        byrow = TRUE
      )
    return(list(ev = ev))
  }
  ord <- .edt_pathway_events(st, g)
  bel <- vector("list", length(dates))
  p_error <- vector("list", length(dates))
  # With `pars$nodes` the events whose time within the day is integrated
  # carry one message per node. Every other event has the one.
  within_day <- if (is.null(pars$nodes)) {
    rep(FALSE, length(dates))
  } else {
    .edt_within_day_events(g, st, obs, pars$nodes$sides %||% 2L)
  }
  n_node <- function(e) {
    return(if (within_day[e]) length(pars$nodes$u) else 1L)
  }
  incoming <- lapply(seq_along(dates), function(e) {
    return(replicate(n_node(e), matrix(1, n_s, n), simplify = FALSE))
  })
  for (e in rev(ord[-1])) {
    evidence_e <- evidence(e)
    p_error[e] <- list(evidence_e$p_error)
    bel[[e]] <- lapply(incoming[[e]], function(x) {
      return(evidence_e$ev * x)
    })
    k <- st$pdelay[g, e]
    p <- st$parent[g, e]
    kern <- .edt_kernel_of(pars, k, within_day[p], within_day[e], limits[k])
    msg <- .edt_lag_messages(kern, bel[[e]], n_node(p), limits[k], n_s, n)
    incoming[[p]] <- Map(function(a, b) {
      return(a * b)
    }, incoming[[p]], msg)
  }
  r <- ord[1]
  root_prior <- .edt_root_weight(days, tref, win, pars)
  root_prior[, days > tc] <- 0
  evidence_r <- evidence(r)
  p_error[r] <- list(evidence_r$p_error)
  bel[[r]] <- lapply(incoming[[r]], function(x) {
    return(evidence_r$ev * x * root_prior)
  })
  root_total <- 0
  for (i in seq_len(n_node(r))) {
    wi <- if (within_day[r]) pars$nodes$w[, i] else 1
    root_total <- root_total + wi * rowSums(bel[[r]][[i]])
  }
  # Beliefs are one matrix for each event without nodes.
  bel <- lapply(bel, function(b) {
    return(if (length(b) == 1L) b[[1]] else b)
  })
  return(list(
    ltotal = log(root_total), grid = days, bel = bel, order = ord,
    obs = obs, p_error = p_error
  ))
}

#' Messages from a child event to its parent
#'
#' For each node `i` of the parent, the sum over the child's nodes `j` and
#' the lags `d` of `kern[, d + 1, i, j]` times the child's belief `d` days
#' later, with beliefs after the last day zero. The belief of a leaf takes few
#' values over the days, as it changes only at its record and the observation
#' time. Each run of days with one value then adds that value times the
#' kernel's mass over the run. A belief that changes on many days is summed
#' over the lags, one lag at a time over every day and draw.
#' @param kern Array of draws, lags, parent nodes and child nodes.
#' @param bel List of draw by day matrices, one for each child node.
#' @param n_p Number of parent nodes.
#' @param D Number of lags in the kernel.
#' @param n_s Number of draws.
#' @param n Number of days.
#' @return A list of draw by day matrices, one for each parent node.
#' @keywords internal
.edt_lag_messages <- function(kern, bel, n_p, D, n_s, n) {
  n_d <- min(D, n)
  msg <- replicate(n_p, matrix(0, n_s, n), simplify = FALSE)
  for (j in seq_along(bel)) {
    b <- bel[[j]]
    changes <- .colSums(
      b[, -1L, drop = FALSE] != b[, -n, drop = FALSE], n_s, n - 1L
    )
    from <- c(1L, which(changes > 0) + 1L)
    len <- diff(c(from, n + 1L))
    # The days added up over the runs, against those over the lags. A day
    # takes about twice as long in a run.
    by_run <- 2 * sum(len + n_d + len * pmax(n_d - len, 0L)) < n * n_d
    k <- array(kern[, seq_len(n_d), , j], c(n_s, n_d, n_p))
    msg <- if (by_run) {
      .edt_run_messages(msg, k, b, from)
    } else {
      .edt_day_messages(msg, k, b)
    }
  }
  return(msg)
}

#' Messages from a belief with few values
#'
#' @param msg List of draw by day matrices to add the messages to, one for
#'   each parent node.
#' @param k Array of draws, lags and parent nodes of the kernel.
#' @param b Draw by day matrix of the belief.
#' @param from The first day of each run of days on which `b` does not change.
#' @return `msg` with the messages added.
#' @keywords internal
.edt_run_messages <- function(msg, k, b, from) {
  n_d <- ncol(k)
  to <- c(from[-1L] - 1L, ncol(b))
  # The days that reach each run, and the first and last lag that do so.
  runs <- lapply(seq_along(from), function(q) {
    at <- max(1L, from[q] - n_d + 1L):to[q]
    lo <- pmax(from[q] - at, 0L) + 1L
    hi <- pmin(to[q] - at + 1L, n_d)
    return(list(at = at, lo = lo, hi = hi, value = b[, from[q]]))
  })
  return(lapply(seq_along(msg), function(i) {
    x <- matrix(k[, , i], nrow(b), n_d)
    # The mass up to each lag and from each lag on. A mass between two lags
    # is summed, as a difference would lose the digits of a far tail.
    up <- down <- x
    for (d in seq_len(n_d)[-1L]) {
      up[, d] <- up[, d - 1L] + x[, d]
      down[, n_d - d + 1L] <- down[, n_d - d + 2L] + x[, n_d - d + 1L]
    }
    out <- msg[[i]]
    for (r in runs) {
      lo <- r$lo
      mass <- matrix(0, nrow(b), length(lo))
      whole <- lo == 1L
      tail_only <- !whole & r$hi == n_d
      mass[, whole] <- up[, r$hi[whole]]
      mass[, tail_only] <- down[, lo[tail_only]]
      between <- which(!whole & !tail_only)
      while (length(between) > 0) {
        mass[, between] <- mass[, between] + x[, lo[between]]
        lo[between] <- lo[between] + 1L
        between <- between[lo[between] <= r$hi[between]]
      }
      out[, r$at] <- out[, r$at] + r$value * mass
    }
    return(out)
  }))
}

#' Messages from a belief that changes on many days
#'
#' @inheritParams .edt_run_messages
#' @return `msg` with the messages added.
#' @keywords internal
.edt_day_messages <- function(msg, k, b) {
  # The draws run fastest, then the days, so a lag is one slice and the
  # kernel of a draw recycles over the days.
  len <- length(b)
  pad <- c(b, numeric(nrow(b) * ncol(k)))
  for (d in seq_len(ncol(k))) {
    skip <- (d - 1L) * nrow(b)
    later <- pad[(skip + 1L):(skip + len)]
    for (i in seq_along(msg)) {
      msg[[i]] <- msg[[i]] + k[, d, i] * later
    }
  }
  return(msg)
}

#' Probability of a wrong date given the true date
#'
#' A mixture of the error families of [epidisttree_family()], with weights
#' `pars$errortheta`. A uniform wrong date has probability `1 / win`. A
#' kernel is [.edt_kernel()] with shifts of up to `pars$error_reach` days,
#' capped at `win - 1`.
#'
#' @inheritParams .edt_row
#' @param y The recorded date.
#' @param u True dates.
#' @return A draw by true date matrix.
#' @keywords internal
.edt_wrong <- function(y, u, tref, win, pars) {
  n_s <- NROW(pars$perror)
  kinds <- .edt_error_parts(pars)
  theta <- .edt_error_theta(pars, n_s)
  W <- min(pars$error_reach, win - 1L)
  out <- matrix(0, n_s, length(u))
  for (c in seq_along(kinds)) {
    f <- if (kinds[c] == "uniform") {
      1 / win
    } else {
      .edt_kernel(y, u, tref, win, .edt_kernel_lw(pars, kinds[c], n_s), W)
    }
    out <- out + theta[, c] * f
  }
  return(out)
}

#' Whether the last contact date limits when an event can be recorded
#'
#' It does not limit the entry event, or the root when there is none.
#' @param e Indices of events.
#' @param entry Index of the entry event, or `0` for none.
#' @param root Index of the root.
#' @return A logical vector.
#' @keywords internal
.edt_is_limited <- function(e, entry, root) {
  return(e != if (entry == 0L) root else entry)
}

#' Days a wrong date can fall on
#'
#' A row with a last contact before its observation time records no date
#' after the last contact, so the wrong date of an event other than the entry
#' event falls on a day from `tref` up to `tcens`. The entry event puts the
#' person in the line list, so its wrong date can fall on any day of the
#' window. A row without a last contact keeps the whole window.
#'
#' @inheritParams .edt_row
#' @param limited Whether the event is one the last contact limits, that is
#'   any event except the entry event.
#' @return The number of days from `tref`.
#' @keywords internal
.edt_wrong_window <- function(ewin, tref, tobs, tcens, limited) {
  if (!limited || tcens >= tobs) {
    return(ewin)
  }
  return(max(1L, min(ewin, tcens - tref + 1L)))
}

#' The error families of a draw list
#' @inheritParams .edt_row
#' @return `pars$error_kinds`, or `"uniform"` without it.
#' @keywords internal
.edt_error_parts <- function(pars) {
  return(pars$error_kinds %||% "uniform")
}

#' Mixing weights of the error families
#' @inheritParams .edt_row
#' @param n_s Number of draws.
#' @return A draw by family matrix of weights that sum to one.
#' @keywords internal
.edt_error_theta <- function(pars, n_s) {
  K <- length(.edt_error_parts(pars))
  if (K == 1L) {
    return(matrix(1, n_s, 1L))
  }
  return(pars$errortheta[rep_len(seq_len(nrow(pars$errortheta)), n_s), ,
    drop = FALSE
  ])
}

#' Log weights of an error kernel
#' @inheritParams .edt_row
#' @param kind `"laplace"` or `"normal"`.
#' @param n_s Number of draws.
#' @return A function of the shifts `k` giving a draw by shift matrix of log
#'   weights, from [.edt_error_kernels()].
#' @keywords internal
.edt_kernel_lw <- function(pars, kind, n_s) {
  shape <- .edt_error_kernels()[[kind]]
  s <- rep_len(pars[[shape$size]], n_s)
  return(function(k) shape$log_weight(s, k))
}

#' An error kernel
#'
#' The probability that a wrong date records the true date `u` as `y`. It is
#' proportional to the weight of the shift `|y - u|` over the days of the
#' window `1` to `W` days from `u`, and is `0` elsewhere.
#'
#' @inheritParams .edt_wrong
#' @param lw Output of [.edt_kernel_lw()].
#' @param W Largest shift in days.
#' @return A draw by true date matrix.
#' @keywords internal
.edt_kernel <- function(y, u, tref, win, lw, W) {
  tend <- tref + win - 1L
  w <- exp(lw(seq_len(W)))
  out <- matrix(0, nrow(w), length(u))
  if (y < tref || y > tend) {
    return(out)
  }
  for (j in seq_along(u)) {
    k <- abs(y - u[j])
    if (k < 1L || k > W) next
    # The shifts that keep a wrong date in the window, below and above u.
    lo <- seq_len(W) >= max(1L, u[j] - tend) & seq_len(W) <= u[j] - tref
    hi <- seq_len(W) >= max(1L, tref - u[j]) & seq_len(W) <= tend - u[j]
    z <- w %*% (as.numeric(lo) + as.numeric(hi))
    out[, j] <- w[, k] / z
  }
  return(out)
}

#' Weight of the root prior on given days
#'
#' The root prior is flat over the root window, grows at rate `pgrowth`
#' towards its last day, or follows the root curve `lroot`, the log prior of
#' each day of the window. It is zero outside the window.
#'
#' @inheritParams .edt_row
#' @param t Days relative to the anchor.
#' @return A draw by day matrix of prior probabilities.
#' @keywords internal
.edt_root_weight <- function(t, tref, win, pars) {
  n_s <- NROW(pars$perror)
  at <- t - tref + 1L
  inside <- at >= 1L & at <= win
  out <- matrix(0, n_s, length(t))
  if (!is.null(pars$lroot)) {
    out[, inside] <- exp(pars$lroot[, at[inside], drop = FALSE])
  } else if (is.null(pars$pgrowth)) {
    out[, inside] <- 1 / win
  } else {
    rho <- pars$pgrowth
    out[, inside] <- exp(
      outer(rho, at[inside] - win) - .edt_root_lnorm(rho, win)
    )
  }
  return(out)
}

#' Log probability that an individual is in the line list
#'
#' The normalising constant of the likelihood of one individual. An
#' individual is in the line list only if their entry event has happened by
#' the observation time and at least one of their dates is recorded. Its
#' probability is that of entry (see [.edt_entry_lnorm()]) less that of
#' entry with nothing recorded (see [.edt_none_recorded()]). Both average
#' over the root prior, so they depend on the delays, the missingness and
#' the growth rate only, and are the same for every individual in a stratum
#' and pathway. Without censoring every event has happened, so the
#' probability is that of at least one recorded date.
#'
#' @inheritParams .edt_row
#' @return The log probability for each draw.
#' @keywords internal
.edt_cond_lnorm <- function(pars, g, entry, st, D, win, tobs) {
  if (.edt_is_inf(tobs)) {
    n_s <- NROW(pars$perror)
    pm <- .edt_event_matrix(pars$pmiss, n_s, ncol(st$active))
    on <- st$active[g, ] == 1L
    return(log1p(-apply(pm[, on, drop = FALSE], 1, prod)))
  }
  lentry <- .edt_entry_lnorm(pars, g, entry, st, D, win)
  return(log(exp(lentry) - .edt_none_recorded(pars, g, entry, st, D, win)))
}

#' Probability of entry with no date recorded
#'
#' The upward pass of the likelihood with every date unrecorded, on days
#' before the observation time rather than on calendar days. Let `h_e(x)`
#' be the probability that nothing at or below event `e` is recorded, and
#' that the entry event has happened if it is there, given that `e` falls
#' `x` days before the observation time. An event that has happened is
#' unrecorded with probability `pmiss`, so `h_e(x)` is `pmiss` times the
#' messages from the children of `e` for `x >= 0`. After the observation
#' time nothing below `e` has happened, so `h_e(x)` is `0` if the entry
#' event is at or below `e` and `1` otherwise. Past the longest path of
#' maximum delays less one day every event has happened, and `h` at the root
#' no longer changes.
#'
#' @inheritParams .edt_row
#' @return The probability for each draw, averaged over the root falling
#'   `0` to `win - 1` days before the observation time.
#' @keywords internal
.edt_none_recorded <- function(pars, g, entry, st, D, win) {
  D <- .edt_limits(D, st)
  L <- min(win, .edt_reach(st, D)[g] + 1L)
  hr <- .edt_none_recorded_root(pars, g, entry, st, D, seq_len(L) - 1L)
  # The root falls `0` to `win - 1` days before the end of its window.
  w <- .edt_root_weight(win - seq_len(win), 0L, win, pars)
  # Beyond the last computed day the root's h is constant.
  w_after <- rowSums(w[, -seq_len(L), drop = FALSE])
  return(rowSums(w[, seq_len(L), drop = FALSE] * hr) + w_after * hr[, L])
}

#' Probability of entry with no date recorded, given the root's day
#'
#' The `h` of the root in [.edt_none_recorded()]. With a last contact before
#' the observation time, an event it limits is recorded only if it happened
#' by the last contact, `delta` days before the observation time, so it is
#' unrecorded for sure until the root is `delta` days before the observation
#' time. The days are any integers, so an infinite observation time is a
#' large day.
#'
#' @inheritParams .edt_row
#' @param D Maximum delay of each delay, from [.edt_limits()].
#' @param ys Days before the observation time the root falls, sorted, at
#'   least `0`.
#' @param delta Days from the last contact to the observation time, `0`
#'   without an earlier last contact.
#' @return A draw by day matrix, one column for each of `ys`.
#' @keywords internal
.edt_none_recorded_root <- function(pars, g, entry, st, D, ys, delta = 0L) {
  n_s <- NROW(pars$perror)
  n_e <- ncol(st$active)
  pm <- .edt_event_matrix(pars$pmiss, n_s, n_e)
  root <- st$order[g, 1]
  limited <- .edt_is_limited(seq_len(n_e), entry, root)
  thr <- ifelse(limited, delta, 0)
  # Whether the entry event is not at or below an event.
  clear <- function(e) {
    below <- vapply(.edt_children(st, g, e), clear, numeric(1))
    return((e != entry) * prod(below))
  }
  h <- function(e, y) {
    out <- matrix(1, n_s, length(y))
    rec <- y >= thr[e]
    out[, rec] <- pm[, e]
    for (k in .edt_children(st, g, e)) {
      out <- out * msg(k, y)
    }
    return(out)
  }
  msg <- function(k, y) {
    pmf <- pars$pmf[[st$pdelay[g, k]]]
    Dk <- min(D[st$pdelay[g, k]], ncol(pmf))
    yk <- sort(unique(as.vector(outer(y, seq_len(Dk) - 1L, "-"))))
    yk <- yk[yk >= 0]
    hk <- h(k, yk)
    after <- clear(k)
    out <- matrix(0, n_s, length(y))
    for (j in seq_along(y)) {
      d <- 0:min(y[j], Dk - 1L)
      p <- pmf[, d + 1L, drop = FALSE]
      out[, j] <- rowSums(p * hk[, match(y[j] - d, yk), drop = FALSE]) +
        after * (1 - rowSums(p))
    }
    return(out)
  }
  return(h(root, ys))
}

#' Log probability that the entry event has happened by the observation time
#'
#' An individual is in a line list defined by a later event, such as
#' hospital admission, only if that event happened by the observation time.
#' This is the probability of that, averaged over the root prior: the root
#' falls `u` days before the observation time with the prior's weight, and
#' the entry event follows by the sum of the delays on the path from the root
#' to it. It depends on the delays and the growth rate only, so it is the
#' same for every individual in a stratum and pathway.
#'
#' @inheritParams .edt_row
#' @return The log probability for each draw, `0` when `entry` is `0` or the
#'   root.
#' @keywords internal
.edt_entry_lnorm <- function(pars, g, entry, st, D, win) {
  n_s <- NROW(pars$perror)
  ks <- .edt_entry_path(g, entry, st)
  # The root falls `0` to `win - 1` days before the end of its window.
  w_all <- .edt_root_weight(win - seq_len(win), 0L, win, pars)
  if (length(ks) == 0) {
    # Only a root curve can give the days up to the observation time less
    # than full mass.
    if (is.null(pars$lroot)) {
      return(rep(0, n_s))
    }
    return(log(rowSums(w_all)))
  }
  path <- .edt_path_pmf(pars, ks)
  f <- .edt_lookup(.edt_row_cumsum(path), seq_len(win) - 1L, cdf = TRUE)
  return(log(rowSums(w_all * f)))
}

#' Pmf of the sum of several delays
#' @param pars Parameters of the row, from [.edt_row_pars()].
#' @param ks Indices of the delays. With none the sum is `0`.
#' @return A draw by day matrix, from day `0`.
#' @keywords internal
.edt_path_pmf <- function(pars, ks) {
  return(Reduce(
    .edt_conv_pmf, pars$pmf[ks], matrix(1, NROW(pars$perror), 1L)
  ))
}

#' Events on the path from an event up to the root
#' @param st The tree structure from [.edt_delay_structure()].
#' @param g The pathway.
#' @param e The event, or `0` for none.
#' @return Event indices, from `e` to the root, or none when `e` is `0`.
#' @keywords internal
.edt_path_up <- function(st, g, e) {
  path <- integer(0)
  while (e > 0L) {
    path <- c(path, e)
    e <- st$parent[g, e]
  }
  return(path)
}

#' Delays on the path from the root to the entry event
#' @inheritParams .edt_row
#' @return Delay indices, from the entry event up to the root.
#' @keywords internal
.edt_entry_path <- function(g, entry, st) {
  # The root has no delay into it.
  return(st$pdelay[g, utils::head(.edt_path_up(st, g, entry), -1)])
}

#' Error or missingness probabilities as a draw by event matrix
#'
#' @param x A vector of draws shared by every event, or a draw by event
#'   matrix.
#' @param n_s Number of draws.
#' @param n_e Number of events.
#' @return A draw by event matrix.
#' @keywords internal
.edt_event_matrix <- function(x, n_s, n_e) {
  if (is.matrix(x)) {
    return(x[rep_len(seq_len(nrow(x)), n_s), , drop = FALSE])
  }
  return(matrix(rep_len(x, n_s), n_s, n_e))
}

#' Sample true dates and error indicators for one individual
#'
#' Forward filtering, backward sampling from the beliefs of [.edt_messages()].
#'
#' @inheritParams .edt_upward
#' @param up Output of [.edt_messages()].
#' @return A list of draw by event matrices: `true` (relative true dates,
#'   `NA` for events outside the pathway) and `error` (logical, `NA` where no
#'   date was recorded).
#' @keywords internal
.edt_sample <- function(rw, up) {
  dates <- rw$dates
  g <- rw$g
  pars <- rw$pars
  st <- rw$st
  n_s <- NROW(pars$perror)
  n_e <- length(dates)
  days <- up$grid
  n <- length(days)
  true <- matrix(NA_integer_, n_s, n_e)
  error <- matrix(NA, n_s, n_e)
  # An event at nodes is drawn with its node, which the delays out of it use.
  node <- matrix(1L, n_s, n_e)
  r <- up$order[1]
  root <- .edt_root_belief(rw, up)
  kernels <- .edt_draw_kernels(rw, up)
  bel <- lapply(up$bel, function(b) {
    return(if (is.list(b)) b else list(b))
  })
  for (s in seq_len(n_s)) {
    at <- .edt_draw_one(root[s, ]) - 1L
    true[s, r] <- days[at %% n + 1L]
    node[s, r] <- at %/% n + 1L
    for (e in up$order[-1]) {
      p <- st$parent[g, e]
      kern <- kernels[[e]]
      n_d <- ncol(kern)
      idx <- match(true[s, p] + seq_len(n_d) - 1L, days)
      ok <- !is.na(idx)
      w <- matrix(0, n_d, length(bel[[e]]))
      for (j in seq_along(bel[[e]])) {
        w[ok, j] <- kern[s, ok, node[s, p], j] * bel[[e]][[j]][s, idx[ok]]
      }
      at <- .edt_draw_one(w) - 1L
      true[s, e] <- true[s, p] + at %% n_d
      node[s, e] <- at %/% n_d + 1L
    }
  }
  # A true date outside the record makes it wrong. One of its days can still
  # be recorded by an error, as a uniform error can fall on the true date and
  # a kernel can move it to another day of a range.
  for (e in which(up$obs)) {
    day <- true[, e] - dates[e] + 1L
    inside <- which(day >= 1L & day <= ncol(up$p_error[[e]]))
    p <- rep(1, n_s)
    p[inside] <- up$p_error[[e]][cbind(inside, day[inside])]
    error[, e] <- stats::runif(n_s) < p
    error[is.na(true[, e]), e] <- NA
  }
  return(list(true = true, error = error))
}

#' The belief about the root's day and node
#' @inheritParams .edt_sample
#' @return A matrix with a row for each draw and a column for each day, the
#'   days of each node in turn.
#' @keywords internal
.edt_root_belief <- function(rw, up) {
  bel <- up$bel[[up$order[1]]]
  if (!is.list(bel)) {
    return(bel)
  }
  return(do.call(cbind, lapply(seq_along(bel), function(i) {
    return(rw$pars$nodes$w[, i] * bel[[i]])
  })))
}

#' The delay probabilities that dates are drawn with
#' @inheritParams .edt_sample
#' @return A list with the output of [.edt_kernel_of()] for the delay into
#'   each event, `NULL` for the root and events outside the pathway.
#' @keywords internal
.edt_draw_kernels <- function(rw, up) {
  at_nodes <- vapply(up$bel, is.list, logical(1))
  limits <- .edt_limits(rw$D, rw$st)
  out <- vector("list", length(up$bel))
  for (e in up$order[-1]) {
    k <- rw$st$pdelay[rw$g, e]
    p <- rw$st$parent[rw$g, e]
    out[[e]] <- .edt_kernel_of(
      rw$pars, k, at_nodes[p], at_nodes[e], limits[k]
    )
  }
  return(out)
}

#' Draw one value by its weight
#' @param w Weights. Rounding can leave the probability of a delay to a node
#'   just below zero, which counts as zero.
#' @return The index drawn, or `NA` when every weight is zero.
#' @keywords internal
.edt_draw_one <- function(w) {
  w[!is.finite(w) | w < 0] <- 0
  if (sum(w) <= 0) {
    return(NA_integer_)
  }
  return(sample.int(length(w), 1, prob = w))
}

#' Mixture likelihood of an individual with several possible pathways
#'
#' The likelihood of one row given that its pathway is one of `set`, with
#' pathway probabilities `exp(lpp)`. Each possible pathway has its own
#' parameters, as with a covariate derived from the pathway. The numerator
#' sums the unnormalised likelihood of each possible pathway, weighted by
#' its probability. The denominator is the probability of being in the
#' line list, averaged over every pathway, so the pathway is a categorical
#' outcome of the model.
#'
#' @param rows The individual's row under each pathway of the model, each
#'   from [.edt_row()].
#' @param set Indices of the individual's possible pathways.
#' @param lpp Log probability of each pathway, one per pathway of the model,
#'   or a draw by pathway matrix.
#' @return The log-likelihood per draw.
#' @keywords internal
.edt_mix_loglik <- function(rows, set, lpp) {
  n_g <- length(rows)
  lpp <- matrix(lpp, ncol = n_g)
  lnum <- vapply(set, function(k) {
    return(lpp[, k] + .edt_messages(rows[[k]])$ltotal)
  }, numeric(nrow(lpp)))
  lden <- vapply(seq_len(n_g), function(k) {
    rw <- rows[[k]]
    return(lpp[, k] + .edt_cond_lnorm(
      rw$pars, k, rw$entry, rw$st, rw$D, rw$win, rw$tobs
    ))
  }, numeric(nrow(lpp)))
  lnum <- matrix(lnum, nrow = nrow(lpp))
  lden <- matrix(lden, nrow = nrow(lpp))
  return(.edt_row_log_sum_exp(lnum) - .edt_row_log_sum_exp(lden))
}
