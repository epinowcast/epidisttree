#' Tell the user which rows are treated as not censored
#' @param out The model columns from [.edt_model_columns()].
#' @param g Pathway of each row.
#' @param st The tree structure.
#' @param max_delay The maximum delays.
#' @return `NULL`, called for its message.
#' @keywords internal
.edt_inform_uncensored <- function(out, g, st, max_delay) {
  last <- as.matrix(out[paste0("edt_u", seq_along(st$events))])
  uncensored <- .edt_all_occurred_key(
    last, g, out$edt_tobs, st, max_delay
  ) > 0L &
    !.edt_is_inf(out$edt_tobs) & out$edt_tcens >= out$edt_tobs
  if (any(uncensored)) {
    msg <- c(
      "Treating {sum(uncensored)} row{?s} as not censored, as their
      observation time is at least their pathway's longest possible delay
      after their latest recorded date.",
      "This does not change the likelihood, as no delay is longer than its
      {.arg max_delay}.",
      "Raise {.arg max_delay} to treat fewer rows this way."
    )
    cli_inform(stats::setNames(msg, rep("i", 3)))
  }
  return(invisible(NULL))
}

#' Count the recorded delays over their maximum
#'
#' A delay counts when both its dates are recorded and it is part of every
#' pathway the row may have, as another pathway could otherwise explain the
#' dates. The delay between two ranges of days is the shortest it can be.
#' @param data The model columns, with the attributes of an
#'   `epidist_tree_model`.
#' @param limit The shortest delay in days that is over, one for each delay.
#' @return A data frame with one row per delay: its `name`, the number `n`
#'   over, the number `recorded` and the `longest`, `NA` with none over.
#' @keywords internal
.edt_over_max <- function(data, limit) {
  st <- attr(data, "structure")
  first <- .edt_model_dates(data)
  first[first == .edt_missing_date] <- NA
  last <- .edt_model_dates(data, "edt_u")
  last[last == .edt_missing_date] <- NA
  each <- lapply(seq_along(limit), function(k) {
    # The end of the delay in each pathway, 0 for one without it.
    ends <- apply(st$pdelay == k, 1, function(x) match(TRUE, x, nomatch = 0L))
    without <- sum(2L^(which(ends == 0L) - 1L))
    rows <- which(bitwAnd(data$edt_paths, as.integer(without)) == 0L)
    g <- data$edt_pathway[rows]
    to <- ends[g]
    from <- st$parent[cbind(g, to)]
    gap <- first[cbind(rows, to)] - last[cbind(rows, from)]
    gap <- gap[!is.na(gap)]
    over <- gap[gap >= limit[k]]
    return(data.frame(
      n = length(over), recorded = length(gap),
      longest = if (length(over) > 0) max(over) else NA_real_
    ))
  })
  return(cbind(name = names(limit), do.call(rbind, each)))
}

#' Say how many recorded delays are over their maximum
#' @inheritParams .edt_over_max
#' @param allowed Days a recorded delay can reach past `max_delay - 1` and
#'   still be possible. It is 1 for the latent model, which cuts the time
#'   between two events at `max_delay`, so their days can be `max_delay`
#'   apart.
#' @return `NULL`, called for its message.
#' @keywords internal
.edt_inform_over_max <- function(data, allowed = 0L) {
  max_delay <- attr(data, "max_delay")
  over <- .edt_over_max(data, max_delay + allowed)
  over$max_delay <- unname(max_delay)
  over <- over[over$n > 0, , drop = FALSE]
  if (nrow(over) == 0) {
    return(invisible(NULL))
  }
  items <- sprintf(
    "{.val %s}: %d of %d recorded, longest %d day%s, {.arg max_delay} %d.",
    over$name, over$n, over$recorded, as.integer(over$longest),
    ifelse(over$longest == 1, "", "s"), over$max_delay
  )
  reach <- if (allowed > 0L) "longer than" else "at or over"
  cli_inform(c(
    "Some recorded delays are {reach} their {.arg max_delay}, so the model
    takes at least one of the two dates of each to be wrong.",
    stats::setNames(items, rep("*", length(items))),
    i = "Raise {.arg max_delay} for a delay that can truly be this long.
    Judge that from what is known about the delay, as the longest recorded
    value may itself come from a wrong date."
  ), class = "epidisttree_over_max_delay")
  return(invisible(NULL))
}

#' Check the maximum delay of each delay
#'
#' @param max_delay One maximum delay for every delay, or a vector named by
#'   the delay names.
#' @param names The delay names.
#' @return A named integer vector with one maximum delay per delay, in the
#'   order of `names`.
#' @keywords internal
.edt_check_max_delay <- function(max_delay, names) {
  assert_integerish(
    max_delay,
    lower = 1, any.missing = FALSE, min.len = 1
  )
  if (length(max_delay) == 1L && is.null(names(max_delay))) {
    max_delay <- stats::setNames(rep(max_delay, length(names)), names)
  }
  if (!setequal(names(max_delay), names) ||
    length(max_delay) != length(names)) {
    cli_abort(c(
      "{.arg max_delay} must be one number or have one value for each
      delay, named by delay.",
      i = "The delays are {.val {names}}."
    ))
  }
  out <- as.integer(max_delay[names])
  return(stats::setNames(out, names))
}

#' Recorded delays without those likely to come from wrong dates
#'
#' A wrong date is about as likely to make a delay negative as to make it
#' long, and a true delay is never negative. So each negative delay is taken
#' to stand for one long delay from a wrong date, and as many of the longest
#' delays are dropped. With at least as many negative delays as others, the
#' recorded delays say little about which are wrong, so none is dropped.
#'
#' @param x Recorded delays in days, `NA` where a date is missing.
#' @return The non-negative delays, sorted, less as many of the longest as
#'   there are negative ones, or all of them when that would leave none.
#'   The attribute `discounted` gives how many were dropped.
#' @keywords internal
.edt_discount_wrong <- function(x) {
  x <- x[!is.na(x)]
  neg <- sum(x < 0)
  x <- sort(x[x >= 0])
  keep <- if (neg < length(x)) length(x) - neg else length(x)
  out <- x[seq_len(keep)]
  attr(out, "discounted") <- length(x) - keep
  return(out)
}

#' The 95th percentile of a delay when rows are still waiting for it
#'
#' Rows still waiting for the later date are cut short by the observation
#' date, so they count as followed up to it. The percentile is the
#' Kaplan-Meier one, taken again with the maximum delay it gives, until it
#' repeats.
#' @param x The recorded delays.
#' @param followed The days each waiting row was followed.
#' @param q95 The percentile of the recorded delays.
#' @param limit_of Function that gives the maximum delay of a percentile.
#' @param min_rows Fewest recorded delays to allow for censoring.
#' @return A list with the percentile `q95` and whether too `few` rows were
#'   followed long enough, so it is the one of the recorded delays.
#' @keywords internal
.edt_waiting_q95 <- function(x, followed, q95, limit_of, min_rows) {
  seen <- q95
  out <- NULL
  while (is.null(out)) {
    waiting <- followed[followed < limit_of(q95)]
    uncut <- .edt_km_quantile(x, waiting, 0.95)
    if (is.null(uncut) || length(x) < min_rows) {
      out <- list(q95 = seen[1], few = TRUE)
    } else if (uncut %in% seen) {
      out <- list(
        q95 = max(seen[seq(match(uncut, seen), length(seen))]), few = FALSE
      )
    } else {
      seen <- c(seen, uncut)
      q95 <- uncut
    }
  }
  return(out)
}

#' The messages and warnings of the default maximum delays
#' @param max_delay The named maximum delays.
#' @param discounted Number of the longest recorded delays left out.
#' @param filled Delays with no recorded pair, which take the largest.
#' @param few Delays set from every recorded delay, as too few rows were
#'   followed long enough.
#' @param n_values Number of recorded values of each delay.
#' @param min_rows Fewest recorded delays to allow for censoring.
#' @return `NULL`, called for its messages.
#' @keywords internal
.edt_max_delay_messages <- function(max_delay, discounted, filled, few,
                                    n_values, min_rows) {
  delay_names <- names(max_delay)
  each <- paste0(delay_names, " = ", max_delay, collapse = ", ")
  msg <- "Using {.arg max_delay} of {each} days, set from the recorded
    delays. Give {.arg max_delay} to change them, and lower them to fit
    faster."
  if (discounted > 0) {
    msg <- c(msg, i = "{discounted} of the longest recorded delay{?s}
      {?is/are} left out, as negative delays show that wrong dates likely
      give some of them.")
  }
  if (length(filled) > 0) {
    msg <- c(msg, i = "No pair of dates is recorded for {.val {filled}}, so
      {?it takes/they take} the largest of the others.")
  }
  cli_inform(msg)
  sparse <- delay_names[n_values > 0L & n_values < min_rows]
  if (length(sparse) > 0) {
    cli_warn(c(
      "The default {.arg max_delay} of {.val {sparse}} comes from fewer than
      {min_rows} recorded delays.",
      i = "A few delays give a poor estimate of the longest delay. Give
      {.arg max_delay} to set it yourself."
    ), class = "epidisttree_few_delays")
  }
  if (length(few) > 0) {
    cli_warn(c(
      "Too few rows were followed long enough to set the default
      {.arg max_delay} of {.val {unique(few)}} from delays the observation
      date cannot cut short, so it is set from every recorded delay.",
      i = "Delays still to be recorded may be longer. Give {.arg max_delay}
      to set it yourself."
    ))
  }
  return(invisible(NULL))
}

#' Default maximum delay of each delay from the recorded delays
#'
#' As described in [as_epidist_tree_model()].
#'
#' @param date_mat Matrix of recorded dates as integers, one column per
#'   event.
#' @param g Pathway of each row.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param obs_time_threshold Ratio of the maximum delay to the 95th
#'   percentile of the recorded values of each delay.
#' @param names The delay names.
#' @param row_obs Time each row was followed, its observation time or its
#'   last contact date if that is earlier, `Inf` where rows are not
#'   censored. `NULL` takes every row as not censored.
#' @param paths Bit mask of each row's possible pathways. `NULL` takes the
#'   pathway `g` only.
#' @param min_rows Fewest recorded delays to allow for censoring.
#' @return A named integer vector with one maximum delay per delay.
#' @keywords internal
.edt_default_max_delay <- function(date_mat, g, st, obs_time_threshold,
                                   names, row_obs = NULL, paths = NULL,
                                   min_rows = 20L) {
  if (is.null(row_obs)) row_obs <- rep(Inf, nrow(date_mat))
  if (is.null(paths)) paths <- 2L^(g - 1L)
  limit_of <- function(q95) {
    return(as.integer(ceiling(obs_time_threshold * q95) + 1))
  }
  longest <- rep(NA_real_, length(names))
  discounted <- 0L
  few <- character(0)
  n_values <- rep(0L, length(names))
  for (e in seq_along(st$events)) {
    rows <- which(st$parent[cbind(g, e)] > 0L)
    p <- st$parent[cbind(g[rows], e)]
    first <- date_mat[cbind(rows, p)]
    delay <- date_mat[cbind(rows, e)] - first
    # Days each row was followed from the start of the delay.
    followed <- row_obs[rows] - first
    k <- st$pdelay[cbind(g[rows], e)]
    for (kk in unique(k)) {
      of_k <- k == kk & !is.na(first)
      x <- .edt_discount_wrong(delay[of_k])
      if (length(x) == 0) next
      n_values[kk] <- n_values[kk] + length(x)
      discounted <- discounted + attr(x, "discounted")
      q95 <- stats::quantile(x, 0.95, names = FALSE)
      # Rows still waiting for the later date are cut short by the
      # observation date, so they count as followed up to it. A row whose
      # event has happened, as a later event is recorded, or that may not
      # reach the event, is not waiting.
      pending <- of_k & is.na(delay) & is.finite(followed) &
        .edt_may_wait(
          date_mat[rows, , drop = FALSE], g[rows], paths[rows],
          st, e
        )
      if (any(pending)) {
        waited <- .edt_waiting_q95(
          x, followed[pending], q95, limit_of, min_rows
        )
        q95 <- waited$q95
        if (waited$few) few <- c(few, names[kk])
      }
      longest[kk] <- q95
    }
  }
  if (all(is.na(longest))) {
    cli_abort(c(
      "No delay is recorded, so {.arg max_delay} cannot be set from the
      data.",
      i = "Give {.arg max_delay}."
    ))
  }
  filled <- names[is.na(longest)]
  longest[is.na(longest)] <- max(longest, na.rm = TRUE)
  max_delay <- stats::setNames(limit_of(longest), names)
  .edt_max_delay_messages(
    max_delay, discounted, filled, few, n_values, min_rows
  )
  return(max_delay)
}

#' Warn that a later entry event can cut the default maximum delays short
#'
#' A line list defined by an entry event after the root holds only those
#' whose entry event has happened by the observation time. The delays up to
#' the entry event are then cut short without any row waiting for them, so
#' the default `max_delay` cannot allow for it.
#' @param entry The entry event, or `NULL`.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param row_obs Observation time of each row.
#' @return `NULL`, invisibly, with a warning when the entry event ends a
#'   delay and an observation time is finite.
#' @keywords internal
.edt_check_entry_default <- function(entry, st, row_obs) {
  e <- match(entry, st$events)
  if (length(e) == 1L && !is.na(e) && any(st$parent[, e] > 0L) &&
    any(is.finite(row_obs))) {
    cli_warn(c(
      "The default {.arg max_delay} may be too short for the delays up to
      the entry event {.val {entry}}.",
      i = "The line list holds only those whose entry event has happened by
      {.arg obs_date}, so the longest of these delays are not yet in it.
      Give {.arg max_delay} for them."
    ))
  }
  return(invisible(NULL))
}

#' Whether each row may still be waiting for an event
#'
#' A row may be waiting for an unrecorded event only if every pathway it may
#' take reaches the event and no event after it is recorded.
#' @param date_mat Recorded dates of the rows, one column per event.
#' @param g,paths First possible pathway and bit mask of the possible
#'   pathways of each row.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param e The event.
#' @return A logical vector, one per row.
#' @keywords internal
.edt_may_wait <- function(date_mat, g, paths, st, e) {
  n_g <- nrow(st$active)
  out <- rep(TRUE, length(g))
  for (h in seq_len(n_g)) {
    may_take <- bitwAnd(paths, 2L^(h - 1L)) > 0L
    if (st$active[h, e] == 0L) {
      out[may_take] <- FALSE
      next
    }
    # Events below `e` in pathway `h`.
    below <- vapply(seq_along(st$events), function(f) {
      return(f != e && e %in% .edt_path_up(st, h, f))
    }, logical(1))
    if (any(below)) {
      later <- rowSums(!is.na(date_mat[, below, drop = FALSE])) > 0L
      out[g == h & later] <- FALSE
    }
  }
  return(out)
}

#' Quantile of a delay from recorded and pending rows
#'
#' The Kaplan-Meier estimate of the distribution of a delay, with each
#' recorded delay an event and each row still waiting for its later date
#' censored at the days it has been followed.
#' @param x Recorded delays in days.
#' @param waiting Days followed by each row still waiting.
#' @param p The probability.
#' @return The smallest recorded delay at which the estimated distribution
#'   reaches `p`, or `NULL` if it does not.
#' @keywords internal
.edt_km_quantile <- function(x, waiting, p) {
  surv <- 1
  for (t in sort(unique(x))) {
    at_risk <- sum(x >= t) + sum(waiting >= t)
    surv <- surv * (1 - sum(x == t) / at_risk)
    if (1 - surv >= p) {
      return(t)
    }
  }
  return(NULL)
}
