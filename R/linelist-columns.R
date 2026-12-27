#' Recorded dates of a line list as an integer matrix
#' @param data The line list.
#' @param events Event names, which are columns of `data`.
#' @return An integer matrix with one row per individual and one column per
#'   event, `NA` where unrecorded.
#' @keywords internal
.edt_date_matrix <- function(data, events) {
  date_mat <- vapply(
    lapply(data[events], as.Date), as.integer, integer(nrow(data))
  )
  return(matrix(date_mat, nrow = nrow(data), dimnames = list(NULL, events)))
}

#' The last day of each recorded date of a line list
#'
#' A date that is a single day ends on itself. An interval ends on the day
#' given in the column named by `upper`.
#' @param data The line list.
#' @param events Event names, which are columns of `data`.
#' @param upper `NULL`, or the `upper` argument of
#'   [as_epidist_tree_model()].
#' @return A named character vector of the column of last days of each event
#'   that has one. These are the columns `upper` names, and the column
#'   `<event>_upr` of any other event, if `data` has it.
#' @keywords internal
.edt_upper_columns <- function(data, events, upper) {
  if (!is.null(upper)) {
    assert_character(upper, any.missing = FALSE, names = "named")
    if (!all(names(upper) %in% events)) {
      cli_abort(
        "The names of {.arg upper} must be events of {.arg delays}, not
        {.val {setdiff(names(upper), events)}}."
      )
    }
    assert_names(unname(upper), subset.of = names(data))
  }
  default <- paste0(events, "_upr")
  names(default) <- events
  default <- default[default %in% names(data)]
  default <- default[!names(default) %in% names(upper)]
  return(c(upper, default))
}

#' The last day of each recorded date of a line list
#'
#' A date that is a single day ends on itself. An interval ends on the day
#' given in the column of its event in `upper`. A last day after the
#' observation time is set to it.
#' @param data The line list.
#' @param upper Output of [.edt_upper_columns()].
#' @param date_mat Matrix of first days from [.edt_date_matrix()].
#' @param obs_date The `obs_date` of [as_epidist_tree_model()].
#' @return An integer matrix like `date_mat` with the last day of each
#'   recorded date.
#' @keywords internal
.edt_upper_matrix <- function(data, upper, date_mat, obs_date) {
  out <- date_mat
  if (length(upper) == 0L) {
    return(out)
  }
  for (e in names(upper)) {
    last_day <- as.integer(as.Date(data[[upper[[e]]]]))
    given <- !is.na(last_day)
    if (any(given & is.na(date_mat[, e]))) {
      cli_abort(
        "Column {.val {upper[[e]]}} has a last day for a row with no first
        day of {.val {e}}."
      )
    }
    if (any(last_day[given] < date_mat[given, e])) {
      cli_abort(
        "Column {.val {upper[[e]]}} has a last day before the first day in
        column {.val {e}}."
      )
    }
    out[given, e] <- last_day[given]
  }
  if (!is.null(obs_date)) {
    row_obs <- .edt_obs_time(obs_date, data, date_mat)
    # A range ending after the observation time is cut to it, unless it
    # starts after it, which the root window reports.
    over <- out > row_obs & date_mat <= row_obs
    over[is.na(over)] <- FALSE
    if (any(over)) {
      cli_inform(
        "Setting {sum(over)} last day{?s} after {.arg obs_date} to
        {.arg obs_date}."
      )
      out[over] <- (matrix(row_obs, nrow(out), ncol(out)))[over]
    }
  }
  return(out)
}

#' Possible pathways of each individual in a line list
#'
#' Reads each individual's possible pathways from the `pathway` column. A
#' character value is one pathway and `NA` is any pathway. A list-column
#' gives a set of pathways, where `NA` or an empty element is any pathway.
#' A recorded date for an event a pathway does not have removes that
#' pathway. Checks that every pathway is in `delays` and that everyone has
#' a possible pathway left.
#' @param data The line list.
#' @param pathway `NULL` for a single pathway, or the name of the column of
#'   `data` giving each individual's pathway or possible pathways.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param date_mat Matrix of recorded dates from [.edt_date_matrix()].
#' @return A list with `g`, the index in `st$pathways` of each individual's
#'   first possible pathway, and `paths`, a bitmask of their possible
#'   pathways, with bit `k - 1` for pathway `k`.
#' @keywords internal
.edt_resolve_pathway <- function(data, pathway, st, date_mat) {
  n_g <- length(st$pathways)
  if (is.null(pathway)) {
    if (n_g != 1) {
      cli_abort(paste(
        "{.arg delays} has several pathways, so {.arg pathway} must be",
        "supplied."
      ))
    }
    sets <- rep(list(st$pathways), nrow(data))
  } else {
    assert_names(names(data), must.include = pathway)
    sets <- lapply(data[[pathway]], function(x) {
      x <- as.character(unlist(x))
      if (length(x) == 0 || all(is.na(x))) {
        return(st$pathways)
      }
      return(x)
    })
  }
  unknown <- setdiff(unlist(sets), st$pathways)
  if (length(unknown) > 0) {
    cli_abort("Pathways {.val {unknown}} are not in {.arg delays}.")
  }
  # Pathway k is possible for a row if every recorded event is in it.
  recorded <- !is.na(date_mat)
  fits <- vapply(seq_len(n_g), function(k) {
    return(rowSums(recorded[, st$active[k, ] == 0L, drop = FALSE]) == 0)
  }, logical(nrow(data)))
  fits <- matrix(fits, nrow = nrow(data))
  listed <- vapply(seq_len(n_g), function(k) {
    return(vapply(sets, function(x) st$pathways[k] %in% x, logical(1)))
  }, logical(nrow(data)))
  listed <- matrix(listed, nrow = nrow(data))
  ok <- fits & listed
  none <- rowSums(ok) == 0
  if (any(none)) {
    cli_abort(c(
      "Some individuals have dates for events not in any of their possible
      pathways.",
      x = "{sum(none)} row{?s} affected."
    ))
  }
  g <- max.col(ok, ties.method = "first")
  paths <- as.integer(ok %*% (2L^(seq_len(n_g) - 1L)))
  return(list(g = g, paths = paths))
}

#' Observation times and root window of a line list
#'
#' The window runs from `date_min` to the latest finite observation time,
#' or to the latest recorded date if that is later. Wrong dates can fall on
#' any day of it. A row's root window ends at its observation time. Without
#' censoring it ends at the latest first recorded date that another date of
#' its row supports (see [.edt_supported_first()]), or at the latest first
#' recorded date when no row has one. A root falls on or before its row's
#' first recorded date unless that date is wrong. Later days hold few roots,
#' and a growing root prior puts its most mass there, so a late date that is
#' its row's only one does not move the end.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.edt_date_matrix()].
#' @param upper_mat Matrix of the last day of each recorded date, from
#'   [.edt_upper_matrix()].
#' @param obs_date,date_min As in [as_epidist_tree_model()].
#' @param start The first day of the window when `date_min` is `NULL`,
#'   from [.edt_root_first()]. It is the earliest day any row's root can
#'   fall on, or the earliest recorded date if that is earlier.
#' @param paths,st,max_delay As in [.edt_supported_first()].
#' @return A list with `row_obs`, each row's observation time (`Inf` for
#'   no censoring), `inf`, whether it is `Inf`, `row_end`, the last day a
#'   row's wrong dates can fall on, `row_root_end`, the end of each row's
#'   root window, `start` and `end`, the first and last days of the whole
#'   window, and `root_end`, the last day of any root window. Days are
#'   integers since the epoch.
#' @keywords internal
.edt_root_window <- function(data, date_mat, obs_date, date_min, start,
                             paths, st, max_delay, upper_mat = date_mat) {
  row_obs <- .edt_obs_time(obs_date, data, upper_mat)
  if (any(upper_mat > row_obs, na.rm = TRUE)) {
    cli_abort("Recorded dates must be on or before {.arg obs_date}.")
  }
  inf <- is.infinite(row_obs)
  last <- as.integer(max(c(row_obs[!inf], upper_mat), na.rm = TRUE))
  # By default the window starts on the earliest day a root can fall on,
  # so no root is cut off, and no later than the earliest recorded date,
  # as wrong dates fall within the window.
  first <- if (is.null(date_min)) {
    as.integer(min(start, min(date_mat, na.rm = TRUE)))
  } else {
    as.integer(as.Date(date_min))
  }
  if (first > min(date_mat, na.rm = TRUE)) {
    cli_abort(
      "{.arg date_min} must be on or before the earliest recorded date."
    )
  }
  row_end <- as.integer(ifelse(inf, last, row_obs))
  row_root_end <- row_end
  if (any(inf)) {
    first_rec <- .edt_supported_first(
      date_mat[inf, , drop = FALSE], upper_mat[inf, , drop = FALSE],
      paths[inf], st, max_delay
    )
    supported <- first_rec$supported
    row_root_end[inf] <- max(
      first_rec$day[if (any(supported)) supported else TRUE]
    )
  }
  return(list(
    row_obs = row_obs, inf = inf, row_end = row_end,
    row_root_end = as.integer(row_root_end),
    start = first, end = last, root_end = max(row_root_end)
  ))
}

#' Each row's first recorded date and whether another date supports it
#'
#' Another recorded date supports the first when both can be right on one of
#' the row's possible pathways, with every delay of that pathway shorter than
#' its maximum. The other events of the pathway are left free, so an
#' unrecorded event between the two, or one that both follow, is allowed for.
#' @param date_mat,upper_mat Matrices of the first and last day of each
#'   recorded date. The first recorded date of a row is the one with the
#'   earliest last day, as the root can fall up to that day.
#' @param paths The possible pathways of each row, as a bit for each.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param max_delay Maximum delay of each delay.
#' @return A list with `day`, the last day of each row's first recorded
#'   date, and `supported`, whether another date supports it.
#' @keywords internal
.edt_supported_first <- function(date_mat, upper_mat, paths, st, max_delay) {
  lo <- ifelse(is.na(date_mat), -Inf, date_mat)
  hi <- ifelse(is.na(upper_mat), Inf, upper_mat)
  n <- nrow(lo)
  first <- max.col(-hi, ties.method = "first")
  at <- cbind(seq_len(n), first)
  supported <- rep(FALSE, n)
  for (e in seq_len(ncol(lo))) {
    pair_lo <- matrix(-Inf, n, ncol(lo))
    pair_hi <- matrix(Inf, n, ncol(lo))
    pair_lo[, e] <- lo[, e]
    pair_hi[, e] <- hi[, e]
    pair_lo[at] <- lo[at]
    pair_hi[at] <- hi[at]
    supported <- supported | (
      first != e & is.finite(hi[, e]) &
        .edt_dates_fit(pair_lo, pair_hi, paths, st, max_delay)
    )
  }
  return(list(day = as.integer(hi[at]), supported = supported))
}

#' Whether some true dates fit the range of each event
#'
#' Every delay is from `0` to its maximum delay less one. On a tree this is
#' checked leaf to root: each event's feasible true dates are an interval,
#' narrowed by its own range and by its children.
#' @param lo,hi Matrices of the first and last day each event can fall on, a
#'   row for each individual and a column for each event, infinite where
#'   there is no limit.
#' @param paths The possible pathways of each row, as a bit for each. A row
#'   fits when any of them does.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param max_delay Maximum delay of each delay.
#' @param root_lo,root_hi First and last day of each row's root window.
#' @return A logical vector over the rows.
#' @keywords internal
.edt_dates_fit <- function(lo, hi, paths, st, max_delay, root_lo = -Inf,
                           root_hi = Inf) {
  dmax <- unname(max_delay)
  ok <- rep(FALSE, nrow(lo))
  for (g in seq_len(nrow(st$active))) {
    from <- lo
    to <- hi
    root <- st$order[g, 1]
    from[, root] <- pmax(from[, root], root_lo)
    to[, root] <- pmin(to[, root], root_hi)
    active <- st$active[g, ] == 1L
    for (e in rev(st$order[g, ])) {
      if (e == 0L || !active[e] || st$parent[g, e] == 0L) next
      p <- st$parent[g, e]
      span <- dmax[st$pdelay[g, e]] - 1L
      from[, p] <- pmax(from[, p], from[, e] - span)
      to[, p] <- pmin(to[, p], to[, e])
    }
    empty <- rowSums(from[, active, drop = FALSE] > to[, active, drop = FALSE])
    ok <- ok | (.edt_may_take(paths, g) & empty == 0L)
  }
  return(ok)
}

#' Model columns of a line list
#'
#' Dates become days since each row's earliest recorded date (its anchor),
#' with `.edt_missing_date` where unrecorded.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.edt_date_matrix()].
#' @param g Pathway index of each row.
#' @param win The root window from [.edt_root_window()].
#' @param smooth Whether the root prior is a smooth curve.
#' @param upper_mat,upper The last day of each recorded date from
#'   [.edt_upper_matrix()], and the `upper` argument of
#'   [as_epidist_tree_model()], whose columns are not kept.
#' @return A data frame with the columns of `data` that are not event
#'   dates, and the model's columns.
#' @keywords internal
.edt_model_columns <- function(data, date_mat, g, win, smooth,
                               upper_mat = date_mat, upper = NULL) {
  events <- colnames(date_mat)
  out <- data[setdiff(names(data), c(events, unname(upper)))]
  anchor <- apply(date_mat, 1, min, na.rm = TRUE)
  rel <- date_mat - anchor
  out$.anchor <- as.Date(anchor)
  out$.obs_date <- as.Date(win$row_obs)
  out$edt_pathway <- g
  out$edt_tobs <- as.integer(
    ifelse(win$inf, .edt_inf_time, win$row_end - anchor)
  )
  # Unrecorded events are censored at the observation time unless
  # `as_epidist_tree_model()` gives a last contact date.
  out$edt_tcens <- out$edt_tobs
  # The first day of the row's root window.
  out$edt_tref <- as.integer(win$start - anchor)
  # Days in the row's root window.
  out$edt_win <- as.integer(win$row_root_end - win$start + 1L)
  # Days from the same start a wrong date can fall on. Without censoring
  # they run past the root window.
  out$edt_ewin <- as.integer(win$row_end - win$start + 1L)
  # The day is set when the rows of the window are added.
  if (smooth) out$root_day <- 0L
  rel_upper <- upper_mat - anchor
  rel[is.na(rel)] <- .edt_missing_date
  rel_upper[is.na(rel_upper)] <- .edt_missing_date
  for (e in seq_along(events)) {
    out[[paste0("edt_d", e)]] <- as.integer(rel[, e])
    out[[paste0("edt_u", e)]] <- as.integer(rel_upper[, e])
  }
  out$edt_stratum <- 1L
  out$edt_curve <- 1L
  out$y <- as.integer(rowSums(!is.na(date_mat)))
  out$n <- 1
  rownames(out) <- NULL
  return(out)
}

#' Observation time of each row of a line list
#' @param obs_date `NULL`, a date, `Inf`, or the name of a column of
#'   `data`.
#' @param data The line list.
#' @param date_mat Matrix of the last day of each recorded date, as
#'   integers.
#' @return A numeric vector with one observation time per row, as days
#'   since the epoch, `Inf` for no censoring. With `obs_date = NULL` every
#'   row gets the latest recorded date.
#' @keywords internal
.edt_obs_time <- function(obs_date, data, date_mat) {
  n <- nrow(data)
  if (is.null(obs_date)) {
    return(rep(max(date_mat, na.rm = TRUE), n))
  }
  return(rep_len(.edt_obs_days(obs_date, data), n))
}

#' Read an observation date
#'
#' Every function with an `obs_date` argument reads it with this, so they
#' take the same values and stop with the same messages.
#' @param obs_date A date, as a `Date`, a time or text such as
#'   `"2025-01-31"`, or `Inf` for none. With `data` it can also be the name of
#'   a column of dates.
#' @param data `NULL`, or a data frame that can hold a date for each row.
#' @return Days since the epoch, `Inf` for no date. There is one value, or one
#'   for each row of `data` when `obs_date` names a column.
#' @keywords internal
.edt_obs_days <- function(obs_date, data = NULL) {
  days <- function(x) {
    out <- tryCatch(.edt_as_time(x), error = function(e) NA_real_)
    out[is.infinite(out) & out < 0] <- NA
    return(out)
  }
  if (is.character(obs_date) && length(obs_date) == 1L &&
    obs_date %in% names(data)) {
    x <- data[[obs_date]]
    out <- days(x)
    if (length(out) != length(x) || any(is.na(out) & !is.na(x))) {
      cli_abort("Column {.val {obs_date}}, given as {.arg obs_date}, must hold
                dates or {.code Inf}.")
    }
    if (anyNA(out)) {
      cli_abort("Column {.val {obs_date}}, given as {.arg obs_date}, has
                missing dates.")
    }
    return(out)
  }
  out <- if (length(obs_date) == 1L && !is.list(obs_date)) days(obs_date)
  if (length(out) != 1L || is.na(out)) {
    cli_abort(c(
      if (is.null(data)) {
        "{.arg obs_date} must be one date or {.code Inf}."
      } else {
        "{.arg obs_date} must be one date, {.code Inf} or the name of a
        column."
      },
      x = if (is.character(obs_date) && length(obs_date) == 1L) {
        "{.val {obs_date}} is not one of these."
      }
    ))
  }
  return(out)
}

#' Time each row was followed
#'
#' A row is followed to its last contact date, or to its observation time
#' where it has none.
#'
#' @param last_contact `NULL` or the name of a column of `data` of last contact
#'   dates, `NA` for the row's observation time. A column that is not valid is
#'   left for [.edt_censor_time()] to report.
#' @param data The line list.
#' @param row_obs Observation time of each row, from [.edt_obs_time()].
#' @return A numeric vector of times, as days since the epoch.
#' @keywords internal
.edt_follow_time <- function(last_contact, data, row_obs) {
  if (!is.character(last_contact) || length(last_contact) != 1L ||
    !last_contact %in% names(data)) {
    return(row_obs)
  }
  cdate <- suppressWarnings(.edt_as_time(data[[last_contact]]))
  given <- !is.na(cdate) & is.finite(cdate)
  return(ifelse(given, pmin(cdate, row_obs), row_obs))
}

# The name of the argument for the last contact dates, for messages.
.edt_censor_arg <- "last_contact"

#' Censoring time of each row of a line list
#'
#' @param last_contact `NULL` or the name of a column of `data` of last contact
#'   dates, `NA` for the row's observation time.
#' @param data The line list.
#' @param date_mat Matrix of recorded dates as integers.
#' @param win The root window from [.edt_root_window()].
#' @param out The model columns from [.edt_model_columns()].
#' @param st The tree structure from [.edt_delay_structure()].
#' @param entry `NULL` or an event name.
#' @return An integer vector of censoring times in days from each row's
#'   anchor, the row's `edt_tobs` where there is no last contact date.
#' @keywords internal
.edt_censor_time <- function(last_contact, data, date_mat, win, out, st,
                             entry) {
  if (is.null(last_contact)) {
    return(out$edt_tobs)
  }
  arg <- .edt_censor_arg
  assert_string(last_contact)
  if (!last_contact %in% names(data)) {
    cli_abort("{.arg {arg}} must name a column of the data.")
  }
  cdate <- .edt_as_time(data[[last_contact]])
  if (any(is.infinite(cdate), na.rm = TRUE)) {
    cli_abort("Column {.val {last_contact}} must hold dates or {.code NA}.")
  }
  given <- !is.na(cdate)
  if (any(cdate[given] > win$row_obs[given])) {
    cli_abort(
      "Last contact dates must be on or before {.arg obs_date}."
    )
  }
  anchor <- as.numeric(out$.anchor)
  if (any(cdate[given] < anchor[given])) {
    cli_abort(
      "Last contact dates must be on or after a row's first recorded date."
    )
  }
  e <- match(entry, st$events)
  if (length(e) == 1L && !is.na(e) && e > 0L) {
    rec <- !is.na(date_mat[, e]) & given
    if (any(cdate[rec] < date_mat[rec, e])) {
      cli_abort(
        "Last contact dates must be on or after the recorded date of the entry
        event {.val {entry}}."
      )
    }
  }
  .edt_check_after_contact(cdate, date_mat, st, e)
  return(as.integer(ifelse(given, cdate - anchor, out$edt_tobs)))
}

#' Check that no event is recorded after the last contact date
#'
#' Last contact is the last day a person's events can be recorded, so every
#' recorded date is on or before it. The entry event is checked against it
#' by [.edt_censor_time()], and without an entry event the root of each
#' pathway is the event that puts a person in the line list, so it is not
#' checked here. A date known to a range counts by its first day, which is
#' what `date_mat` holds.
#'
#' @param cdate Last contact dates as days, `NA` for none.
#' @param date_mat Matrix of recorded dates as days, a column for each event.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param e The column of the entry event, `NA` for none.
#' @return `NULL`, or an error that names each event recorded after the last
#'   contact date, the number of rows and an example.
#' @keywords internal
.edt_check_after_contact <- function(cdate, date_mat, st, e) {
  arg <- .edt_censor_arg
  exempt <- if (length(e) == 1L && !is.na(e) && e > 0L) {
    e
  } else {
    unique(st$order[, 1])
  }
  bad <- vapply(seq_along(st$events), function(j) {
    return(!j %in% exempt && any(date_mat[, j] > cdate, na.rm = TRUE))
  }, logical(1))
  if (!any(bad)) {
    return(invisible(NULL))
  }
  found <- vapply(which(bad), function(j) {
    rows <- which(date_mat[, j] > cdate)
    return(sprintf(
      "%s is after it in %d row%s, for example row %d (%s after %s).",
      encodeString(st$events[j], quote = "\""), length(rows),
      if (length(rows) == 1L) "" else "s", rows[1],
      format(as.Date(date_mat[rows[1], j])), format(as.Date(cdate[rows[1]]))
    ))
  }, character(1))
  return(cli_abort(c(
    "A recorded date is after the row's last contact date.",
    stats::setNames(found, rep("x", length(found))),
    i = "Last contact is the last day a person's events can be recorded.
    Set {.arg {arg}} on or after the date, or to {.code NA}."
  )))
}

#' Dates as days since the epoch, keeping `Inf`
#' @param x Dates, or `Inf`.
#' @return A numeric vector.
#' @keywords internal
.edt_as_time <- function(x) {
  if (is.numeric(x) && !inherits(x, "Date")) {
    out <- rep(NA_real_, length(x))
    out[is.infinite(x) & x > 0] <- Inf
    fin <- is.finite(x)
    out[fin] <- as.numeric(as.Date(x[fin]))
    return(out)
  }
  return(as.numeric(as.Date(x)))
}

# Rows with `obs_date = Inf` hold this in `edt_tobs`. It is far beyond any
# date, so no event counts as not yet happened.
.edt_inf_time <- 1000000000L

#' Whether an observation time is infinite
#' @param tobs Observation times, relative or absolute.
#' @return A logical vector.
#' @keywords internal
.edt_is_inf <- function(tobs) {
  return(tobs >= .edt_inf_time)
}

#' Check the entry event of a line list
#' @param entry `NULL` or an event name.
#' @param st The tree structure from [.edt_delay_structure()].
#' @return `NULL` when the line list is defined by the root event of every
#'   pathway, otherwise `entry`.
#' @keywords internal
.edt_check_entry <- function(entry, st) {
  if (is.null(entry)) {
    return(NULL)
  }
  assert_string(entry)
  e <- match(entry, st$events)
  if (is.na(e)) {
    cli_abort(
      "{.arg entry} must be one of the events: {.val {st$events}}."
    )
  }
  if (any(st$active[, e] == 0L)) {
    cli_abort(
      "{.arg entry} must be an event in every pathway."
    )
  }
  if (all(st$order[, 1] == e)) {
    return(NULL)
  }
  return(entry)
}

#' Index of the entry event
#' @param entry `NULL` or an event name, as returned by [.edt_check_entry()].
#' @param st The tree structure from [.edt_delay_structure()].
#' @return The entry event's index, or `0` when the line list is defined by
#'   the root event.
#' @keywords internal
.edt_entry_index <- function(entry, st) {
  if (is.null(entry)) {
    return(0L)
  }
  return(match(entry, st$events))
}

#' Which dates of a matrix are recorded
#' @param dates Integer dates, `.edt_missing_date` or `NA` where unrecorded.
#' @return `TRUE` where a date is recorded, in the shape of `dates`.
#' @keywords internal
.edt_is_recorded <- function(dates) {
  return(!is.na(dates) & dates != .edt_missing_date)
}

#' The recorded dates of a model as a matrix
#'
#' The `edt_d` columns of an `epidist_tree_model`, relative to each
#' row's anchor. A subset of the columns is not a valid model, and
#' `epidist`'s methods for `epidist_data` warn and drop the class, so the
#' columns are taken from a plain data frame.
#' @param data An `epidist_tree_model`.
#' @param prefix `"edt_d"` for the first day of each date, `"edt_u"` for the
#'   last.
#' @return An integer matrix with one row per row of `data` and one column
#'   per event, `.edt_missing_date` where unrecorded.
#' @keywords internal
.edt_model_dates <- function(data, prefix = "edt_d") {
  st <- attr(data, "structure")
  cols <- paste0(prefix, seq_along(st$events))
  return(as.matrix(as.data.frame(data)[cols]))
}
