#' Whether the closed-form likelihood applies to a pathway
#'
#' The closed form covers trees of depth one or two in which every event
#' below the root has at most one child, such as onset to report and onset
#' to hospitalisation to outcome. Other trees use the grid.
#'
#' @param g Pathway index.
#' @param st The tree structure from [.edt_delay_structure()].
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_closed_ok <- function(g, st) {
  if (st$depth[g] > 2L) {
    return(FALSE)
  }
  ord <- st$order[g, st$order[g, ] > 0]
  n_children <- tabulate(st$parent[g, ord[-1]], nbins = ncol(st$parent))
  inner <- ord[-1][n_children[ord[-1]] > 0]
  return(all(n_children[inner] <= 1L))
}

#' Look up a daily table at integer offsets
#'
#' @param tab A draw by day matrix over offsets `0` to `ncol(tab) - 1`.
#' @param x Integer offsets.
#' @param cdf Whether `tab` is cumulative. A pmf is `0` outside its support.
#'   A CDF is `0` below it and `1` from its last offset on.
#' @return A draw by offset matrix.
#' @keywords internal
.edt_lookup <- function(tab, x, cdf = FALSE) {
  L <- ncol(tab)
  out <- matrix(0, nrow(tab), length(x))
  inside <- x >= 0 & x < L - as.integer(cdf)
  out[, inside] <- tab[, x[inside] + 1L]
  if (cdf) out[, x >= L - 1L] <- 1
  return(out)
}

#' Daily pmf of the sum of two delays
#'
#' The one convolution of the R reference code, as
#' `epidisttree_convolve_fwd()` is in Stan.
#'
#' @param p1,p2 Draw by day pmf matrices from `0` days.
#' @return A draw by day matrix over `0` to
#'   `ncol(p1) + ncol(p2) - 2` days.
#' @keywords internal
.edt_conv_pmf <- function(p1, p2) {
  n_2 <- ncol(p2)
  out <- matrix(0, nrow(p2), ncol(p1) + n_2 - 1L)
  for (v in seq_len(ncol(p1))) {
    idx <- v:(v + n_2 - 1L)
    out[, idx] <- out[, idx] + p1[, v] * p2
  }
  return(out)
}

#' Cumulative sum along each row of a matrix
#'
#' @param m A matrix.
#' @return A matrix of the same size.
#' @keywords internal
.edt_row_cumsum <- function(m) {
  out <- t(apply(m, 1, cumsum))
  if (nrow(m) == 1L || ncol(m) == 1L) out <- matrix(out, nrow(m))
  return(out)
}

#' Log of the row sums of exponentials
#'
#' The largest of each row is factored out, so a sum cannot overflow.
#' @param x A matrix of logs.
#' @return `log(rowSums(exp(x)))`.
#' @keywords internal
.edt_row_log_sum_exp <- function(x) {
  m <- apply(x, 1, max)
  return(m + log(rowSums(exp(x - m))))
}

#' Log softmax of each row
#' @param x A matrix of logs.
#' @return `x` less a constant in each row, so that the exponentials of a
#'   row sum to one.
#' @keywords internal
.edt_row_log_softmax <- function(x) {
  return(x - .edt_row_log_sum_exp(x))
}

#' Log normalising constant of the growth root prior
#'
#' @param rho Growth rates.
#' @param win Number of days in the window.
#' @return `log(sum(exp(-rho * (0:(win - 1)))))` for each rate.
#' @keywords internal
.edt_root_lnorm <- function(rho, win) {
  return(.edt_row_log_sum_exp(-outer(rho, seq(0, win - 1))))
}

#' Pairs of delays in sequence used by the closed-form likelihood
#'
#' An event below the root with a leaf below it needs the pmf of its own
#' delay followed by the leaf's. Each distinct pair is built once per
#' stratum in Stan.
#'
#' @param st The tree structure from [.edt_delay_structure()].
#' @return A list with `pairs`, a matrix of delay index pairs with at least
#'   one row, `index`, a pathway by event matrix of each event's pair (`0`
#'   for none), and `closed`, whether each pathway uses the closed form.
#' @keywords internal
.edt_pairs <- function(st) {
  n_g <- nrow(st$parent)
  closed <- vapply(seq_len(n_g), .edt_closed_ok, logical(1), st = st)
  index <- matrix(0L, n_g, ncol(st$parent))
  seq_pairs <- matrix(0L, 0, 2)
  for (g in which(closed)) {
    ord <- st$order[g, st$order[g, ] > 0]
    for (x in ord[-1]) {
      h <- st$parent[g, x]
      if (st$parent[g, h] == 0L) next
      key <- c(st$pdelay[g, h], st$pdelay[g, x])
      p <- which(seq_pairs[, 1] == key[1] & seq_pairs[, 2] == key[2])
      if (length(p) == 0) {
        seq_pairs <- rbind(seq_pairs, key)
        p <- nrow(seq_pairs)
      }
      index[g, h] <- p
    }
  }
  # Stan data cannot hold an empty matrix here, so a dummy pair stands in.
  if (nrow(seq_pairs) == 0) seq_pairs <- matrix(1L, 1, 2)
  return(list(
    pairs = unname(seq_pairs), index = index, closed = as.integer(closed)
  ))
}

#' Children of the root of each pathway
#'
#' @param st The tree structure from [.edt_delay_structure()].
#' @return A list of pathway by event matrices: `root_children`, the children of
#'   the root in topological order padded with `0`, and `below`, the event below
#'   each child of the root (`0` for none).
#' @keywords internal
.edt_root_children <- function(st) {
  root_children <- below <- matrix(0L, nrow(st$parent), ncol(st$parent))
  for (g in seq_len(nrow(st$parent))) {
    ord <- st$order[g, st$order[g, ] > 0]
    pa <- st$parent[g, ord[-1]]
    at_root <- pa == ord[1]
    root_children[g, seq_len(sum(at_root))] <- ord[-1][at_root]
    below[g, pa[!at_root]] <- ord[-1][!at_root]
  }
  return(list(root_children = root_children, below = below))
}

#' Pack each pathway's children of the root with the events below them
#'
#' @param below_root The output of [.edt_root_children()].
#' @return An integer pathway by 2 by event array: `[g, 1, ]` is
#'   `root_children[g, ]` and `[g, 2, ]` is `below[g, ]`.
#' @keywords internal
.edt_pack_root_children <- function(below_root) {
  out <- array(
    0L, c(nrow(below_root$root_children), 2L, ncol(below_root$root_children))
  )
  out[, 1L, ] <- below_root$root_children
  out[, 2L, ] <- below_root$below
  return(out)
}

#' Recorded dates of the events of each row's pathway
#' @param dates Integer matrix of recorded dates, one row per row of data and
#'   one column per event, `.edt_missing_date` or `NA` where unrecorded.
#' @param g Pathway of each row.
#' @param st The tree structure from [.edt_delay_structure()].
#' @return `dates`, with `NA` where the date is unrecorded or the event is not
#'   in the row's pathway.
#' @keywords internal
.edt_pathway_dates <- function(dates, g, st) {
  dates[!.edt_is_recorded(dates) | st$active[g, , drop = FALSE] == 0L] <-
    NA_integer_
  return(dates)
}

#' First and last date of each row
#' @param dates Matrix of dates, `NA` where unrecorded.
#' @return A list with `first` and `last`, `Inf` and `-Inf` for a row without
#'   a date.
#' @keywords internal
.edt_row_range <- function(dates) {
  return(suppressWarnings(list(
    first = apply(dates, 1, min, na.rm = TRUE),
    last = apply(dates, 1, max, na.rm = TRUE)
  )))
}

#' What the closed-form indices are built from
#'
#' @param data An `epidist_tree_model`.
#' @return A list. These have one entry or row for each row of data:
#'   - `dates` and `upper`: the first and last day of each recorded date, from
#'     [.edt_pathway_dates()]. They differ for a date known only to a range of
#'     days;
#'   - `first` and `last`: the earliest and latest recorded day;
#'   - `g`, `tobs`, `tref`, `ewin` and `stratum`: the row's pathway,
#'     observation time, first day of the root window, days from it a wrong
#'     date can fall on, and stratum;
#'   - `all_occurred_key`: the output of [.edt_all_occurred_key()];
#'   - `within_day`: the output of [.edt_row_within_day()];
#'   - `all_wrong_key`: the pathway and recorded pattern of each row whose
#'     all-wrong roots are looked up, and `0` for every other row (see
#'     [.edt_data_index()]).
#'
#'   The others describe the model: the tree structure `st`, the maximum delays
#'   `D`, the number of delays `n_k`, `pairs`, from [.edt_pairs()], `curve`,
#'   whether the root prior is a curve, `max_shift`, the largest shift of an
#'   error kernel (see [.edt_error_reach_of()]), and `nodes`, the number of
#'   nodes of the time within the day.
#' @keywords internal
.edt_index_rows <- function(data) {
  st <- attr(data, "structure")
  max_delay <- attr(data, "max_delay")
  g <- data$edt_pathway
  tobs <- data$edt_tobs
  max_shift <- .edt_error_reach_of(data)
  nodes <- .edt_quad_of(data)
  dates <- .edt_pathway_dates(.edt_model_dates(data), g, st)
  upper <- .edt_pathway_dates(.edt_model_dates(data, "edt_u"), g, st)
  within_day <- .edt_row_within_day(dates, g, st, nodes)
  # The root message when every record is wrong is shared by the rows of a
  # stratum with the same recorded pattern. For a within-day row it does not
  # depend on the observation time.
  all_wrong_key <- ifelse(
    !.edt_is_inf(tobs) | within_day > 0L, .edt_row_pattern(dates, g, st), 0L
  )
  return(list(
    dates = dates, upper = upper, first = .edt_row_range(dates)$first,
    last = .edt_row_range(upper)$last, g = g, tobs = tobs, tref = data$edt_tref,
    ewin = data$edt_ewin, stratum = data$edt_stratum,
    all_occurred_key = .edt_all_occurred_key(
      upper, g, tobs, st, max_delay, max_shift
    ),
    within_day = within_day, all_wrong_key = as.integer(all_wrong_key), st = st,
    D = max_delay, n_k = nrow(attr(data, "delays")), pairs = .edt_pairs(st),
    curve = identical(attr(data, "primary"), "curve"), max_shift = max_shift,
    nodes = nodes
  ))
}

#' Closed-form indices of each row
#'
#' Everything the closed-form likelihood needs from a row that does not
#' depend on parameters, built once in R rather than in every gradient. As
#' in epidist's marginal model, Stan then only looks these up.
#'
#' A pending row sums its roots up to its latest recorded date and looks the
#' later roots up, which make every record wrong. The lookup assumes each row's
#' root window ends at its observation time, as [as_epidist_tree_model()] builds
#' it. Rows whose events have all occurred are indexed as if their observation
#' time were infinite.
#'
#' @param data An `epidist_tree_model`.
#' @param rows Output of [.edt_index_rows()].
#' @return A list of integer arrays, each with one row per row of data:
#'   - `cfcol`, by event: the column of the event's evidence coefficients in
#'     Stan, `kind * E + e` for event `e` of `E` with a record of kind `0`
#'     (unrecorded), `1` (recorded by the observation time) or `2` (recorded
#'     after it), so above `E` means recorded;
#'   - `root`: the earliest and the latest recorded day;
#'   - `basis` and `offset`, by child of the root (up to two) and term (five):
#'     the basis function (`-1` for no term, `0` for a constant) and offset
#'     of each term of the child's message to the root. Basis functions are
#'     numbered as in [.edt_tables()];
#'   - `all_occurred_key`, `within_day`: as in [.edt_index_rows()];
#'   - `all_wrong_key`: the pathway and recorded pattern of each row with a
#'     finite observation time, and `0` for every other row. A root after a
#'     row's latest recorded date, or after its reach (see
#'     [.edt_all_occurred_key()]) before its observation time if its events have
#'     all occurred, makes every record wrong. So the likelihood of those roots
#'     depends only on the pathway, the pattern and how far the observation time
#'     is from the cut. The Stan likelihood builds it once per stratum, pathway
#'     and pattern and looks each row's value up. A row without an observation
#'     time sums every root, as none is cut.
#'   - `mpat`: the output of [.edt_row_patterns()].
#'   - `kmsg`: the output of [.edt_root_child_tables()].
#' @keywords internal
.edt_data_index <- function(data, rows = .edt_index_rows(data)) {
  dates <- rows$dates
  g <- rows$g
  st <- rows$st
  pair_tables <- rows$pairs
  n_k <- rows$n_k
  n <- nrow(dates)
  n_e <- ncol(dates)
  n_p <- nrow(pair_tables$pairs)
  obs <- !is.na(dates)
  pending <- rows$all_occurred_key == 0L
  tlim <- ifelse(pending, rows$tobs, .edt_inf_time)
  kind <- ifelse(obs, 1L + (dates > tlim), 0L)
  root <- cbind(rows$first, rows$last)
  # Rows without a recorded date in the pathway are not used.
  root[!is.finite(root)] <- 0L
  ix <- list(
    cfcol = unname(kind * n_e + rep(seq_len(n_e), each = n)),
    root = unname(root), basis = array(-1L, c(n, 2L, 5L)),
    offset = array(0L, c(n, 2L, 5L)), all_occurred_key = rows$all_occurred_key,
    within_day = rows$within_day, all_wrong_key = rows$all_wrong_key,
    mpat = .edt_row_patterns(rows), kmsg = .edt_root_child_tables(rows)
  )
  for (x in c("cfcol", "root")) storage.mode(ix[[x]]) <- "integer"
  term <- function(ix, i, root_child, j, b, offset) {
    ix$basis[i, root_child, j] <- as.integer(b)
    ix$offset[i, root_child, j] <- as.integer(offset)
    return(ix)
  }
  below_root <- .edt_root_children(st)
  for (h in which(pair_tables$closed == 1L)) {
    n_root_children <- sum(below_root$root_children[h, ] > 0)
    if (n_root_children > 2L) next
    i <- which(g == h)
    for (j in seq_len(n_root_children)) {
      e <- below_root$root_children[h, j]
      x <- below_root$below[h, e]
      k <- st$pdelay[h, e]
      p <- pair_tables$index[h, e]
      at_e <- i[obs[i, e]]
      ix <- term(ix, at_e, j, 1L, k, dates[at_e, e])
      if (x == 0L) {
        i_pending <- i[pending[i]]
        ix <- term(ix, i_pending, j, 2L, n_k + k, tlim[i_pending])
        ix <- term(ix, i, j, 3L, 0L, 0L)
        next
      }
      at_x <- i[obs[i, x]]
      ix <- term(ix, at_x, j, 2L, 2L * n_k + p, dates[at_x, x])
      i_pending <- i[pending[i]]
      ix <- term(ix, i_pending, j, 3L, 2L * n_k + n_p + p, tlim[i_pending])
      ix <- term(ix, i_pending, j, 4L, n_k + k, tlim[i_pending])
      ix <- term(ix, i, j, 5L, 0L, 0L)
    }
  }
  return(ix)
}

#' Rows that share their messages below the root
#'
#' The messages to the root depend only on a row's stratum and pathway, on its
#' dates below the root relative to the earliest of them, and on its observation
#' time relative to that date where the row is pending. They do not depend on
#' the root's own date or on where the row's root window falls. Rows of a
#' closed-form pathway that share these form a *pattern*, and the Stan
#' likelihood builds each pattern's messages once per stratum
#' (`epidisttree_closed_msgs()`). Each row then sums them over its own root
#' window. A row whose events have all occurred ignores its observation time. A
#' range of days for the root's date does not enter its messages either, so only
#' the row's own sum depends on that range. The messages do depend on the ranges
#' of the events below the root, so rows share a pattern only when those ranges
#' have the same widths. A row that has a range and does not use the closed form
#' builds its own messages in Stan.
#'
#' Rows of other pathways share their grid of messages to the root in the
#' same way (`epidisttree_grid_msgs()`). The grid's messages stop changing
#' once its observation time is past the grid and every delay from it.
#'
#' @param rows Output of [.edt_index_rows()]. Rows of different strata never
#'   share a pattern. With a root curve less is stored per pattern.
#' @return An integer matrix with one row per row of data and three columns:
#'   the pattern of the row, then the first position before and the last
#'   position of its messages in the Stan store. Positions do not overlap
#'   between patterns, and those of a stratum's patterns are contiguous when
#'   rows are sorted by stratum.
#' @keywords internal
.edt_row_patterns <- function(rows) {
  dates <- rows$dates
  g <- rows$g
  tobs <- rows$tobs
  all_occurred_key <- rows$all_occurred_key
  st <- rows$st
  max_shift <- rows$max_shift
  within_day <- rows$within_day
  n <- nrow(dates)
  root <- cbind(seq_along(g), st$order[g, 1])
  # A within-day row passes its messages on the grid, whatever its pathway.
  closed <- rows$pairs$closed[g] == 1L & within_day == 0L
  span <- (.edt_reach(st, rows$D) + st$depth)[g]
  # Closed-form rows: the dates below the root, relative to the earliest.
  below <- dates
  below[root] <- NA_integer_
  below_range <- .edt_row_range(below)
  kmin <- below_range$first
  kmax <- below_range$last
  none <- !is.finite(kmin)
  kmin[none] <- 0L
  below <- below - kmin
  # The days after the first of each range below the root.
  width <- rows$upper - dates
  width[root] <- NA_integer_
  # A pending row's runs stop at its cut: its latest record when its later roots
  # are looked up, and its observation time otherwise.
  tcut <- ifelse(rows$all_wrong_key > 0L, rows$last, tobs)
  tkey <- paste(tobs - kmin, tcut - kmin)
  tkey[none] <- paste(NA, tcut - tobs)[none]
  tkey[all_occurred_key > 0L] <- Inf
  # A kernel's cut depends on how far each record is from the ends of the
  # window and from the observation time, up to the kernel's reach.
  kkey <- rep("", n)
  if (max_shift > 0L) {
    kkey <- .edt_kernel_key(
      dates, rows$tref, rows$ewin,
      ifelse(all_occurred_key > 0L, NA_integer_, tobs), max_shift,
      st$order[g, 1],
      upper = rows$upper
    )
  }
  # Whether the root is recorded decides which events a within-day row
  # integrates over their time within the day.
  rdate <- dates[root]
  root_obs <- !is.na(rdate)
  # Grid rows: the messages stop changing once the observation time is past
  # the latest record, the root's included when a kernel spreads it, by
  # the kernel's shift and every delay from it.
  klast <- ifelse(max_shift > 0L & root_obs, pmax(kmax, rdate), kmax)
  tkey[!closed] <- (
    pmin(tobs, klast + span + max(rows$D) - 1L + max_shift) - kmin
  )[!closed]
  # A kernel spreads the root's own record, so a recorded root outside the
  # range of the dates below it moves the ends of the grid.
  if (max_shift > 0L) {
    rkey <- ifelse(
      root_obs & !none,
      paste(pmin(rdate - kmin, 0L), pmax(rdate - kmax, 0L)), ""
    )
    kkey <- paste(kkey, rkey, sep = ";")
  }
  key <- paste(
    closed, rows$stratum, g, do.call(paste, unname(as.data.frame(below))),
    do.call(paste, unname(as.data.frame(width))), tkey, kkey, within_day,
    root_obs & within_day > 0L,
    sep = "\r"
  )
  id <- match(key, unique(key))
  first <- match(seq_len(max(id)), id)
  # Room for each pattern's messages: a run of days from the reach before
  # the earliest record to the latest, and one up to the observation time.
  # Without a curve each run also holds its running sums.
  days <- rows$last - rows$first + 2L * span + 2L * .edt_row_max_shift(
    max_shift, rows$ewin
  )
  days <- days[first]
  # Rows with no recorded date in their pathway are not used.
  days[!is.finite(days)] <- 0L
  room <- if (rows$curve) days + 6L else 2L * days + 8L
  last <- cumsum(room)
  out <- unname(cbind(id, (last - room)[id], last[id]))
  storage.mode(out) <- "integer"
  return(out)
}

#' Tables of the messages of the children of the root that rows share
#'
#' The message to the root from a child of the root and the leaf below it
#' depends on the root's day only through the days to their records and to the
#' observation time. It depends on the child's delays, the leaf's delay, which
#' of the two are recorded, the days between their records, and the days from
#' the first of them to the observation time. It does not depend on the other
#' events of the row or the pathway. Rows of a stratum with the same child share
#' one table of that message (`epidisttree_root_child_table()`), and each
#' pattern's messages to the root are the product of its children's tables
#' (`epidisttree_closed_msgs()`). A row whose events have all occurred has no
#' such time in its key.
#'
#' A table runs from one day more than the delays can reach before the
#' first of the records and the observation time, to one day after the last
#' of them. A date known to a range of days counts by its first day at the start
#' and its last at the end, and the widths of the ranges of the child and the
#' leaf are part of the table's key. With no record and no observation time it
#' holds the one value of a constant message. With no record and an observation
#' time it is centred on that time.
#' With a kernel error the table also depends on how far each record is
#' from the ends of the root window and from the observation time, up to the
#' reach of the kernel (see [.edt_kernel_offsets()]), and runs the kernel's
#' largest shift further each way.
#'
#' @param rows Output of [.edt_index_rows()]. Rows of different strata never
#'   share a table. A table of a within-day root has one column for each node.
#' @return An integer matrix with one row per row of data and three columns
#'   for each child of the root of the pathway with the most: the number of
#'   the child's table, `0` for none, the position before it in the Stan
#'   store and its length. Tables do not overlap, and those of a stratum are
#'   contiguous when rows are sorted by stratum.
#' @keywords internal
.edt_root_child_tables <- function(rows) {
  n <- nrow(rows$dates)
  below_root <- .edt_root_children(rows$st)
  n_root_children <- max(rowSums(below_root$root_children > 0L))
  out <- matrix(0L, n, 3L * n_root_children)
  if (n_root_children == 0L) {
    return(out)
  }
  tables <- .edt_root_child_table_keys(
    rows, below_root$root_children, n_root_children
  )
  # Numbered in the order the rows reach them, so a stratum's are together.
  flat <- as.vector(t(tables$keys))
  sz <- as.vector(t(tables$size))
  has <- !is.na(flat)
  id <- rep(0L, length(flat))
  id[has] <- match(flat[has], unique(flat[has]))
  first_at <- match(seq_len(max(id, 0L)), id)
  room <- sz[first_at]
  pos <- cumsum(room) - room
  put <- function(v) {
    return(t(matrix(v, n_root_children, n)))
  }
  tid <- put(id)
  at <- put(ifelse(has, pos[pmax(id, 1L)], 0L))
  len <- put(ifelse(has, sz, 0L))
  for (q in seq_len(n_root_children)) {
    out[, 3L * (q - 1L) + 1:3] <- cbind(tid[, q], at[, q], len[, q])
  }
  storage.mode(out) <- "integer"
  return(out)
}

#' Which rows share the table of each child of the root
#' @param rows Output of [.edt_index_rows()].
#' @param root_children The children of the root of each pathway, from
#'   [.edt_root_children()].
#' @param n_root_children Number of children of the root of the pathway with the
#'   most.
#' @return A list of two matrices with a row for each row of data and a column
#'   for each child: `keys`, the same for rows that share a table and `NA`
#'   without a child, and `size`, the length of the table.
#' @keywords internal
.edt_root_child_table_keys <- function(rows, root_children, n_root_children) {
  dates <- rows$dates
  g <- rows$g
  st <- rows$st
  max_shift <- rows$max_shift
  within_day <- rows$within_day
  n <- nrow(dates)
  row_max_shift <- .edt_row_max_shift(max_shift, rows$ewin)
  obs <- !is.na(dates)
  # The observation time a row's messages see, none for a row whose events have
  # all occurred.
  pending <- rows$all_occurred_key == 0L & !.edt_is_inf(rows$tobs)
  tl <- ifelse(pending, rows$tobs, NA_integer_)
  keys <- matrix(NA_character_, n, n_root_children)
  size <- matrix(0L, n, n_root_children)
  for (gi in unique(g)) {
    at <- which(g == gi)
    below <- .edt_subtrees(st, gi, rows$D)
    root <- st$order[gi, 1]
    # Events integrated over their time within the day, by recorded pattern.
    pat <- apply(
      obs[at, , drop = FALSE] + 0L, 1, paste,
      collapse = ""
    )
    sc <- do.call(rbind, lapply(
      unique(pat), function(p) {
        rec <- strsplit(p, "", fixed = TRUE)[[1]] == "1"
        return(.edt_within_day_events(gi, st, rec))
      }
    ))[match(pat, unique(pat)), , drop = FALSE]
    root_sc <- sc[, root] & within_day[at] > 0L
    for (q in seq_len(n_root_children)) {
      e <- root_children[gi, q]
      if (e == 0L) {
        next
      }
      members <- below$members[[e]]
      reach <- below$reach[e]
      # Recorded dates of the child and everything below it.
      x <- dates[at, members, drop = FALSE]
      x_last <- rows$upper[at, members, drop = FALSE]
      first <- .edt_row_range(x)$first
      last <- .edt_row_range(x_last)$last
      first[!is.finite(first)] <- NA_integer_
      last[!is.finite(last)] <- NA_integer_
      tr <- tl[at]
      pending_r <- pending[at]
      # The same window as epidisttree_root_child_window().
      lo <- pmin(first, tr, na.rm = TRUE)
      hi <- pmax(last, tr, na.rm = TRUE)
      size[at, q] <- ifelse(
        is.na(first) & !pending_r, 1L,
        hi - lo + reach + 3L + 2L * row_max_shift[at]
      ) * ifelse(root_sc, rows$nodes, 1L)
      # Days from the first record to the observation time, or from the
      # observation time to itself without a record.
      to_t <- ifelse(
        pending_r, tr - ifelse(is.na(first), tr, first), NA_integer_
      )
      # Each record's first and last day.
      rel <- cbind(x - first, x_last - first)
      rel_key <- do.call(paste, c(as.data.frame(unname(rel)), sep = ","))
      kkey <- rep("", length(at))
      if (max_shift > 0L) {
        kkey <- .edt_kernel_key(
          dates[at, , drop = FALSE], rows$tref[at], rows$ewin[at], tl[at],
          max_shift, rep(0L, length(at)),
          cols = matrix(
            c(members, rep(0L, ncol(dates) - length(members))),
            length(at), ncol(dates),
            byrow = TRUE
          ),
          upper = rows$upper[at, , drop = FALSE]
        )
      }
      # Which events are integrated over their time within the day depends
      # on the root and on whether anything outside the subtree is recorded.
      outside <- within_day[at] > 0L &
        rowSums(obs[at, -members, drop = FALSE]) > 0L
      keys[at, q] <- paste(
        rows$stratum[at], within_day[at], gi, e, rel_key, to_t, kkey,
        root_sc, outside,
        sep = "\r"
      )
    }
  }
  return(list(keys = keys, size = size))
}

#' Events below each event of a pathway
#'
#' @param st The tree structure from [.edt_delay_structure()].
#' @param g Pathway.
#' @inheritParams .edt_limits
#' @return A list with `members`, for each event the event and every event
#'   below it, and `reach`, for each event the longest sum of the maximum
#'   delays along a path from its parent's date to an event below it.
#'   Both are empty or `0` for events outside the pathway.
#' @keywords internal
.edt_subtrees <- function(st, g, D) {
  n_e <- ncol(st$parent)
  parent <- st$parent[g, ]
  Dk <- .edt_limits(D, st)
  members <- lapply(seq_len(n_e), function(e) {
    return(integer(0))
  })
  since <- integer(n_e)
  ord <- st$order[g, st$order[g, ] > 0]
  for (e in ord[-1]) {
    since[e] <- since[parent[e]] + Dk[st$pdelay[g, e]]
  }
  for (e in rev(ord)) {
    members[[e]] <- c(e, unlist(members[which(parent == e)]))
  }
  reach <- integer(n_e)
  for (e in ord[-1]) {
    reach[e] <- max(since[members[[e]]]) - since[parent[e]]
  }
  return(list(members = members, reach = reach))
}

#' Rows whose events have all occurred
#'
#' A row's reach is the latest an event can fall after its root (see
#' [.edt_reach()]). A row's events have all occurred when its latest recorded
#' date is at least its reach before its observation time, or that time is
#' infinite. The row is pending otherwise. Every event below a root up to the
#' reach before the observation time has happened by then. A later root makes
#' every recorded date wrong. So the likelihood of a row whose events have all
#' occurred is a sum over earlier roots without censoring, plus a term that
#' depends only on which events are recorded. The Stan likelihood builds that
#' term once per stratum, pathway and recorded pattern.
#'
#' @inheritParams .edt_pathway_dates
#' @param tobs Observation time of each row.
#' @param D Maximum delay, one for every delay or one per delay.
#' @param shift Largest shift of an error kernel, `0` without one.
#' @return An integer vector, `0` for a pending row and otherwise the index of
#'   its pathway and recorded pattern, from `1` to the number of pathways times
#'   `2^E`.
#' @keywords internal
.edt_all_occurred_key <- function(dates, g, tobs, st, D, shift = 0L) {
  last <- .edt_row_range(.edt_pathway_dates(dates, g, st))$last
  all_occurred <- .edt_is_inf(tobs) |
    last <= tobs - .edt_reach(st, D)[g] - shift
  return(as.integer(ifelse(all_occurred, .edt_row_pattern(dates, g, st), 0L)))
}

#' Pathway and recorded pattern of each row
#'
#' @inheritParams .edt_pathway_dates
#' @return An integer vector indexing each row's pathway and which of its
#'   events are recorded, from `1` to the number of pathways times `2^E`.
#' @keywords internal
.edt_row_pattern <- function(dates, g, st) {
  n_e <- ncol(dates)
  obs <- !is.na(.edt_pathway_dates(dates, g, st))
  pattern <- as.vector(obs %*% 2L^(seq_len(n_e) - 1L))
  return(as.integer((g - 1L) * 2L^n_e + pattern + 1L))
}

#' Tables the closed-form likelihood sums the root's date with
#'
#' Each message to the root is a sum of terms, each a coefficient times a basis
#' function of the root date: a delay pmf or CDF, or the pmf or CDF of a pair of
#' delays in sequence. Basis functions are numbered pmfs `1:K`, CDFs `K +
#' 1:K`, pair pmfs `2K + 1:P` and pair CDFs `2K + P + 1:P`. With two children of
#' the root, the sum over the root's date of a product of two terms is a lag
#' table when one term is a pmf (`lags`), and a tail sum of a CDF or of the
#' product of two CDFs otherwise (`tails`, with `0` for a single CDF). Only the
#' combinations some pathway needs are listed. For rows whose events have all
#' occurred every CDF term is one, so without pending rows no CDF tables are
#' needed.
#'
#' @param st The tree structure from [.edt_delay_structure()].
#' @param n_k Number of delays.
#' @param pending Whether any row is pending.
#' @param pairs Output of [.edt_pairs()].
#' @return A list with `lags` and `tails`, two-column matrices of basis
#'   function pairs with at least one row, and `lagid` and `tailid`, basis
#'   by basis (for `tailid`, basis by basis plus one) matrices of each
#'   combination's position in the Stan tables, which hold the lag tables
#'   and then the tail tables.
#' @keywords internal
.edt_tables <- function(st, n_k, pending, pairs = .edt_pairs(st)) {
  n_p <- nrow(pairs$pairs)
  n_b <- 2L * n_k + 2L * n_p
  is_pmf <- function(b) {
    return(b <= n_k | (b > 2L * n_k & b <= 2L * n_k + n_p))
  }
  lags <- matrix(0L, 0, 2)
  tails <- matrix(0L, 0, 2)
  for (g in which(pairs$closed == 1L)) {
    ord <- st$order[g, st$order[g, ] > 0]
    root_children <- ord[st$parent[g, ord] == ord[1]]
    if (length(root_children) > 2L) next
    basis <- lapply(root_children, function(e) {
      k <- st$pdelay[g, e]
      p <- pairs$index[g, e]
      b <- if (p == 0L) {
        c(k, n_k + k)
      } else {
        c(k, 2L * n_k + p, 2L * n_k + n_p + p, n_k + k)
      }
      if (!pending) b <- b[is_pmf(b)]
      return(b)
    })
    one <- unlist(basis)
    one <- one[!is_pmf(one)]
    tails <- rbind(tails, cbind(one, rep(0L, length(one))))
    if (length(root_children) < 2L) next
    combos <- expand.grid(b1 = basis[[1]], b2 = basis[[2]])
    both_cdf <- !is_pmf(combos$b1) & !is_pmf(combos$b2)
    cdfs <- combos[both_cdf, , drop = FALSE]
    tails <- rbind(tails, cbind(pmin(cdfs$b1, cdfs$b2), pmax(cdfs$b1, cdfs$b2)))
    # The first of a lag pair is a pmf: the smaller when both are.
    pmfs <- combos[!both_cdf, , drop = FALSE]
    swap <- !is_pmf(pmfs$b1) | (is_pmf(pmfs$b2) & pmfs$b2 < pmfs$b1)
    lags <- rbind(lags, cbind(
      ifelse(swap, pmfs$b2, pmfs$b1), ifelse(swap, pmfs$b1, pmfs$b2)
    ))
  }
  lags <- unique(lags)
  tails <- unique(tails)
  # Stan data cannot hold an empty matrix here, so dummies stand in.
  if (nrow(lags) == 0) lags <- matrix(1L, 1, 2)
  if (nrow(tails) == 0) tails <- matrix(c(n_k + 1L, 0L), 1, 2)
  lagid <- matrix(0L, n_b, n_b)
  lagid[lags] <- seq_len(nrow(lags))
  # Stan stores the tail tables after the lag tables.
  tailid <- matrix(0L, n_b, n_b + 1L)
  tailid[cbind(tails[, 1], tails[, 2] + 1L)] <- nrow(lags) +
    seq_len(nrow(tails))
  return(list(
    lags = unname(lags), tails = unname(tails), lagid = lagid,
    tailid = tailid
  ))
}

#' Largest shift of an error kernel in each row
#'
#' @param max_shift Largest shift of the kernels, `0` without one.
#' @param ewin Number of days from the start of each row's root window a
#'   wrong date can fall on. A shift is less than it.
#' @return The largest shift of each row, as in `epidisttree_row_max_shift()`.
#' @keywords internal
.edt_row_max_shift <- function(max_shift, ewin) {
  if (max_shift == 0L) {
    return(rep(0L, length(ewin)))
  }
  return(as.integer(pmin(max_shift, ewin - 1L)))
}

#' Distances from a record to what cuts its error kernel
#'
#' The evidence a record gives about the true date `u` of its event is
#' cut by the ends of the root window and by the observation time (see
#' `epidisttree_kernel_ev()`). It depends on the distances from the record
#' to each, which stop mattering at the kernel's reach: twice the largest
#' shift for the ends of the window, and the largest shift for the
#' observation time. Rows with the same capped distances have the same
#' evidence.
#'
#' @param y Recorded dates.
#' @param tref,ewin First day of the root window and number of days from it
#'   a wrong date can fall on.
#' @param tl Observation time, `NA` or infinite for none.
#' @param max_shift Largest shift of the kernels.
#' @param last Last day of each record, `y` for a single day. The kernels of
#'   the days of a range are cut alike when its ends are, so the first day
#'   gives the distance to the start of the window and the last day the
#'   others.
#' @return An integer matrix with a column for the capped distance to the
#'   first day of the window, to its last day and to the observation time.
#'   A record outside the window has no kernel, so its distances to the
#'   ends stop at minus its number of days, where a range has left it.
#' @keywords internal
.edt_kernel_offsets <- function(y, tref, ewin, tl, max_shift, last = y) {
  k <- .edt_row_max_shift(max_shift, ewin)
  tl[is.na(tl) | .edt_is_inf(tl)] <- .edt_inf_time
  days <- last - y + 1L
  a <- pmax(pmin(y - tref, 2L * k), -days)
  b <- pmax(pmin(tref + ewin - 1L - last, 2L * k), -days)
  # Large when there is no observation time, so capped as if every event had
  # occurred.
  cc <- pmax(pmin(tl - last, k), -k - days)
  out <- cbind(a, b, cc)
  storage.mode(out) <- "integer"
  return(out)
}

#' Key of the kernel cuts of the records of each row
#'
#' @param dates Matrix of dates, one column per event, `NA` where
#'   unrecorded.
#' @inheritParams .edt_kernel_offsets
#' @param skip Column of each row to leave out, `0` for none. The root's
#'   record has no kernel in the messages below it.
#' @param cols Optionally a matrix with the columns to use for each row,
#'   `0` for none. Otherwise every column but `skip`.
#' @param upper Matrix of the last day of each date, as `dates`.
#' @return A character vector, one key per row.
#' @keywords internal
.edt_kernel_key <- function(dates, tref, ewin, tl, max_shift, skip,
                            cols = NULL, upper = dates) {
  n <- nrow(dates)
  if (is.null(cols)) {
    cols <- matrix(seq_len(ncol(dates)), n, ncol(dates), byrow = TRUE)
    cols[cols == skip] <- 0L
  }
  key <- rep("", n)
  for (j in seq_len(ncol(cols))) {
    e <- cols[, j]
    ix <- cbind(seq_len(n), pmax(e, 1L))
    rec <- e > 0L & !is.na(dates[ix])
    off <- .edt_kernel_offsets(
      dates[ix], tref, ewin, tl, max_shift, upper[ix]
    )
    part <- ifelse(rec, do.call(paste, c(as.data.frame(off), sep = ",")), "-")
    key <- paste(key, part, sep = ";")
  }
  return(key)
}
