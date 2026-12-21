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
  kids <- tabulate(st$parent[g, ord[-1]], nbins = ncol(st$parent))
  inner <- ord[-1][kids[ord[-1]] > 0]
  return(all(kids[inner] <= 1L))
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

#' Log normalising constant of the growth root prior
#'
#' @param rho Growth rates.
#' @param win Number of days in the window.
#' @return `log(sum(exp(-rho * (0:(win - 1)))))` for each rate.
#' @keywords internal
.edt_root_lnorm <- function(rho, win) {
  return(vapply(rho, function(x) {
    # The largest weight is factored out so the sum cannot overflow.
    lw <- -x * seq(0, win - 1)
    return(max(lw) + log(sum(exp(lw - max(lw)))))
  }, numeric(1)))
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
#' @return A list of pathway by event matrices: `kids`, the children of the
#'   root in topological order padded with `0`, and `below`, the event below
#'   each child of the root (`0` for none).
#' @keywords internal
.edt_kids <- function(st) {
  kids <- below <- matrix(0L, nrow(st$parent), ncol(st$parent))
  for (g in seq_len(nrow(st$parent))) {
    ord <- st$order[g, st$order[g, ] > 0]
    pa <- st$parent[g, ord[-1]]
    at_root <- pa == ord[1]
    kids[g, seq_len(sum(at_root))] <- ord[-1][at_root]
    below[g, pa[!at_root]] <- ord[-1][!at_root]
  }
  return(list(kids = kids, below = below))
}

#' Pack each pathway's children of the root with the events below them
#'
#' @param kids The output of [.edt_kids()].
#' @return An integer pathway by 2 by event array: `[g, 1, ]` is `kids[g, ]`
#'   and `[g, 2, ]` is `below[g, ]`.
#' @keywords internal
.edt_pack_kids <- function(kids) {
  out <- array(0L, c(nrow(kids$kids), 2L, ncol(kids$kids)))
  out[, 1L, ] <- kids$kids
  out[, 2L, ] <- kids$below
  return(out)
}

#' Closed-form indices of each row
#'
#' Everything the closed-form likelihood needs from a row that does not
#' depend on parameters, built once in R rather than in every gradient. As
#' in epidist's marginal model, Stan then only looks these up.
#'
#' @param dates Integer matrix of recorded dates, one row per row of data and
#'   one column per event, `.edt_missing_date` or `NA` where unrecorded.
#' @param g Pathway of each row.
#' @param tobs Observation time of each row.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param D Maximum delay, one for every delay or one per delay.
#' @param n_k Number of delays.
#' @param pairs Output of [.edt_pairs()].
#' @param far Output of [.edt_row_far()]. Rows far from their observation
#'   time are indexed as if it were infinite.
#' @param split Whether rows near their observation time sum their roots
#'   up to their latest recorded date and look the later roots up. `FALSE`
#'   sums every root of a near row, which the tests use as the reference.
#'   The lookup assumes each row's root window ends at its observation
#'   time, as [as_epidist_tree_model()] builds it.
#' @param stratum Stratum of each row, as in [.edt_row_patterns()].
#' @param curve Whether the root prior is a curve, as in
#'   [.edt_row_patterns()].
#' @param kw Largest shift of an error kernel (see [.edt_error_reach_of()]). A
#'   row is far only when its latest record is also more than this before
#'   its observation time.
#' @param tref,ewin First day of each row's root window and the number of
#'   days from it a wrong date can fall on. They are only used with a
#'   kernel (`kw > 0`), whose cut at the window's ends makes messages
#'   depend on them (see [.edt_kernel_offsets()]).
#' @return A list of integer arrays, each with one row per row of data:
#'   - `cfcol`, by event: the column of the event's evidence coefficients in
#'     Stan, `kind * E + e` for event `e` of `E` with a record of kind `0`
#'     (unrecorded), `1` (recorded by the observation time) or `2` (recorded
#'     after it), so above `E` means recorded;
#'   - `root`: the earliest and the latest recorded date;
#'   - `basis` and `offset`, by child of the root (up to two) and term (five):
#'     the basis function (`-1` for no term, `0` for a constant) and offset
#'     of each term of the child's message to the root. Basis functions are
#'     numbered as in [.edt_tables()];
#'   - `far`: as `far`;
#'   - `late`: the pathway and recorded pattern of each row with a finite
#'     observation time, and `0` for every other row. A root after a row's
#'     latest recorded date, or after its reach (see [.edt_row_far()]) before
#'     its observation time if far, makes every record wrong. So the likelihood
#'     of those roots depends only on the pathway, the pattern and how far
#'     the observation time is from the cut. The Stan likelihood builds it
#'     once per stratum, pathway and pattern and looks each row's value up.
#'     A row without an observation time sums every root, as none is cut.
#'   - `mpat`: the output of [.edt_row_patterns()].
#'   - `kmsg`: the output of [.edt_row_kid_tables()].
#' @keywords internal
.edt_row_index <- function(dates, g, tobs, st, D, n_k, pairs = .edt_pairs(st),
                           far = .edt_row_far(dates, g, tobs, st, D, kw),
                           split = TRUE, stratum = rep(1L, nrow(dates)),
                           curve = FALSE, kw = 0L, tref = rep(0L, nrow(dates)),
                           ewin = rep(.edt_inf_time, nrow(dates)),
                           nodes = 1L) {
  n <- nrow(dates)
  n_e <- ncol(dates)
  n_p <- nrow(pairs$pairs)
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .edt_missing_date
  near <- far == 0L
  tlim <- ifelse(near, tobs, .edt_inf_time)
  kind <- ifelse(obs, 1L + (dates > tlim), 0L)
  cfcol <- kind * n_e + rep(seq_len(n_e), each = n)
  rec <- dates
  rec[!obs] <- NA_integer_
  min_obs <- suppressWarnings(apply(rec, 1, min, na.rm = TRUE))
  max_obs <- suppressWarnings(apply(rec, 1, max, na.rm = TRUE))
  root <- cbind(min_obs, max_obs)
  # Rows without a recorded date in the pathway are not used.
  root[!is.finite(root)] <- 0L
  ix <- list(
    cfcol = unname(cfcol), root = unname(root),
    basis = array(-1L, c(n, 2L, 5L)), offset = array(0L, c(n, 2L, 5L)),
    far = as.integer(far)
  )
  ix$scoped <- .edt_row_scope(dates, g, st, nodes)
  # The root message when every record is wrong is shared by the rows of a
  # stratum with the same recorded pattern. For a scoped row it does not
  # depend on the observation time.
  ix$late <- as.integer(ifelse(
    (!.edt_is_inf(tobs) & (!near | split)) | ix$scoped > 0L,
    .edt_row_pattern(dates, g, st), 0L
  ))
  ctx <- list(
    dates = dates, g = g, tobs = tobs, far = far, st = st, D = D,
    pairs = pairs, stratum = stratum, curve = curve, late = ix$late, kw = kw,
    tref = tref, ewin = ewin, scoped = ix$scoped, nodes = nodes
  )
  ix$mpat <- .edt_row_patterns(ctx)
  ix$kmsg <- .edt_row_kid_tables(ctx)
  ix$kcut <- .edt_row_cuts(ctx)
  for (x in c("cfcol", "root")) storage.mode(ix[[x]]) <- "integer"
  term <- function(ix, i, kid, j, b, offset) {
    ix$basis[i, kid, j] <- as.integer(b)
    ix$offset[i, kid, j] <- as.integer(offset)
    return(ix)
  }
  kids <- .edt_kids(st)
  for (h in which(pairs$closed == 1L)) {
    n_kids <- sum(kids$kids[h, ] > 0)
    if (n_kids > 2L) next
    i <- which(g == h)
    for (j in seq_len(n_kids)) {
      e <- kids$kids[h, j]
      x <- kids$below[h, e]
      k <- st$pdelay[h, e]
      p <- pairs$index[h, e]
      at_e <- i[obs[i, e]]
      ix <- term(ix, at_e, j, 1L, k, dates[at_e, e])
      if (x == 0L) {
        i_near <- i[near[i]]
        ix <- term(ix, i_near, j, 2L, n_k + k, tlim[i_near])
        ix <- term(ix, i, j, 3L, 0L, 0L)
        next
      }
      at_x <- i[obs[i, x]]
      ix <- term(ix, at_x, j, 2L, 2L * n_k + p, dates[at_x, x])
      i_near <- i[near[i]]
      ix <- term(ix, i_near, j, 3L, 2L * n_k + n_p + p, tlim[i_near])
      ix <- term(ix, i_near, j, 4L, n_k + k, tlim[i_near])
      ix <- term(ix, i, j, 5L, 0L, 0L)
    }
  }
  return(ix)
}

#' Closed-form indices of each row of a prepared data set
#' @param data An `epidist_tree_model`.
#' @return Output of [.edt_row_index()].
#' @keywords internal
.edt_data_index <- function(data) {
  st <- attr(data, "structure")
  dates <- .edt_model_dates(data)
  return(.edt_row_index(
    dates, data$edt_pathway, data$edt_tobs, st, attr(data, "max_delay"),
    nrow(attr(data, "delays")),
    stratum = data$edt_stratum,
    curve = identical(attr(data, "primary"), "curve"),
    kw = .edt_error_reach_of(data),
    tref = data$edt_tref, ewin = data$edt_ewin,
    nodes = .edt_quad_of(data)
  ))
}

#' The rows of a context of [.edt_row_patterns()] in `keep`
#' @param ctx The list [.edt_row_index()] passes to its helpers, with the
#'   dates, pathway, observation time, `far`, stratum, `late`, `tref`,
#'   `ewin` and `scoped` of each row, and the rest as given to it.
#' @param keep Logical or integer index of the rows.
#' @return `ctx` with only those rows.
#' @keywords internal
.edt_ctx_rows <- function(ctx, keep) {
  by_row <- c("g", "tobs", "far", "stratum", "late", "tref", "ewin", "scoped")
  ctx$dates <- ctx$dates[keep, , drop = FALSE]
  ctx[by_row] <- lapply(ctx[by_row], function(x) x[keep])
  return(ctx)
}

#' Rows that share their messages below the root
#'
#' The messages to the root depend only on a row's stratum and pathway, on
#' its dates below the root relative to the earliest of them, and on its
#' observation time relative to that date where it is near enough to
#' censor them. They do not depend on the root's own date or on where the
#' row's root window falls. Rows of a closed-form pathway that share these
#' form a *pattern*, and the Stan likelihood builds each pattern's messages
#' once per stratum (`epidisttree_closed_msgs()`). Each row then sums them
#' over its own root window. A row far from its observation time ignores
#' it.
#'
#' Rows of other pathways share their grid of messages to the root in the
#' same way (`epidisttree_grid_msgs()`). The grid's messages stop changing
#' once its observation time is past the grid and every delay from it.
#'
#' @param ctx The list [.edt_row_index()] builds for its helpers. Its
#'   `dates`, `g`, `tobs`, `far`, `stratum`, `late`, `tref`, `ewin` and
#'   `scoped` have one entry or row for each row of data. `far` is the
#'   output of [.edt_row_far()], `late` the `late` index of
#'   [.edt_row_index()], `stratum` the stratum of each row, which rows of
#'   different strata never share a pattern across, `curve` whether the
#'   root prior is a curve, which stores less per pattern, and `scoped` the
#'   output of [.edt_row_scope()]. `st`, `D`, `pairs`, `kw` and `nodes` are
#'   as in [.edt_row_index()].
#' @return An integer matrix with one row per row of data and three columns:
#'   the pattern of the row, then the first position before and the last
#'   position of its messages in the Stan store. Positions do not overlap
#'   between patterns, and those of a stratum's patterns are contiguous when
#'   rows are sorted by stratum.
#' @keywords internal
.edt_row_patterns <- function(ctx) {
  dates <- ctx$dates
  g <- ctx$g
  tobs <- ctx$tobs
  far <- ctx$far
  st <- ctx$st
  max_delay <- ctx$D
  pair_tables <- ctx$pairs
  stratum <- ctx$stratum
  use_curve <- ctx$curve
  late <- ctx$late
  kw <- ctx$kw
  tref <- ctx$tref
  ewin <- ctx$ewin
  scoped <- ctx$scoped
  n <- nrow(dates)
  # A scoped row passes its messages on the grid, whatever its pathway.
  closed <- pair_tables$closed[g] == 1L & scoped == 0L
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .edt_missing_date
  rec <- dates
  rec[!obs] <- NA_integer_
  min_obs <- suppressWarnings(apply(rec, 1, min, na.rm = TRUE))
  max_obs <- suppressWarnings(apply(rec, 1, max, na.rm = TRUE))
  span <- (.edt_reach(st, max_delay) + st$depth)[g]
  # Closed-form rows: the dates below the root, relative to the earliest.
  below <- rec
  below[cbind(seq_along(g), st$order[g, 1])] <- NA_integer_
  kmin <- suppressWarnings(apply(below, 1, min, na.rm = TRUE))
  none <- !is.finite(kmin)
  kmin[none] <- 0L
  below <- below - kmin
  # A near row's runs stop at its cut: its latest record when its later
  # roots are looked up, and its observation time otherwise.
  tcut <- ifelse(late > 0L, max_obs, tobs)
  tkey <- paste(tobs - kmin, tcut - kmin)
  tkey[none] <- paste(NA, tcut - tobs)[none]
  tkey[far > 0L] <- Inf
  # Grid rows: the observation time until it stops mattering.
  kmax <- suppressWarnings(apply(below, 1, max, na.rm = TRUE)) + kmin
  # A kernel's cut depends on how far each record is from the ends of the
  # window and from the observation time, up to the kernel's reach.
  kkey <- rep("", n)
  if (kw > 0L) {
    kkey <- .edt_kernel_key(
      dates, obs, tref, ewin, ifelse(far > 0L, NA_integer_, tobs), kw,
      st$order[g, 1]
    )
  }
  # Whether the root is recorded decides which events a scoped row
  # integrates over their time within the day.
  root_obs <- obs[cbind(seq_along(g), st$order[g, 1])]
  # The grid's messages stop changing once the observation time is past
  # the latest record, the root's included when a kernel spreads it, by
  # the kernel's shift and every delay from it.
  rlast <- dates[cbind(seq_along(g), st$order[g, 1])]
  klast <- ifelse(kw > 0L & root_obs, pmax(kmax, rlast), kmax)
  tkey[!closed] <- (
    pmin(tobs, klast + span + max(max_delay) - 1L + kw) - kmin
  )[!closed]
  # A kernel spreads the root's own record, so a recorded root outside the
  # range of the dates below it moves the ends of the grid.
  if (kw > 0L) {
    rdate <- dates[cbind(seq_along(g), st$order[g, 1])]
    kmaxb <- suppressWarnings(apply(below + kmin, 1, max, na.rm = TRUE))
    rkey <- ifelse(
      root_obs & !none,
      paste(pmin(rdate - kmin, 0L), pmax(rdate - kmaxb, 0L)), ""
    )
    kkey <- paste(kkey, rkey, sep = ";")
  }
  key <- paste(
    closed, stratum, g, do.call(paste, unname(as.data.frame(below))), tkey,
    kkey, scoped, root_obs & scoped > 0L,
    sep = "\r"
  )
  id <- match(key, unique(key))
  first <- match(seq_len(max(id)), id)
  # Room for each pattern's messages: a run of days from the reach before
  # the earliest record to the latest, and one up to the observation time.
  # Without a curve each run also holds its running sums.
  days <- (max_obs - min_obs + 2L * span + 2L * .edt_row_kw(kw, ewin))
  days <- days[first]
  # Rows with no recorded date in their pathway are not used.
  days[!is.finite(days)] <- 0L
  room <- if (use_curve) days + 6L else 2L * days + 8L
  last <- cumsum(room)
  out <- unname(cbind(id, (last - room)[id], last[id]))
  storage.mode(out) <- "integer"
  return(out)
}

#' Number of the kernel cut of each recorded date of each row
#'
#' A recorded date's kernel evidence is cut by the ends of the root window
#' and by the observation time, and depends only on the capped distances to
#' them (see [.edt_kernel_offsets()]). Dates of the same stratum, with the
#' same largest shift and distances, have the same evidence per unit
#' probability of a wrong date, and so the same kernel smoothed by a delay.
#' Stan builds each such kernel once and each date scales it. A date the
#' window and the observation time do not cut has the stratum's kernel
#' instead.
#'
#' @param ctx The list [.edt_row_index()] builds for its helpers (see
#'   [.edt_row_patterns()]).
#' @return An integer matrix with one row per row of data and one column per
#'   event. Each entry is the number of the date's cut kernel, `0` for a date
#'   that is not recorded, not cut, or has no kernel. Numbers run in the
#'   order the rows reach them, so a stratum's are together when rows are
#'   sorted by stratum.
#' @keywords internal
.edt_row_cuts <- function(ctx) {
  dates <- ctx$dates
  n <- nrow(dates)
  out <- matrix(0L, n, ncol(dates))
  if (ctx$kw == 0L) {
    return(out)
  }
  st <- ctx$st
  obs <- st$active[ctx$g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .edt_missing_date
  k <- .edt_row_kw(ctx$kw, ctx$ewin)
  tl <- ifelse(ctx$far > 0L, NA_integer_, ctx$tobs)
  keys <- matrix(NA_character_, n, ncol(dates))
  for (e in seq_len(ncol(dates))) {
    off <- .edt_kernel_offsets(dates[, e], ctx$tref, ctx$ewin, tl, ctx$kw)
    uncut <- off[, 1] >= 2L * k & off[, 2] >= 2L * k & off[, 3] >= k
    has <- obs[, e] & !uncut & k > 0L
    keys[has, e] <- paste(
      ctx$stratum[has], k[has], off[has, 1], off[has, 2], off[has, 3],
      sep = ","
    )
  }
  flat <- as.vector(t(keys))
  has <- !is.na(flat)
  id <- rep(0L, length(flat))
  id[has] <- match(flat[has], unique(flat[has]))
  out <- t(matrix(id, ncol(dates), n))
  storage.mode(out) <- "integer"
  return(unname(out))
}

#' Tables of the messages of the children of the root that rows share
#'
#' The message to the root from a child of the root and the leaf below it
#' depends on the root's day only through the days to their records and to
#' the observation time. It depends on the child's delays, the leaf's delay,
#' which of the two are recorded, the days between their records, and the
#' days from the first of them to the observation time. It does not depend
#' on the other events of the row or the pathway. Rows of a stratum with the
#' same child share one table of that message (`epidisttree_kid_table()`),
#' and each pattern's messages to the root are the product of its
#' children's tables (`epidisttree_closed_msgs()`). A row far from its
#' observation time has no such time in its key.
#'
#' A table runs from one day more than the delays can reach before the
#' first of the records and the observation time, to one day after the last
#' of them. With no record and no observation time it holds the one value of
#' a constant message. With no record and an observation time it is
#' centred on that time.
#' With a kernel error the table also depends on how far each record is
#' from the ends of the root window and from the observation time, up to the
#' reach of the kernel (see [.edt_kernel_offsets()]), and runs the kernel's
#' largest shift further each way.
#'
#' @param ctx The list [.edt_row_index()] builds for its helpers (see
#'   [.edt_row_patterns()]). Rows of different strata never share a table.
#'   `nodes` is the number of nodes of the time within the day, and a table
#'   of a scoped root has one column for each.
#' @return An integer matrix with one row per row of data and three columns
#'   for each child of the root of the pathway with the most: the number of
#'   the child's table, `0` for none, the position before it in the Stan
#'   store and its length. Tables do not overlap, and those of a stratum are
#'   contiguous when rows are sorted by stratum.
#' @keywords internal
.edt_row_kid_tables <- function(ctx) {
  dates <- ctx$dates
  g <- ctx$g
  tobs <- ctx$tobs
  far <- ctx$far
  st <- ctx$st
  max_delay <- ctx$D
  stratum <- ctx$stratum
  kw <- ctx$kw
  tref <- ctx$tref
  ewin <- ctx$ewin
  scoped <- ctx$scoped
  nodes <- ctx$nodes
  n <- nrow(dates)
  kids <- .edt_kids(st)
  n_kids <- max(rowSums(kids$kids > 0L))
  out <- matrix(0L, n, 3L * n_kids)
  if (n_kids == 0L) {
    return(out)
  }
  kws <- .edt_row_kw(kw, ewin)
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .edt_missing_date
  # The observation time a row's messages see, none for a far row.
  near <- far == 0L & !.edt_is_inf(tobs)
  tl <- ifelse(near, tobs, NA_integer_)
  keys <- matrix(NA_character_, n, n_kids)
  size <- matrix(0L, n, n_kids)
  for (gi in unique(g)) {
    rows <- which(g == gi)
    below <- .edt_subtrees(st, gi, max_delay)
    root <- st$order[gi, 1]
    # Events integrated over their time within the day, by recorded pattern.
    pat <- apply(
      obs[rows, , drop = FALSE] + 0L, 1, paste,
      collapse = ""
    )
    sc <- do.call(rbind, lapply(
      unique(pat), function(p) {
        rec <- strsplit(p, "", fixed = TRUE)[[1]] == "1"
        return(.edt_scoped_events(gi, st, rec))
      }
    ))[match(pat, unique(pat)), , drop = FALSE]
    root_sc <- sc[, root] & scoped[rows] > 0L
    for (q in seq_len(n_kids)) {
      e <- kids$kids[gi, q]
      if (e == 0L) {
        next
      }
      members <- below$members[[e]]
      reach <- below$reach[e]
      # Recorded dates of the child and everything below it.
      x <- dates[rows, members, drop = FALSE]
      rec <- obs[rows, members, drop = FALSE]
      x[!rec] <- NA_integer_
      first <- suppressWarnings(apply(x, 1, min, na.rm = TRUE))
      last <- suppressWarnings(apply(x, 1, max, na.rm = TRUE))
      first[!is.finite(first)] <- NA_integer_
      last[!is.finite(last)] <- NA_integer_
      tr <- tl[rows]
      near_r <- near[rows]
      # The same window as epidisttree_kid_window().
      lo <- pmin(first, tr, na.rm = TRUE)
      hi <- pmax(last, tr, na.rm = TRUE)
      size[rows, q] <- ifelse(
        is.na(first) & !near_r, 1L, hi - lo + reach + 3L + 2L * kws[rows]
      ) * ifelse(root_sc, nodes, 1L)
      # Days from the first record to the observation time, or from the
      # observation time to itself without a record.
      to_t <- ifelse(near_r, tr - ifelse(is.na(first), tr, first), NA_integer_)
      rel <- x - first
      rel_key <- do.call(paste, c(as.data.frame(unname(rel)), sep = ","))
      kkey <- rep("", length(rows))
      if (kw > 0L) {
        kkey <- .edt_kernel_key(
          dates[rows, , drop = FALSE], obs[rows, , drop = FALSE], tref[rows],
          ewin[rows], tl[rows], kw, rep(0L, length(rows)),
          cols = matrix(
            c(members, rep(0L, ncol(dates) - length(members))),
            length(rows), ncol(dates),
            byrow = TRUE
          )
        )
      }
      # Which events are integrated over their time within the day depends
      # on the root and on whether anything outside the subtree is recorded.
      outside <- scoped[rows] > 0L &
        rowSums(obs[rows, -members, drop = FALSE]) > 0L
      keys[rows, q] <- paste(
        stratum[rows], scoped[rows], gi, e, rel_key, to_t, kkey,
        root_sc, outside,
        sep = "\r"
      )
    }
  }
  # Numbered in the order the rows reach them, so a stratum's are together.
  flat <- as.vector(t(keys))
  sz <- as.vector(t(size))
  has <- !is.na(flat)
  id <- rep(0L, length(flat))
  id[has] <- match(flat[has], unique(flat[has]))
  first_at <- match(seq_len(max(id, 0L)), id)
  room <- sz[first_at]
  pos <- cumsum(room) - room
  put <- function(v) {
    return(t(matrix(v, n_kids, n)))
  }
  tid <- put(id)
  at <- put(ifelse(has, pos[pmax(id, 1L)], 0L))
  len <- put(ifelse(has, sz, 0L))
  for (q in seq_len(n_kids)) {
    out[, 3L * (q - 1L) + 1:3] <- cbind(tid[, q], at[, q], len[, q])
  }
  storage.mode(out) <- "integer"
  return(out)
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

#' Rows far from their observation time
#'
#' A row's reach is the latest an event can fall after its root (see
#' [.edt_reach()]). A row is far when its latest recorded date is at least
#' its reach before its observation time, or that time is infinite. Every
#' event below a root up to the reach before the observation time has
#' happened by then. A later root makes every recorded date wrong. So a far
#' row's likelihood is a sum over earlier roots without censoring,
#' plus a term that depends only on which events are recorded. The Stan
#' likelihood builds that term once per stratum, pathway and recorded
#' pattern.
#'
#' @inheritParams .edt_row_index
#' @param shift Largest shift of an error kernel, `0` without one.
#' @return An integer vector, `0` for a row near its observation time and
#'   otherwise the index of its pathway and recorded pattern, from `1` to
#'   the number of pathways times `2^E`.
#' @keywords internal
.edt_row_far <- function(dates, g, tobs, st, D, shift = 0L) {
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .edt_missing_date
  rec <- dates
  rec[!obs] <- NA_integer_
  max_obs <- suppressWarnings(apply(rec, 1, max, na.rm = TRUE))
  far <- .edt_is_inf(tobs) |
    max_obs <= tobs - .edt_reach(st, D)[g] - shift
  return(as.integer(ifelse(far, .edt_row_pattern(dates, g, st), 0L)))
}

#' Pathway and recorded pattern of each row
#'
#' @inheritParams .edt_row_index
#' @return An integer vector indexing each row's pathway and which of its
#'   events are recorded, from `1` to the number of pathways times `2^E`.
#' @keywords internal
.edt_row_pattern <- function(dates, g, st) {
  n_e <- ncol(dates)
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .edt_missing_date
  pattern <- as.vector(obs %*% 2L^(seq_len(n_e) - 1L))
  return(as.integer((g - 1L) * 2L^n_e + pattern + 1L))
}

#' Tables the closed-form likelihood sums the root's date with
#'
#' Each message to the root is a sum of terms, each a coefficient times a
#' basis function of the root date: a delay pmf or CDF, or the pmf or CDF of
#' a pair of delays in sequence. Basis functions are numbered pmfs
#' `1:K`, CDFs `K + 1:K`, pair pmfs `2K + 1:P` and pair CDFs `2K + P + 1:P`.
#' With two children of the root, the sum over the root's date of a product
#' of two terms is a lag table when one term is a pmf (`lags`), and a tail
#' sum of a CDF or of the product of two CDFs otherwise (`tails`, with `0`
#' for a single CDF). Only the combinations some pathway needs are listed.
#' For rows far from their observation time every CDF term is one, so
#' without near rows no CDF tables are needed.
#'
#' @param st The tree structure from [.edt_delay_structure()].
#' @param n_k Number of delays.
#' @param near Whether any row is near its observation time.
#' @param pairs Output of [.edt_pairs()].
#' @return A list with `lags` and `tails`, two-column matrices of basis
#'   function pairs with at least one row, and `lagid` and `tailid`, basis
#'   by basis (for `tailid`, basis by basis plus one) matrices of each
#'   combination's position in the Stan tables, which hold the lag tables
#'   and then the tail tables.
#' @keywords internal
.edt_tables <- function(st, n_k, near, pairs = .edt_pairs(st)) {
  n_p <- nrow(pairs$pairs)
  n_b <- 2L * n_k + 2L * n_p
  is_pmf <- function(b) {
    return(b <= n_k | (b > 2L * n_k & b <= 2L * n_k + n_p))
  }
  lags <- matrix(0L, 0, 2)
  tails <- matrix(0L, 0, 2)
  for (g in which(pairs$closed == 1L)) {
    ord <- st$order[g, st$order[g, ] > 0]
    kids <- ord[st$parent[g, ord] == ord[1]]
    if (length(kids) > 2L) next
    basis <- lapply(kids, function(e) {
      k <- st$pdelay[g, e]
      p <- pairs$index[g, e]
      b <- if (p == 0L) {
        c(k, n_k + k)
      } else {
        c(k, 2L * n_k + p, 2L * n_k + n_p + p, n_k + k)
      }
      if (!near) b <- b[is_pmf(b)]
      return(b)
    })
    one <- unlist(basis)
    one <- one[!is_pmf(one)]
    tails <- rbind(tails, cbind(one, rep(0L, length(one))))
    if (length(kids) < 2L) next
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
#' @param kw Largest shift of the kernels, `0` without one.
#' @param ewin Number of days from the start of each row's root window a
#'   wrong date can fall on. A shift is less than it.
#' @return The largest shift of each row, as in `epidisttree_row_kw()`.
#' @keywords internal
.edt_row_kw <- function(kw, ewin) {
  if (kw == 0L) {
    return(rep(0L, length(ewin)))
  }
  return(as.integer(pmin(kw, ewin - 1L)))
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
#' @param kw Largest shift of the kernels.
#' @return An integer matrix with a column for the capped distance to the
#'   first day of the window, to its last day and to the observation time.
#'   A record outside the window has no kernel, so its distances to the
#'   ends stop at `-1`.
#' @keywords internal
.edt_kernel_offsets <- function(y, tref, ewin, tl, kw) {
  k <- .edt_row_kw(kw, ewin)
  tl[is.na(tl) | .edt_is_inf(tl)] <- .edt_inf_time
  a <- pmax(pmin(y - tref, 2L * k), -1L)
  b <- pmax(pmin(tref + ewin - 1L - y, 2L * k), -1L)
  # Large when there is no observation time, so capped as if far.
  cc <- pmax(pmin(tl - y, k), -k - 1L)
  out <- cbind(a, b, cc)
  storage.mode(out) <- "integer"
  return(out)
}

#' Key of the kernel cuts of the records of each row
#'
#' @param dates Matrix of dates, one column per event.
#' @param obs Logical matrix of recorded dates.
#' @inheritParams .edt_kernel_offsets
#' @param skip Column of each row to leave out, `0` for none. The root's
#'   record has no kernel in the messages below it.
#' @param cols Optionally a matrix with the columns to use for each row,
#'   `0` for none. Otherwise every column but `skip`.
#' @return A character vector, one key per row.
#' @keywords internal
.edt_kernel_key <- function(dates, obs, tref, ewin, tl, kw, skip,
                            cols = NULL) {
  n <- nrow(dates)
  if (is.null(cols)) {
    cols <- matrix(seq_len(ncol(dates)), n, ncol(dates), byrow = TRUE)
    cols[cols == skip] <- 0L
  }
  key <- rep("", n)
  for (j in seq_len(ncol(cols))) {
    e <- cols[, j]
    ix <- cbind(seq_len(n), pmax(e, 1L))
    rec <- e > 0L & obs[ix]
    off <- .edt_kernel_offsets(dates[ix], tref, ewin, tl, kw)
    part <- ifelse(rec, do.call(paste, c(as.data.frame(off), sep = ",")), "-")
    key <- paste(key, part, sep = ";")
  }
  return(key)
}
