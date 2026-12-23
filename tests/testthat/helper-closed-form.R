# The list .edt_index_rows() builds from data, for rows built by hand from the
# pieces a test varies. `all_occurred_key`, `all_wrong_key` and `within_day`
# replace the values it finds. Without `split` a pending row sums every root
# itself, which is the reference for looking the later roots up. Rows built by
# hand need not have a root window that ends at their observation time, as the
# lookup assumes.
index_rows <- function(dates, g, tobs, st, D, n_k = max(st$pdelay),
                       all_occurred_key = NULL, all_wrong_key = NULL,
                       within_day = NULL, split = TRUE, stratum = 1L,
                       curve = FALSE, max_shift = 0L, tref = 0L,
                       ewin = .edt_inf_time, nodes = 1L, upper = dates) {
  out <- as.data.frame(unname(dates))
  names(out) <- paste0("edt_d", seq_along(st$events))
  out[paste0("edt_u", seq_along(st$events))] <-
    as.data.frame(unname(upper))
  n <- nrow(out)
  out$edt_pathway <- g
  out$edt_tobs <- tobs
  out$edt_tref <- rep_len(tref, n)
  out$edt_ewin <- rep_len(ewin, n)
  out$edt_stratum <- rep_len(stratum, n)
  attr(out, "structure") <- st
  attr(out, "max_delay") <- D
  attr(out, "delays") <- data.frame(delay = seq_len(n_k))
  attr(out, "primary") <- if (curve) "curve" else "uniform"
  attr(out, "error_reach") <- max_shift
  attr(out, "quad_nodes") <- nodes
  rows <- .edt_index_rows(out)
  if (!is.null(all_occurred_key)) {
    rows$all_occurred_key <- as.integer(all_occurred_key)
  }
  if (!is.null(within_day)) rows$within_day <- within_day
  sums_all <- !split & rows$all_occurred_key == 0L & rows$within_day == 0L
  rows$all_wrong_key[sums_all] <- 0L
  if (!is.null(all_wrong_key)) rows$all_wrong_key <- all_wrong_key
  return(rows)
}

# The closed-form indices of rows built by hand.
row_index <- function(...) {
  return(.edt_data_index(rows = index_rows(...)))
}

# The patterns and tables of rows built by hand, without looking up all-wrong
# roots.
edt_test_patterns <- function(dates, g, tobs, all_occurred_key, st, D, ...) {
  return(.edt_row_patterns(index_rows(
    dates, g, tobs, st, D,
    all_occurred_key = all_occurred_key,
    all_wrong_key = rep(0L, nrow(dates)), ...
  )))
}

edt_test_root_child_tables <- function(dates, g, tobs, all_occurred_key, st, D,
                                       stratum, ...) {
  return(.edt_root_child_tables(index_rows(
    dates, g, tobs, st, D,
    all_occurred_key = all_occurred_key,
    all_wrong_key = rep(0L, nrow(dates)), stratum = stratum, ...
  )))
}
