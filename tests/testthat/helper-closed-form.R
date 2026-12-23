# The list .edt_index_rows() builds from data, for rows built by hand from the
# pieces a test varies. `far`, `late` and `scoped` replace the values it finds.
# Without `split` a row near its observation time sums every root itself, which
# is the reference for looking the later roots up. Rows built by hand need not
# have a root window that ends at their observation time, as the lookup assumes.
index_rows <- function(dates, g, tobs, st, D, n_k = max(st$pdelay),
                       far = NULL, late = NULL, scoped = NULL, split = TRUE,
                       stratum = 1L, curve = FALSE, kw = 0L, tref = 0L,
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
  attr(out, "error_reach") <- kw
  attr(out, "quad_nodes") <- nodes
  rows <- .edt_index_rows(out)
  if (!is.null(far)) rows$far <- as.integer(far)
  if (!is.null(scoped)) rows$scoped <- scoped
  sums_all <- !split & rows$far == 0L & rows$scoped == 0L
  rows$late[sums_all] <- 0L
  if (!is.null(late)) rows$late <- late
  return(rows)
}

# The closed-form indices of rows built by hand.
row_index <- function(...) {
  return(.edt_data_index(rows = index_rows(...)))
}

# The patterns and tables of rows built by hand, without looking up late roots.
edt_test_patterns <- function(dates, g, tobs, far, st, D, ...) {
  return(.edt_row_patterns(index_rows(
    dates, g, tobs, st, D,
    far = far, late = rep(0L, nrow(dates)), ...
  )))
}

edt_test_kid_tables <- function(dates, g, tobs, far, st, D, stratum, ...) {
  return(.edt_row_kid_tables(index_rows(
    dates, g, tobs, st, D,
    far = far, late = rep(0L, nrow(dates)), stratum = stratum, ...
  )))
}
