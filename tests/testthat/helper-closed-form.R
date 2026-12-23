# The row-index helpers take the list `.edt_row_index()` builds. These
# wrappers build it from the pieces a test varies.
edt_test_ctx <- function(dates, g, tobs, far, st, D, stratum, pairs,
                         curve = FALSE, late = rep(0L, nrow(dates)),
                         kw = 0L, tref = rep(0L, nrow(dates)),
                         ewin = rep(.edt_inf_time, nrow(dates)),
                         scoped = rep(0L, nrow(dates)), nodes = 1L,
                         upper = dates) {
  return(list(
    dates = dates, g = g, tobs = tobs, far = far, st = st, D = D,
    pairs = pairs, stratum = stratum, curve = curve, late = late,
    kw = kw, tref = tref, ewin = ewin, scoped = scoped, nodes = nodes,
    upper = upper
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
