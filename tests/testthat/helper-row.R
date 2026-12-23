# The likelihood functions called with the fields of a row, as in .edt_row(),
# for tests that build a row by hand.

upward_of <- function(...) {
  return(.edt_upward(.edt_row(...)))
}

replicate_of <- function(...) {
  return(.edt_replicate(.edt_row(...)))
}

# `pars` has the parameters under each pathway of the model.
mix_loglik_of <- function(dates, set, lpp, tobs, tref, win, pars, st, D, ...) {
  rows <- lapply(seq_along(pars), function(k) {
    return(.edt_row(dates, k, tobs, tref, win, pars[[k]], st, D, ...))
  })
  return(.edt_mix_loglik(rows, set, lpp))
}

# The rows `rows` of a prep from mock_prep().
prep_rows <- function(prep, rows) {
  own <- c("Y", "vreal1", grep("^vint", names(prep$data), value = TRUE))
  prep$data[own] <- lapply(prep$data[own], `[`, rows)
  prep$dpars <- lapply(prep$dpars, function(x) {
    return(if (is.matrix(x)) x[, rows, drop = FALSE] else x)
  })
  prep$nobs <- length(rows)
  return(prep)
}
