# Helpers shared by test-root-range.R and test-later-range.R.

range_events <- function() {
  return(c("onset", "report", "hosp", "death"))
}

# The shifted toy rows, with the root recorded to 1, 3 or 7 days in turn.
root_range_linelist <- function(shifts = c(0, 0, 3, 9, 25)) {
  ll <- shifted_linelist(range_events(), tabled_base(), shifts)
  width <- rep_len(c(3L, 1L, 7L, 1L, 3L), nrow(ll))
  ll$onset_upr <- ll$onset + width - 1L
  return(ll)
}

# The same rows with ranges on every event. The widths have different periods,
# so ranges fall on one event or several, and on a child, its leaf or both.
# The first two shifts are the same rows, which share.
later_range_linelist <- function(shifts = c(0, 0, 3, 9, 25)) {
  ll <- root_range_linelist(shifts)
  n <- length(tabled_base())
  widths <- list(
    report = c(1L, 1L, 3L, 1L, 7L), hosp = c(7L, 1L, 1L, 4L),
    death = c(1L, 3L, 7L)
  )
  for (e in names(widths)) {
    # A different start for each block after the second.
    add <- unlist(lapply(c(0, 0, seq_len(length(shifts) - 2L)), function(s) {
      return(rep_len(widths[[e]], n + s)[s + seq_len(n)])
    }))
    ll[[paste0(e, "_upr")]] <- ll[[e]] + add - 1L
  }
  return(ll)
}

# Whether each row has a range for an event below the root.
later_ranged <- function(ll) {
  wide <- vapply(c("report", "hosp", "death"), function(e) {
    return(ll[[paste0(e, "_upr")]] > ll[[e]])
  }, logical(nrow(ll)))
  return(rowSums(wide, na.rm = TRUE) > 0)
}

range_model <- function(ll, obs = Inf, primary = "uniform", error = NULL,
                        D = 6L) {
  model <- suppressMessages(as_epidist_tree_model(
    ll, toy_structure()$delays,
    obs_date = obs, max_delay = D, primary = primary, quad_nodes = 1L
  ))
  model <- free_pmiss(model)
  if (!is.null(error)) {
    attr(model, "error") <- error
    attr(model, "error_reach") <- .edt_error_reach(error)
  }
  return(model)
}

range_dpars <- function(data) {
  dp <- c(
    toy_dpars(n = 1),
    pgrowth = 0.05, errorscale = 2, errorsd = 1.5,
    errorthetanormal = 0.4
  )
  return(dp[intersect(names(dp), .edt_dpar_spec(data)$dpars)])
}

# Parameters for `.edt_upward()` and stan_closed(), with a Laplace kernel for
# more than one error family.
range_pars <- function(D, growth, error) {
  pars <- toy_pars(D, growth = growth, n = 1)
  if (length(error) > 1L) {
    pars$error_kinds <- error
    pars$error_reach <- .edt_error_reach(error)
    pars$errorscale <- 2
    pars$errortheta <- matrix(c(0.6, 0.4), 1)
  }
  return(pars)
}

# Rows give the R likelihood, whether they share their messages, build their
# own or are split over slices.
expect_ranges_match <- function(ll, obs, primary = "uniform",
                                error = NULL) {
  model <- range_model(ll, obs, primary, error)
  lq <- NULL
  if (primary == "curve") {
    withr::local_seed(21)
    lq <- as.vector(toy_lroot(attr(model, "edt_W"), n = 1))
  }
  out <- shared_lpmfs(
    model, range_dpars(model), compile_edt_functions(model), lq
  )
  label <- paste(primary, toString(error), format(obs))
  expect_equal(out[["shared"]], out[["expected"]],
    tolerance = 1e-8, label = label
  )
  expect_equal(out[["shared"]], out[["alone"]],
    tolerance = 1e-12, label = label
  )
  expect_equal(out[["sliced"]], out[["shared"]],
    tolerance = 1e-12, label = label
  )
  return(invisible(out))
}
