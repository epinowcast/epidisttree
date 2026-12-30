#' Posterior draws of the root curve
#'
#' The prior on the date of the root event fitted with
#' `primary = "curve"` in [as_epidist_tree_model()]. It is the share
#' of root events, usually onsets, on each day of the root window, among
#' individuals who would be in the line list without truncation. The draws
#' are in the long format of `tidybayes`, with one row per draw, row of
#' `newdata` and day of the root window. A curve that uses covariates, such
#' as `lroot ~ s(root_day, by = site)`, is given for each of their values.
#'
#' @inheritSection epidisttree_delay_parameter_draws New data
#' @inheritParams epidisttree_prob_draws
#' @param newdata Rows to evaluate the curve at. They need only the
#'   covariates in the model's formulas. Defaults to one row per
#'   stratum of the variables in the `lroot` formula, from
#'   [epidist::epidist_strata()]. The day, `root_day`, is left out, as every
#'   day of the root window is returned. Rows of `fit$data` for the
#'   days of the root curve are left out.
#' @param vars Variables to stratify by, passed to
#'   [epidist::epidist_strata()]. Only used when `newdata` is `NULL`.
#'   Defaults to the variables in the `lroot` formula.
#' @return A `tibble` with the strata columns of `newdata` (the variables in
#'   the `lroot` formula and any others in `vars`), then `.row` (the row of
#'   `newdata`), `.chain`, `.iteration` and `.draw`, then `date` and `prior`,
#'   the probability of the root falling on that date. Each draw's `prior`
#'   sums to one over the root window for each row of `newdata`.
#' @family postprocess
#' @examplesIf interactive()
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_tree_model(
#'   sim$observed, delays,
#'   obs_date = Inf, date_min = as.Date("2025-01-01")
#' )
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(epidisttree_root_draws(fit, ndraws = 20))
#' @export
epidisttree_root_draws <- function(object, newdata = NULL, ndraws = NULL,
                                   vars = NULL, ...) {
  info <- .edt_fit_data(object)
  if (!identical(attr(info, "primary"), "curve")) {
    cli_abort(
      "{.arg object} has no root curve.
       Fit it with {.code primary = \"curve\"}."
    )
  }
  curve_vars <- .edt_curve_vars(object$formula, object$data)
  if (is.null(newdata)) {
    newdata <- .edt_default_newdata(object, vars %||% curve_vars)
  } else {
    newdata <- .edt_drop_window_rows(newdata)
    vars <- NULL
  }
  pp <- .edt_prepare(object, newdata, ndraws, ...)
  strata_vars <- intersect(union(curve_vars, vars), names(newdata))
  strata <- as.data.frame(newdata)[strata_vars]
  out <- lapply(seq_len(nrow(newdata)), function(i) {
    lq <- .edt_row_pars(pp$prep, i)$lroot
    long <- .edt_long_rows(pp$index, i)
    n_days <- ncol(lq)
    draws <- long[rep(seq_len(nrow(lq)), n_days), , drop = FALSE]
    draws$date <- rep(
      attr(info, "date_min") + seq_len(n_days) - 1L,
      each = nrow(lq)
    )
    draws$prior <- as.vector(exp(lq))
    return(draws)
  })
  out <- .edt_add_strata(do.call(rbind, out), strata)
  return(tibble::as_tibble(out))
}
