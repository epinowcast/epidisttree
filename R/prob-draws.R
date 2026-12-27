#' Posterior draws of the pathway probabilities
#'
#' The probability of each pathway, from the `ppath` parameters, in the long
#' format of `tidybayes`, with one row per draw, row of `newdata` and
#' pathway. Each `ppath` parameter is the log-odds of its pathway against
#' the first, and the probabilities sum to one. They are in
#' the model when some row has more than one possible pathway, or the
#' formula names a `ppath` parameter (see [as_epidist_tree_model()]).
#' Covariates of the `ppath` formulas are taken from `newdata`.
#'
#' @inheritSection epidisttree_delay_parameter_draws New data
#' @inheritParams epidisttree_prob_draws
#' @return A `tibble` with the strata columns of `newdata`, then `.row`,
#'   `.chain`, `.iteration` and `.draw`, then `pathway` and `prob`.
#' @family postprocess
#' @examplesIf interactive()
#' delays <- epidisttree_delays(
#'   c("onset", "onset"), c("death", "recovery"),
#'   pathway = list("died", "recovered")
#' )
#' sim <- simulate_epidisttree(
#'   200, delays,
#'   mean = c(10, 15), sd = c(4, 5),
#'   pathway_probs = c(died = 0.2, recovered = 0.8),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
#'   obs_date = as.Date("2025-03-01")
#' )
#' # Only a recorded outcome tells the pathway.
#' obs <- sim$observed
#' obs$pathway <- ifelse(
#'   !is.na(obs$death), "died", ifelse(!is.na(obs$recovery), "recovered", NA)
#' )
#' data <- as_epidist_tree_model(
#'   obs, delays,
#'   pathway = "pathway", obs_date = as.Date("2025-03-01"),
#'   date_min = as.Date("2025-01-01")
#' )
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(epidisttree_pathway_draws(fit))
#' @export
epidisttree_pathway_draws <- function(object, newdata = NULL, ndraws = NULL,
                                      vars = NULL, ...) {
  fit_data <- .edt_fit_data(object)
  if (is.null(newdata)) newdata <- .edt_default_newdata(object, vars)
  newdata <- .edt_drop_window_rows(newdata)
  pp <- .edt_prepare(object, newdata, ndraws, ...)
  rows <- seq_len(nrow(newdata))
  pathways <- attr(fit_data, "structure")$pathways
  lpp <- lapply(rows, function(i) {
    return(.edt_row_lpp(pp$prep, i))
  })
  if (is.null(lpp[[1]])) {
    cli_abort(c(
      "The pathway probabilities are not in the model.",
      i = "They are when some row has more than one possible pathway, or
      when the formula names a {.code ppath} parameter."
    ))
  }
  out <- .edt_long_rows(pp$index, rows)
  probs <- exp(do.call(rbind, lpp))
  n <- nrow(out)
  out <- out[rep(seq_len(n), length(pathways)), , drop = FALSE]
  out$pathway <- rep(pathways, each = n)
  out$prob <- as.vector(probs)
  out <- .edt_add_strata(out, .edt_strata_cols(object, newdata))
  return(tibble::as_tibble(out))
}

#' Posterior draws of the error and missingness probabilities
#'
#' Also returns the parameters of an error kernel or mixture. The draws
#' are in the long format of `tidybayes`, with one row per draw and row of
#' `newdata` and event, and one column per probability. Each event's
#' probability is the shared one moved by the event's offset on the logit
#' scale. Without an offset every event has the shared value.
#'
#' @inheritSection epidisttree_delay_parameter_draws New data
#' @inheritParams epidisttree_delay_summary_draws
#' @param ndraws Number of posterior draws. `NULL`, the default, uses all of
#'   them. With a subset, `.chain` and `.iteration` are `NA`, as in
#'   `tidybayes`.
#' @param ... Arguments passed to [brms::prepare_predictions()], such as
#'   `draw_ids` or `re_formula`, as in [epidist::delay_parameter_draws()].
#' @return A `tibble` with the strata columns of `newdata`, then `.row`,
#'   `.chain`, `.iteration` and `.draw`, then `event`, then `perror` and
#'   `pmiss`. With an error kernel (see
#'   [epidisttree_family()]) it also has the kernel's scale, `errorscale`
#'   for a Laplace kernel and `errorsd` for a normal kernel, in days. With
#'   a mixture it has the weight of each error family, such as
#'   `errorthetauniform` and `errorthetalaplace`, which sum to one. These
#'   are shared by every event.
#'   When no row is censored `pmiss` is not estimated, unless the formula
#'   names it or one of its offsets, and there is no `pmiss` column. A
#'   `pmiss` fixed in the formula is shown at its value.
#' @family postprocess
#' @examplesIf interactive()
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
#'   obs_date = as.Date("2025-03-01")
#' )
#' data <- as_epidist_tree_model(
#'   sim$observed, delays,
#'   obs_date = as.Date("2025-03-01"), date_min = as.Date("2025-01-01")
#' )
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(epidisttree_prob_draws(fit))
#' @export
epidisttree_prob_draws <- function(object, newdata = NULL, ndraws = NULL,
                                   vars = NULL, ...) {
  fit_data <- .edt_fit_data(object)
  if (is.null(newdata)) newdata <- .edt_default_newdata(object, vars)
  newdata <- .edt_drop_window_rows(newdata)
  # A `pmiss` the model fixes itself is not in the likelihood. One the user
  # fixes is shown.
  shown <- !"pmiss" %in% .edt_default_dpars(object)
  pp <- .edt_prepare(object, newdata, ndraws, ...)
  return(tibble::as_tibble(.edt_prob_draws(
    pp$prep, fit_data, pp$index, seq_len(nrow(newdata)),
    strata = .edt_strata_cols(object, newdata),
    dpars = c("perror", if (shown) "pmiss")
  )))
}

#' Long draws of the error and missingness probabilities from a `brmsprep`
#' @inheritParams .edt_delay_draws
#' @param dpars The probabilities to return, `perror`, `pmiss` or both.
#' @return A data frame as returned by [epidisttree_prob_draws()].
#' @keywords internal
.edt_prob_draws <- function(prep, data, index, rows, strata = NULL,
                            dpars = c("perror", "pmiss")) {
  out <- .edt_long_rows(index, rows)
  # The error family's parameters are shared by every event, so they are
  # added before the rows are split by event.
  err <- .edt_error_draws(prep, data, rows)
  events <- attr(data, "structure")$events
  offsets <- .edt_dpar_spec(data)$offsets
  probs <- lapply(stats::setNames(nm = dpars), function(dp) {
    p <- lapply(rows, function(i) {
      x <- .edt_event_prob(prep, dp, offsets[[dp]], i)
      return(matrix(x, nrow = prep$ndraws))
    })
    return(do.call(rbind, p))
  })
  n <- nrow(out)
  out <- out[rep(seq_len(n), length(events)), , drop = FALSE]
  out$event <- rep(events, each = n)
  for (dp in names(probs)) {
    x <- .edt_event_matrix(probs[[dp]], n, length(events))
    # A probability shared by every event repeats on each event's row.
    if (ncol(x) == 1L) x <- x[, rep(1L, length(events)), drop = FALSE]
    out[[dp]] <- as.vector(x)
  }
  out[names(err)] <- lapply(err, rep, times = length(events))
  return(tibble::as_tibble(.edt_add_strata(out, strata)))
}

#' Long draws of the parameters of an error family
#'
#' The kernel scales `errorscale` and `errorsd`, and for a mixture the
#' weight of each family, `errortheta<family>`, as probabilities from a
#' softmax with the first family as reference.
#' @inheritParams .edt_delay_draws
#' @return A named list of vectors in the row order of [.edt_long_rows()],
#'   empty with uniform errors alone.
#' @keywords internal
.edt_error_draws <- function(prep, data, rows) {
  spec <- .edt_dpar_spec(data)$error
  out <- lapply(stats::setNames(nm = spec$sizes), function(dp) {
    return(.edt_dpar_long(prep, dp, rows))
  })
  kinds <- .edt_error(data)
  if (length(kinds) > 1L) {
    theta <- .edt_softmax_theta(vapply(spec$theta[-1], function(dp) {
      return(.edt_dpar_long(prep, dp, rows))
    }, numeric(prep$ndraws * length(rows))))
    for (k in seq_along(kinds)) {
      out[[paste0("errortheta", kinds[k])]] <- theta[, k]
    }
  }
  return(out)
}
