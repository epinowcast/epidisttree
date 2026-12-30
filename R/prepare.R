#' Prepare predictions for a set of posterior draws
#'
#' Passes the draws to [brms::prepare_predictions()] and numbers them with
#' [epidist::epidist_draw_index()]. With a subset of draws, `.chain` and
#' `.iteration` are `NA`, as in `tidybayes`. With a root curve, rows for the
#' days of its window are added after those of `newdata`.
#' @param object A `brmsfit`.
#' @param newdata Data to predict for.
#' @param ndraws Number of draws, or `NULL` for all of them.
#' @param draw_ids Ids of the draws to use, or `NULL`.
#' @param ... Other arguments for [brms::prepare_predictions()].
#' @return A list with `prep`, a `brmsprep`, and `index`, a data frame with
#'   columns `.chain`, `.iteration` and `.draw`.
#' @keywords internal
.edt_prepare <- function(object, newdata, ndraws = NULL, draw_ids = NULL,
                         ...) {
  pp <- .edt_prepare_draws(object, newdata, ndraws, draw_ids, ...)
  .edt_warn_wrong_mode(.edt_wrong_mode(pp$prep, pp$index))
  return(pp)
}

#' Give new data that hold only covariates the columns of the model
#'
#' The parameters depend on the covariates and not on the records of a row,
#' so any row of the fit can give the other columns, as in
#' [.edt_default_newdata()]. Data with some of these columns, or prepared as
#' an `epidist_tree_model`, are left as they are.
#' @inheritParams .edt_prepare
#' @return `newdata` with the model's columns.
#' @keywords internal
.edt_fill_newdata <- function(object, newdata) {
  st <- .edt_family_info(object)$structure
  own <- c(.edt_vint_cols(st), "root_day", "y", "n")
  if (is_epidist_tree_model(newdata) || any(own %in% names(newdata))) {
    return(newdata)
  }
  from <- object$data[which(object$data$n > 0)[1], ]
  for (col in intersect(own, names(from))) {
    newdata[[col]] <- rep(from[[col]], nrow(newdata))
  }
  return(newdata)
}

#' Prepare draws for `newdata` without checking them
#' @inheritParams .edt_prepare
#' @return As [.edt_prepare()], with `checks`, the last two checks of
#'   [epidisttree_check_fit()].
#' @keywords internal
.edt_prepare_draws <- function(object, newdata, ndraws = NULL,
                               draw_ids = NULL, ...) {
  if (!is.null(ndraws) && ndraws >= brms::ndraws(object)) {
    ndraws <- NULL
  }
  # Nothing from an earlier call, such as an interrupted one, is kept.
  .edt_cache_clear(object$family$edt_cache)
  info <- object$family$epidisttree
  newdata <- .edt_pathway_data(object, newdata, copies = FALSE)
  newdata <- .edt_fill_newdata(object, newdata)
  # Without the columns that the rows of the window set, `brms` stops and
  # names those that are missing.
  has_cols <- all(c("n", "edt_tref", "root_day") %in% names(newdata))
  if (identical(info$primary, "curve") && is.null(info$root_lq) &&
    has_cols && !any(.edt_in_window(newdata))) {
    # Each root curve is read from rows holding the days of its window,
    # placed after the rows asked for.
    newdata <- as.data.frame(newdata)
    newdata$edt_curve <- .edt_curve_groups(
      newdata, .edt_curve_vars(object$formula, newdata)
    )
    newdata <- rbind(newdata, .edt_window_rows(newdata, info$edt_W))
  }
  prep <- brms::prepare_predictions(
    object,
    newdata = newdata, ndraws = ndraws, draw_ids = draw_ids, ...
  )
  checks <- list(
    error_reach = .edt_check_reach(prep),
    delay_tail = .edt_check_delay_tail(prep)
  )
  index <- as.data.frame(
    epidist::epidist_draw_index(object, ndraws = prep$ndraws)
  )
  # Draws picked by id may be in any order, so their chain and iteration
  # are unknown, as in `tidybayes`.
  if (!is.null(draw_ids)) {
    index$.chain <- NA_integer_
    index$.iteration <- NA_integer_
  }
  # Rows of one call share their delay pmfs through this cache.
  prep$edt_cache <- new.env(parent = emptyenv())
  return(list(prep = prep, index = index, checks = checks))
}

#' Get a distributional parameter as a vector of draws
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @param i Row.
#' @return A numeric vector of draws.
#' @keywords internal
.edt_get_dpar <- function(prep, dpar, i) {
  x <- if (.edt_has_gp(prep, prep$dpars[[dpar]])) {
    .edt_whole_dpar(prep, dpar)[, i]
  } else {
    brms::get_dpar(prep, dpar, i = i)
  }
  if (length(x) == 1) x <- rep(x, prep$ndraws)
  return(as.numeric(x))
}

#' Whether a parameter has a Gaussian process
#' @param prep A `brmsprep` object.
#' @param x An element of `prep$dpars` or `prep$nlpars`.
#' @return `TRUE` or `FALSE`. A non-linear parameter has one when a parameter
#'   it uses does.
#' @keywords internal
.edt_has_gp <- function(prep, x) {
  if (!is.list(x)) {
    return(FALSE)
  }
  used <- prep$nlpars[x$used_nlpars]
  return(length(x[["gp"]]) > 0 ||
    any(vapply(used, .edt_has_gp, logical(1), prep = prep)))
}

#' A distributional parameter on every row
#'
#' `brms` evaluates a parameter with a Gaussian process on all rows at
#' once, so it is evaluated once and kept in the cache of the call (see
#' [.edt_cache_of()]) for the rows that follow.
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @return A draws by rows matrix.
#' @keywords internal
.edt_whole_dpar <- function(prep, dpar) {
  cache <- .edt_cache_sync(.edt_cache_of(prep), prep)
  if (is.null(cache)) {
    return(brms::get_dpar(prep, dpar))
  }
  if (is.null(cache$whole[[dpar]])) {
    cache$whole[[dpar]] <- brms::get_dpar(prep, dpar)
  }
  return(cache$whole[[dpar]])
}

#' A distributional parameter on every row
#' @inheritParams epidisttree-predict
#' @param dpar Parameter name.
#' @return A draws by rows matrix.
#' @keywords internal
.edt_dpar_rows <- function(prep, dpar) {
  x <- .edt_whole_dpar(prep, dpar)
  if (!is.matrix(x) || ncol(x) == 1L) {
    x <- matrix(x, prep$ndraws, prep$nobs)
  }
  return(x)
}

#' Draws of a distributional parameter for several rows
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @param rows Rows of `prep`.
#' @return A numeric vector with draws varying fastest, then rows.
#' @keywords internal
.edt_dpar_long <- function(prep, dpar, rows) {
  return(as.numeric(.edt_dpar_rows(prep, dpar)[, rows, drop = FALSE]))
}

#' The `epidist_tree_model` behind a fit
#' @param object A fit.
#' @return The fitted data with its attributes.
#' @keywords internal
.edt_fit_data <- function(object) {
  return(.edt_set_attrs(object$data, .edt_info(object)))
}

#' The rows of individuals to sample true dates for
#'
#' The data a model was fitted to are aggregated to unique patterns of
#' recorded dates, without each row's anchor and observation date. Each
#' row is expanded to one individual per count in `n`, and the anchor and
#' observation date are recovered from the row's position in the root
#' window.
#' @param object A fit.
#' @param newdata `NULL` for the fitted data, or an
#'   `epidist_tree_model` with one row per individual.
#' @return An `epidist_tree_model` with one row per individual and no
#'   root-window rows.
#' @keywords internal
.edt_individual_rows <- function(object, newdata = NULL) {
  if (!is.null(newdata)) {
    if (!is_epidist_tree_model(newdata)) {
      cli_abort(c(
        "{.arg newdata} must be model data from
        {.fn as_epidist_tree_model}.",
        i = "Leave it out to use the data the model was fitted to."
      ))
    }
    return(.edt_drop_empty_rows(newdata))
  }
  rows <- .edt_drop_empty_rows(.edt_fit_data(object))
  attrs <- .edt_extra_attrs(rows)
  out <- as.data.frame(rows)
  if (!".anchor" %in% names(out)) out$.anchor <- .edt_row_anchor(rows)
  if (!".obs_date" %in% names(out)) {
    out$.obs_date <- .Date(ifelse(
      .edt_is_inf(out$edt_tobs), Inf, as.numeric(out$.anchor) + out$edt_tobs
    ))
  }
  out <- out[rep(seq_len(nrow(out)), .edt_row_counts(out)), , drop = FALSE]
  out$n <- 1
  # Each individual is its own unit once the rows are expanded.
  if (!is.null(out[["edt_unit"]])) out$edt_unit <- seq_len(nrow(out))
  rownames(out) <- NULL
  return(new_epidist_tree_model(.edt_set_attrs(out, attrs)))
}

#' Drop the rows that hold no individuals
#'
#' These are the days of the root window (see [.edt_window_rows()]) and,
#' when a parameter uses a covariate derived from the pathway, each
#' individual's rows for its other pathways (see [.edt_pathway_rows()]).
#' They are dropped where each row is taken as an individual.
#' @param data An `epidist_tree_model`.
#' @return `data` without rows whose weight `n` is zero.
#' @keywords internal
.edt_drop_empty_rows <- function(data) {
  # `$` would match the start of a name, and new data may have no count.
  return(.edt_keep_rows(data, data[["n"]] != 0))
}

#' Drop the rows that hold the days of the root window
#'
#' A fit with a smooth root curve has one row per day of the root window,
#' with no individuals (see [.edt_window_rows()]). They are dropped when such
#' data, for example `fit$data`, are passed to the functions that return
#' draws at covariates. An individual's rows for its other pathways are
#' kept, as they hold covariates that can be asked for.
#' @param data Rows of a fit, or new data.
#' @return `data` without the days of the root window.
#' @keywords internal
.edt_drop_window_rows <- function(data) {
  return(.edt_keep_rows(data, !.edt_in_window(data)))
}

#' Keep some rows of the model data with its attributes
#' @param data Rows of a fit, or new data.
#' @param keep A logical vector over the rows.
#' @return The rows of `data` to keep.
#' @keywords internal
.edt_keep_rows <- function(data, keep) {
  if (all(keep)) {
    return(data)
  }
  out <- data[keep, , drop = FALSE]
  rownames(out) <- NULL
  return(.edt_set_attrs(out, .edt_extra_attrs(data)))
}

#' Rows with no individuals left out of `log_lik`, `posterior_predict` and
#' `pp_check`
#'
#' Rows whose weight `n` is zero hold no individuals. They are the rows of
#' the root window (see [.edt_window_rows()]) and, when a parameter uses a
#' covariate derived from the pathway, each individual's rows for its other
#' pathways (see [.edt_pathway_rows()]). Each individual's likelihood sits on
#' its row with `n > 0`. `epidist` leaves the rows this method returns out
#' of [brms::log_lik()], [brms::posterior_predict()] and [brms::pp_check()]
#' on a fit.
#' @param family The family of the fit.
#' @param data The data of the fit, or new data.
#' @param ... Unused.
#' @return The rows of `data` whose weight `n` is zero: the root window rows
#'   and each individual's other pathway rows. None when `data` has no `n`.
#' @keywords internal
#' @exportS3Method epidist::epidist_excluded_rows
epidist_excluded_rows.epidisttree_family <- function(family, data, ...) {
  if (is.null(data$n)) {
    return(integer(0))
  }
  return(which(data$n == 0))
}
