#' Compare fits by leaving out one person at a time
#'
#' [loo::loo()] and [loo::waic()] of an `epidisttree` fit have one value for
#' each person of the line list, in the order of the data from
#' [as_epidist_tree_model()].
#' [loo::loo_compare()] pairs the values of two fits by their position, so
#' its standard error is only right when both have the same people in the same
#' order.
#' The model puts people in an order of its own, which depends on the formula,
#' and gives identical people one row with their number, `n`.
#' [brms::log_lik()] keeps those rows.
#'
#' Fits can be compared when they are of the same people in the same order.
#' [loo::loo_compare()] warns that the `yhash` attributes do not match when
#' they are not.
#' That is also the case for a fit from [stats::update()] with rows of
#' `fit$data` as its `newdata`, as those rows are not in the order of the line
#' list.
#'
#' [brms::reloo()] leaves out a whole row, so it stops for a fit that has
#' identical people in one row.
#' [loo::loo_subsample()] is of the rows of the fit, so its results should not
#' be compared between fits.
#'
#' @param x A fit from [epidist::epidist()].
#' @param ... More fits, and arguments for the `loo()`, `waic()`, `reloo()`
#'   or `loo_moment_match()` method of `brms` fits.
#' @param compare Whether to compare the fits when there are several.
#' @param reloo,k_threshold,reloo_args Whether to refit without the people
#'   with a Pareto k over `k_threshold`, and the arguments for that, as in the
#'   `loo()` method of `brms` fits.
#' @param model_names Names for the fits, or `NULL` for those in the call.
#' @param loo A `loo` object of the fit.
#' @return As the method of `brms` fits: a `loo` or `waic` object, or a
#'   `loolist` with several fits.
#' @family epidisttree_model
#' @name epidisttree-loo
NULL

#' @rdname epidisttree-loo
#' @exportS3Method loo::loo
loo.epidist_fit <- function(x, ..., compare = TRUE, reloo = FALSE,
                            k_threshold = 0.7, reloo_args = list(),
                            model_names = NULL) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  one <- function(fit, ...) {
    if (!.edt_is_tree_fit(fit)) {
      return(loo::loo(fit, ...))
    }
    out <- .edt_loo_people(fit, "loo", ...)
    if (reloo) {
      out <- do.call(brms::reloo, c(
        list(fit, loo = out, k_threshold = k_threshold), reloo_args
      ))
    }
    return(out)
  }
  calls <- vapply(substitute(list(x, ...))[-1], deparse1, character(1))
  return(.edt_each_fit(x, list(...), one, compare, model_names, calls))
}

#' @rdname epidisttree-loo
#' @exportS3Method loo::waic
waic.epidist_fit <- function(x, ..., compare = TRUE, model_names = NULL) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  one <- function(fit, ...) {
    if (!.edt_is_tree_fit(fit)) {
      return(loo::waic(fit, ...))
    }
    return(.edt_loo_people(fit, "waic", ...))
  }
  calls <- vapply(substitute(list(x, ...))[-1], deparse1, character(1))
  return(.edt_each_fit(x, list(...), one, compare, model_names, calls))
}

#' @rdname epidisttree-loo
#' @exportS3Method brms::reloo
reloo.epidist_fit <- function(x, loo = NULL, ...) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  if (any(x$data$n > 1)) {
    cli_abort(c(
      "{.fn reloo} cannot refit a fit that has identical people in one row.",
      i = "It would leave out all of them, and {.fn loo} leaves out one."
    ))
  }
  people <- .edt_fit_people(x)
  rows <- .edt_loo_rows(loo %||% loo::loo(x), people)
  method <- utils::getS3method("reloo", "brmsfit", envir = asNamespace("brms"))
  return(.edt_expand_loo(method(x, loo = rows, ...), people))
}

#' @rdname epidisttree-loo
#' @exportS3Method loo::loo_moment_match
loo_moment_match.epidist_fit <- function(x, loo, ...) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  people <- .edt_fit_people(x)
  method <- utils::getS3method(
    "loo_moment_match", "brmsfit",
    envir = asNamespace("brms")
  )
  rows <- .edt_loo_rows(loo, people)
  return(.edt_expand_loo(method(.edt_count_once(x), rows, ...), people))
}

#' Whether a fit is of an `epidisttree` model
#' @param x A fit.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_is_tree_fit <- function(x) {
  return("epidist_tree_model" %in% attr(x, "epidist_model_class"))
}

#' Apply a function to each fit in a call
#' @param x The first fit.
#' @param dots The `...` of the call, with more fits and other arguments.
#' @param one A function of a fit and the other arguments.
#' @param compare,model_names As in [epidisttree-loo].
#' @param calls The code of each argument in the call, for the names.
#' @return The value of `one` for one fit, or a `loolist`.
#' @keywords internal
.edt_each_fit <- function(x, dots, one, compare, model_names, calls) {
  is_fit <- vapply(dots, brms::is.brmsfit, logical(1))
  fits <- c(list(x), unname(dots[is_fit]))
  names(fits) <- model_names %||% calls[c(TRUE, is_fit)]
  loos <- Map(function(fit, name) {
    out <- do.call(one, c(list(fit), dots[!is_fit]))
    attr(out, "model_name") <- name
    return(out)
  }, fits, names(fits))
  if (length(loos) == 1) {
    return(loos[[1]])
  }
  out <- list(loos = loos)
  if (compare) out$diffs <- loo::loo_compare(loos)
  class(out) <- "loolist"
  return(out)
}

#' `loo()` or `waic()` of a fit by person
#' @param x A fit of an `epidisttree` model.
#' @param what `"loo"` or `"waic"`.
#' @param ... Arguments for the method of `brms` fits.
#' @param newdata Rows to use in place of those of the fit, or `NULL`.
#' @return A `loo` object with a value for each person.
#' @keywords internal
.edt_loo_people <- function(x, what, ..., newdata = NULL) {
  method <- utils::getS3method(what, "brmsfit", envir = asNamespace("brms"))
  people <- .edt_fit_people(x, newdata)
  given <- list(.edt_count_once(x), ...)
  if (!is.null(newdata)) {
    newdata$n <- pmin(newdata$n, 1)
    given$newdata <- newdata
  }
  return(.edt_expand_loo(do.call(method, given), people))
}

#' A fit with each row counted as one person
#'
#' The log-likelihood of a row is that of one person times `n`. The methods
#' of `brms` call each other, so the class of the model is dropped for the
#' methods in [epidisttree-loo] to leave the fit to them.
#' @param x A fit.
#' @return `x` with an `n` of one for the rows that hold people.
#' @keywords internal
.edt_count_once <- function(x) {
  x$data$n <- pmin(x$data$n, 1)
  attr(x, "epidist_model_class") <- NULL
  return(x)
}

#' The row that each person is counted on
#'
#' @param data The model data that were transformed, one row for each person
#'   or for `n` identical people.
#' @param rows The transformed rows.
#' @param by_cols The columns that people in one row share.
#' @return A list with `row`, the position of each person's row among the
#'   `rows` with people, and `hash`, a hash of everyone's recorded dates.
#' @keywords internal
.edt_people <- function(data, rows, by_cols = NULL) {
  st <- attr(data, "structure")
  date_min <- attr(data, "date_min")
  # A subset of the columns is not a valid model, so work on plain data
  # frames.
  data <- as.data.frame(data)
  rows <- as.data.frame(rows)
  if (is.null(by_cols)) {
    at <- seq_len(nrow(data))
  } else {
    at <- match(
      .edt_key(by_cols, data), .edt_key(by_cols, rows[rows$n > 0, ])
    )
  }
  each <- rep(seq_len(nrow(data)), data$n)
  return(list(
    row = at[each], hash = .edt_dates_hash(data[each, ], st, date_min)
  ))
}

#' A hash of the recorded dates of each row
#'
#' The columns hold dates from the first of their row, so they are put back
#' on the calendar.
#' @param data Rows of model data.
#' @param st,date_min The tree structure and first day of the model.
#' @return A string.
#' @keywords internal
.edt_dates_hash <- function(data, st, date_min) {
  events <- seq_along(st$events)
  cols <- c(paste0("edt_d", events), paste0("edt_u", events))
  dates <- as.matrix(as.data.frame(data)[cols])
  dates[dates == .edt_missing_date] <- NA
  dates <- dates - data$edt_tref + as.integer(date_min)
  return(rlang::hash(unname(matrix(as.numeric(dates), nrow(dates)))))
}

#' The row that each person of a fit is counted on
#' @param x A fit of an `epidisttree` model.
#' @param newdata Rows to use in place of those of the fit, or `NULL`.
#' @return As [.edt_people()]. People are in the order of the rows for
#'   `newdata`, and for a fit that did not keep their order.
#' @keywords internal
.edt_fit_people <- function(x, newdata = NULL) {
  kept <- x$family$edt_store$people
  if (is.null(newdata) && !is.null(kept)) {
    return(kept)
  }
  rows <- as.data.frame(newdata %||% x$data)
  rows <- rows[rows$n > 0, , drop = FALSE]
  each <- rep(seq_len(nrow(rows)), rows$n)
  info <- .edt_family_info(x)
  return(list(
    row = each,
    hash = .edt_dates_hash(rows[each, ], info$structure, info$date_min)
  ))
}

#' Give a `loo` object of rows a value for each person
#' @param x A `loo` or `waic` object with a value for each row with people.
#' @param people Output of [.edt_fit_people()].
#' @return `x` with a value for each person.
#' @keywords internal
.edt_expand_loo <- function(x, people) {
  row_hash <- attr(x, "yhash")
  x <- .edt_take_loo(x, people$row)
  attr(x, "yhash") <- people$hash
  attr(x, "edt_row_hash") <- row_hash
  return(x)
}

#' Give a `loo` object of people a value for each row
#' @inheritParams .edt_expand_loo
#' @param x A `loo` object with a value for each person.
#' @return `x` with a value for each row, or an error when it is not of these
#'   people.
#' @keywords internal
.edt_loo_rows <- function(x, people) {
  if (!identical(attr(x, "yhash"), people$hash)) {
    cli_abort(c(
      "{.arg loo} is not of this fit.",
      i = "Give the output of {.fn loo} for the fit."
    ))
  }
  row_hash <- attr(x, "edt_row_hash")
  x <- .edt_take_loo(x, match(seq_len(max(people$row)), people$row))
  attr(x, "yhash") <- row_hash
  attr(x, "edt_row_hash") <- NULL
  return(x)
}

#' Take observations of a `loo` object, in a given order
#' @param x A `loo` or `waic` object.
#' @param at The observations to take, which can repeat.
#' @return `x` with those observations and its estimates for them.
#' @keywords internal
.edt_take_loo <- function(x, at) {
  x$pointwise <- x$pointwise[at, , drop = FALSE]
  total <- rownames(x$estimates)
  values <- x$pointwise[, total, drop = FALSE]
  x$estimates[, "Estimate"] <- colSums(values)
  x$estimates[, "SE"] <- sqrt(length(at) * apply(values, 2, stats::var))
  # `loo` also keeps the estimates as elements of their own.
  x[total] <- x$estimates[, "Estimate"]
  x[paste0("se_", total)] <- x$estimates[, "SE"]
  if (!is.null(x$diagnostics)) {
    x$diagnostics <- lapply(x$diagnostics, function(d) d[at])
  }
  if (!is.null(x$psis_object)) {
    x$psis_object <- .edt_take_psis(x$psis_object, at)
  }
  attr(x, "dims")[2] <- length(at)
  return(x)
}

#' Take observations of a `psis` object
#' @param x A `psis` object.
#' @inheritParams .edt_take_loo
#' @return `x` with those observations.
#' @keywords internal
.edt_take_psis <- function(x, at) {
  x$log_weights <- x$log_weights[, at, drop = FALSE]
  x$diagnostics <- lapply(x$diagnostics, function(d) d[at])
  for (a in c("norm_const_log", "tail_len", "r_eff")) {
    if (length(attr(x, a)) > 1) attr(x, a) <- attr(x, a)[at]
  }
  attr(x, "dims")[2] <- length(at)
  return(x)
}
