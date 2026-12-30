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
#' [brms::add_criterion()] keeps these values with the fit.
#' [loo::loo_model_weights()] and [brms::model_weights()] pair the people of
#' the fits, and stop when they are not the same people in the same order.
#'
#' Moment matching needs a fit with `save_pars = brms::save_pars(all = TRUE)`.
#'
#' [loo::loo_subsample()] works on the rows of the fit and not on people, so its
#' results should not be compared between fits.
#'
#' @param x A fit from [epidist::epidist()].
#' @param ... More fits, and arguments for the method of `brms` fits.
#'   `loo_model_weights()` also takes those of [loo::loo_model_weights()].
#' @param compare Whether to compare the fits when there are several.
#' @param moment_match,reloo Whether to use moment matching for the people
#'   with a Pareto k over `k_threshold`, or to refit
#'   without them, as [`reloo()`][epidisttree-kfold] does.
#' @param k_threshold The largest Pareto k to leave as it is.
#' @param moment_match_args,reloo_args Lists of arguments for
#'   `loo_moment_match()` and `reloo()`.
#' @param model_names Names for the fits, or `NULL` for those in the call.
#' @param loo A `loo` object of the fit, or `NULL` for the one kept with the
#'   fit or a new one.
#' @param newdata Rows of `fit$data` to use in place of all of them, or
#'   `NULL`.
#' @param check Whether to stop when `loo` is not of the people of the fit.
#' @return As the method of `brms` fits: a `loo` or `waic` object, a `loolist`
#'   with several fits, or the weight of each fit.
#' @family epidisttree_model
#' @examplesIf interactive()
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_tree_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal()
#' )
#' gamma_fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = stats::Gamma(link = "log")
#' )
#' loo::loo(fit, gamma_fit)
#' @name epidisttree-loo
NULL

#' @rdname epidisttree-loo
#' @exportS3Method loo::loo
loo.epidist_fit <- function(x, ..., compare = TRUE, moment_match = FALSE,
                            reloo = FALSE, k_threshold = 0.7,
                            moment_match_args = list(), reloo_args = list(),
                            model_names = NULL) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  one <- function(fit, ...) {
    if (!.edt_is_tree_fit(fit)) {
      return(loo::loo(fit, ...))
    }
    fresh <- moment_match || reloo
    out <- .edt_loo_people(fit, "loo", ..., stored = !fresh)
    if (moment_match) {
      out <- do.call(loo::loo_moment_match, c(
        list(fit, loo = out, k_threshold = k_threshold),
        list(...)[intersect("newdata", ...names())], moment_match_args
      ))
    }
    if (reloo) {
      out <- do.call(brms::reloo, c(
        list(fit, loo = out, k_threshold = k_threshold), reloo_args
      ))
    }
    return(out)
  }
  calls <- .edt_call_names(substitute(list(x, ...)))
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
  calls <- .edt_call_names(substitute(list(x, ...)))
  return(.edt_each_fit(x, list(...), one, compare, model_names, calls))
}

#' @rdname epidisttree-loo
#' @exportS3Method loo::loo_moment_match
loo_moment_match.epidist_fit <- function(x, loo = NULL, k_threshold = 0.7,
                                         newdata = NULL, check = TRUE, ...) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  people <- .edt_fit_people(x, newdata)
  loo <- loo %||% .edt_loo_people(x, "loo", newdata = newdata)
  rows <- .edt_loo_rows(loo, people, check)
  # The posterior is that of `x` with everyone, and the likelihood that of
  # one person in each row.
  given <- as.data.frame(newdata %||% x$data)
  one <- given[given$n > 0, , drop = FALSE]
  one$n <- rep(1, nrow(one))
  attr(x, "edt_no_people") <- given[given$n == 0, , drop = FALSE]
  attr(x, "epidist_model_class") <- NULL
  class(x) <- c("epidisttree_person_fit", class(x))
  # The hash of `brms` covers the rows with no people, so the people are
  # checked above.
  out <- .edt_brms_method("loo_moment_match")(
    x,
    loo = rows, k_threshold = k_threshold, newdata = one, check = FALSE, ...
  )
  return(.edt_expand_loo(out, people))
}

#' The log-likelihood of one person for moment matching
#'
#' Moment matching asks for one row at a time. The model also reads the rows
#' of the root window and those of a person's other pathways, which hold no
#' people, so they are added.
#' @param object The fit given to the `loo_moment_match()` method of `brms`.
#' @param newdata The person's row.
#' @param ... Arguments for [brms::log_lik()].
#' @return A matrix with a row for each draw and one column.
#' @keywords internal
#' @exportS3Method brms::log_lik
log_lik.epidisttree_person_fit <- function(object, newdata, ...) {
  others <- attr(object, "edt_no_people")
  others <- others[others$edt_unit %in% c(0, newdata$edt_unit), , drop = FALSE]
  class(object) <- setdiff(class(object), "epidisttree_person_fit")
  return(brms::log_lik(object, newdata = rbind(newdata, others), ...))
}

#' @rdname epidisttree-loo
#' @exportS3Method loo::loo_model_weights
loo_model_weights.epidist_fit <- function(x, ..., model_names = NULL) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  dots <- list(...)
  is_fit <- vapply(dots, brms::is.brmsfit, logical(1))
  fits <- c(list(x), unname(dots[is_fit]))
  calls <- .edt_call_names(substitute(list(x, ...)))
  # `loo` weighs the fits, and the other arguments are for `loo()`.
  weigh <- utils::getS3method(
    "loo_model_weights", "default",
    envir = asNamespace("loo")
  )
  to_weigh <- names(dots) %in% setdiff(names(formals(weigh)), c("x", "..."))
  loos <- lapply(fits, function(fit) {
    return(do.call(loo::loo, c(list(fit), dots[!is_fit & !to_weigh])))
  })
  names(loos) <- model_names %||% calls[c(TRUE, is_fit)]
  if (length(unique(lapply(loos, attr, "yhash"))) > 1) {
    cli_abort(c(
      "The fits are not of the same people in the same order.",
      i = "Fit them to the same line list."
    ))
  }
  return(do.call(weigh, c(list(loos), dots[to_weigh])))
}

#' Whether a fit is of an `epidisttree` model
#' @param x A fit.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_is_tree_fit <- function(x) {
  return("epidist_tree_model" %in% attr(x, "epidist_model_class"))
}

#' The method of `brms` for its own fits
#' @param what The name of a generic function.
#' @return A function.
#' @keywords internal
.edt_brms_method <- function(what) {
  return(utils::getS3method(what, "brmsfit", envir = asNamespace("brms")))
}

#' The code of each argument in a call
#' @param call A call to `list()` with the arguments.
#' @return A character vector. A fit given as a value, as `do.call()` does,
#'   is named by its position.
#' @keywords internal
.edt_call_names <- function(call) {
  parts <- as.list(call)[-1]
  code <- paste0("model", seq_along(parts))
  has_code <- vapply(parts, is.language, logical(1))
  code[has_code] <- vapply(parts[has_code], deparse1, character(1))
  return(code)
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
#' @param stored Whether to return the object that [brms::add_criterion()]
#'   kept with the fit, when there is one and no other arguments are given.
#' @return A `loo` object with a value for each person.
#' @keywords internal
.edt_loo_people <- function(x, what, ..., newdata = NULL, stored = TRUE) {
  method <- .edt_brms_method(what)
  people <- .edt_fit_people(x, newdata)
  kept <- x$criteria[[what]]
  if (stored && ...length() == 0 && is.null(newdata) &&
    identical(attr(kept, "yhash"), people$hash)) {
    return(kept)
  }
  # `brms` writes the code of its argument in warnings, so it gets a name and
  # not the fit, whose code can be too long to write.
  fit <- .edt_count_once(x)
  given <- list(quote(fit), ...)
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
#' methods in [epidisttree-loo] to leave the fit to them. The criteria kept
#' with the fit are of people and not of rows, so they are dropped too.
#' @param x A fit.
#' @return `x` with an `n` of one for the rows that hold people.
#' @keywords internal
.edt_count_once <- function(x) {
  x$data$n <- pmin(x$data$n, 1)
  x$criteria <- NULL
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
#' @param check Whether to stop when `x` is not of these people.
#' @return `x` with a value for each row.
#' @keywords internal
.edt_loo_rows <- function(x, people, check = TRUE) {
  if (check && !identical(attr(x, "yhash"), people$hash)) {
    .edt_abort_other_loo()
  }
  row_hash <- attr(x, "edt_row_hash")
  x <- .edt_take_loo(x, match(seq_len(max(people$row)), people$row))
  attr(x, "yhash") <- row_hash
  attr(x, "edt_row_hash") <- NULL
  return(x)
}

#' Stop for a `loo` object of another fit
#' @return An error.
#' @keywords internal
.edt_abort_other_loo <- function() {
  return(cli_abort(c(
    "{.arg loo} is not of this fit.",
    i = "Give the output of {.fn loo} for the fit."
  )))
}

#' Work out the estimates of a `loo` object from its values
#' @param x A `loo`, `waic` or `kfold` object.
#' @return `x` with new estimates and standard errors.
#' @keywords internal
.edt_loo_estimates <- function(x) {
  total <- rownames(x$estimates)
  values <- x$pointwise[, total, drop = FALSE]
  x$estimates[, "Estimate"] <- colSums(values)
  x$estimates[, "SE"] <- sqrt(nrow(values) * apply(values, 2, stats::var))
  # `loo` also keeps the estimates as elements of their own.
  x[total] <- x$estimates[, "Estimate"]
  x[paste0("se_", total)] <- x$estimates[, "SE"]
  return(x)
}

#' Take observations of a `loo` object, in a given order
#' @param x A `loo` or `waic` object.
#' @param at The observations to take, which can repeat.
#' @return `x` with those observations and its estimates for them.
#' @keywords internal
.edt_take_loo <- function(x, at) {
  x$pointwise <- x$pointwise[at, , drop = FALSE]
  x <- .edt_loo_estimates(x)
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
