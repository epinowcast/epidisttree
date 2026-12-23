#' Prepare new data for `update()` of a fit
#'
#' `update()` keeps the `stanvars` of the original fit, whose index arrays
#' follow the rows it was fitted to. The new data are transformed as
#' [epidist::epidist()] does, and the `stanvars` built from the result. A fit
#' stores its data transformed and without attributes, so rows of `fit$data`,
#' which is what [brms::kfold()] and [brms::reloo()] pass, take the settings
#' of the fit. A new prior is joined to those of the fit (see
#' [.edt_keep_priors()]).
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return A list with `data`, the data to fit to, and `args`, with
#'   `newdata`, `stanvars`, `prior` and `family` replaced. Without `newdata`,
#'   or with `stanvars` from the user, only the prior and the family are
#'   replaced, and only when `args` has a prior.
#' @keywords internal
.edt_refit <- function(data, args, family, formula) {
  if (!is.null(args$prior)) {
    args$prior <- .edt_keep_priors(args$prior, family$edt_store$prior)
    # The refit has its own store, so the fit keeps its prior and reach.
    family$edt_store <- list2env(as.list(family$edt_store), parent = emptyenv())
    family$edt_store$prior <- args$prior
    args$family <- family
  }
  if (is.null(args$newdata) || !is.null(args$stanvars)) {
    return(list(data = data, args = args))
  }
  if (!is.null(args[["formula."]])) {
    cli_abort(c(
      "{.fn update} cannot change the formula and the data together.",
      i = "Fit the new data with {.fn epidist::epidist}."
    ))
  }
  if (is.null(attr(data, "structure"))) {
    data <- .edt_fit_rows(data, family, formula)
  } else {
    .edt_check_settings(data, family)
  }
  data <- epidist::epidist_transform_data_model(data, family, formula)
  # The prior sets the reach of an error kernel. It is the fit's unless a new
  # one is given.
  reach <- family$edt_store$error_reach
  if (!is.null(reach)) {
    attr(data, "error_reach") <- reach
  }
  .edt_check_new_terms(data, formula, family$edt_store, args$prior)
  family$edt_store <- list2env(as.list(family$edt_store), parent = emptyenv())
  args$family <- family
  # The fit has already named its effects with a flat prior.
  args$stanvars <- suppressMessages(
    epidist::epidist_stancode(
      data,
      family = family, formula = formula, prior = args$prior
    ),
    classes = "epidisttree_flat_prior"
  )
  args$newdata <- data
  return(list(data = data, args = args))
}

#' Join a prior given to `update()` to the priors of the fit
#'
#' `brms` keeps only the priors the user has set, so without the others the
#' model's defaults would be lost. `brms` leaves out the priors of terms that
#' a new formula does not have. It also keeps only the first prior written as
#' Stan code, so more than one is an error.
#' @param prior The new `brmsprior`.
#' @param old The prior of the fit, a `brmsprior`, or `NULL` when it is not
#'   known.
#' @return A `brmsprior` with `prior` and the rows of `old` for other
#'   parameters.
#' @keywords internal
.edt_keep_priors <- function(prior, old) {
  if (is.null(old) || !brms::is.brmsprior(prior)) {
    return(prior)
  }
  key <- function(p) {
    return(do.call(paste, c(
      as.data.frame(p)[c("class", "coef", "group", "resp", "dpar", "nlpar")],
      sep = "\r"
    )))
  }
  # A prior written as Stan code has no class, so nothing says what it is for.
  replaced <- nzchar(old$class) & key(old) %in% key(prior)
  out <- c(prior, old[!replaced, ])
  if (length(unique(out$prior[!nzchar(out$class)])) > 1) {
    cli_abort(c(
      "{.fn update} cannot keep more than one prior written as Stan code.",
      i = "Give all the priors to {.fn epidist::epidist} in a new fit."
    ))
  }
  return(out)
}

#' Rows of the data of a fit as model data
#'
#' The rows without individuals are dropped, as the transform adds them.
#' @inheritParams .edt_refit
#' @return An `epidist_tree_model` with the settings of the fit.
#' @keywords internal
.edt_fit_rows <- function(data, family, formula) {
  info <- .edt_family_info(family)
  needed <- c("y", "n", .edt_vint_cols(info$structure))
  if (!all(needed %in% names(data))) {
    cli_abort(c(
      "{.arg newdata} is not data for this model.",
      i = "Give the output of {.fn as_epidist_tree_model}, or rows of
      {.code fit$data}."
    ))
  }
  derived <- .edt_data_pathway_covariates(
    data, formula, info$structure$pathways
  )
  if (.edt_has_pathway_rows(data) || length(derived) > 0) {
    cli_abort(c(
      "A fit with a covariate that follows the pathway cannot be refitted to
      rows of {.code fit$data}.",
      i = "Each individual has a row for each pathway. Give
      {.arg newdata} from {.fn as_epidist_tree_model} instead.
      {.fn brms::kfold} and {.fn brms::reloo} leave out rows, so they
      cannot be used with this fit."
    ))
  }
  if (identical(info$primary, "curve") && is.null(info$root_lq)) {
    held <- data$edt_curve[data$n > 0]
    days <- table(factor(data$edt_curve[data$edt_unit == 0], unique(held)))
    if (any(days != info$edt_W)) {
      cli_abort(c(
        "{.arg newdata} leaves out rows for the days of the root window.",
        i = "Keep the rows of {.code fit$data} with an {.field edt_unit} of
        0, or give {.arg newdata} from {.fn as_epidist_tree_model}.
        {.fn brms::kfold} leaves out these rows, so it cannot be used
        with a smooth root curve."
      ))
    }
  }
  model <- class(data)
  data <- tibble::as_tibble(as.data.frame(data)[data$n > 0, , drop = FALSE])
  class(data) <- unique(c(model, class(data)))
  return(.edt_set_attrs(data, info[intersect(.edt_attrs(), names(info))]))
}

#' Stop when new data have other settings than the fit
#' @inheritParams .edt_refit
#' @return `NULL`, invisibly, or an error naming the settings.
#' @keywords internal
.edt_check_settings <- function(data, family) {
  info <- .edt_family_info(family)
  # The families, priors and last observation date may differ.
  settings <- setdiff(
    .edt_attrs(), c("delays", "obs_date", "edt_fixed", "error", "error_reach")
  )
  same <- vapply(settings, function(s) {
    return(isTRUE(all.equal(attr(data, s), info[[s]])))
  }, logical(1))
  if (!all(same)) {
    first <- format(info$date_min)
    cli_abort(c(
      "{.arg newdata} differs from the fit in {.field {settings[!same]}}.",
      if (!same[["date_min"]]) {
        c(i = "The fit has {.code date_min = \"{first}\"}.")
      },
      i = "Give {.fn as_epidist_tree_model} the same delays and settings as
      for the fit, or fit the new data with {.fn epidist::epidist}."
    ))
  }
  return(invisible(NULL))
}
