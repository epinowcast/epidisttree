#' Rebuild the model for `update()` of a fit
#'
#' `update()` keeps the `stanvars` of the original fit, which follow the rows
#' it was fitted to, its formula and the reach of its error kernel. With new
#' data, a new formula or a prior on an error kernel, the data are
#' transformed as [epidist::epidist()] does, and the `stanvars` built from
#' the result. A fit stores its data transformed and without attributes, so
#' rows of `fit$data` take the settings of the fit. A new prior is joined to
#' those of the fit (see [.edt_keep_priors()]). `kfold()` and `reloo()` give
#' the `stanvars` of the fit, as only the counts of its rows change.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return A list with `data`, the data to fit to, the `formula`, and `args`,
#'   with `newdata`, `stanvars`, `prior`, `formula.` and `family` replaced.
#'   When nothing needs a rebuild, or with `stanvars` from the user, only the
#'   prior and the family are replaced, and only when `args` has a prior or
#'   another algorithm. `algorithm` is that of the fit when `args` has none.
#' @keywords internal
.edt_refit <- function(data, args, family, formula) {
  # The latent model prepares its refit before the method for both models
  # does, so the family may be that of the refit already.
  if (is.environment(args$family$edt_store)) {
    family <- args$family
  }
  if (!.edt_updating(data, args)) {
    if (is.environment(formula$family$edt_store)) {
      formula$family$edt_store$algorithm <- .edt_algorithm(args)
      formula$family$edt_store$data2 <- args$data2
    }
    return(list(data = data, args = args, formula = formula))
  }
  # `update()` does not pass on the algorithm and `data2` of the fit, so the
  # store keeps them.
  args$algorithm <- args$algorithm %||% family$edt_store$algorithm
  args$data2 <- args$data2 %||% family$edt_store$data2
  change <- args[["formula."]]
  # A prior on the scale of an error kernel changes its reach.
  error_dpars <- .edt_family_info(family)$spec$error$dpars
  rebuild <- !is.null(args$newdata) || !is.null(change) ||
    any(args$prior$dpar %in% error_dpars)
  if (
    !is.null(args$prior) ||
      !identical(args$algorithm, family$edt_store$algorithm) ||
      !identical(args$data2, family$edt_store$data2)
  ) {
    # The refit has its own store, so the fit keeps its settings.
    family$edt_store <- list2env(as.list(family$edt_store), parent = emptyenv())
    family$edt_store$algorithm <- args$algorithm
    family$edt_store$data2 <- args$data2
    if (!is.null(args$prior)) {
      args$prior <- .edt_keep_priors(args$prior, family$edt_store$prior)
      family$edt_store$prior <- args$prior
    }
    args$family <- family
    formula$family <- family
  }
  if (!rebuild || !is.null(args$stanvars)) {
    return(list(data = data, args = args, formula = formula))
  }
  if (is.null(attr(data, "structure"))) {
    data <- .edt_fit_rows(data, family, formula)
  } else {
    .edt_check_settings(data, family)
  }
  rows <- data
  if (!is.null(change)) {
    formula <- .edt_change_formula(
      formula, change, data, family,
      kept = is.null(args$newdata)
    )
  }
  data <- epidist::epidist_transform_data_model(data, family, formula)
  if (is.null(args$newdata)) {
    attr(data, "edt_people") <- .edt_keep_people(
      family$edt_store$people, attr(data, "edt_people"), rows$n
    )
  }
  if (!is.null(change)) {
    args$prior <- .edt_new_term_priors(
      args$prior %||% family$edt_store$prior, data, formula, args$data2
    )
  }
  if (is.null(change)) {
    # An earlier update() with a formula dropped them from it.
    attr(formula, "edt_defaults") <- .edt_default_dpars(
      list(formula = formula, family = family)
    )
  }
  # The prior sets the reach of an error kernel. It is the fit's unless a new
  # one is given.
  reach <- family$edt_store$error_reach
  if (!is.null(reach)) {
    attr(data, "error_reach") <- reach
  }
  .edt_check_new_terms(data, formula, family$edt_store, args$prior)
  family$edt_store <- list2env(as.list(family$edt_store), parent = emptyenv())
  args$family <- family
  # The Stan code writes the settings of the refit to the store of the
  # formula's family. brms also takes the family from a new formula.
  formula$family <- family
  if (!is.null(change)) args[["formula."]] <- formula
  # The fit has already named its effects with a flat prior.
  args$stanvars <- suppressMessages(
    epidist::epidist_stancode(
      data,
      family = family, formula = formula, prior = args$prior,
      data2 = args$data2
    ),
    classes = "epidisttree_flat_prior"
  )
  args$newdata <- data
  return(list(data = data, args = args, formula = formula))
}

#' The people of a fit on the rows of its refit
#'
#' The refit is given the rows of the fit, so its people are in the order of
#' those rows. They are put back in the order of the line list.
#' @param kept The people of the fit, from [.edt_people()], or `NULL`.
#' @param people Those of the refit.
#' @param n The number of people in each row of the fit that holds some.
#' @return As [.edt_people()].
#' @keywords internal
.edt_keep_people <- function(kept, people, n) {
  if (is.null(kept)) {
    return(people)
  }
  # The first person of each row of the fit.
  first <- cumsum(n) - n + 1
  kept$row <- people$row[first][kept$row]
  return(kept)
}

#' The formula of a fit with the changes given to `update()`
#'
#' The parameters the model fixes unless a formula names them are fixed again
#' for the new formula, as in a first fit.
#' @inheritParams .edt_refit
#' @param change The formula given to `update()`.
#' @param kept Whether `data` are the rows of the fit, which have only the
#'   columns its formula uses.
#' @return A `brmsformula`.
#' @keywords internal
.edt_change_formula <- function(formula, change, data, family, kept) {
  defaults <- .edt_default_dpars(list(formula = formula, family = family))
  formula$pfix[defaults] <- NULL
  # `brms::lf()` and `brms::nlf()` give a list of formulas.
  if (is.list(change) && !brms::is.brmsformula(change)) {
    change <- brms::bf(. ~ .) + change
  } else {
    change <- brms::bf(change)
  }
  is_nl <- function(f) {
    return(isTRUE(attr(f, "nl")))
  }
  if (is_nl(change$formula) && !is_nl(formula$formula)) {
    cli_abort(c(
      "{.fn update} cannot change a linear main formula to a non-linear one.",
      i = "Fit the new formula with {.fn epidist::epidist}."
    ))
  }
  # brms would keep the parameters that only the old formula has.
  given <- names(change$pforms)
  linear <- given[vapply(given, function(p) {
    return(is_nl(formula$pforms[[p]]) && !is_nl(change$pforms[[p]]))
  }, logical(1))]
  if (length(linear) > 0) {
    cli_abort(c(
      "{.fn update} cannot change the non-linear formula of {.code {linear}}
      to a linear one.",
      i = "Fit the new formula with {.fn epidist::epidist}."
    ))
  }
  # Updating a non-linear formula term by term would expand it. As in brms, it
  # is kept when the new one is only dots, and replaced otherwise.
  how <- "update"
  if (is_nl(formula$formula)) {
    dots <- length(setdiff(all.vars(change$formula), ".")) == 0
    how <- if (dots) "keep" else "replace"
    attr(change$formula, "nl") <- TRUE
  }
  formula <- stats::update(formula, change, mode = how)
  out <- tryCatch(
    epidist::epidist_formula(data, family, formula),
    error = function(e) {
      return(cli_abort(c(
        "{.fn update} cannot build the model for the new {.arg formula.}.",
        i = if (
          kept && grepl("not be found", conditionMessage(e), fixed = TRUE)
        ) {
          "A fit keeps only the columns its formula uses. Give the data in
          {.arg newdata} to use another."
        }
      ), parent = e))
    }
  )
  return(out)
}

#' Join the model's priors for the terms a new formula adds
#' @param prior The `brmsprior` of the fit, or `NULL` when it is not known.
#' @param data The transformed data.
#' @param formula The new formula.
#' @param data2 The `data2` of the refit, or `NULL`.
#' @return `prior`, with the model's default priors for other parameters. It
#'   is returned as it is for a fit that does not use the model's defaults.
#' @keywords internal
.edt_new_term_priors <- function(prior, data, formula, data2 = NULL) {
  if (is.null(prior)) {
    return(NULL)
  }
  if (!"model" %in% prior$source) {
    return(.edt_check_code_priors(prior))
  }
  model <- epidist::epidist_model_prior(data, formula)
  model$source <- "model"
  known <- brms::default_prior(formula, data = data, data2 = data2)
  return(.edt_keep_priors(prior, .edt_place_intercepts(model, known)))
}

#' Put intercept priors where the formula has its intercepts
#'
#' `brms` has no `Intercept` class for a formula with `center = FALSE`. Its
#' intercept is the coefficient named `Intercept`. As
#' [epidist::epidist_prior()] does for a first fit, this moves the priors of
#' such intercepts to that coefficient.
#' @param prior The model's `brmsprior`.
#' @param known The priors of the formula, from [brms::default_prior()].
#' @return `prior`, with the class and coefficient of its intercepts as in
#'   `known`.
#' @keywords internal
.edt_place_intercepts <- function(prior, known) {
  uncentred <- known$dpar[
    known$class == "b" & known$coef == "Intercept" & !nzchar(known$nlpar)
  ]
  moved <- prior$class == "Intercept" & prior$dpar %in% uncentred
  prior$class[moved] <- "b"
  prior$coef[moved] <- "Intercept"
  return(prior)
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
  return(.edt_check_code_priors(c(prior, old[!replaced, ])))
}

#' Stop when `brms` would drop a prior written as Stan code
#' @param prior A `brmsprior` for `update()`.
#' @return `prior`, or an error when it has more than one such prior.
#' @keywords internal
.edt_check_code_priors <- function(prior) {
  if (length(unique(prior$prior[!nzchar(prior$class)])) > 1) {
    cli_abort(c(
      "{.fn update} cannot keep more than one prior written as Stan code.",
      i = "Give all the priors to {.fn epidist::epidist} in a new fit."
    ))
  }
  return(prior)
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
      {.arg newdata} from {.fn as_epidist_tree_model} instead."
    ))
  }
  if (identical(info$primary, "curve") && is.null(info$root_lq)) {
    held <- data$edt_curve[data$n > 0]
    days <- table(factor(data$edt_curve[data$edt_unit == 0], unique(held)))
    if (any(days != info$edt_W)) {
      cli_abort(c(
        "{.arg newdata} leaves out rows for the days of the root window.",
        i = "Keep the rows of {.code fit$data} with an {.field edt_unit} of
        0, or give {.arg newdata} from {.fn as_epidist_tree_model}."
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
