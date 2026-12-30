#' Posterior draws of each delay's parameters
#'
#' The `epidisttree` version of [epidist::delay_parameter_draws()]. Evaluates
#' every delay's distributional parameters for the rows of `newdata`.
#'
#' The draws are in the long format of `tidybayes`, with one row per draw,
#' row of `newdata` and delay, so they work with `tidybayes` and `ggdist`
#' summaries such as `ggdist::median_qi()`. They are not grouped, as each
#' row of `newdata` has one row per delay.
#'
#' @param object A fit from [epidist::epidist()] with an
#'   `epidist_tree_model`.
#' @param newdata Rows to evaluate the parameters at. They need only the
#'   covariates in the model's formulas. Defaults to the rows the model was
#'   fitted to, as in [epidist::delay_parameter_draws()].
#'   [epidisttree_delay_summary_draws()] defaults to one row per stratum.
#'   See the section on new data.
#' @section New data:
#' [epidisttree_delay_parameter_draws()],
#' [epidisttree_delay_summary_draws()], [epidisttree_prob_draws()],
#' [epidisttree_pathway_draws()] and [epidisttree_root_draws()] take rows of
#' covariates as `newdata`. They also take `fit$data` or some of its rows.
#' Its rows for the days of the root curve hold no individuals and are left
#' out. When a parameter uses a covariate derived from the pathway,
#' `fit$data` has a row for each pathway of each individual, and draws are
#' given at all of them.
#'
#' [epidisttree_date_draws()] and [epidisttree_projected_draws()] need the
#' recorded dates of each individual, so their `newdata` must be model data
#' from [as_epidist_tree_model()]. Leave it out to use the data of the fit.
#' [epidisttree_predicted_draws()] takes either model data or `fit$data`.
#' @param ... Arguments passed to [brms::prepare_predictions()], such as
#'   `ndraws`, `draw_ids` or `re_formula`. With a subset of draws, `.chain`
#'   and `.iteration` are `NA`, as in `tidybayes`.
#' @return A `tibble` with the strata columns of `newdata` (the variables
#'   in the model's formulas), then `.row` (the row of `newdata`),
#'   `.chain`, `.iteration`, `.draw`, `delay`, `from`, `to`,
#'   `delay_pathways` (the pathways the delay applies to), `family` and the
#'   delay's distributional parameters in the family's own names (for
#'   example `mu` and `sigma`). Parameters a delay's family does not have
#'   are `NA`. A variable with the name of another column is left out,
#'   with a message. With the default `newdata` the number of rows grows
#'   with the fitted data, as there is one row per draw, fitted row and
#'   delay. It has the `epidisttree_delay_draws` class, which `dplyr`
#'   verbs keep and which gives it [plot()][plot.epidisttree_delay_draws] and
#'   `autoplot()` methods.
#' @seealso [epidisttree_delay_summary_draws()] for each delay's mean,
#'   standard deviation and quantiles.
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
#' epidisttree_delay_parameter_draws(fit, ndraws = 100)
#' @export
# The name mirrors epidist::delay_parameter_draws().
# nolint next: object_length_linter.
epidisttree_delay_parameter_draws <- function(object, newdata = NULL, ...) {
  fit_data <- .edt_fit_data(object)
  if (is.null(newdata)) newdata <- object$data
  newdata <- .edt_drop_window_rows(newdata)
  pp <- .edt_prepare(object, newdata, ...)
  return(.edt_delay_draws(
    pp$prep, fit_data, pp$index, seq_len(nrow(newdata)),
    strata = .edt_strata_cols(object, newdata), summarise = FALSE
  ))
}

#' @rdname epidisttree_delay_parameter_draws
#' @export
# The name mirrors epidist::add_delay_parameter_draws().
# nolint next: object_length_linter.
add_epidisttree_delay_parameter_draws <- function(newdata, object, ...) {
  return(epidisttree_delay_parameter_draws(object, newdata = newdata, ...))
}

#' Posterior draws of each delay, summarised
#'
#' The `epidisttree` version of [epidist::delay_summary_draws()]. Builds one
#' row per stratum with [epidist::epidist_strata()], draws each delay's
#' parameters for it as [epidisttree_delay_parameter_draws()] does, and adds
#' the mean and standard deviation of each (untruncated) delay distribution,
#' and any quantiles asked for, with [epidist::add_summaries()].
#' There is one row per draw, stratum and delay.
#'
#' @inheritParams epidisttree_delay_parameter_draws
#' @param newdata Rows to evaluate the delays at. They need only the
#'   covariates in the model's formulas. Defaults to one row per
#'   stratum of the variables in the model's formulas, from
#'   [epidist::epidist_strata()]. The day of the root curve, `root_day`, is
#'   left out, as the curve is shared by every row. When a parameter uses a
#'   covariate derived from the pathway, the strata are those of the rows
#'   with individuals, so they hold only combinations of covariates that
#'   occur. Rows of `fit$data` for the days of the root curve are left out
#'   (see the section on new data).
#' @inheritSection epidisttree_delay_parameter_draws New data
#' @param vars Variables to stratify by, passed to
#'   [epidist::epidist_strata()]. Only used when `newdata` is `NULL`.
#'   Defaults to the variables in the model's formulas.
#' @param probs Optional quantiles of each delay to add, passed to
#'   [epidist::add_summaries()]. A column `q50` holds the median, for
#'   example.
#' @param method Passed to [epidist::add_summaries()]. `"auto"`, the
#'   default, uses the analytic solution when there is one and simulates
#'   otherwise. `"analytic"` or `"sample"` force one or the other.
#' @param nsim Number of delays to simulate per row. Passed to
#'   [epidist::add_summaries()] and only used when simulating.
#' @return The output of [epidisttree_delay_parameter_draws()] with `mean`,
#'   `sd` and one column per element of `probs` added.
#' @seealso [epidisttree_delay_parameter_draws()] for the parameters alone.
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
#' epidisttree_delay_summary_draws(fit, probs = c(0.05, 0.95), ndraws = 100)
#' @export
epidisttree_delay_summary_draws <- function(object, newdata = NULL, # nolint
                                            vars = NULL, probs = NULL,
                                            method = c(
                                              "auto", "analytic", "sample"
                                            ),
                                            nsim = 1000, ...) {
  method <- match.arg(method)
  fit_data <- .edt_fit_data(object)
  if (is.null(newdata)) newdata <- .edt_default_newdata(object, vars)
  newdata <- .edt_drop_window_rows(newdata)
  pp <- .edt_prepare(object, newdata, ...)
  return(.edt_delay_draws(
    pp$prep, fit_data, pp$index, seq_len(nrow(newdata)), probs,
    strata = .edt_strata_cols(object, newdata), method = method, nsim = nsim
  ))
}

#' The delay family of the first delay of an `epidisttree` fit
#'
#' `epidist` uses it to summarise an `epidisttree` fit, with
#' [epidist::delay_summary_draws()] for example.
#' [epidisttree_delay_summary_draws()] summarises every delay.
#'
#' @param family The family of an `epidisttree` fit.
#' @param ... Not used.
#' @return The value of [epidist::epidist_delay_family()].
#' @family postprocess
#' @exportS3Method epidist::epidist_delay_family
epidist_delay_family.epidisttree_family <- function(family, ...) {
  first <- family$epidisttree$delays$family[[1]]
  return(epidist::epidist_delay_family(first))
}

#' Variables that define the strata of a fit
#'
#' The variables of the formulas of every distributional parameter, as
#' in [epidist::epidist_strata()], without the day of the root curve.
#' @param object A fit, or a list with its `data` and `formula`.
#' @return A character vector.
#' @keywords internal
.edt_strata_vars <- function(object) {
  dpars <- brms::brmsterms(object$formula)$dpars
  vars <- unique(unlist(lapply(dpars, function(x) {
    return(all.vars(x$allvars))
  })))
  return(setdiff(intersect(vars, names(object$data)), "root_day"))
}

#' Default rows to evaluate a fit at
#'
#' One row per stratum, from [epidist::epidist_strata()]. A fit whose
#' parameters use covariates derived from the pathway (see
#' [.edt_fit_pathway_covariates()]) also holds a row for each pathway of
#' each individual, with a count of 0 for the pathways the individual does
#' not follow. Those rows keep the individual's other covariates, so they
#' can combine a covariate of one pathway with one of another, such as
#' `outcome = "dead"` with `place = "hospitalised"` for survivors. The
#' strata are then those of the rows with individuals, which hold
#' combinations that occur.
#' @inheritParams .edt_strata_vars
#' @param vars Variables to stratify by, or `NULL` for those of the model's
#'   formulas.
#' @return A data frame with the strata variables first.
#' @keywords internal
.edt_default_newdata <- function(object, vars = NULL) {
  if (is.null(vars)) vars <- .edt_strata_vars(object)
  # Only the number of pathways matters here, not their names.
  pathways <- seq_len(max(0L, object$data[["edt_pathway"]]))
  derived <- .edt_data_pathway_covariates(
    object$data, object$formula, pathways
  )
  if (length(derived) > 0 && "n" %in% names(object$data)) {
    object$data <- object$data[object$data$n > 0, , drop = FALSE]
  }
  return(as.data.frame(epidist::epidist_strata(object, vars = vars)))
}

#' Strata columns of the rows a fit is evaluated at
#' @inheritParams .edt_strata_vars
#' @param newdata The rows.
#' @return A data frame of the strata variables in `newdata`, or `NULL`
#'   when there are none.
#' @keywords internal
.edt_strata_cols <- function(object, newdata) {
  vars <- intersect(.edt_strata_vars(object), names(newdata))
  if (length(vars) == 0) {
    return(NULL)
  }
  out <- as.data.frame(newdata)[vars]
  rownames(out) <- NULL
  return(out)
}

#' The draw and row columns of long draws for several rows
#'
#' Draws vary fastest, then rows, as in `tidybayes`.
#' @param index The `index` of [.edt_prepare()].
#' @param rows Rows of `newdata`.
#' @return A data frame with `.row` and the columns of `index`, one row per
#'   draw and row.
#' @keywords internal
.edt_long_rows <- function(index, rows) {
  n_s <- nrow(index)
  out <- data.frame(
    .row = rep(rows, each = n_s),
    index[rep(seq_len(n_s), length(rows)), , drop = FALSE]
  )
  rownames(out) <- NULL
  return(out)
}

#' Put the strata columns before the columns of draws
#'
#' The draws keep their own columns. A strata column with the name of one of
#' them is left out, and a message names it.
#' @param out A data frame of draws.
#' @param strata `NULL` or the strata columns, with a row for each row of the
#'   data.
#' @param at The row of `strata` for each row of `out`.
#' @return `out` with the other strata columns first.
#' @keywords internal
.edt_add_strata <- function(out, strata, at = out$.row) {
  clash <- intersect(names(strata), names(out))
  if (length(clash) > 0) {
    cli_inform(c(
      i = "Left out the covariate{?s} {.val {clash}}, as the output has
      {?a column/columns} of its own with {?that name/those names}."
    ))
  }
  keep <- setdiff(names(strata), clash)
  if (length(keep) > 0) {
    out <- cbind(strata[at, keep, drop = FALSE], out)
  }
  rownames(out) <- NULL
  return(out)
}

#' Long draws of each delay from a `brmsprep`
#' @param prep A `brmsprep` object.
#' @param data The `epidist_tree_model` behind it.
#' @param index The `index` of [.edt_prepare()] for the draws in `prep`.
#' @param rows Rows of `prep` to use.
#' @param probs Optional quantiles, as in [epidisttree_delay_summary_draws()].
#' @param strata `NULL` or a data frame with the strata columns of each row
#'   of `prep`, put first.
#' @param summarise Whether to add each delay's summaries.
#' @param ... Other arguments for [epidist::add_summaries()], such as
#'   `method` and `nsim`, which keep its defaults when not given.
#' @return An `epidisttree_delay_draws` object, as returned by
#'   [epidisttree_delay_summary_draws()], or by
#'   [epidisttree_delay_parameter_draws()] when `summarise` is `FALSE`.
#' @keywords internal
.edt_delay_draws <- function(prep, data, index, rows, probs = NULL,
                             strata = NULL, summarise = TRUE, ...) {
  delays <- attr(data, "delays")
  spec <- .edt_dpar_spec(data)
  long <- .edt_long_rows(index, rows)
  delay_labels <- .edt_delay_labels(delays)
  out <- lapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    d <- data.frame(
      long,
      delay = delay_labels$delay[k],
      from = delays$from[k], to = delays$to[k],
      delay_pathways = delay_labels$delay_pathways[k],
      family = delays$dist[k],
      stringsAsFactors = FALSE
    )
    for (j in seq_along(fam$dpars)) {
      d[[fam$dpars[j]]] <- .edt_dpar_long(prep, spec$delay[[k]][j], rows)
    }
    if (!summarise) {
      return(d)
    }
    return(.edt_add_summaries(d, fam, probs, ...))
  })
  out <- .edt_add_strata(.edt_rbind_fill(out), strata)
  return(.edt_new_delay_draws(out))
}

#' Labels of the delays in draws and true values
#' @param delays A [epidisttree_delays()] object.
#' @return A data frame with one row per delay and columns `delay` and
#'   `delay_pathways`.
#' @keywords internal
.edt_delay_labels <- function(delays) {
  return(data.frame(
    delay = paste(delays$from, "to", delays$to),
    delay_pathways = vapply(delays$pathway, toString, character(1)),
    stringsAsFactors = FALSE
  ))
}

#' Add delay summaries with `epidist`
#'
#' Uses [epidist::add_summaries()].
#' @param draws Draws of one delay with its parameters as columns.
#' @param family The delay's family.
#' @param probs Optional quantiles.
#' @param ... Other arguments for [epidist::add_summaries()].
#' @return `draws` with `mean`, `sd` and any quantile columns, as a data
#'   frame without the `epidist` attributes, which describe one family.
#' @keywords internal
.edt_add_summaries <- function(draws, family, probs = NULL, ...) {
  out <- as.data.frame(epidist::add_summaries(
    draws,
    family = family, probs = probs, ...
  ))
  attr(out, "epidist_family") <- NULL
  attr(out, "epidist_vars") <- NULL
  return(out)
}

#' Bind data frames, filling missing columns with `NA`
#' @param x A list of data frames.
#' @return A data frame.
#' @keywords internal
.edt_rbind_fill <- function(x) {
  cols <- unique(unlist(lapply(x, names)))
  x <- lapply(x, function(d) {
    d[setdiff(cols, names(d))] <- NA_real_
    return(d[cols])
  })
  out <- do.call(rbind, x)
  rownames(out) <- NULL
  return(out)
}
