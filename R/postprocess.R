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
#' covariates as `newdata`. They also take `fit$data`. That has rows with a
#' count `n` of 0, such as those for the days of the root curve, which hold no
#' individuals and are left out.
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
#' @examples
#' \dontrun{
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
#' }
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
#'   occur. Rows of `fit$data` that hold no individuals are left out (see
#'   the section on new data).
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
#' @examples
#' \dontrun{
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
#' }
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

#' Draws of a distributional parameter for several rows
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @param rows Rows of `prep`.
#' @return A numeric vector with draws varying fastest, then rows.
#' @keywords internal
.edt_dpar_long <- function(prep, dpar, rows) {
  return(as.numeric(.edt_dpar_rows(prep, dpar)[, rows, drop = FALSE]))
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

#' Covariates of a fit derived from the pathway
#'
#' A fit whose parameters use covariates derived from the pathway has a row
#' for each pathway of each individual (see [.edt_pathway_rows()]), and
#' each row holds the covariates of its own pathway. So these covariates
#' are those the parameters other than the pathway probabilities use that
#' are constant within each pathway and differ between pathways, as
#' [.edt_pathway_covariates()] finds them in the data. The fitted data
#' hold only the model's columns, so they are read from these.
#' @param object A fit of an `epidist_tree_model`.
#' @return As [.edt_pathway_covariates()].
#' @keywords internal
.edt_fit_pathway_covariates <- function(object) {
  return(.edt_data_pathway_covariates(
    object$data, object$formula, .edt_info(object)$structure$pathways
  ))
}

#' Covariates derived from the pathway in data with a pathway column
#'
#' As [.edt_fit_pathway_covariates()], from the data and formula, for data
#' such as a fit's that hold `edt_pathway` but not the individual of each
#' row.
#' @param data Data with an `edt_pathway` column.
#' @param formula The model formula.
#' @param pathways The pathway names.
#' @return As [.edt_pathway_covariates()].
#' @keywords internal
.edt_data_pathway_covariates <- function(data, formula, pathways) {
  fd <- as.data.frame(data)
  none <- character(0)
  attr(none, "values") <- list()
  if (is.null(formula) || is.null(fd[["edt_pathway"]])) {
    return(none)
  }
  # Each row of a fit holds the covariates of its own pathway.
  return(.edt_used_pathway_covariates(
    fd, formula, pathways,
    known = rep(TRUE, nrow(fd))
  ))
}

#' Data with the pathway covariates of a fit
#'
#' Rows with several possible pathways take their first possible
#' pathway's value of each covariate derived from the pathway. With
#' `copies`, each individual then has a row for each pathway, as in the
#' fit (see [.edt_pathway_rows()]).
#' @param object A fit of an `epidist_tree_model`.
#' @param data An `epidist_tree_model`.
#' @param copies Whether to add a row for each pathway.
#' @return `data` with these covariates.
#' @keywords internal
.edt_pathway_data <- function(object, data, copies = TRUE) {
  derived <- .edt_fit_pathway_covariates(object)
  if (length(derived) == 0 || is.null(data$edt_paths)) {
    return(data)
  }
  data <- .edt_first_pathway_values(data, derived)
  if (!copies) {
    return(data)
  }
  n_g <- length(.edt_info(object)$structure$pathways)
  attrs <- .edt_extra_attrs(data)
  out <- .edt_pathway_rows(as.data.frame(data), derived, n_g)
  rownames(out) <- NULL
  out <- .edt_set_attrs(out, attrs)
  class(out) <- class(data)
  return(out)
}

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
#' @examples
#' \dontrun{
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
#' }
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
#' @examples
#' \dontrun{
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
#' }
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

#' Posterior draws of the true dates of each individual
#'
#' For each posterior draw, samples each individual's true event dates and
#' whether each recorded date is wrong, given the delays, error and
#' missingness probabilities of that draw. The draws are in the long format
#' of `tidybayes`, so summarise them afterwards, for example with
#' [epidisttree_summarise_dates()].
#'
#' @inheritSection epidisttree_delay_parameter_draws New data
#' @inheritParams epidisttree_prob_draws
#' @param ndraws Number of posterior draws. `NULL`, the default, uses all of
#'   them, as in `epidist`. The time taken and the size of the output grow
#'   with the number of draws times the number of individuals, so give a
#'   smaller number for a large line list. With a subset, `.chain` and
#'   `.iteration` are `NA`, as in `tidybayes`.
#' @param newdata The individuals, an `epidist_tree_model` from
#'   [as_epidist_tree_model()] with one row per individual. `NULL`,
#'   the default, uses the data the model was fitted to. These are
#'   aggregated to unique patterns of recorded dates, so each row is
#'   expanded to one individual per count, numbered in order. `fit$data` is
#'   not accepted, as it does not hold the calendar dates.
#' @return A `tibble` with one row per individual, event in their pathway
#'   and draw. Columns are the strata columns (the variables in the model's
#'   formulas, less any derived from the pathway, which follow the sampled
#'   `pathway`), `.row` (the individual's row), `.chain`,
#'   `.iteration`, `.draw`, `id` (the `id` column given to
#'   [as_epidist_tree_model()], or the row), `pathway`, `event`,
#'   the `recorded` date, the sampled true `date`
#'   and `error`, whether the recorded date is wrong in that draw (`NA` if
#'   it is unrecorded). A variable with the name of another column is left
#'   out, with a message. A true date after the observation time means the
#'   event has not happened yet.
#' @family postprocess
#' @examples
#' \dontrun{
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
#' head(epidisttree_date_draws(fit, data, ndraws = 20))
#' }
#' @export
epidisttree_date_draws <- function(object, newdata = NULL, ndraws = NULL,
                                   ...) {
  rows <- .edt_pathway_data(object, .edt_individual_rows(object, newdata))
  pp <- .edt_prepare(object, rows, ndraws, ...)
  return(tibble::as_tibble(.edt_date_rows(pp$prep, rows, function(s) {
    return(.edt_row_draws(s, pp$index))
  }, strata = .edt_individual_strata(object, rows))))
}

#' Sample the true dates of every row and apply a function to each
#' @param prep A `brmsprep` object for the rows of `data`.
#' @param data An `epidist_tree_model`.
#' @param fun A function of one row's samples, a list with `row`, `id`,
#'   `pathway` (the pathway of each draw), `events`, `recorded` (dates),
#'   `tobs` (the row's observation time as days since 1970-01-01), `tcens`
#'   (the last day the row's events could be recorded, on the same scale,
#'   which is `tobs` without a last contact date), `true` (a
#'   draws by events matrix of true dates as days since 1970-01-01, `NA` for
#'   an event the draw's pathway does not have) and `error` (a draws by
#'   events logical matrix, `NA` for unrecorded events), `pars` (the
#'   parameters of each possible pathway), `pick` (each draw's position in
#'   the possible pathways), `ev` (the indices of the events) and `n_events`
#'   (the number of events in the structure). It returns a data frame.
#'   A row with more than one possible pathway samples a pathway for
#'   each draw from its posterior, and its events are those of every
#'   possible pathway.
#' @param strata `NULL` or the strata columns of `data`, put first.
#' @return The row-bound output of `fun`.
#' @keywords internal
.edt_date_rows <- function(prep, data, fun, strata = NULL) {
  # Rows of an individual under another pathway are read with its own row.
  own <- which(data$n > 0)
  out <- vector("list", length(own))
  for (j in seq_along(own)) {
    i <- own[j]
    rw <- .edt_prep_row(i, prep)
    st <- rw$st
    paths <- .edt_node_pathways(rw, prep, sides = 0L)
    set <- paths$set
    ups <- .edt_pathway_ups(paths)
    smps <- Map(.edt_sample, paths$rows[set], ups)
    pick <- .edt_pick_pathway(set, ups, paths$lpp)
    true <- .edt_picked(lapply(smps, `[[`, "true"), pick)
    error <- .edt_picked(lapply(smps, `[[`, "error"), pick)
    anchor <- as.integer(data$.anchor[i])
    ev <- which(colSums(st$active[set, , drop = FALSE]) > 0)
    id_row <- data$edt_unit[i]
    out[[j]] <- fun(list(
      row = id_row,
      id = if (".id" %in% names(data)) data$.id[i] else id_row,
      pathway = st$pathways[set[pick]],
      events = st$events[ev],
      recorded = as.Date(anchor + rw$dates[ev]),
      tobs = as.numeric(data$.obs_date[i]),
      tcens = if (.edt_is_inf(rw$tcens)) {
        Inf
      } else {
        anchor + rw$tcens
      },
      true = anchor + true[, ev, drop = FALSE],
      error = error[, ev, drop = FALSE],
      pars = lapply(paths$rows[set], `[[`, "pars"), pick = pick, ev = ev,
      n_events = length(st$events)
    ))
  }
  at <- rep(own, vapply(out, nrow, integer(1)))
  return(.edt_add_strata(do.call(rbind, out), strata, at))
}

#' Posterior probability of each pathway of a row
#'
#' Proportional to the pathway's probability times the row's unnormalised
#' likelihood under it.
#' @param set The row's possible pathways.
#' @param ups The output of [.edt_messages()] for each pathway in `set`.
#' @param lpp A draw by pathway matrix of log pathway probabilities, or
#'   `NULL` with one pathway.
#' @return A matrix with a row for each draw and a column for each pathway in
#'   `set`.
#' @keywords internal
.edt_pathway_weights <- function(set, ups, lpp) {
  n_s <- length(ups[[1]]$ltotal)
  if (length(set) == 1L) {
    return(matrix(1, n_s, 1))
  }
  lw <- vapply(seq_along(set), function(j) {
    return(lpp[, set[j]] + ups[[j]]$ltotal)
  }, numeric(n_s))
  return(exp(.edt_row_log_softmax(matrix(lw, nrow = n_s))))
}

#' Pathway of each draw of a row
#'
#' Samples each draw's pathway from its posterior given the row's dates.
#' @inheritParams .edt_pathway_weights
#' @return The position in `set` of each draw's pathway.
#' @keywords internal
.edt_pick_pathway <- function(set, ups, lpp) {
  w <- .edt_pathway_weights(set, ups, lpp)
  if (length(set) == 1L) {
    return(rep(1L, nrow(w)))
  }
  return(apply(w, 1, function(p) {
    return(sample.int(length(p), 1, prob = p))
  }))
}

#' Take each row of a matrix from the pathway it picked
#' @param x A list with a matrix for each possible pathway, all of one size.
#' @param pick The index in `x` for each row, from [.edt_pick_pathway()].
#' @return A matrix of that size.
#' @keywords internal
.edt_picked <- function(x, pick) {
  out <- x[[1]]
  for (h in seq_along(x)[-1]) {
    at <- pick == h
    out[at, ] <- x[[h]][at, ]
  }
  return(out)
}

#' Long draws of one row's true dates
#' @param s One row's samples, as passed to `fun` by [.edt_date_rows()].
#' @param index The `index` of [.edt_prepare()] for the draws.
#' @return A data frame as returned by [epidisttree_date_draws()].
#' @keywords internal
.edt_row_draws <- function(s, index) {
  n_s <- nrow(s$true)
  n_ev <- length(s$events)
  out <- data.frame(
    .row = s$row,
    index[rep(seq_len(n_s), n_ev), , drop = FALSE],
    id = s$id, pathway = rep(s$pathway, n_ev),
    event = rep(s$events, each = n_s),
    recorded = rep(s$recorded, each = n_s),
    date = as.Date(as.vector(s$true)),
    error = as.vector(s$error),
    stringsAsFactors = FALSE
  )
  # A draw has only the events of its pathway.
  if (length(unique(s$pathway)) > 1L) {
    out <- out[!is.na(out$date), , drop = FALSE]
  }
  return(out)
}

#' Summarise draws of the true dates
#'
#' Gives one row per person and event from the draws of
#' [epidisttree_date_draws()]. Filter the draws first to summarise some
#' people. Keep every event of a person whose pathway is unknown, as
#' `p_happened` is a share of the draws given.
#'
#' The true date of a recorded event is summarised over every draw. That of
#' an unrecorded event is summarised over the draws in which it has happened
#' by `obs_date`, so read it as the date given that it has happened. An
#' event that has happened in no draw has missing dates.
#' @param draws Output of [epidisttree_date_draws()].
#' @param obs_date The date the line list was extracted, or the name of a
#'   column of `draws` with a date for each person. `NULL`, the default, and
#'   `Inf` set no date, so an event in the future counts as happened.
#' @param probs Probabilities of the quantiles to return.
#' @param thresholds Three increasing values of `p_error`, at or above which
#'   a recorded date is labelled a possible, a likely and a highly likely
#'   error in `status`. The defaults are a 5%, a 50% and a 95% chance that
#'   the date is wrong, as in `chronofix`. They only set the label, and
#'   change neither the fit nor the draws.
#' @return A `tibble` with one row per person and event, with columns
#'   - any other columns of `draws` that have one value for each person and
#'     event, such as covariates, less any named as a column below;
#'   - `.row`, `id`, `pathway`, `event` and `recorded`, as in the draws.
#'     `pathway` is `NA` for a person whose pathway differs between draws;
#'   - `p_error`, the probability that the recorded date is wrong, `NA` for
#'     an unrecorded event;
#'   - `p_happened`, the probability that the event has happened by
#'     `obs_date`, or that it happens at all when there is no `obs_date`;
#'   - `median` and `mean`, of the true date. The mean is a `Date` that can
#'     hold a fraction of a day, which `as.numeric()` shows and printing does
#'     not;
#'   - a column for each of `probs`, named as `posterior` names them, such as
#'     `q2.5`. The median and quantiles are always dates in the draws;
#'   - `status`, a label that depends only on `p_error` and `p_happened`.
#'     For a recorded date it is `"Correct"`, when `p_error` is below every
#'     threshold, `"Possible error"`, `"Likely error"` or
#'     `"Highly likely error"`. For an unrecorded event it is
#'     `"Not yet happened"` when `p_happened` is below 0.5, and
#'     `"Imputed missing"` otherwise.
#' @family postprocess
#' @examples
#' draws <- data.frame(
#'   .row = 1, .draw = 1:4, id = "a", pathway = "all", event = "onset",
#'   recorded = as.Date("2025-01-20"),
#'   date = as.Date("2025-01-01") + c(1, 2, 2, 19),
#'   error = c(TRUE, TRUE, TRUE, FALSE)
#' )
#' epidisttree_summarise_dates(draws)
#' # Call a date a likely error only from an 80% chance that it is wrong.
#' epidisttree_summarise_dates(draws, thresholds = c(0.05, 0.8, 0.95))
#' @export
epidisttree_summarise_dates <- function(draws, obs_date = NULL,
                                        probs = c(0.025, 0.975),
                                        thresholds = c(0.05, 0.5, 0.95)) {
  .edt_assert_date_draws(draws)
  assert_numeric(probs, lower = 0, upper = 1, any.missing = FALSE)
  assert_numeric(
    thresholds,
    lower = 0, upper = 1, len = 3, any.missing = FALSE, sorted = TRUE
  )
  draws <- as.data.frame(draws)
  day <- as.numeric(draws$date)
  # A missing date is an event that does not happen in that draw.
  happened <- !is.na(day) & day <= .edt_summary_obs(draws, obs_date)
  used <- !is.na(day) & (happened | !is.na(draws$recorded))
  n_draw <- length(unique(draws$.draw))
  key <- paste(draws$.row, draws$event)
  key <- factor(key, levels = unique(key))
  groups <- unname(split(seq_along(key), key))
  over <- function(fun) {
    return(vapply(groups, fun, numeric(1)))
  }
  dates <- function(fun) {
    return(as.Date(over(function(i) {
      x <- day[i[used[i]]]
      return(if (length(x) > 0) fun(x) else NA_real_)
    })))
  }
  quantile_date <- function(prob) {
    return(dates(function(x) {
      return(stats::quantile(x, prob, type = 1, names = FALSE))
    }))
  }

  out <- draws[!duplicated(key), , drop = FALSE]
  first <- which(!duplicated(key))[as.integer(key)]
  ids <- c(".row", "id", "pathway", "event", "recorded")
  other <- setdiff(
    names(draws), c(ids, ".chain", ".iteration", ".draw", "date", "error")
  )
  constant <- vapply(draws[other], function(x) {
    return(identical(x, x[first]))
  }, logical(1))
  covariates <- out[other[constant]]
  out <- out[ids]
  paths <- unique(draws[c(".row", "pathway")])
  out$pathway[out$.row %in% paths$.row[duplicated(paths$.row)]] <- NA
  out$p_error <- over(function(i) {
    return(if (all(is.na(draws$error[i]))) {
      NA_real_
    } else {
      mean(draws$error[i], na.rm = TRUE)
    })
  })
  out$p_happened <- over(function(i) sum(happened[i])) / n_draw
  out$median <- quantile_date(0.5)
  out$mean <- dates(mean)
  out[paste0("q", 100 * probs)] <- lapply(probs, quantile_date)
  out$status <- .edt_status(out, thresholds)
  out <- .edt_add_strata(out, covariates, seq_len(nrow(out)))
  return(tibble::as_tibble(out))
}

#' Check that a data frame has the columns of draws of the true dates
#' @param draws A data frame.
#' @return `NULL`, invisibly. It aborts when a column is missing.
#' @keywords internal
.edt_assert_date_draws <- function(draws) {
  assert_data_frame(draws)
  assert_names(
    names(draws),
    must.include = c(
      ".row", ".draw", "id", "pathway", "event", "recorded", "date", "error"
    )
  )
  return(invisible(NULL))
}

#' Observation date of each row of draws of the true dates
#' @inheritParams epidisttree_summarise_dates
#' @return Days since 1970-01-01, `Inf` for none, with one value or one for
#'   each row of `draws`.
#' @keywords internal
.edt_summary_obs <- function(draws, obs_date) {
  return(.edt_obs_days(obs_date %||% Inf, draws))
}

#' Status of each date, following `chronofix_linelist()`
#' @param x Output of [epidisttree_summarise_dates()], without `status`.
#' @param thresholds As in [epidisttree_summarise_dates()].
#' @return A character vector.
#' @keywords internal
.edt_status <- function(x, thresholds) {
  status <- rep("Correct", nrow(x))
  unrecorded <- is.na(x$recorded)
  status[unrecorded] <- "Imputed missing"
  status[unrecorded & x$p_happened < 0.5] <- "Not yet happened"
  pe <- x$p_error
  status[!unrecorded & pe >= thresholds[1]] <- "Possible error"
  status[!unrecorded & pe >= thresholds[2]] <- "Likely error"
  status[!unrecorded & pe >= thresholds[3]] <- "Highly likely error"
  return(status)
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

#' The `epidist_tree_model` behind a fit
#' @param object A fit.
#' @return The fitted data with its attributes.
#' @keywords internal
.edt_fit_data <- function(object) {
  return(.edt_set_attrs(object$data, .edt_info(object)))
}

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
#'   day of the root window is returned. Rows of `fit$data` that hold no
#'   individuals are left out.
#' @param vars Variables to stratify by, passed to
#'   [epidist::epidist_strata()]. Only used when `newdata` is `NULL`.
#'   Defaults to the variables in the `lroot` formula.
#' @return A `tibble` with the strata columns of `newdata` (the variables in
#'   the `lroot` formula and any others in `vars`), then `.row` (the row of
#'   `newdata`), `.chain`, `.iteration` and `.draw`, then `date` and `prior`,
#'   the probability of the root falling on that date. Each draw's `prior`
#'   sums to one over the root window for each row of `newdata`.
#' @family postprocess
#' @examples
#' \dontrun{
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
#' }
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
    return(.edt_drop_window_rows(newdata))
  }
  rows <- .edt_drop_window_rows(.edt_fit_data(object))
  attrs <- .edt_extra_attrs(rows)
  out <- as.data.frame(rows)
  if (!".anchor" %in% names(out)) out$.anchor <- .edt_row_anchor(rows)
  if (!".obs_date" %in% names(out)) {
    out$.obs_date <- as.Date(ifelse(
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

#' Drop the rows that hold the days of the root window
#'
#' A fit with a smooth root curve has one row per day of the root window,
#' with no individuals (see [.edt_window_rows()]). They are dropped when such
#' data, for example `fit$data`, are passed to the functions that return
#' draws.
#' @param data An `epidist_tree_model`.
#' @return `data` without rows whose weight `n` is zero.
#' @keywords internal
.edt_drop_window_rows <- function(data) {
  # `$` would match the start of a name, and new data may have no count.
  keep <- data[["n"]] != 0
  if (all(keep)) {
    return(data)
  }
  out <- data[keep, , drop = FALSE]
  rownames(out) <- NULL
  return(.edt_set_attrs(out, .edt_extra_attrs(data)))
}

#' Warn when a fit's error kernel may be cut by its reach
#'
#' The reach is set before fitting from the prior on each kernel's scale
#' (see [.edt_error_reach()]). If the posterior puts the scale higher, the
#' kernel the fit used was cut short of where it would fall below 1% of
#' its peak.
#' @param prep A `brmsprep` of an `epidisttree` fit.
#' @return A `tibble`, invisibly, with one row per kernel and columns
#'   `parameter`, `reach`, `needed` and `flagged`, as in
#'   [epidisttree_check_fit()]. It warns when the 99th percentile of a
#'   kernel's posterior scale needs a longer reach than the fit used.
#' @keywords internal
.edt_check_reach <- function(prep) {
  info <- .edt_family_info(prep)
  reach <- prep$data$edt_error_reach %||% info$error_reach
  kinds <- info$error %||% "uniform"
  size <- .edt_kernel_sizes(kinds)
  size <- size[size %in% info$spec$dpars]
  out <- tibble::tibble(
    parameter = unname(size), reach = rep(as.integer(reach), length(size)),
    needed = NA_integer_, flagged = NA
  )
  for (k in seq_along(size)) {
    kind <- names(size)[k]
    s <- stats::quantile(
      as.numeric(brms::get_dpar(prep, size[[kind]])), 0.99,
      names = FALSE
    )
    needed <- as.integer(ceiling(s * .edt_error_kernels()[[kind]]$reach))
    out$needed[k] <- needed
    out$flagged[k] <- needed > reach
    if (out$flagged[k]) {
      cli_warn(c(
        "The posterior of {.code {size[[kind]]}} needs an error kernel
        reaching {needed} days, but the fit used {reach}.",
        i = "Wrong dates further from their true date than {reach} days
        were read as uniform. Refit with a wider prior on
        {.code {size[[kind]]}}."
      ), class = "epidisttree_error_reach")
    }
  }
  return(invisible(out))
}

#' Warn when a fitted delay has mass beyond its maximum delay
#'
#' A delay is cut at its `max_delay`, and a recorded delay longer than that
#' is read as a wrong date. If the fitted delay puts more than 0.1% of its
#' mass beyond the maximum, the cut matters. The mass is that of the delay
#' at the posterior median of its parameters, and the largest over the rows
#' of the data.
#' @param prep A `brmsprep` of an `epidisttree` fit.
#' @param tail The share of a delay's mass beyond its maximum above which
#'   to warn.
#' @return A `tibble`, invisibly, with one row per delay and columns `delay`,
#'   `max_delay`, `beyond`, `.row` and `flagged`, as in
#'   [epidisttree_check_fit()]. It warns for each delay with more mass beyond
#'   its maximum than `tail`.
#' @keywords internal
.edt_check_delay_tail <- function(prep, tail = 0.001) {
  info <- .edt_family_info(prep)
  out <- lapply(seq_len(nrow(info$delays)), function(k) {
    fam <- info$delays$family[[k]]
    delay_dist <- epidist::epidist_family_dist(fam)
    pars <- lapply(info$spec$delay[[k]], function(dpar) {
      draws <- as.matrix(brms::get_dpar(prep, dpar))
      return(apply(draws, 2, stats::median))
    })
    mx <- unname(info$max_delay[[k]])
    mass <- 1 - do.call(delay_dist$p, c(
      list(mx), delay_dist$args(stats::setNames(pars, delay_dist$dpars))
    ))
    # Empty when no row has a delay that can be evaluated.
    at_row <- which.max(mass)
    beyond <- if (length(at_row) > 0) mass[[at_row]] else NA_real_
    flagged <- !is.na(beyond) && beyond > tail
    if (flagged) {
      cli_warn(c(
        "The fitted {.val {info$delays$name[[k]]}} delay has
        {round(100 * beyond, 1)}% of its mass beyond its
        {.arg max_delay} of {mx} days, at most in row {at_row} of the data.",
        i = "Recorded delays that long were read as wrong dates. Refit
        with a higher {.arg max_delay} or {.arg obs_time_threshold}."
      ), class = "epidisttree_delay_tail")
    }
    return(tibble::tibble(
      delay = info$delays$name[[k]], max_delay = mx, beyond = beyond,
      .row = if (length(at_row) > 0) unname(at_row) else NA_integer_,
      flagged = flagged
    ))
  })
  return(invisible(do.call(rbind, out)))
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
