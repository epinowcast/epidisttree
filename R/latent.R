#' Prepare a line list for the latent time model
#'
#' Every event of every individual has a time as a parameter, whether its
#' date is recorded or not, and the likelihood has no sum over days, nodes or
#' the root window.
#' A recorded date puts the time in its day, `date + u` with `u` in the
#' unit interval.
#' A date known to a range of days puts it in the range.
#' An unrecorded event has a time after its parent, within the longest delay.
#' It either happened before the observation date and was missed, or has not
#' happened yet, and each case has its own time bounded to its range.
#' A recorded date that may be wrong has a second time over the whole range
#' that its parent and the observation date allow.
#' The right or wrong state of each date, and the missed or not yet happened
#' state of each unrecorded event, is a discrete indicator.
#' Stan cannot sample discrete parameters, so it is the only quantity that is
#' summed out, as the log of a sum over its two cases.
#' The model is that of [as_epidist_tree_model()], with the times of every
#' event sampled in place of summed out.
#' Each individual is conditioned on being in the line list, as in
#' [as_epidist_tree_model()].
#' The probability of that is computed here at `quad_nodes` nodes within each
#' day, and in that model from the daily delay pmfs, whatever its
#' `quad_nodes`.
#' Each delay's probability of ending on each day after a node is exact, so
#' the nodes only place an event within its day.
#' Without an observation date every event has happened, and both use the
#' probabilities of a missing date only.
#' The root time has the density of the root prior.
#'
#' Each time is sampled as the logit of its position in its range, divided by
#' the square root of the number of individuals.
#' More individuals narrow the posterior of the delay parameters but not of
#' the times, so this puts both on a similar scale and shortens warm-up.
#' It does not change the model.
#' Reading the time of a single event, from `edt_zu` or `edt_zw`, can need
#' longer chains than the delay parameters do.
#'
#' The times start in the middle of their ranges, also when an `init` given
#' as a list or a function leaves them out.
#' With `init = "random"` or a number, random starts for the times get more
#' extreme with more individuals and can stop the fit, so use the default
#' starts or a small number such as `0.1`.
#'
#' The model takes the arguments of [as_epidist_tree_model()].
#'
#' [brms::log_lik()] and [loo::loo()] of a fit use the 5-node marginal
#' likelihood of the rows, whatever `quad_nodes` is.
#' That includes its probability of being in the line list from the daily
#' delay pmfs.
#' The draws of dates use 5 nodes too.
#' `posterior_predict()` and `posterior_epred()` are not supported.
#'
#' `max_delay` cuts the time between two events here, and the number of days
#' between their dates in [as_epidist_tree_model()].
#' Two dates `max_delay` days apart can therefore both be right here, so the
#' message about recorded delays counts only those longer than `max_delay`.
#'
#' @inheritParams as_epidist_tree_model
#' @param primary The root prior, `"curve"` (the default), `"uniform"` or
#'   `"expgrowth"`, as in [as_epidist_tree_model()].
#' @param quad_nodes Gauss-Legendre nodes a day for the probability of being
#'   in the line list, 2 or more.
#' @param ... Arguments passed to the method for `data`. The method for a data
#'   frame passes them to [as_epidist_tree_model()].
#' @return An `epidist_tree_latent_model`, which is an
#'   `epidist_tree_model`.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' as_epidist_tree_latent_model(ll, delays, max_delay = 10)
as_epidist_tree_latent_model <- function(data, ...) {
  UseMethod("as_epidist_tree_latent_model")
}

#' @rdname as_epidist_tree_latent_model
#' @export
as_epidist_tree_latent_model.default <- function(data, ...) {
  return(as_epidist_tree_model(data, ...))
}

#' @rdname as_epidist_tree_latent_model
#' @export
as_epidist_tree_latent_model.data.frame <- function(
  data, delays, primary = c("curve", "uniform", "expgrowth"),
  quad_nodes = 5L, ...
) {
  primary <- match.arg(primary)
  # The delays over their maximum are counted below, by the limit of this
  # model.
  out <- withCallingHandlers(
    as_epidist_tree_model(
      data, delays,
      primary = primary, quad_nodes = quad_nodes, ...
    ),
    epidisttree_over_max_delay = function(m) invokeRestart("muffleMessage")
  )
  if (.edt_quad_of(out) < 2L) {
    cli_abort("The latent time model needs {.arg quad_nodes} of 2 or more.")
  }
  .edt_inform_over_max(out, allowed = 1L)
  return(new_epidist_tree_latent_model(out))
}

#' Class constructor for `epidist_tree_latent_model` objects
#'
#' Sets the class only, as [new_epidist_tree_model()] does. Use
#' [as_epidist_tree_latent_model()] to prepare a line list.
#' @param data A data frame with the columns and attributes made by
#'   [as_epidist_tree_latent_model()].
#' @return `data` with class `epidist_tree_latent_model`.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' data <- as_epidist_tree_latent_model(ll, delays, max_delay = 10)
#' # Restore the class after an operation that drops it
#' new_epidist_tree_latent_model(as.data.frame(data))
new_epidist_tree_latent_model <- function(data) {
  data <- new_epidist_tree_model(data)
  model <- "epidist_tree_latent_model"
  class(data) <- c(model, setdiff(class(data), model))
  return(data)
}

#' Check if an object is an `epidist_tree_latent_model`
#' @inheritParams is_epidist_tree_model
#' @return A logical.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' is_epidist_tree_latent_model(
#'   as_epidist_tree_latent_model(ll, delays, max_delay = 10)
#' )
#' is_epidist_tree_latent_model(
#'   as_epidist_tree_model(ll, delays, max_delay = 10)
#' )
is_epidist_tree_latent_model <- function(data) {
  return(inherits(data, "epidist_tree_latent_model"))
}

#' @rdname epidist_transform_data_model.epidist_tree_model
#' @method epidist_transform_data_model epidist_tree_latent_model
#' @export
epidist_transform_data_model.epidist_tree_latent_model <- function(
  data, family, formula, ...
) {
  parts <- .edt_model_covariates(data, family, formula)
  data <- parts$data
  derived <- parts$derived
  if (length(derived) > 0) {
    cli_abort(c(
      "The latent time model does not take parameters that use
      {.var {derived}}, which follows the pathway.",
      i = "Each individual would need a row for each possible pathway."
    ))
  }
  # Each row keeps its own times within the day, so rows are not combined.
  # Those that share covariates share every parameter, so they are put
  # together and the likelihood builds what depends on the parameters once.
  # The day of the root window is on rows of its own.
  rows <- as.data.frame(data)
  key <- .edt_key(setdiff(parts$covs, "root_day"), rows)
  ord <- order(match(key, unique(key)))
  people <- .edt_people(data, data)
  people$row <- order(ord)[people$row]
  rows <- rows[ord, , drop = FALSE]
  rownames(rows) <- NULL
  rows <- .edt_set_attrs(rows, .edt_extra_attrs(data))
  class(rows) <- class(data)
  data <- rows
  data$edt_stratum <- 1L
  data$edt_curve <- 1L
  attr(data, "edt_people") <- people
  if (!.edt_smooth_curve(data)) {
    return(data)
  }
  # A smooth root curve is computed on rows that hold the days of the
  # window, which carry no individuals and come last.
  data$edt_curve <- .edt_curve_groups(data, .edt_curve_vars(formula, data))
  out <- .edt_add_window_rows(data, attr(data, "edt_W"))
  out <- .edt_set_attrs(out, .edt_extra_attrs(data))
  class(out) <- class(data)
  return(out)
}

#' @rdname epidist_family_model.epidist_tree_model
#' @method epidist_family_model epidist_tree_latent_model
#' @export
epidist_family_model.epidist_tree_latent_model <- function(
  data, family, ...
) {
  fam <- NextMethod()
  # The dates are those before the stratum, which the latent model lacks.
  vint_cols <- .edt_vint_cols(attr(data, "structure"))
  used <- c(
    seq_len(match("edt_stratum", vint_cols) - 1L),
    match("edt_curve", vint_cols)
  )
  fam$vars <- c(
    paste0("vint", used, "[start:end]"),
    "vreal1[start:end]", "edt_paths[start:end]", "edt_tree", "edt_Dk",
    "start", "edt_error_reach", "edt_entry", "edt_uppers",
    "primary_params",
    "edt_u_all[start:end]", "edt_w_all[start:end]",
    if (identical(attr(data, "primary"), "curve")) "edt_lq"
  )
  fam$epidisttree$r_nodes <- .edt_latent_nodes
  # The functions that simulate read the data layout of the model with the
  # times summed out, so a latent fit stops rather than returns wrong numbers.
  fam$posterior_predict <- .edt_latent_unsupported("posterior_predict")
  fam$posterior_epred <- .edt_latent_unsupported("posterior_epred")
  return(fam)
}

#' @rdname epidist_fit_args.epidist_tree_model
#' @method epidist_fit_args epidist_tree_latent_model
#' @export
epidist_fit_args.epidist_tree_latent_model <- function(
  data, args, family, formula, ...
) {
  if (!is.null(args$threads)) {
    cli_abort(c(
      "The latent time model does not fit with threading.",
      i = "Remove {.arg threads}."
    ))
  }
  chains <- .edt_init_chains(data, args)
  # The starting times below need a row for each row of the new data.
  refit <- .edt_refit(data, args, family, formula)
  data <- refit$data
  args <- refit$args
  formula <- refit$formula
  # The latent times make a dense metric slow to estimate and to use.
  if (
    is.null(.edt_user_metric(args)) && .edt_algorithm(args) == "sampling"
  ) {
    args <- .edt_with_metric(args, "diag_e")
  }
  args <- NextMethod()
  if (is.null(data[["edt_pathway"]]) || !.edt_takes_starts(args)) {
    return(args)
  }
  # The data of a fit have no attributes.
  info <- .edt_family_info(family)
  data <- .edt_set_attrs(
    data, info[intersect(.edt_attrs(), names(info))],
    overwrite = FALSE
  )
  # Any position gives a time in the range that the other events leave. A
  # logit of 0 is the middle.
  # Everyone has times, also those that kfold() leaves out with a count of 0.
  middle <- matrix(
    0, sum(data$edt_unit > 0), length(attr(data, "structure")$events)
  )
  times <- list(edt_zu = middle, edt_zw = middle)
  add_times <- function(given) {
    return(c(given, times[setdiff(names(times), names(given))]))
  }
  init <- args$init
  if (is.null(init)) {
    args$init <- .edt_chain_init(chains, function(chain, n) times)
  } else if (is.function(init)) {
    args$init <- function(chain_id = 1L) {
      given <- if (length(formals(init)) > 0) init(chain_id) else init()
      return(add_times(given))
    }
  } else if (is.list(init) && all(vapply(init, is.list, logical(1)))) {
    args$init <- lapply(init, add_times)
  }
  return(args)
}

#' Nodes a day of the R functions of a latent fit
#'
#' The model samples the times within the day, so its `quad_nodes` is only for
#' the probability of being in the line list. In R the times are summed out,
#' in `log_lik` and in the draws of dates, on these nodes.
#' @keywords internal
.edt_latent_nodes <- 5L

#' A function that stops for a latent time model
#' @param what The name of the unsupported function.
#' @return A function with any arguments that stops with an error.
#' @keywords internal
.edt_latent_unsupported <- function(what) {
  return(function(...) {
    return(cli_abort(
      "{.fn {what}} is not supported for latent time model fits."
    ))
  })
}

#' @rdname epidist_stancode.epidist_tree_model
#' @method epidist_stancode epidist_tree_latent_model
#' @export
epidist_stancode.epidist_tree_latent_model <- function(
  data,
  family = epidist::epidist_family(data),
  formula = epidist::epidist_formula(data, family, mu ~ 1),
  ...
) {
  .edt_check_prior_links(attr(data, "delays"), list(...)$prior)
  data <- .edt_set_reach(data, formula, list(...)$prior)
  .edt_inform_flat_prior(data, formula, list(...))
  .edt_inform_named_values(data, list(...))
  .edt_inform_whole_prior(list(...)$prior)
  st <- attr(data, "structure")
  scalars <- list(
    edt_G = nrow(st$active), edt_E = ncol(st$active),
    edt_K = nrow(attr(data, "delays")),
    edt_error_reach = .edt_error_reach_of(data),
    edt_entry = .edt_entry_index(attr(data, "entry"), st),
    # Rows that hold the days of a root curve's window have no times.
    edt_Nu = sum(data$n > 0)
  )
  arrays <- list(
    edt_paths = list(as.array(data$edt_paths), "N"),
    edt_tree = list(.edt_pack_tree(st), "edt_G, 4, edt_E"),
    edt_Dk = list(as.array(unname(attr(data, "max_delay"))), "edt_K"),
    edt_uppers = list(.edt_model_dates(data, "edt_u"), "N, edt_E")
  )
  sv <- .edt_data_stanvars(data, scalars, arrays)
  if (identical(attr(data, "primary"), "curve")) {
    sv <- sv + .edt_stan_lq(data, formula, family, list(...)$data2)
  }
  return(Reduce(`+`, list(
    sv, .edt_primary_params_stanvar(),
    # The logit of the time within the day of each event. The time has a flat
    # prior, as the likelihood is the density of the times, so its logit has
    # a logistic prior.
    # The posterior standard deviations of the delay parameters fall with the
    # square root of the number of individuals, and those of the times do
    # not. The multiplier makes the two alike, so the sampler's first metric,
    # which is the same for every parameter, suits both.
    brms::stanvar(
      block = "parameters",
      scode = "matrix<multiplier=sqrt(edt_Nu)>[edt_Nu, edt_E] edt_zu;",
      pll_args = "matrix edt_zu"
    ),
    # The logit of the time of each event on its second branch, a wrong date
    # or an event not yet happened, in its range.
    brms::stanvar(
      block = "parameters",
      scode = "matrix<multiplier=sqrt(edt_Nu)>[edt_Nu, edt_E] edt_zw;",
      pll_args = "matrix edt_zw"
    ),
    brms::stanvar(
      block = "model", position = "start",
      scode = paste0(
        "int start = 1;\n  int end = N;\n",
        "  matrix[N, edt_E] edt_u_all = append_row(\n",
        "    inv_logit(edt_zu), rep_matrix(0.5, N - edt_Nu, edt_E)\n  );\n",
        "  matrix[N, edt_E] edt_w_all = append_row(\n",
        "    inv_logit(edt_zw), rep_matrix(0.5, N - edt_Nu, edt_E)\n  );\n",
        "  target += logistic_lpdf(to_vector(edt_zu) | 0, 1);\n",
        "  target += logistic_lpdf(to_vector(edt_zw) | 0, 1);"
      )
    )
  )))
}
