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
#' It is a constant of the stratum and pathway that does not depend on any
#' individual's times, so it normalises the density and does not sum over the
#' events of a row.
#' The root time has the density of the root prior.
#'
#' The model takes the arguments of [as_epidist_tree_model()].
#'
#' [brms::log_lik()] and [loo::loo()] of a fit use the 5-node marginal
#' likelihood of the rows, whatever `quad_nodes` is.
#' That includes its probability of being in the line list from the daily
#' delay pmfs.
#' `posterior_predict()` and `posterior_epred()` are not yet supported.
#'
#' @inheritParams as_epidist_tree_model
#' @param primary The root prior, `"curve"` (the default), `"uniform"` or
#'   `"expgrowth"`, as in [as_epidist_tree_model()].
#' @param quad_nodes Gauss-Legendre nodes a day for the probability of being
#'   in the line list, 2 or more.
#' @return An `epidist_tree_latent_model`, which is an
#'   `epidist_tree_model`.
#' @family epidisttree_model
#' @export
as_epidist_tree_latent_model <- function(
  data, delays, primary = c("curve", "uniform", "expgrowth"),
  quad_nodes = 5L, ...
) {
  primary <- match.arg(primary)
  out <- as_epidist_tree_model(
    data, delays,
    primary = primary, quad_nodes = quad_nodes, ...
  )
  if (.edt_quad_of(out) < 2L) {
    cli_abort("The latent time model needs {.arg quad_nodes} of 2 or more.")
  }
  class(out) <- c("epidist_tree_latent_model", class(out))
  return(out)
}

#' @rdname epidist_transform_data_model.epidist_tree_model
#' @method epidist_transform_data_model epidist_tree_latent_model
#' @export
epidist_transform_data_model.epidist_tree_latent_model <- function(
  data, family, formula, ...
) {
  data <- .edt_set_attrs(data, .edt_info(data, family))
  attr(data, "edt_fixed") <- as.list(formula$pfix)
  vint <- .edt_vint_cols(attr(data, "structure"))
  vars <- setdiff(
    all.vars(brms::brmsterms(formula)$allvars), c("y", "n", vint)
  )
  covs <- intersect(vars, names(data))
  data <- .edt_fill_pathway_covariates(data, covs)
  .edt_check_covariates(data, covs)
  derived <- .edt_used_pathway_covariates(data, formula)
  if (length(derived) > 0) {
    cli_abort(c(
      "The latent time model does not yet take parameters that use
      {.var {derived}}, which follows the pathway.",
      i = "Each individual would need a row for each possible pathway."
    ))
  }
  # Each row keeps its own times within the day, so rows are not combined.
  data$edt_stratum <- 1L
  data$edt_curve <- 1L
  if (!.edt_smooth_curve(data)) {
    return(data)
  }
  # A smooth root curve is computed on rows that hold the days of the
  # window, which carry no individuals and come last.
  data$edt_curve <- .edt_curve_groups(data, .edt_curve_vars(formula, data))
  out <- rbind(data, .edt_window_rows(data, attr(data, "edt_W")))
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
  n_e <- length(attr(data, "structure")$events)
  fam$vars <- c(
    paste0("vint", seq_len(6L + n_e), "[start:end]"),
    paste0("vint", 8L + n_e, "[start:end]"),
    "vreal1[start:end]", "edt_paths[start:end]", "edt_tree", "edt_Dk",
    "start", "edt_error_reach", "edt_entry", "edt_uppers",
    "primary_params",
    "edt_u_all[start:end]", "edt_w_all[start:end]",
    if (identical(attr(data, "primary"), "curve")) "edt_lq"
  )
  fam$log_lik <- .edt_latent_log_lik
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
      "The latent time model does not yet fit with threading.",
      i = "Remove {.arg threads}."
    ))
  }
  chains <- .edt_init_chains(data, args)
  # The starting times below need a row for each row of the new data.
  refit <- .edt_refit(data, args, family, formula)
  data <- refit$data
  args <- refit$args
  start_given <- !is.null(args$init)
  # The latent times make a dense metric slow to estimate and to use.
  if (is.null(.edt_user_metric(args))) {
    args <- .edt_with_metric(args, "diag_e")
  }
  args <- NextMethod()
  if (start_given || is.null(data[["edt_pathway"]])) {
    return(args)
  }
  # A child on the same day as its parent has a density only after it, so
  # the times start in the order of the tree.
  # The data of a fit have no attributes.
  info <- .edt_family_info(family)
  data <- .edt_set_attrs(
    data, info[intersect(.edt_attrs(), names(info))],
    overwrite = FALSE
  )
  u <- .edt_latent_init_u(data)
  u <- .edt_latent_scaled(u)
  w <- .edt_latent_scaled(matrix(0.5, nrow(u), ncol(u)))
  means <- args$init
  shapes <- .edt_init_shapes(data, family, formula)
  args$init <- .edt_chain_init(chains, function(chain, n) {
    first <- if (is.function(means)) means(chain) else means[[chain]]
    return(c(
      first, shapes(.edt_chain_offset(chain, n)),
      list(edt_u_raw = u, edt_w_raw = w)
    ))
  })
  return(args)
}

#' Stan code that turns the sampled values into positions of the times
#'
#' Each event has two positions between 0 and 1. The sampled value is the
#' logit of the position over the square root of the number of individuals.
#' The posterior standard deviations of the delay parameters fall with that
#' square root and those of the positions do not. The scale makes the two
#' alike, so the sampler's first metric, which is the same for every
#' parameter, suits both. The model is unchanged, as the density has the
#' Jacobian of the transform, up to a constant.
#' @return Stan code for the start of the model block.
#' @keywords internal
.edt_latent_transform <- function() {
  return(paste0(
    "  matrix[edt_Nu, edt_E] edt_u_logit = sqrt(edt_Nu) * edt_u_raw;\n",
    "  matrix[edt_Nu, edt_E] edt_w_logit = sqrt(edt_Nu) * edt_w_raw;\n",
    "  matrix[edt_Nu, edt_E] edt_u = inv_logit(edt_u_logit);\n",
    "  matrix[edt_Nu, edt_E] edt_w = inv_logit(edt_w_logit);\n",
    "  target += sum(log_inv_logit(edt_u_logit))\n",
    "    + sum(log1m_inv_logit(edt_u_logit))\n",
    "    + sum(log_inv_logit(edt_w_logit))\n",
    "    + sum(log1m_inv_logit(edt_w_logit));\n"
  ))
}

#' Sampled values of positions
#' @param x A matrix of positions between 0 and 1, with a row for each
#'   individual.
#' @return The values that `.edt_latent_transform()` turns into `x`.
#' @keywords internal
.edt_latent_scaled <- function(x) {
  return(stats::qlogis(x) / sqrt(nrow(x)))
}

#' Starting times within the day of a latent time model
#'
#' Each event starts later in its day than its parent, by its depth in the
#' pathway's tree. A recorded date that is not after its parent's gives a
#' zero density whatever the time, and only a wrong date can explain it.
#' @param data An `epidist_tree_latent_model` with a pathway for each row.
#' @return A matrix with a row for each individual of `data` and a column for
#'   each event, with values strictly between 0 and 1.
#' @keywords internal
.edt_latent_init_u <- function(data) {
  st <- attr(data, "structure")
  depth <- matrix(0L, nrow(st$parent), ncol(st$parent))
  for (g in seq_len(nrow(depth))) {
    for (e in seq_len(ncol(depth))) {
      up <- st$parent[g, e]
      while (up > 0L) {
        depth[g, e] <- depth[g, e] + 1L
        up <- st$parent[g, up]
      }
    }
  }
  d <- depth[data$edt_pathway[data$n > 0], , drop = FALSE]
  return((d + 1) / (max(depth) + 2))
}

#' Nodes a day of the marginal likelihood that `log_lik` of a latent fit uses
#' @keywords internal
.edt_latent_log_nodes <- 5L

#' Pointwise log-likelihood of a latent time model fit
#'
#' The row likelihood of the model with the times within the day summed out
#' on `.edt_latent_log_nodes` nodes a day, so `loo` compares with that model
#' whatever the fit's `quad_nodes`.
#' @inheritParams epidisttree-predict
#' @return A vector with one value per draw.
#' @keywords internal
.edt_latent_log_lik <- function(i, prep, ...) {
  prep$family$epidisttree$quad_nodes <- .edt_latent_log_nodes
  return(.edt_log_lik(i, prep, ...))
}

#' A function that stops for a latent time model
#' @param what The name of the unsupported function.
#' @return A function with any arguments that stops with an error.
#' @keywords internal
.edt_latent_unsupported <- function(what) {
  return(function(...) {
    return(cli_abort(
      "{.fn {what}} is not yet supported for latent time model fits."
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
  # The prior the fit uses sets the kernel's reach, which sizes Stan arrays.
  prior <- list(...)$prior
  if (!is.null(prior)) {
    attr(data, "error_reach") <- .edt_error_reach(
      .edt_error(data), prior, data, formula
    )
  }
  .edt_check_kernel_reach(data, .edt_error_reach_of(data))
  if (is.environment(family$edt_store)) {
    family$edt_store$error_reach <- .edt_error_reach_of(data)
  }
  st <- attr(data, "structure")
  scalars <- list(
    edt_G = nrow(st$active), edt_E = ncol(st$active),
    edt_K = nrow(attr(data, "delays")),
    edt_error_reach = .edt_error_reach_of(data),
    edt_entry = .edt_entry_index(attr(data, "entry"), st),
    # Rows that hold the days of a root curve's window have no times.
    edt_Nu = sum(data$n > 0)
  )
  sizes <- c(scalars, list(N = nrow(data)))
  arrays <- list(
    edt_paths = list(as.array(data$edt_paths), "N"),
    edt_tree = list(.edt_pack_tree(st), "edt_G, 4, edt_E"),
    edt_Dk = list(as.array(unname(attr(data, "max_delay"))), "edt_K"),
    edt_uppers = list(.edt_model_dates(data, "edt_u"), "N, edt_E")
  )
  sv <- Reduce(`+`, c(
    list(
      .edt_version_stanvar(),
      brms::stanvar(block = "functions", scode = .edt_pcd_stan_functions()),
      brms::stanvar(block = "functions", scode = .edt_stan_functions()),
      brms::stanvar(block = "functions", scode = .edt_stan_lpmf(data))
    ),
    lapply(names(scalars), function(name) {
      return(brms::stanvar(
        x = scalars[[name]], name = name, scode = sprintf("int %s;", name)
      ))
    }),
    unname(Map(function(name, a) {
      return(.edt_int_array_stanvar(a[[1]], name, a[[2]], sizes))
    }, names(arrays), arrays)),
    if (identical(attr(data, "primary"), "curve")) {
      list(.edt_stan_lq(data, formula, family))
    },
    list(
      brms::stanvar(
        block = "tdata", scode = "array[0] real primary_params;",
        pll_args = "data array[] real primary_params"
      ),
      # The time within the day of each event. Its prior is flat, as the
      # likelihood is the density of the times. The sampled value is on a
      # scale, see .edt_latent_transform().
      brms::stanvar(
        block = "parameters",
        scode = "matrix[edt_Nu, edt_E] edt_u_raw;",
        pll_args = "matrix edt_u_raw"
      ),
      # The time of each event on its second branch, a wrong date or an
      # event not yet happened, in its range.
      brms::stanvar(
        block = "parameters",
        scode = "matrix[edt_Nu, edt_E] edt_w_raw;",
        pll_args = "matrix edt_w_raw"
      ),
      brms::stanvar(
        block = "model", position = "start",
        scode = paste0(
          "int start = 1;\n  int end = N;\n",
          .edt_latent_transform(),
          "  matrix[N, edt_E] edt_u_all = append_row(\n",
          "    edt_u, rep_matrix(0.5, N - edt_Nu, edt_E)\n  );\n",
          "  matrix[N, edt_E] edt_w_all = append_row(\n",
          "    edt_w, rep_matrix(0.5, N - edt_Nu, edt_E)\n  );"
        )
      )
    )
  ))
  return(sv)
}
