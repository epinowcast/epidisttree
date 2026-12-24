#' The error families
#' @return The names of the error families, in the order Stan numbers them.
#' @keywords internal
.edt_error_kinds <- function() {
  return(c("uniform", names(.edt_error_kernels())))
}

#' The error kernels
#'
#' The one list of what sets each kernel apart.
#' @return A list named by kernel. Each has its `size`, the name of its scale
#'   parameter, its `reach`, the shift in units of that scale where its weight
#'   falls to 1% of its peak, and `log_weight`, a function of the scales `s`
#'   and shifts `k` that gives a scale by shift matrix.
#' @keywords internal
.edt_error_kernels <- function() {
  return(list(
    laplace = list(
      size = "errorscale", reach = log(100),
      log_weight = function(s, k) -outer(1 / s, k)
    ),
    normal = list(
      size = "errorsd", reach = sqrt(2 * log(100)),
      log_weight = function(s, k) -outer(1 / (2 * s^2), k^2)
    )
  ))
}

#' Scale parameters of the error kernels
#' @param error Error families, as in [epidisttree_family()].
#' @return The name of the scale parameter of each kernel in `error`, named
#'   by kernel.
#' @keywords internal
.edt_kernel_sizes <- function(error = .edt_error_kinds()) {
  kernels <- .edt_error_kernels()
  return(vapply(
    kernels[intersect(names(kernels), error)], `[[`, character(1), "size"
  ))
}

#' Check an error family
#' @param error The `error` argument of [epidisttree_family()].
#' @return `error`, invisibly. It errors when `error` is not one or more
#'   distinct error families.
#' @keywords internal
.edt_check_error <- function(error) {
  assert_character(error, min.len = 1, any.missing = FALSE)
  assert_subset(error, .edt_error_kinds(), .var.name = "error")
  if (anyDuplicated(error)) {
    cli_abort("Each family in {.arg error} can appear once.")
  }
  return(invisible(error))
}

#' The error family of a `epidisttree` model
#' @param data An `epidist_tree_model`.
#' @return The error family, as in [epidisttree_family()]. Data without one
#'   have uniform errors.
#' @keywords internal
.edt_error <- function(data) {
  return(attr(data, "error") %||% "uniform")
}

#' Distributional parameters of an error family
#'
#' A Laplace kernel takes `errorscale` and a normal kernel `errorsd`, each
#' with a log link. A mixture takes a mixing weight for each family but the
#' first, which is the reference, as in [brms::mixture()]. The weights are
#' named by family, such as `errorthetalaplace`, as `brms` keeps names that
#' end in a number for its own mixtures.
#' @param error The error family, as in [epidisttree_family()].
#' @return A list of `dpars` and `links`, the `sizes` (the kernel
#'   parameters) and `size`, the kernel parameter of each family (`NA` for
#'   `"uniform"`), and `theta`, the mixing weight of each family (`NA` for
#'   the first).
#' @keywords internal
.edt_error_dpars <- function(error) {
  size <- unname(.edt_kernel_sizes(error)[error])
  theta <- c(NA_character_, sprintf("errortheta%s", error[-1]))
  sizes <- size[!is.na(size)]
  thetas <- theta[!is.na(theta)]
  return(list(
    dpars = c(sizes, thetas),
    links = c(rep("log", length(sizes)), rep("identity", length(thetas))),
    sizes = sizes, size = size, theta = theta
  ))
}

#' Mixing weights of an error mixture
#'
#' A softmax with the first family as reference, whose linear predictor is
#' 0, as in [brms::mixture()].
#' @param eta A draw by family matrix of the linear predictors of every
#'   family but the first, or a vector for one family.
#' @return A draw by family matrix of weights that sum to one, the first
#'   family first.
#' @keywords internal
.edt_softmax_theta <- function(eta) {
  return(exp(.edt_row_log_softmax(cbind(0, eta))))
}

#' Largest shift of an error kernel
#'
#' Where each kernel falls below 1% of its peak: `s log(100)` for a Laplace
#' kernel of scale `s` and `sd sqrt(2 log(100))` for a normal kernel,
#' rounded up, with the scale at a high quantile of its prior (see
#' [.edt_scale_bound()]). A mixture takes the largest. The reach is Stan
#' data, set from the prior the fit uses, so the Stan code does not depend
#' on it. Without one it uses the default priors. If the shift is longer than
#' the days from `date_min` to the observation time, it is cut to that
#' length, with a warning.
#' @param error The error family, as in [epidisttree_family()].
#' @param prior A `brmsprior` of the fit, or `NULL` for the default priors.
#' @param data,formula The transformed data and the formula, used to bound a
#'   scale that has predictors. `NULL` without a prior.
#' @return The reach in days, `0` without a kernel.
#' @keywords internal
.edt_error_reach <- function(error, prior = NULL, data = NULL,
                             formula = NULL) {
  reach <- 0L
  for (kernel in .edt_error_kernels()[setdiff(error, "uniform")]) {
    s <- exp(.edt_scale_bound(kernel$size, prior, data, formula))
    reach <- max(reach, as.integer(ceiling(s * kernel$reach)))
  }
  limit <- if (!is.null(data) && "edt_ewin" %in% names(data)) {
    max(data$edt_ewin) - 1L
  }
  if (!is.null(limit) && reach > limit) {
    cli::cli_warn(c(
      "The error kernel's prior extends {reach} days, longer than the
      window of wrong dates, so it is cut to {limit} days.",
      i = "Narrow the prior on the kernel's scale if wrong dates cannot
      fall that far from the true date."
    ))
    reach <- as.integer(limit)
  }
  return(reach)
}

#' High quantile of a kernel scale's prior, on the log scale
#'
#' The `.edt_reach_quantile()` quantile of the intercept prior of `dpar`.
#' With predictors, each fixed effect adds the same quantile of the size of
#' its coefficient times its largest centred value in `data`, as `brms`
#' centres the predictors of the intercept. With `center = FALSE`, the
#' intercept is a coefficient at zero of the predictors, so their largest
#' values are not centred. A coefficient with a flat prior,
#' or a term that is not a fixed effect, cannot be bounded this way, so it
#' is left out with a warning, as is a non-linear formula. A scale the
#' formula fixes, such as `errorscale = 10`, is that value.
#' @param dpar `errorscale` or `errorsd`.
#' @inheritParams .edt_error_reach
#' @return The bound on the log scale.
#' @keywords internal
.edt_scale_bound <- function(dpar, prior = NULL, data = NULL, formula = NULL) {
  # A scale the formula fixes is known.
  fixed_at <- if (!is.null(formula)) formula$pfix[[dpar]]
  if (!is.null(fixed_at)) {
    return(log(fixed_at))
  }
  p_hi <- .edt_reach_quantile()
  default <- .edt_prior_quantile(.edt_priors()[[dpar]], p_hi)
  if (is.null(prior)) {
    return(default)
  }
  rows <- prior[prior$dpar == dpar, , drop = FALSE]
  coefs <- rows[rows$class == "b", ]
  rhs <- if (!is.null(formula)) formula$pforms[[dpar]]
  # brms does not centre the predictors of a sparse design.
  centred <- !isFALSE(attr(rhs, "center")) && !isTRUE(attr(rhs, "sparse"))
  int <- if (centred) {
    rows$prior[rows$class == "Intercept" & !nzchar(rows$coef)]
  } else {
    .edt_coef_priors(coefs, "Intercept")$prior
  }
  bound <- if (length(int) == 1L && !is.na(int) && nzchar(int)) {
    .edt_prior_quantile(int, p_hi)
  } else {
    default
  }
  if (is.null(rhs)) {
    return(bound)
  }
  if (isTRUE(attr(rhs, "nl"))) {
    cli::cli_warn(c(
      "The non-linear formula of {.code {dpar}} does not bound how far the
      error kernel extends.",
      i = "It can lengthen the kernel past the bound of a scale without
      predictors."
    ))
    return(bound)
  }
  parts <- .edt_formula_parts(rhs)
  fixed <- attr(stats::terms(parts$fe), "term.labels")
  if (any(c("sm", "re", "sp", "gp") %in% names(parts))) {
    cli::cli_warn(c(
      "Only the fixed effects of {.code {dpar}} bound how far the error
      kernel extends.",
      i = "Its other terms can lengthen the kernel past that."
    ))
  }
  if (length(fixed) == 0L) {
    return(bound)
  }
  x <- stats::model.matrix(
    stats::reformulate(fixed), as.data.frame(data[data$n > 0, , drop = FALSE])
  )[, -1L, drop = FALSE]
  if (centred) {
    x <- sweep(x, 2, colMeans(x))
  }
  spread <- apply(abs(x), 2, max)
  for (coef in colnames(x)) {
    pr <- .edt_coef_priors(coefs, coef)$prior
    if (is.na(pr) || !nzchar(pr)) {
      cli::cli_warn(c(
        "The coefficient {.val {coef}} of {.code {dpar}} has a flat prior,
        so it cannot bound how far the error kernel extends.",
        i = "Give it a proper prior, such as
        {.code prior(normal(0, 1), class = \"b\", dpar = \"{dpar}\")}."
      ), class = "epidisttree_error_reach")
      next
    }
    size <- max(abs(.edt_prior_quantile(pr, c(1 - p_hi, p_hi))))
    bound <- bound + size * spread[[coef]]
  }
  return(bound)
}

#' Quantile of the scale prior that sets the error kernel's reach
#' @return The quantile.
#' @keywords internal
.edt_reach_quantile <- function() {
  return(0.9)
}

#' Quantiles of a normal or Student t prior
#' @param prior A prior string, such as `"normal(log(3), 0.5)"`.
#' @param p Probabilities.
#' @return The quantiles. Other priors give an error.
#' @keywords internal
.edt_prior_quantile <- function(prior, p) {
  expr <- str2lang(prior)
  pars <- lapply(as.list(expr)[-1], eval, envir = baseenv())
  shape <- as.character(expr[[1]])
  if (shape == "constant") {
    return(rep(pars[[1]], length(p)))
  }
  if (shape == "normal") {
    return(stats::qnorm(p, pars[[1]], pars[[2]]))
  }
  if (shape == "student_t") {
    return(pars[[2]] + pars[[3]] * stats::qt(p, pars[[1]]))
  }
  return(cli::cli_abort(c(
    "How far the error kernel extends is set from a normal, Student t or
    constant prior on its scale, not {.code {prior}}.",
    i = "Use {.code normal()}, {.code student_t()} or {.code constant()} for
    the scale's intercept and coefficients."
  )))
}

#' Stop when a kernel-only error family cannot explain some individuals
#'
#' A Laplace or normal kernel gives no probability to a wrong date beyond
#' its reach (see [.edt_error_reach()]). Without a uniform component, an
#' individual whose recorded dates need such a wrong date has a likelihood
#' of zero for every parameter value, so sampling cannot start. A root that
#' would fall outside the root window needs one too. This stops before
#' fitting, naming how many individuals, their first recorded dates and the
#' remedies.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param reach The kernel's reach in days, from the prior the fit uses.
#' @return `NULL`, invisibly. It errors when some individuals cannot be
#'   explained.
#' @keywords internal
.edt_check_kernel_reach <- function(data, reach) {
  error <- .edt_error(data)
  sizes <- .edt_kernel_sizes(error)
  if ("uniform" %in% error || length(sizes) == 0L) {
    return(invisible(NULL))
  }
  bad <- .edt_unreachable(data, reach) & data$n > 0
  if (!any(bad)) {
    return(invisible(NULL))
  }
  n_bad <- sum(data$n[bad])
  from <- attr(data, "date_min")
  firsts <- format(sort(unique(from - data$edt_tref[bad])))
  ends <- format(range(from + data$edt_win[bad] - 1L))
  scale_dpar <- sizes[[1]]
  return(cli::cli_abort(c(
    "{n_bad} individual{?s} cannot be explained by the error kernel alone:
    a recorded date would have to be wrong by more than the {reach} days
    that it extends.",
    x = "First recorded: {.val {firsts}}. End of the root window:
    {.val {unique(ends)}}.",
    i = "That distance is set from the prior on the kernel's scale. Widen it
    with a prior on {.code {scale_dpar}}, such as
    {.code prior(normal(log(10), 0.5), class = \"Intercept\",
    dpar = \"{scale_dpar}\")}, or",
    " " = "let wrong dates fall anywhere with a mixture with uniform
    errors, such as
    {.code epidisttree_family(error = c(\"uniform\", \"{names(sizes)[1]}\"))}."
  )))
}

#' Rows no true dates can explain with every error within a reach
#'
#' Every delay's pmf is positive from `0` to its maximum delay less one, so
#' a row has positive likelihood under a kernel-only error family exactly
#' when some true dates give every delay in that range and put every
#' recorded date within `reach` of its true date, with the root in the row's
#' root window (see [.edt_dates_fit()]). The observation time of the other
#' events is not used, so a row this flags cannot be explained, while a row
#' it passes may still fail on it.
#' @inheritParams .edt_check_kernel_reach
#' @return A logical vector over the rows of `data`, `TRUE` where no true
#'   dates can explain the row.
#' @keywords internal
.edt_unreachable <- function(data, reach) {
  st <- attr(data, "structure")
  dates <- .edt_model_dates(data)
  recorded <- .edt_is_recorded(dates)
  paths <- data[["edt_paths"]]
  if (is.null(paths)) {
    paths <- bitwShiftL(1L, data$edt_pathway - 1L)
  }
  # A recorded date for an event a pathway does not have rules it out.
  for (g in seq_len(nrow(st$active))) {
    lacks <- rowSums(recorded[, st$active[g, ] == 0L, drop = FALSE]) > 0L
    paths[lacks] <- bitwAnd(paths[lacks], bitwNot(bitwShiftL(1L, g - 1L)))
  }
  return(!.edt_dates_fit(
    ifelse(recorded, dates - reach, -Inf),
    ifelse(recorded, dates + reach, Inf),
    paths, st, attr(data, "max_delay"),
    root_lo = data$edt_tref, root_hi = data$edt_tref + data$edt_win - 1L
  ))
}

#' Reach of a model's error kernels
#' @param data An `epidist_tree_model`.
#' @return The `error_reach` attribute, or the reach of its error family.
#' @keywords internal
.edt_error_reach_of <- function(data) {
  return(attr(data, "error_reach") %||% .edt_error_reach(.edt_error(data)))
}

#' Set the reach of the error kernels from the prior of the fit
#'
#' [epidist::epidist()] passes the prior the fit will use, so the reach,
#' which sizes Stan arrays, follows it. The store of the formula's family
#' keeps both, and the parameters the model fixes, for a refit. It also keeps
#' the row of each person for [epidisttree-loo].
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param formula The model formula.
#' @param prior A `brmsprior`, or `NULL` to keep the reach `data` has.
#' @return `data` with the attribute `error_reach`. It errors when some
#'   individuals cannot be explained within it.
#' @keywords internal
.edt_set_reach <- function(data, formula, prior = NULL) {
  if (!is.null(prior)) {
    attr(data, "error_reach") <- .edt_error_reach(
      .edt_error(data), prior, data, formula
    )
  }
  .edt_check_kernel_reach(data, .edt_error_reach_of(data))
  store <- formula$family$edt_store
  if (is.environment(store)) {
    store$error_reach <- .edt_error_reach_of(data)
    if (!is.null(prior)) store$prior <- prior
    store$defaults <- attr(formula, "edt_defaults")
    store$people <- attr(data, "edt_people")
  }
  return(data)
}
