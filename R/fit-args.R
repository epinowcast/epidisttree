#' Default initial values for a `epidisttree` fit
#'
#' A chain that starts with a high probability of wrong dates or of missing
#' events can stay where every recorded date is wrong, or every event is
#' missing, as `brms` starts each parameter uniformly between `-2` and `2`
#' on the unconstrained scale. So the intercepts of `perror` and `pmiss`
#' and of their per-event offsets start within `0.5` of their prior means,
#' each chain at a different value. A chain can also get there from delays
#' that start far too long or too short. So the delay parameters start near
#' the medians of the prior the fit uses, within half a standard deviation and
#' at most `0.5`. For a parameter without an intercept, such as `mu ~ 0 +
#' group`, these are its coefficients. For a non-linear one, they are those of
#' the parameters in its formula. Every other parameter starts as `brms` sets
#' it. So does a delay parameter whose prior is not a normal or Student t that
#' R can evaluate, or whose starts would be out of bounds. An `init` given to
#' [epidist::epidist()] is kept. Variational inference and the Laplace method
#' take a single start, which is left to `brms`.
#'
#' When a parameter uses a covariate derived from the pathway, each
#' individual has a row for each pathway (see [.edt_pathway_rows()]). The
#' likelihood of an individual then needs all of its rows, so the rows are
#' in blocks of whole individuals and `threads` cuts whole blocks (see
#' [.edt_block_layout()]). The data of a fit do not keep the blocks, so
#' `update()` with `threads` drops them with a message.
#'
#' The sampler adapts a dense metric, `metric = "dense_e"`, rather than the
#' diagonal one of `brms`. The parameters of the model are strongly
#' correlated, for example the delay parameters and the root curve, and a
#' dense metric takes the correlation into account. The metric is estimated
#' from the draws of the last slow window of warm-up, which is 500 draws in
#' the default warm-up of 1000 iterations. Estimating a covariance matrix
#' needs many more draws than parameters, so the dense metric is only the
#' default when the model has at most 50 sampled parameters, counted as `brms`
#' counts them, with their random effects and spline coefficients. A larger
#' model keeps the diagonal metric and says how to change it. A user with more
#' parameters, such as a district random effect on every delay, can still pass
#' `metric = "dense_e"` and check the divergences. A `metric` the user gives,
#' or a `metric` in the `control` of the `rstan` backend, is always kept. The
#' default applies to the model at any `quad_nodes`. The latent time model
#' keeps the diagonal metric.
#'
#' When the dense metric is the default and no `adapt_delta` is given, the
#' sampler uses `adapt_delta = 0.9` rather than the `0.8` of `brms`. The
#' dense metric lets the sampler take longer steps, and the higher target
#' acceptance rate keeps the steps small enough in the narrow parts of the
#' posterior. An `adapt_delta` the user gives, as an argument or in
#' `control`, is always kept. A fit with a `metric` the user gives, and the
#' latent time model, keep the `adapt_delta` of `brms`.
#'
#' @inheritParams epidist::epidist_fit_args
#' @param family The model's family, from [epidist::epidist_family()].
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... Not used.
#' @returns `args`, with `init` set to a list with the initial values of
#'   each chain when the user gave none, with the sampler's metric, and
#'   `adapt_delta` when the metric is the default dense one, set when the
#'   user gave none, and with `threads` set to cut whole blocks of rows when
#'   the model has rows per pathway. When `args` has `newdata`, as from
#'   `update()`, it is transformed for the model and `stanvars` is set to
#'   the Stan data for its rows.
#' @family epidisttree_model
#' @method epidist_fit_args epidist_tree_model
#' @importFrom epidist epidist_fit_args
#' @export
epidist_fit_args.epidist_tree_model <- function(data, args, family,
                                                formula, ...) {
  chains <- .edt_init_chains(data, args)
  refit <- .edt_refit(data, args, family, formula)
  data <- refit$data
  args <- refit$args
  formula <- refit$formula
  # A fit's data, as `update()` passes, hold the pathway of each row but
  # not its individual, so the rows per pathway are found from the formula.
  pathway_rows <- .edt_has_pathway_rows(data) ||
    (is.null(data[["edt_unit"]]) && length(.edt_data_pathway_covariates(
      data, formula, .edt_family_info(family)$structure$pathways
    )) > 0)
  if (!is.null(args$threads) && pathway_rows) {
    blocks <- attr(data, "edt_blocks")
    if (is.null(blocks)) {
      cli_inform(c(
        "Fitting without threading.",
        i = "Each individual has a row for each pathway, and threading needs
        the rows laid out in blocks of whole individuals, which the data of
        a fit do not keep. Fit the model data again to thread."
      ))
    }
    args$threads <- .edt_block_threading(args$threads, blocks)
  }
  model <- .edt_brms_model(
    data, family, formula, args$data2, args$drop_unused_levels %||% TRUE
  )
  args <- .edt_default_metric(data, args, family, formula, model)
  if (!is.null(args$init) || !.edt_takes_starts(args)) {
    return(args)
  }
  means <- .edt_init_means(data, family, formula, model)
  delays <- .edt_init_delays(data, family, formula, model)
  if (length(means) + length(delays) == 0) {
    return(args)
  }
  # Spread evenly over the half-unit around each mean.
  args$init <- .edt_chain_init(chains, function(chain, n) {
    x <- if (n > 1) (chain - 1) / (n - 1) - 0.5 else 0
    return(c(as.list(means + x), lapply(delays, function(d) {
      return(d$median + 2 * x * d$spread)
    })))
  })
  return(args)
}

#' The model as `brms` writes it
#'
#' Each part takes `brms` a while to make, so it is made when it is first
#' read and then kept.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @param data2,drop_unused_levels As given to [brms::brm()].
#' @return An environment with the Stan `code`, the Stan data as `sdata` and
#'   the default `prior`.
#' @keywords internal
.edt_brms_model <- function(data, family, formula, data2 = NULL,
                            drop_unused_levels = TRUE) {
  data <- as.data.frame(data)
  model <- new.env(parent = emptyenv())
  delayedAssign("code", brms::make_stancode(
    formula,
    data = data, family = family, data2 = data2
  ), assign.env = model)
  delayedAssign("sdata", brms::make_standata(
    formula,
    data = data, family = family, data2 = data2,
    drop_unused_levels = drop_unused_levels
  ), assign.env = model)
  delayedAssign("prior", brms::default_prior(
    formula,
    data = data, family = family, data2 = data2
  ), assign.env = model)
  return(model)
}

#' The algorithm that fits the model
#' @param args The arguments for [brms::brm()].
#' @return Its name, as in the `algorithm` argument of [brms::brm()].
#' @keywords internal
.edt_algorithm <- function(args) {
  return(args$algorithm %||% getOption("brms.algorithm", "sampling"))
}

#' Whether the algorithm takes starting values for each chain
#'
#' Pathfinder takes them for each path. Variational inference and the Laplace
#' method take a single start, which is left to `brms`.
#' @inheritParams .edt_algorithm
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_takes_starts <- function(args) {
  return(.edt_algorithm(args) %in% c("sampling", "pathfinder"))
}

#' Whether the arguments are those of `update()` and not of a first fit
#'
#' The data of a fit have no attributes.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_updating <- function(data, args) {
  return(!is.null(args$newdata) || is.null(attr(data, "structure")))
}

#' The number of chains to give starting values for
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return The number of chains, or `NULL` when `update()` keeps the number
#'   of the original fit, which it does not pass on.
#' @keywords internal
.edt_init_chains <- function(data, args) {
  if (is.null(args$chains) && !.edt_updating(data, args)) {
    return(4L)
  }
  return(args$chains)
}

#' Starting values for each chain
#' @param chains Output of [.edt_init_chains()].
#' @param values A function of the chain and the number of chains that
#'   returns the chain's starting values as a named list.
#' @return A list with an element for each chain. When `chains` is `NULL`, a
#'   function of the chain, which Stan calls for as many chains as it runs.
#'   It spreads the chains as four are, and starts again after the fourth.
#' @keywords internal
.edt_chain_init <- function(chains, values) {
  if (is.null(chains)) {
    return(function(chain_id = 1L) {
      return(values((chain_id - 1L) %% 4L + 1L, 4L))
    })
  }
  return(lapply(seq_len(chains), values, n = chains))
}

#' Most sampled parameters for which a dense metric is the default
#'
#' The sampler estimates a dense metric from the draws of the last slow
#' window of warm-up, which is 500 draws in the default warm-up of 1000
#' iterations. A covariance matrix of `d` parameters needs many more draws
#' than `d`, so that its estimate is not dominated by noise. We ask for
#' at least 10 draws for each parameter, which is 50 parameters.
#' @keywords internal
.edt_dense_max_pars <- 50L

#' Set the sampler's metric when the user has not
#'
#' The metric is `"dense_e"` when the model has at most
#' `.edt_dense_max_pars` sampled parameters, and the diagonal one of
#' `brms` otherwise, with a message. The latent time model sets its own
#' metric before this is called.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @param model Output of [.edt_brms_model()].
#' @return `args`, with `metric`, or `control$metric` for the `rstan`
#'   backend, set when the user gave none and the model is small enough.
#' @keywords internal
.edt_default_metric <- function(
  data, args, family, formula,
  model = .edt_brms_model(data, family, formula, args$data2)
) {
  if (!is.null(.edt_user_metric(args)) || .edt_algorithm(args) != "sampling") {
    return(args)
  }
  n_pars <- .edt_n_sampled_pars(data, family, formula, model)
  if (is.na(n_pars)) {
    return(args)
  }
  max_pars <- .edt_dense_max_pars
  if (n_pars > max_pars) {
    cli_inform(c(
      "Sampling with a diagonal metric.",
      i = "The model has {n_pars} sampled parameters, more than the
      {.val {max_pars}} that the default warm-up can estimate a
      dense metric for.",
      " " = "Pass {.code metric = \"dense_e\"}, or {.code control =
      list(metric = \"dense_e\")} for the {.code rstan} backend, to
      {.fn epidist::epidist} to use a dense metric."
    ))
    return(args)
  }
  args <- .edt_with_metric(args, "dense_e")
  return(.edt_default_adapt_delta(args))
}

#' Set `adapt_delta` to 0.9 when the user has not
#'
#' Used with the default dense metric. The `cmdstanr` backend takes
#' `adapt_delta` and the `rstan` backend takes it in `control`.
#' @inheritParams .edt_user_metric
#' @return `args` with `adapt_delta` set unless the user gave one.
#' @keywords internal
.edt_default_adapt_delta <- function(args) {
  if (!is.null(args$adapt_delta %||% args$control$adapt_delta)) {
    return(args)
  }
  backend <- args$backend %||% getOption("brms.backend", "rstan")
  if (identical(backend, "cmdstanr")) {
    args$adapt_delta <- 0.9
  } else {
    args$control <- c(args$control, list(adapt_delta = 0.9))
  }
  return(args)
}

#' The metric a user gave to the sampler, if any
#' @param args The arguments for [brms::brm()].
#' @return The metric as a string, or `NULL`.
#' @keywords internal
.edt_user_metric <- function(args) {
  return(args$metric %||% args$control$metric)
}

#' Set the metric in the arguments for the sampler
#'
#' The `cmdstanr` backend takes `metric` and the `rstan` backend takes it in
#' `control`.
#' @inheritParams .edt_user_metric
#' @param metric The metric, `"diag_e"`, `"dense_e"` or `"unit_e"`.
#' @return `args` with the metric set.
#' @keywords internal
.edt_with_metric <- function(args, metric) {
  backend <- args$backend %||% getOption("brms.backend", "rstan")
  if (identical(backend, "cmdstanr")) {
    args$metric <- metric
  } else {
    args$control <- c(args$control, list(metric = metric))
  }
  return(args)
}

#' Count the parameters the sampler draws
#'
#' Read from the parameters that the `brms` model declares in Stan, with
#' their sizes from its Stan data, so every term of a formula counts. The
#' priors are those of `brms`, as a method for [epidist::epidist_fit_args()]
#' is not given the prior.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @param model Output of [.edt_brms_model()].
#' @return The number of parameters, or `NA` with a warning if they could
#'   not be counted.
#' @keywords internal
.edt_n_sampled_pars <- function(
  data, family, formula, model = .edt_brms_model(data, family, formula)
) {
  return(tryCatch(
    {
      sizes <- vapply(
        .edt_parameter_declarations(model$code), .edt_declared_size,
        numeric(1),
        sdata = model$sdata
      )
      as.integer(sum(sizes))
    },
    error = function(e) {
      cli::cli_warn(c(
        "Sampling with a diagonal metric, as the sampled parameters could
        not be counted.",
        i = "Give {.arg metric} to {.fn epidist::epidist} to choose it."
      ), parent = e)
      return(NA_integer_)
    }
  ))
}

#' The declarations in a block of a Stan program
#' @param code The Stan code of a `brms` model.
#' @param block Name of the block.
#' @return A character vector with a declaration in each element, without
#'   comments and bounds. Blocks after the parameters also have statements,
#'   without the lines inside loops. It is empty without the block.
#' @keywords internal
.edt_parameter_declarations <- function(code, block = "parameters") {
  code_lines <- strsplit(as.character(code), "\n", fixed = TRUE)[[1]]
  opens <- grep(paste0("^", block, " *\\{"), code_lines)
  if (length(opens) == 0) {
    return(character(0))
  }
  closes <- which(code_lines == "}")
  inside <- seq(opens + 1L, closes[closes > opens][1] - 1L)
  lines_in <- code_lines[inside]
  # Loops and local variables are indented further than declarations.
  if (block != "parameters") {
    lines_in <- grep("^ {3}", lines_in, value = TRUE, invert = TRUE)
  }
  lines_in <- sub("//.*", "", lines_in)
  out <- strsplit(paste(lines_in, collapse = " "), "[;{}]")[[1]]
  out <- trimws(gsub("<[^>]*>", "", out))
  return(out[nzchar(out)])
}

#' The sizes in a Stan declaration
#' @param declaration An element of [.edt_parameter_declarations()].
#' @param sdata The Stan data, which hold the sizes.
#' @return A list with the sizes in each pair of brackets.
#' @keywords internal
.edt_declared_dims <- function(declaration, sdata) {
  # Sizes can have an index of their own, as in `simplex[Jmo[1]]`.
  sizes <- "\\[((?:[^\\[\\]]|\\[[^\\[\\]]*\\])*)\\]"
  found <- regmatches(declaration, gregexpr(sizes, declaration, perl = TRUE))
  return(lapply(found[[1]], function(size) {
    values <- paste0("c(", substr(size, 2, nchar(size) - 1), ")")
    return(as.numeric(eval(str2lang(values), sdata, baseenv())))
  }))
}

#' Number of unconstrained values in a declared Stan parameter
#'
#' A simplex has one fewer than its length, as it sums to one, and a
#' correlation matrix has one for each pair.
#' @param declaration An element of [.edt_parameter_declarations()].
#' @param sdata The Stan data, which hold the sizes.
#' @return A number, or an error for a type that is not known.
#' @keywords internal
.edt_declared_size <- function(declaration, sdata) {
  dims <- .edt_declared_dims(declaration, sdata)
  copies <- 1
  if (startsWith(declaration, "array")) {
    copies <- prod(dims[[1]])
    dims <- dims[-1]
    declaration <- sub("^array.*?\\] +([a-z])", "\\1", declaration, perl = TRUE)
  }
  type <- sub("[^a-z_].*", "", declaration)
  n <- if (length(dims) > 0) dims[[1]] else 1
  n_cor <- n[1] * (n[1] - 1) / 2
  each <- switch(type,
    real = 1,
    vector = ,
    row_vector = ,
    ordered = ,
    positive_ordered = ,
    matrix = prod(n),
    simplex = n - 1,
    corr_matrix = ,
    cholesky_factor_corr = n_cor,
    cov_matrix = n_cor + n[1],
    cli_abort("Unknown type of parameter {.val {type}}.")
  )
  return(copies * each)
}

#' Parameters with an intercept
#' @param prior The default priors of the model, from `brms`.
#' @return A list with the names `dpars` of the distributional parameters, with
#'   `""` for the `mu` of the first delay, and `nlpars` of the non-linear ones.
#' @keywords internal
.edt_with_intercept <- function(prior) {
  prior <- prior[prior$class == "Intercept" & !nzchar(prior$coef), ]
  return(list(
    dpars = unique(prior$dpar[!nzchar(prior$nlpar)]),
    nlpars = setdiff(prior$nlpar, "")
  ))
}

#' Prior medians of the delay parameters that start a `epidisttree` fit
#'
#' From the prior the fit uses, which the formula's family keeps. The
#' intercept of each delay parameter starts at its median. A parameter without
#' an intercept starts each coefficient at the median of its prior, and a
#' non-linear one does so for the parameters of its formula. Stan takes the
#' coefficients of a parameter together, so they are left out when one of them
#' has no start (see [.edt_start_range()]).
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @param model Output of [.edt_brms_model()].
#' @return A list with an element for each start, named as in the Stan code.
#'   Each has `median`, and `spread`, how far from it the first and last
#'   chains start.
#' @keywords internal
.edt_init_delays <- function(
  data, family, formula, model = .edt_brms_model(data, family, formula)
) {
  prior <- formula$family$edt_store$prior
  if (is.null(prior)) {
    return(list())
  }
  dpars <- c("", setdiff(unlist(.edt_family_info(family)$spec$delay), "mu"))
  pars <- .edt_start_pars(setdiff(dpars, names(formula$pfix)), formula)
  centred <- .edt_with_intercept(model$prior)
  out <- lapply(pars, function(x) {
    of <- paste0(x$dpar, x$nlpar)
    # A non-linear parameter has no bounds of its own.
    dpar <- if (!nzchar(x$nlpar)) x$dpar
    rows <- prior[prior$dpar == x$dpar & prior$nlpar == x$nlpar, ]
    has_intercept <- if (is.null(dpar)) {
      of %in% centred$nlpars
    } else {
      of %in% centred$dpars
    }
    if (has_intercept) {
      rows <- rows[rows$class == "Intercept" & !nzchar(rows$coef), ]
      starts <- .edt_start_range(rows, dpar, family)
      return(stats::setNames(list(starts), .edt_stan_name("Intercept", of)))
    }
    rows <- .edt_coef_priors(
      rows[rows$class == "b", ],
      colnames(model$sdata[[.edt_stan_name("X", of)]])
    )
    # Stan needs an array even for one coefficient.
    starts <- lapply(.edt_start_range(rows, dpar, family), as.array)
    return(stats::setNames(list(starts), .edt_stan_name("b", of)))
  })
  out <- Filter(length, do.call(c, out))
  return(.edt_declared_starts(out, data, family, formula, model))
}

#' Prior and bounds of each coefficient
#' @param rows The rows of the prior for the coefficients of a parameter.
#' @param coefs Names of the coefficients, in the order of the Stan code.
#' @return A data frame with `prior`, `lb` and `ub` for each of `coefs`.
#' @keywords internal
.edt_coef_priors <- function(rows, coefs) {
  shared <- rows[!nzchar(rows$coef), ]
  own <- rows$prior[match(coefs, rows$coef)]
  none <- is.na(own) | !nzchar(own)
  own[none] <- shared$prior[1]
  # The bounds are those of all the coefficients.
  n <- length(coefs)
  return(data.frame(
    prior = own, lb = rep(shared$lb[1], n), ub = rep(shared$ub[1], n)
  ))
}

#' Keep the starts that the Stan code declares
#' @param starts A list of starts, named as in the Stan code, each with a
#'   `median`.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @param model Output of [.edt_brms_model()].
#' @return The elements of `starts` for which the Stan code has a parameter
#'   with that name and length. `brms` starts the others.
#' @keywords internal
.edt_declared_starts <- function(
  starts, data, family, formula,
  model = .edt_brms_model(data, family, formula)
) {
  if (length(starts) == 0) {
    return(starts)
  }
  declared <- .edt_parameter_declarations(model$code)
  names(declared) <- sub(".* ", "", declared)
  same <- vapply(names(starts), function(name) {
    return(
      name %in% names(declared) && length(starts[[name]]$median) ==
        .edt_declared_size(declared[[name]], model$sdata)
    )
  }, logical(1))
  return(starts[same])
}

#' Name of a parameter in the Stan code of `brms`
#' @param class The class, `"Intercept"` or `"b"`.
#' @param of The parameter it belongs to, `""` for `mu`.
#' @return The names.
#' @keywords internal
.edt_stan_name <- function(class, of) {
  return(sprintf("%s%s%s", class, ifelse(nzchar(of), "_", ""), of))
}

#' Parameters that give each delay parameter its starts
#' @param dpars Names of the delay parameters, `""` for the `mu` of the first
#'   delay.
#' @param formula The model's formula.
#' @return A list with a `dpar` and an `nlpar` for each parameter, one of them
#'   `""`. A delay parameter with a non-linear formula is replaced by the
#'   parameters in it, and in the formulas of those.
#' @keywords internal
.edt_start_pars <- function(dpars, formula) {
  bterms <- brms::brmsterms(formula)
  nlpars <- names(bterms$nlpars)
  out <- lapply(dpars, function(dpar) {
    term <- bterms$dpars[[if (nzchar(dpar)) dpar else "mu"]]
    if (!inherits(term, "btnl")) {
      return(list(list(dpar = dpar, nlpar = "")))
    }
    used <- character(0)
    found <- intersect(all.vars(term$formula), nlpars)
    while (length(found) > 0) {
      used <- c(used, found)
      found <- setdiff(intersect(
        unlist(lapply(bterms$nlpars[found], function(x) all.vars(x$formula))),
        nlpars
      ), used)
    }
    return(lapply(used, function(nlpar) list(dpar = "", nlpar = nlpar)))
  })
  return(unique(unlist(out, recursive = FALSE)))
}

#' Median and spread of the starts from priors
#' @param rows The `prior`, `lb` and `ub` of each value.
#' @param dpar The parameter they belong to, `""` for the `mu` of the first
#'   delay. `NULL` for a non-linear parameter.
#' @param family The model's family.
#' @return A list with the `median` and the `spread` of each. The spread is
#'   half a standard deviation for a normal prior, and at most `0.5`. It is
#'   empty unless every prior is a normal or Student t that R can evaluate,
#'   with every start within bounds (see [.edt_start_bounds()]).
#' @keywords internal
.edt_start_range <- function(rows, dpar, family) {
  known <- grepl("^(normal|student_t)\\(", rows$prior)
  if (!all(known) || length(known) == 0) {
    return(list())
  }
  quantiles <- vapply(rows$prior, function(x) {
    # The prior is Stan code, which R may not be able to evaluate.
    return(tryCatch(
      .edt_prior_quantile(x, stats::pnorm(c(0, 0.5))),
      error = function(e) c(NA_real_, NA_real_)
    ))
  }, numeric(2), USE.NAMES = FALSE)
  centre <- quantiles[1, ]
  spread <- pmin(quantiles[2, ] - centre, 0.5)
  bounds <- .edt_start_bounds(rows, dpar, family)
  inside <- is.finite(centre) & is.finite(spread) &
    centre - spread > bounds$lb + 0.01 & centre + spread < bounds$ub - 0.01
  # A start next to a bound is a poor one. A comparison is `NA` for a prior or
  # bound that R could not evaluate.
  if (!isTRUE(all(inside))) {
    return(list())
  }
  return(list(median = centre, spread = spread))
}

#' Bounds on the starting values of a delay parameter
#'
#' The bounds of the prior, and those of the parameter itself when its link
#' does not keep it within them.
#' @inheritParams .edt_start_range
#' @return A list with `lb` and `ub`, `NA` for a bound that R cannot evaluate.
#' @keywords internal
.edt_start_bounds <- function(rows, dpar, family) {
  value <- function(bound, none) {
    return(vapply(bound, function(x) {
      if (is.na(x) || !nzchar(x)) {
        return(none)
      }
      return(tryCatch(
        as.numeric(eval(str2lang(x), envir = baseenv())),
        error = function(e) NA_real_
      ))
    }, numeric(1), USE.NAMES = FALSE))
  }
  out <- list(lb = value(rows$lb, -Inf), ub = value(rows$ub, Inf))
  if (is.null(dpar)) {
    return(out)
  }
  info <- .edt_family_info(family)
  spec <- info$spec
  # The family has no bound for a mean, which only some families let be
  # negative.
  means <- vapply(spec$delay, `[[`, character(1), 1L)
  positive <- means[!info$delays$dist %in% c("lognormal", "gengamma")]
  spec$lb[spec$dpars %in% positive] <- 0
  at <- match(if (nzchar(dpar)) dpar else "mu", spec$dpars)
  # The inverse of a parameter has its sign.
  if (spec$links[at] %in% c("identity", "inverse")) {
    if (!is.na(spec$lb[at])) out$lb <- pmax(out$lb, spec$lb[at])
    if (!is.na(spec$ub[at])) out$ub <- pmin(out$ub, spec$ub[at])
  }
  return(out)
}

#' Prior means of the intercepts that start a `epidisttree` fit
#'
#' The intercepts of `perror` and `pmiss` and of their per-event offsets,
#' named as in the Stan code, for those the model estimates.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @param model Output of [.edt_brms_model()].
#' @return A named numeric vector.
#' @keywords internal
.edt_init_means <- function(
  data, family, formula, model = .edt_brms_model(data, family, formula)
) {
  # From the family, as `update()` passes the fit's data without attributes.
  offsets <- .edt_offset_dpars(.edt_family_info(family)$structure$events)
  median_of <- function(dpar) {
    return(.edt_prior_quantile(.edt_priors()[[dpar]], 0.5))
  }
  mean_of <- c(
    perror = median_of("perror"), pmiss = median_of("pmiss"),
    stats::setNames(
      rep(median_of("offset"), length(unlist(offsets))), unlist(offsets)
    )
  )
  free <- intersect(
    .edt_with_intercept(model$prior)$dpars, names(mean_of)
  )
  return(stats::setNames(mean_of[free], sprintf("Intercept_%s", free)))
}
