#' Parameters of each simulated person from a model formula
#'
#' Builds the model without sampling, gives it one draw made of the true
#' values and reads every parameter of each person from it, as the
#' predictions of a fit do.
#' @inheritParams simulate_epidisttree
#' @param data The people, one row each.
#' @param simple The values of the other arguments, as built by
#'   [simulate_epidisttree()].
#' @return A list with `dpars`, `pmiss`, `perror`, `sizes`, `theta`, `lpp`
#'   and `lroot`, each with a row or value for each person, and `true`, the
#'   data frames of true values.
#' @keywords internal
.edt_formula_truth <- function(data, delays, formula, values, family, simple,
                               start, end, max_delay) {
  assert_numeric(values, finite = TRUE, null.ok = TRUE)
  if (length(values) > 0) {
    assert_names(names(values), type = "unique", .var.name = "names(values)")
  }
  st <- .edt_delay_structure(delays)
  simple <- .edt_simple_values(simple, delays, st, family$error)
  if ("lroot" %in% names(formula$pforms) && "pgrowth" %in% simple$given) {
    cli_abort(
      "{.arg formula} gives the root curve, so leave out {.arg pgrowth}."
    )
  }
  if (!inherits(formula, "brmsformula")) formula <- brms::bf(formula)
  for (nm in setdiff(simple$events, names(formula$pforms))) {
    formula <- formula + brms::lf(stats::reformulate("1", nm))
  }
  fit <- .edt_unsampled_fit(
    data, delays, formula, family, start, end, max_delay
  )
  values <- .edt_fill_values(fit$object, values, simple)
  truth <- .edt_truth_fit(fit$object, .edt_draw_values(fit$object, values))
  prep <- .edt_quiet(.edt_prepare(truth$object, fit$rows))$prep
  return(c(
    .edt_person_pars(prep, nrow(data), as.integer(end - start) + 1L),
    list(true = .edt_quiet(.edt_formula_true(truth)))
  ))
}

#' Build a model to simulate from, without sampling
#'
#' The parameters do not depend on the dates, so every person has the first
#' day as their root date and no other date.
#' @inheritParams .edt_formula_truth
#' @return A list with `object`, the unsampled fit, and `rows`, the model's
#'   data with a row for each person.
#' @keywords internal
.edt_unsampled_fit <- function(data, delays, formula, family, start, end,
                               max_delay = 30) {
  st <- .edt_delay_structure(delays)
  several <- length(st$pathways) > 1L
  data[st$events] <- as.Date(NA)
  data[[st$events[st$order[1, 1]]]] <- start
  if (several && is.null(data[["pathway"]])) data$pathway <- NA_character_
  dpars <- c(names(formula$pforms), names(formula$pfix))
  # A model needs a finite maximum, which no parameter depends on.
  max_delay[is.infinite(max_delay)] <- 30
  if (length(max_delay) > 1L) names(max_delay) <- delays$name
  rows <- suppressMessages(as_epidist_tree_model(
    data, delays,
    pathway = if (several) "pathway", obs_date = end, date_min = start,
    max_delay = max_delay, primary = if ("lroot" %in% dpars) {
      "curve"
    } else if ("pgrowth" %in% dpars) {
      "expgrowth"
    } else {
      "uniform"
    }
  ))
  object <- suppressMessages(epidist::epidist(
    rows,
    formula = formula, family = family, empty = TRUE
  ))
  return(list(object = object, rows = rows))
}

#' Drop the warnings about a posterior from true values
#' @param expr An expression.
#' @return Its value, without the warnings that a delay or an error kernel
#'   extends beyond the maximum the model was fitted with.
#' @keywords internal
.edt_quiet <- function(expr) {
  muffle <- function(w) tryInvokeRestart("muffleWarning")
  return(withCallingHandlers(
    expr,
    epidisttree_delay_tail = muffle, epidisttree_error_reach = muffle
  ))
}

#' Dimensions of the variables in the Stan code of an unsampled fit
#'
#' Reads the declarations of the parameters and of what is computed from
#' them, with sizes from the Stan data.
#' @param object An unsampled fit.
#' @return A list named by variable of its dimensions, empty for a scalar.
#' @keywords internal
.edt_stan_dims <- function(object) {
  code <- strsplit(object$model, "\n", fixed = TRUE)[[1]]
  code <- trimws(sub("//.*", "", code), "right") # nolint
  from <- match(
    c("parameters {", "transformed parameters {", "generated quantities {"),
    code
  )
  ends <- which(code == "}")
  decl <- unlist(lapply(from[!is.na(from)], function(i) {
    return(code[seq(i + 1L, min(ends[ends > i]) - 1L)])
  }))
  # Declarations at the top of a block are indented by two spaces.
  types <- c(
    "array", "real", "vector", "matrix", "simplex", "corr_matrix",
    "cholesky_factor_corr"
  )
  decl <- grep(
    paste0("^  (", paste(types, collapse = "|"), ")\\b"), decl,
    value = TRUE
  )
  # Bounds and assigned values are not part of the size.
  decl <- sub("(=.*)?;.*$", "", gsub("<[^>]*>", "", decl))
  decl <- trimws(decl)
  sizes <- brms::standata(object)
  name <- sub("^.*[^A-Za-z_0-9]", "", decl)
  size <- regmatches(
    decl, gregexpr("\\[([^][]|\\[[^][]*\\])*\\]", decl) # nolint
  )
  dims <- lapply(size, function(x) {
    x <- sub("^\\[(.*)\\]$", "c(\\1)", x) # nolint
    return(as.integer(unlist(lapply(x, function(d) {
      return(eval(str2lang(d), sizes, baseenv()))
    }))))
  })
  return(stats::setNames(dims, name))
}

#' Give an unsampled fit one draw
#' @param object An unsampled fit.
#' @param dims Dimensions of the variables, by name, as in
#'   [.edt_stan_dims()].
#' @param values The draw, one named value for each element.
#' @return `object` with the draw.
#' @keywords internal
.edt_one_draw <- function(object, dims, values) {
  object$fit <- methods::new(
    methods::getClass("stanfit", where = asNamespace("rstan")),
    model_name = "truth", model_pars = names(dims), par_dims = dims,
    mode = 0L, sim = list(
      samples = list(as.list(values)), chains = 1L, iter = 1L, thin = 1L,
      warmup = 0L, warmup2 = 0L, n_save = 1L, pars_oi = names(dims),
      dims_oi = dims, fnames_oi = names(values),
      n_flatnames = length(values)
    ),
    inits = list(), stan_args = list(list()),
    stanmodel = methods::new("stanmodel"), date = "", .MISC = new.env()
  )
  return(object)
}

#' Names of the variables an unsampled fit would have
#'
#' [brms::rename_pars()] gives the variables of the Stan code the names they
#' have in a fit, so these follow `brms` for every term.
#' @param object An unsampled fit.
#' @return The names, without the parameters of the model fixed at zero.
#' @keywords internal
.edt_fit_variables <- function(object) {
  dims <- .edt_stan_dims(object)
  # brms does not keep the standardised terms.
  hidden <- "^(z|zs|zme|zerr|L|Cor|udf|dfm|lprior|Intercept)(_|$)|^r_[0-9]+$"
  dims <- dims[!grepl(hidden, names(dims))]
  flat <- unlist(lapply(names(dims), function(nm) {
    if (length(dims[[nm]]) == 0) {
      return(nm)
    }
    index <- expand.grid(lapply(dims[[nm]], seq_len))
    if (nrow(index) == 0) {
      return(character(0))
    }
    index <- do.call(paste, c(index, sep = ","))
    return(paste0(nm, "[", index, "]"))
  }))
  values <- stats::setNames(rep(0, length(flat)), flat)
  out <- brms::variables(brms::rename_pars(
    .edt_one_draw(object, dims, values)
  ))
  return(setdiff(out, object$family$epidisttree$spec$dpars))
}

#' Prefixes of the variables of a fit and what they are
#' @return A named character vector.
#' @keywords internal
.edt_value_meanings <- function() {
  return(c(
    b = "coefficient", bs = "slope of the straight part of a smooth",
    bsp = "average step of a monotonic term",
    simo = "share of a monotonic term's steps, summing to one",
    sd = "standard deviation of the group effects",
    cor = "correlation of the group effects",
    df = "degrees of freedom of the group effects",
    sds = "standard deviation of the wiggles of a smooth",
    sdgp = "standard deviation of a Gaussian process",
    lscale = "length scale of a Gaussian process"
  ))
}

#' The true values a user has to give
#'
#' Group effects and the coefficients of smooths and Gaussian processes are
#' drawn. The root curve is a share of each day, so its intercept has no
#' effect.
#' @param variables Output of [.edt_fit_variables()].
#' @return The names of the others. It aborts on a term with a hidden value
#'   for each row, such as `me()`.
#' @keywords internal
.edt_needed_values <- function(variables) {
  prefix <- sub("[_[].*$", "", variables)
  known <- c(names(.edt_value_meanings()), "r", "s", "zgp")
  if (!all(prefix %in% known)) {
    cli_abort(c(
      "{.fn simulate_epidisttree} cannot draw a term of {.arg formula}.",
      x = "Measurement error terms such as {.code me()} and autocorrelation
      terms such as {.code ar()} are not supported."
    ))
  }
  keep <- !prefix %in% c("r", "s", "zgp") & variables != "b_lroot_Intercept"
  return(variables[keep])
}

#' Fill in and check the true values of a formula
#' @param object An unsampled fit.
#' @param values The values given, by name.
#' @param simple The values of the other arguments, from
#'   [.edt_simple_values()].
#' @return The values with every name in [.edt_needed_values()].
#' @keywords internal
.edt_fill_values <- function(object, values, simple) {
  variables <- .edt_fit_variables(object)
  needed <- .edt_needed_values(variables)
  extra <- setdiff(names(values), variables)
  if (length(extra) > 0) {
    cli_abort(c(
      "{.arg values} has names that are not in the model.",
      x = "{.val {extra}} {?is/are} not a parameter of {.arg formula}.",
      i = "It takes {.val {needed}}."
    ))
  }
  # An argument gives a parameter that is only an intercept.
  spec <- object$family$epidisttree$spec
  bterms <- brms::brmsterms(object$formula)$dpars
  constant <- vapply(spec$dpars, function(dp) {
    return(length(all.vars(bterms[[dp]]$formula[[2]])) == 0)
  }, logical(1))
  constant <- constant & !.edt_intercepts(spec$dpars) %in% names(values)
  taken <- setdiff(simple$given, spec$dpars[constant])
  taken <- intersect(taken, spec$dpars)
  if (length(taken) > 0) {
    cli_abort(c(
      "{.arg formula} gives a parameter that another argument also gives.",
      x = "{.val {taken}} {?is/are} given twice.",
      i = "Give a parameter with a formula by {.arg values} alone. With a
      formula {.arg dpars} can give some of a delay's parameters."
    ))
  }
  filled <- simple$values[intersect(
    names(simple$values), spec$dpars[constant]
  )]
  filled <- mapply(
    .edt_link, filled, spec$links[match(names(filled), spec$dpars)]
  )
  names(filled) <- .edt_intercepts(names(filled))
  values <- c(values, filled[names(filled) %in% needed])
  lacking <- setdiff(needed, names(values))
  if (length(lacking) > 0) {
    rlang::abort(c(
      "`values` must give the true value of every parameter in `formula`.",
      i = paste0(
        "Copy these into `values = c(...)` and fill them in:\n",
        paste0("    ", .edt_describe_values(lacking, spec), collapse = "\n")
      )
    ))
  }
  return(values)
}

#' Names of the intercepts of distributional parameters in a fit
#' @param dpars Names of distributional parameters.
#' @return The names. That of `mu` is `b_Intercept`.
#' @keywords internal
.edt_intercepts <- function(dpars) {
  return(paste0(
    "b_", ifelse(dpars == "mu", "", paste0(dpars, "_")), "Intercept"
  ))
}

#' Lines that describe the true values to give
#' @param names Names of values.
#' @param spec Output of [.edt_dpar_spec()].
#' @return A line of R code for each, with its meaning as a comment.
#' @keywords internal
.edt_describe_values <- function(names, spec) {
  # The first delay's `mu` has no name in its variables.
  link <- vapply(names, function(nm) {
    rest <- sub("^[a-z]+_(.*__)?", "", nm)
    of <- spec$dpars[startsWith(rest, paste0(spec$dpars, "_"))]
    dpar <- if (length(of) > 0) of[1] else "mu"
    return(paste0(
      "`", dpar, "`, ", spec$links[match(dpar, spec$dpars)], " scale"
    ))
  }, character(1))
  what <- unname(.edt_value_meanings()[sub("[_[].*$", "", names)])
  what[endsWith(names, "_Intercept") & startsWith(names, "b_")] <- "intercept"
  plain <- names == make.names(names)
  shown <- ifelse(plain, names, paste0("\"", names, "\""))
  comma <- rep(c(", #", " #"), c(length(names) - 1L, 1L))
  return(paste0(shown, " = ", comma, " ", what, ", ", link))
}

#' Put a parameter on its link scale
#' @param x A value.
#' @param link Name of the link.
#' @return The value of the linear predictor.
#' @keywords internal
.edt_link <- function(x, link) {
  return(switch(link,
    identity = x,
    softplus = log(expm1(x)),
    stats::make.link(link)$linkfun(x)
  ))
}

#' Draw the group effects and basis coefficients of a formula
#' @param object An unsampled fit.
#' @param values True values, by name. Those of the group effects and basis
#'   coefficients it has are kept.
#' @return Every variable of the fit that has a value.
#' @keywords internal
.edt_draw_values <- function(object, values) {
  variables <- .edt_fit_variables(object)
  prefix <- sub("[_[].*$", "", variables)
  if ("b_lroot_Intercept" %in% variables) {
    values <- c(c(b_lroot_Intercept = 0), values)
  }
  z <- variables[prefix == "zgp"]
  s <- variables[prefix == "s"]
  drawn <- c(
    stats::setNames(stats::rnorm(length(z)), z),
    stats::setNames(
      stats::rnorm(length(s)) *
        values[sub("\\[.*$", "", sub("^s_", "sds_", s))],
      s
    ),
    .edt_draw_groups(object, values, variables[prefix == "r"])
  )
  return(c(values, drawn[!names(drawn) %in% names(values)]))
}

#' Draw group effects from their standard deviations and correlations
#' @inheritParams .edt_draw_values
#' @param variables Names of the group effects.
#' @return A named vector of `variables`.
#' @keywords internal
.edt_draw_groups <- function(object, values, variables) {
  out <- stats::setNames(rep(NA_real_, length(variables)), variables)
  ranef <- object$ranef
  for (id in unique(ranef$id)) {
    re <- as.data.frame(ranef)[ranef$id == id, ]
    group <- re$group[1]
    members <- attr(ranef, "levels")[[group]]
    of <- paste0(re$dpar, ifelse(nzchar(re$nlpar), "_", ""), re$nlpar)
    of <- sub("^_", "", of)
    coefs <- paste0(of, ifelse(nzchar(of), "_", ""), re$coef)
    n <- length(members)
    z <- matrix(stats::rnorm(n * nrow(re)), n)
    if (re$dist[1] == "student") {
      nu <- values[[paste0("df_", group)]]
      z <- z * sqrt(nu / stats::rchisq(n, nu))
    }
    # With `by`, each value of it has its own standard deviations.
    strata <- attr(members, "by")
    if (is.null(strata)) strata <- rep("", n)
    for (b in unique(strata)) {
      suffix <- if (nzchar(b)) paste0(":", re$by[1], gsub("\\s", "", b)) else ""
      term <- paste0(coefs, suffix)
      at <- which(strata == b)
      z[at, ] <- z[at, , drop = FALSE] %*%
        chol(.edt_group_cor(values, group, term)) %*%
        diag(values[paste0("sd_", group, "__", term)], nrow(re))
    }
    for (j in seq_len(nrow(re))) {
      prefix <- paste0("r_", group, if (nzchar(of[j])) "__", of[j], "[")
      out[startsWith(variables, prefix) &
        endsWith(variables, paste0(",", re$coef[j], "]"))] <- z[, j]
    }
  }
  return(out)
}

#' Correlation matrix of group effects from true values
#' @param values True values, by name.
#' @param group Name of the group.
#' @param term Names of its terms.
#' @return A matrix, with 0 where the model has no correlation.
#' @keywords internal
.edt_group_cor <- function(values, group, term) {
  out <- diag(length(term))
  for (j in seq_along(term)[-1]) {
    for (i in seq_len(j - 1L)) {
      rho <- values[paste0("cor_", group, "__", term[i], "__", term[j])]
      if (!is.na(rho)) out[i, j] <- out[j, i] <- rho
    }
  }
  return(out)
}

#' Give an unsampled fit true values as its one draw
#' @param object An unsampled fit.
#' @param values True values, by name.
#' @return A list with `object`, the fit with the draw, and `values`.
#' @keywords internal
.edt_truth_fit <- function(object, values) {
  dims <- lapply(values, function(x) integer(0))
  return(list(
    object = .edt_one_draw(object, dims, values), values = values
  ))
}

#' Parameters of each person from the one draw of a `brmsprep`
#' @param prep A `brmsprep` object with one draw.
#' @param n Number of people, whose rows come first.
#' @param days Number of days the root event can fall on.
#' @return A list, see [.edt_formula_truth()].
#' @keywords internal
.edt_person_pars <- function(prep, n, days) {
  info <- .edt_family_info(prep)
  spec <- info$spec
  rows <- seq_len(n)
  read <- function(dpar) {
    return(rep_len(.edt_get_dpar(prep, dpar, rows), n))
  }
  events <- function(dpar) {
    return(.edt_event_matrix(
      .edt_event_prob(prep, dpar, spec$offsets[[dpar]], rows), n,
      length(info$structure$events)
    ))
  }
  read_all <- function(dpars) {
    return(vapply(dpars, read, numeric(n)))
  }
  theta <- spec$error$theta[-1]
  lroot <- if ("lroot" %in% spec$dpars) {
    do.call(rbind, lapply(rows, function(i) .edt_root_curve(prep, i = i)))
  } else if ("pgrowth" %in% spec$dpars) {
    outer(read("pgrowth"), seq_len(days) - 1)
  }
  return(list(
    dpars = lapply(seq_along(spec$delay), function(k) {
      out <- lapply(spec$delay[[k]], read)
      names(out) <- epidist::epidist_family_dist(info$delays$dist[k])$dpars
      return(out)
    }),
    pmiss = events("pmiss"), perror = events("perror"),
    sizes = lapply(stats::setNames(nm = spec$error$sizes), read),
    theta = if (length(theta) > 0) {
      .edt_softmax_theta(matrix(read_all(theta), n))
    },
    lpp = if (length(spec$ppath) > 0) {
      .edt_row_log_softmax(cbind(0, matrix(read_all(spec$ppath), n)))
    },
    lroot = lroot,
    pgrowth = if ("pgrowth" %in% spec$dpars) read("pgrowth")
  ))
}

#' Data frames of the true values of a formula
#'
#' They are the matching draws of a fit whose one draw is the true values.
#' @param truth Output of [.edt_truth_fit()].
#' @return A list with `true_delays`, `true_probs`, `true_pathways` and
#'   `true_pars`, as in [simulate_epidisttree()].
#' @keywords internal
.edt_formula_true <- function(truth) {
  object <- truth$object
  spec <- object$family$epidisttree$spec
  index <- c(".row", ".chain", ".iteration", ".draw")
  # The moments describe a delay, so its parameters are left out.
  extra <- c("from", "to", "family", unique(unlist(lapply(
    object$family$epidisttree$delays$family, `[[`, "dpars"
  ))))
  bare <- function(x, drop = character(0)) {
    return(as.data.frame(x)[setdiff(names(x), c(index, drop))])
  }
  return(list(
    true_delays = bare(epidisttree_delay_summary_draws(object), extra),
    true_probs = bare(epidisttree_prob_draws(object)),
    true_pathways = if (length(spec$ppath) == 0) {
      data.frame(
        pathway = object$family$epidisttree$structure$pathways, prob = 1,
        stringsAsFactors = FALSE
      )
    } else if (!all(spec$ppath %in% names(object$formula$pfix))) {
      bare(epidisttree_pathway_draws(object))
    },
    true_pars = data.frame(
      variable = names(truth$values), value = unname(truth$values),
      stringsAsFactors = FALSE
    )
  ))
}

#' True values from the other arguments of the simulator
#' @param simple The values of the arguments, as built by
#'   [simulate_epidisttree()].
#' @param delays The delays, with families.
#' @param st The delay structure.
#' @param kinds The error families.
#' @return A list with `values`, on their natural scale and named by
#'   distributional parameter, `given`, the parameters the call gives, and
#'   `events`, the per-event offsets the probabilities need.
#' @keywords internal
.edt_simple_values <- function(simple, delays, st, kinds) {
  names_of <- .edt_delay_dpars(delays)
  values <- unlist(lapply(seq_len(nrow(delays)), function(k) {
    x <- unlist(simple$dpars[[k]])
    if (is.null(x)) {
      return(NULL)
    }
    fam <- epidist::epidist_family_dist(delays$dist[k])$dpars
    return(stats::setNames(x, names_of[[k]][match(names(x), fam)]))
  }))
  given <- c(simple$given, names(values))
  offsets <- .edt_offset_dpars(st$events)
  events <- character(0)
  for (nm in names(offsets)) {
    p <- simple[[nm]]
    if (length(p) > 1L) {
      # With 0.5 for the shared value, each offset is its event's log-odds.
      p <- stats::qlogis(.edt_per_event(p, st$events, nm))
      values[offsets[[nm]]] <- p
      events <- c(events, offsets[[nm]])
      p <- 0.5
    }
    values[nm] <- p
  }
  values[names(simple$sizes)] <- simple$sizes
  values["pgrowth"] <- simple$pgrowth
  theta <- .edt_error_dpars(kinds)$theta[-1]
  values[theta] <- log(simple$theta[-1] / simple$theta[1])
  probs <- simple$pathway_probs
  values[.edt_ppath_dpars(st$pathways)] <- log(probs[-1] / probs[1])
  return(list(values = values, given = given, events = events))
}
