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
.edt_formula_truth <- function(data, delays, formula, values, family, error,
                               simple, start, end, max_delay,
                               data2 = NULL) {
  assert_numeric(values, finite = TRUE, null.ok = TRUE)
  assert_list(data2, names = "unique", null.ok = TRUE)
  if (length(values) > 0) {
    assert_names(names(values), type = "unique", .var.name = "names(values)")
  }
  family <- .edt_brmsfamily(family)
  family$error <- error
  if (!inherits(formula, "brmsformula")) formula <- brms::bf(formula)
  st <- .edt_delay_structure(delays)
  used <- unlist(lapply(c(list(formula$formula), formula$pforms), all.vars))
  if ("pathway" %in% used && length(st$pathways) > 1L &&
    is.null(data[["pathway"]])) {
    cli_abort("{.arg formula} uses the pathway, so {.arg data} needs a
              {.field pathway} column.")
  }
  simple <- .edt_simple_values(simple, delays, st, error)
  if ("lroot" %in% names(formula$pforms) && "pgrowth" %in% simple$given) {
    cli_abort(
      "{.arg formula} gives the root curve, so leave out {.arg pgrowth}."
    )
  }
  for (nm in setdiff(simple$events, names(formula$pforms))) {
    formula <- formula + brms::lf(stats::reformulate("1", nm))
  }
  fit <- .edt_unsampled_fit(
    data, delays, formula, family, start, end, max_delay, data2
  )
  values <- .edt_fill_values(fit, values, simple)
  object <- .edt_one_draw(fit$object, .edt_draw_values(fit, values))
  # These warnings are about a posterior.
  return(suppressWarnings(
    c(
      .edt_person_pars(
        .edt_prepare(object, fit$rows)$prep, nrow(data),
        as.integer(end - start) + 1L
      ),
      list(true = .edt_formula_true(object))
    ),
    classes = c(
      "epidisttree_delay_tail", "epidisttree_error_reach",
      "epidisttree_wrong_mode"
    )
  ))
}

#' Build a model to simulate from, without sampling
#'
#' The parameters do not depend on the dates, so every person has the first
#' day as their root date and no other date.
#' @inheritParams .edt_formula_truth
#' @return A list with `object`, the unsampled fit, `rows`, the model's data
#'   with a row for each person, and `variables`, the names of the variables
#'   the fit would have.
#' @keywords internal
.edt_unsampled_fit <- function(data, delays, formula, family, start, end,
                               max_delay = 30, data2 = NULL) {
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
  object <- suppressWarnings(suppressMessages(epidist::epidist(
    rows,
    formula = formula, family = family, data2 = data2, empty = TRUE
  )), classes = "epidisttree_error_reach")
  return(list(
    object = object, rows = rows, variables = .edt_fit_variables(object)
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
  # `brms::default_prior()` lists the parameters without their sizes, or the
  # names of correlations and smooth slopes in a fit. `brms::rename_pars()`
  # gives those, but only from the variables of the Stan code.
  sdata <- brms::standata(object)
  decl <- unlist(lapply(
    c("parameters", "transformed parameters", "generated quantities"),
    .edt_parameter_declarations,
    code = object$model
  ))
  decl <- trimws(sub("=.*$", "", grep(
    "^(array|real|vector|matrix|simplex|(cholesky_factor_)?corr)", decl,
    value = TRUE
  )))
  dims <- lapply(decl, function(x) {
    return(as.integer(unlist(
      .edt_declared_dims(x, sdata)
    )))
  })
  return(stats::setNames(dims, sub("^.*[^A-Za-z_0-9]", "", decl)))
}

#' Give an unsampled fit one draw
#' @param object An unsampled fit.
#' @param values The draw, one named value for each element.
#' @param dims Dimensions of the variables, by name, as in
#'   [.edt_stan_dims()]. By default each value is a scalar.
#' @return `object` with the draw.
#' @keywords internal
.edt_one_draw <- function(object, values,
                          dims = lapply(values, function(x) integer(0))) {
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
    .edt_one_draw(object, values, dims)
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
    simo = "share of the steps of a monotonic term, all summing to one,",
    sd = "standard deviation of the group effects",
    cor = "correlation of the group effects",
    df = "degrees of freedom of the group effects",
    sds = "standard deviation of a smooth",
    sdgp = "standard deviation of a Gaussian process",
    lscale = "length scale of a Gaussian process"
  ))
}

#' The true values a user has to give, with their meanings
#'
#' Group effects and the coefficients of smooths and Gaussian processes are
#' drawn. The root curve is a share of each day, so its intercept has no
#' effect.
#' @param fit Output of [.edt_unsampled_fit()].
#' @return A data frame with `variable` and `description`. It aborts on a
#'   term with a hidden value for each row, such as `me()`.
#' @keywords internal
.edt_needed_values <- function(fit) {
  meanings <- .edt_value_meanings()
  drawn <- c("r", "s", "zgp")
  prefix <- sub("[_[].*$", "", fit$variables)
  if (!all(prefix %in% c(names(meanings), drawn))) {
    cli_abort(c(
      "{.fn simulate_epidisttree} cannot draw a term of {.arg formula}.",
      x = "Measurement error terms such as {.code me()} and autocorrelation
      terms such as {.code ar()} are not supported."
    ))
  }
  keep <- !prefix %in% drawn & fit$variables != "b_lroot_Intercept"
  variable <- fit$variables[keep]
  prefix <- prefix[keep]
  what <- unname(meanings[prefix])
  what[prefix == "b" & endsWith(variable, "_Intercept")] <- "intercept"
  spec <- fit$object$family$epidisttree$spec
  of <- vapply(sub("^[a-z]+_(.*__)?", "", variable), function(x) {
    dpar <- spec$dpars[startsWith(x, paste0(spec$dpars, "_"))]
    # The first delay's `mu` has no name in its variables.
    return(c(dpar, "mu")[1])
  }, character(1))
  on <- paste0(", ", spec$links[match(of, spec$dpars)], " scale")
  on[of %in% unlist(spec$offsets)] <- ", added to the log-odds"
  on[prefix %in% c("simo", "cor", "df", "lscale")] <- ""
  return(data.frame(
    variable = variable,
    description = paste0(what, " for ", .edt_dpar_label(fit$object, of), on),
    stringsAsFactors = FALSE
  ))
}

#' Names of parameters with the delay each is for
#' @param object An unsampled fit.
#' @param dpars Names of distributional parameters.
#' @return Labels such as `"mu of onset to report"`, and the names of the
#'   parameters that are not of a delay.
#' @keywords internal
.edt_dpar_label <- function(object, dpars) {
  delays <- object$family$epidisttree$delays
  of <- .edt_delay_dpars(delays)
  k <- rep(seq_along(of), lengths(of))[match(dpars, unlist(of))]
  base <- unlist(lapply(delays$family, `[[`, "dpars"))[
    match(dpars, unlist(of))
  ]
  label <- .edt_delay_labels(delays)
  # Delays between the same events are told apart by their pathways.
  repeated <- label$delay %in% label$delay[duplicated(label$delay)]
  name <- ifelse(repeated, .edt_delay_label(label), label$delay)
  return(ifelse(is.na(k), dpars, paste(base, "of", name[k])))
}

#' Check that true values are possible
#' @param values The values given, by name.
#' @return `NULL`, or an error naming a value that is not possible.
#' @keywords internal
.edt_check_values <- function(values) {
  prefix <- sub("[_[].*$", "", names(values))
  limits <- list(
    sd = c(0, Inf), sds = c(0, Inf), sdgp = c(0, Inf), lscale = c(1e-8, Inf),
    df = c(1, Inf), cor = c(-1, 1), simo = c(0, 1)
  )
  for (i in which(prefix %in% names(limits))) {
    lim <- limits[[prefix[i]]]
    assert_number(
      values[[i]],
      lower = lim[1], upper = lim[2], .var.name = names(values)[i]
    )
  }
  shares <- values[prefix == "simo"]
  total <- tapply(shares, sub("\\[.*$", "", names(shares)), sum)
  wrong <- names(total)[abs(total - 1) > 1e-6]
  if (length(wrong) > 0) {
    cli_abort("The values of {.val {wrong}} must sum to one.")
  }
  return(invisible(NULL))
}

#' Fill in and check the true values of a formula
#' @inheritParams .edt_needed_values
#' @param values The values given, by name.
#' @param simple The values of the other arguments, from
#'   [.edt_simple_values()].
#' @return The values with every name in [.edt_needed_values()].
#' @keywords internal
.edt_fill_values <- function(fit, values, simple) {
  needed <- .edt_needed_values(fit)
  extra <- setdiff(names(values), fit$variables)
  if (length(extra) > 0) {
    cli_abort(c(
      "{.arg values} has names that are not in the model.",
      x = "{.val {extra}} {?is/are} not a parameter of {.arg formula}.",
      i = "It takes {.val {needed$variable}}."
    ))
  }
  # An argument gives a parameter that is only an intercept.
  spec <- fit$object$family$epidisttree$spec
  bterms <- brms::brmsterms(fit$object$formula)$dpars
  fixed <- names(fit$object$formula$pfix)
  constant <- vapply(spec$dpars, function(dp) {
    return(!dp %in% fixed && length(all.vars(bterms[[dp]]$formula[[2]])) == 0)
  }, logical(1))
  constant <- constant & !.edt_intercepts(spec$dpars) %in% names(values)
  taken <- setdiff(simple$given, spec$dpars[constant])
  taken <- intersect(taken, c(spec$dpars, fixed))
  if (length(taken) > 0) {
    cli_abort(c(
      "{.arg formula} gives a parameter that another argument also gives.",
      x = "Given twice: {.val {(.edt_dpar_label(fit$object, taken))}}.",
      i = "Leave the parameter out of the other argument, or a delay out of
      {.arg mean} and {.arg sd}. {.arg dpars} can give a delay's other
      parameters."
    ))
  }
  filled <- simple$values[intersect(
    names(simple$values), spec$dpars[constant]
  )]
  filled <- mapply(
    .edt_link, filled, spec$links[match(names(filled), spec$dpars)]
  )
  names(filled) <- .edt_intercepts(names(filled))
  values <- c(values, filled[names(filled) %in% needed$variable])
  lacking <- needed[!needed$variable %in% names(values), ]
  if (nrow(lacking) > 0) {
    nm <- lacking$variable
    quoted <- nm != make.names(nm)
    nm[quoted] <- paste0("\"", nm[quoted], "\"")
    comma <- rep(c(", #", " #"), c(length(nm) - 1L, 1L))
    rlang::abort(c(
      "`values` must give the true value of every parameter in `formula`.",
      i = paste0(
        "Copy these into `values = c(...)` and fill them in:\n",
        paste0(
          "    ", nm, " = ", comma, " ", lacking$description,
          collapse = "\n"
        )
      )
    ))
  }
  .edt_check_values(values)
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
#' @inheritParams .edt_needed_values
#' @param values True values, by name. Those of the group effects and basis
#'   coefficients it has are kept.
#' @return Every variable of the fit that has a value.
#' @keywords internal
.edt_draw_values <- function(fit, values) {
  of <- function(prefix) {
    return(fit$variables[startsWith(fit$variables, prefix)])
  }
  root <- of("b_lroot_Intercept")
  z <- of("zgp_")
  s <- of("s_")
  ranef <- fit$object$ranef
  # The Stan data have the root of each known covariance.
  known <- if (any(nzchar(ranef$cov))) brms::standata(fit$object)
  s_sd <- values[sub("\\[.*$", "", sub("^s_", "sds_", s))]
  drawn <- c(
    stats::setNames(rep(0, length(root)), root),
    stats::setNames(stats::rnorm(length(z)), z),
    stats::setNames(stats::rnorm(length(s)) * s_sd, s),
    .edt_draw_groups(ranef, values, of("r_"), known)
  )
  return(c(values, drawn[!names(drawn) %in% names(values)]))
}

#' Draw group effects from their standard deviations and correlations
#'
#' `brms` can draw them for new levels, but afresh for each prediction, so a
#' person's delays and the true values would not share them. A known
#' covariance of the levels is applied where the Stan code of `brms` does. That
#' is before the standard deviations of `by`, unless the effects of a level are
#' correlated.
#' @param ranef The table of group effects of a `brmsfit`.
#' @inheritParams .edt_draw_values
#' @param variables Names of the group effects.
#' @param known A list with the Cholesky factor of each known covariance, named
#'   `Lcov_` and the `id` of its effects, such as the Stan data.
#' @return A named vector of `variables`.
#' @keywords internal
.edt_draw_groups <- function(ranef, values, variables, known = NULL) {
  out <- stats::setNames(rep(NA_real_, length(variables)), variables)
  for (id in unique(ranef$id)) {
    re <- as.data.frame(ranef)[ranef$id == id, ]
    group <- re$group[1]
    members <- attr(ranef, "levels")[[group]]
    of <- paste0(re$dpar, ifelse(nzchar(re$nlpar), "_", ""), re$nlpar)
    of <- sub("^_", "", of)
    coefs <- paste0(of, ifelse(nzchar(of), "_", ""), re$coef)
    n <- length(members)
    z <- matrix(stats::rnorm(n * nrow(re)), n)
    student <- if (re$dist[1] == "student") {
      nu <- values[[paste0("df_", group)]]
      sqrt(nu / stats::rchisq(n, nu))
    }
    root_cov <- known[[paste0("Lcov_", id)]]
    correlated <- nrow(re) > 1L && re$cor[1]
    if (!is.null(root_cov) && !correlated) z <- root_cov %*% z
    # With `by`, each value of it has its own standard deviations.
    strata <- attr(members, "by")
    if (is.null(strata)) strata <- rep("", n)
    for (b in unique(strata)) {
      suffix <- if (nzchar(b)) paste0(":", re$by[1], gsub("\\s", "", b)) else ""
      term <- paste0(coefs, suffix)
      at <- which(strata == b)
      rho <- outer(term, term, function(x, y) {
        return(values[paste0("cor_", group, "__", x, "__", y)])
      })
      rho[is.na(rho)] <- 0
      root <- tryCatch(
        chol(rho + t(rho) + diag(nrow(re))),
        error = function(e) {
          return(cli_abort(
            "The correlations of {.val {group}} in {.arg values} are not
            possible together."
          ))
        }
      )
      z[at, ] <- z[at, , drop = FALSE] %*% root %*%
        diag(values[paste0("sd_", group, "__", term)], nrow(re))
    }
    if (!is.null(root_cov) && correlated) z <- root_cov %*% z
    if (!is.null(student)) z <- student * z
    for (j in seq_len(nrow(re))) {
      prefix <- paste0("r_", group, if (nzchar(of[j])) "__", of[j], "[")
      out[startsWith(variables, prefix) &
        endsWith(variables, paste0(",", re$coef[j], "]"))] <- z[, j]
    }
  }
  return(out)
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
#' @param object A fit whose one draw is the true values.
#' @return A list with `true_delays`, `true_probs`, `true_pathways` and
#'   `true_pars`, as in [simulate_epidisttree()].
#' @keywords internal
.edt_formula_true <- function(object) {
  values <- unlist(object$fit@sim$samples[[1]])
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
      variable = names(values), value = unname(values),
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
