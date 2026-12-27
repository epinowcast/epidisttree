#' Default priors of the `epidisttree` model
#'
#' The one place the model's default priors are set, on the link scale of
#' each parameter. They are listed in [as_epidist_tree_model()].
#' @return A named list, of prior strings but for `lroot_growth`: `delay_mu`,
#'   `delay_other`, `perror`, `errorscale`, `errorsd`, `errortheta` (each mixing
#'   weight), `pmiss`, `offset` (each per-event offset of `perror` and `pmiss`),
#'   `ppath` (each pathway probability parameter), `pgrowth`, `lroot_growth`,
#'   the standard deviation of the root curve's growth in a day (see
#'   [.edt_growth_sd()]), and `lroot_sds`.
#' @keywords internal
.edt_priors <- function() {
  return(list(
    delay_mu = "normal(1.5, 1)",
    delay_other = "normal(0, 1)",
    perror = "normal(-3, 1)",
    errorscale = "normal(log(3), 0.5)",
    errorsd = "normal(log(3), 0.5)",
    errortheta = "logistic(0, 1)",
    pmiss = "normal(-2, 1.5)",
    offset = "normal(0, 1)",
    ppath = "logistic(0, 1)",
    pgrowth = "normal(0, 0.25)",
    lroot_growth = 0.15,
    lroot_sds = "normal(0, 1)"
  ))
}

#' Default priors for the `epidisttree` model
#'
#' The priors of every delay's parameters, the error and missingness
#' probabilities and their offsets, the error family, and `pgrowth` and the
#' root curve where the model has them. They are listed in
#' [as_epidist_tree_model()]. Change them with the `prior` argument of
#' [epidist::epidist()].
#'
#' @inheritParams epidist::epidist_model_prior
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... Not used.
#' @returns A `brmsprior` object.
#' @family epidisttree_model
#' @method epidist_model_prior epidist_tree_model
#' @importFrom epidist epidist_model_prior
#' @export
epidist_model_prior.epidist_tree_model <- function(data, formula, ...) {
  spec <- .edt_dpar_spec(data)
  defaults <- .edt_priors()
  intercept <- function(dpar, prior = defaults[[dpar]]) {
    return(brms::prior_string(prior, class = "Intercept", dpar = dpar))
  }
  # Every offset gets a prior here. epidist drops the priors of those the
  # formula fixes.
  prior <- c(
    list(
      .edt_delay_priors(attr(data, "delays")), intercept("perror"),
      intercept("pmiss")
    ),
    lapply(spec$error$sizes, intercept),
    lapply(spec$error$theta[-1], intercept, prior = defaults$errortheta),
    lapply(unlist(spec$offsets), intercept, prior = defaults$offset),
    lapply(spec$ppath, intercept, prior = defaults$ppath)
  )
  if ("pgrowth" %in% spec$dpars) {
    prior <- c(prior, list(intercept("pgrowth")))
  }
  if ("lroot" %in% spec$dpars) {
    prior <- c(
      prior, .edt_curve_priors(formula, defaults$lroot_sds),
      .edt_growth_priors(data, formula)
    )
  }
  return(Reduce(`+`, prior))
}

#' Stop when a default prior is on another link than it was made for
#'
#' The default priors of the delays are on the link scale of each parameter,
#' for the links a family has when it is given by name. A parameter with a
#' prior from the user can have any link.
#' @param delays The delays with their families, from [.edt_set_families()].
#' @param prior The `brmsprior` of the fit, whose default priors have the
#'   `source` `"model"`, or `NULL` when it is not known.
#' @return `NULL`, invisibly, or an error naming the parameters.
#' @keywords internal
.edt_check_prior_links <- function(delays, prior) {
  if (is.null(prior)) {
    return(invisible(NULL))
  }
  default <- unique(prior$dpar[prior$source == "model"])
  default[!nzchar(default)] <- "mu"
  dpars <- .edt_delay_dpars(delays)
  wrong <- lapply(seq_along(dpars), function(k) {
    family <- delays$family[[k]]
    suited <- .edt_family(.edt_brmsfamily(delays$dist[k]))
    links <- c(family$link, family$other_links)
    expected <- c(suited$link, suited$other_links)
    at <- links != expected & dpars[[k]] %in% default
    return(data.frame(
      dpar = dpars[[k]][at], link = links[at], expected = expected[at],
      family = rep(.edt_family_call(delays$dist[k]), sum(at))
    ))
  })
  wrong <- do.call(rbind, wrong)
  if (nrow(wrong) == 0) {
    return(invisible(NULL))
  }
  items <- sprintf(
    "{.code {wrong$dpar[%1$d]}} has the {.val {wrong$link[%1$d]}} link, and
    its default prior is for {.val {wrong$expected[%1$d]}}.",
    seq_len(nrow(wrong))
  )
  cli_abort(c(
    "The default priors do not suit the links of the delay families.",
    stats::setNames(items, rep("x", length(items))),
    i = "Use {.code {unique(wrong$family)}}, or give {.code {wrong$dpar}}
    your own {.arg prior}."
  ))
}

#' The code for a delay family with the links its default priors are for
#' @param name The name of the family.
#' @return A string.
#' @keywords internal
.edt_family_call <- function(name) {
  return(switch(name,
    gamma = "Gamma(link = \"log\")",
    gengamma = "epidist::gengamma()",
    paste0("brms::", name, "()")
  ))
}

#' Say which covariate effects on the offsets have a flat prior
#'
#' `brms` gives a covariate effect a flat prior unless the user sets one.
#' The effects of `pmiss`, `perror` and the pathway probabilities can then
#' have an improper posterior, so a fit names them in one message.
#' [epidist::epidist()] passes the prior the fit will use to
#' [epidist::epidist_stancode()], whose methods call this.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param formula The model formula.
#' @param args The `...` of the method. Nothing is said when it has no
#'   `prior`, as the prior of the fit is then not known.
#' @return `NULL`, called for its message, which has the class
#'   `epidisttree_flat_prior`.
#' @keywords internal
.edt_inform_flat_prior <- function(data, formula, args) {
  if (!"prior" %in% names(args)) {
    return(invisible(NULL))
  }
  flat <- .edt_flat_effects(data, formula, args$prior, args$data2)
  if (nrow(flat) == 0) {
    return(invisible(NULL))
  }
  # A parameter of a non-linear formula is set by `nlpar`.
  arg <- if (nzchar(flat$dpar[1])) "dpar" else "nlpar"
  owner <- paste0(flat$dpar, flat$nlpar)
  coefs <- split(flat$coef, factor(owner, unique(owner)))
  items <- sprintf(
    "{.code {names(coefs)[%1$d]}}: {.val {coefs[[%1$d]]}}",
    seq_along(coefs)
  )
  shapes <- intersect(flat$nlpar, .edt_nlpars(formula$pforms, "lroot"))
  cli_inform(c(
    "Some covariate effects have no prior set, so their prior is flat.",
    stats::setNames(items, rep("*", length(items))),
    if (length(shapes) > 0) {
      c("!" = "The root curve uses {.code {shapes}}, so the posterior may be
        improper.")
    },
    i = "Set one with the {.arg prior} argument, for example
    {.code brms::prior(normal(0, 1), class = \"b\", {arg} = \"{owner[1]}\")}."
  ), class = "epidisttree_flat_prior")
  return(invisible(NULL))
}

#' The covariate effects on the offsets with a flat prior
#'
#' The effects are the `class = "b"` coefficients that `brms` lists for
#' `pmiss`, `perror`, their offsets and the pathway probabilities, and for
#' the parameters of their non-linear formulas and of a non-linear root
#' curve. A prior on a coefficient or on every coefficient of its parameter
#' counts.
#' @inheritParams .edt_inform_flat_prior
#' @param prior A `brmsprior`, or `NULL` for none.
#' @param data2 The `data2` given to [brms::brm()], or `NULL`.
#' @return The rows of [brms::default_prior()] of the effects, as a data
#'   frame.
#' @keywords internal
.edt_flat_effects <- function(data, formula, prior, data2 = NULL) {
  spec <- .edt_dpar_spec(data)
  forms <- formula$pforms
  dpars <- intersect(
    c("pmiss", "perror", unlist(spec$offsets), unlist(spec$ppath)),
    names(forms)
  )
  nlpars <- .edt_nlpars(forms, c(dpars, "lroot"))
  covariates <- unlist(lapply(forms[c(dpars, nlpars)], function(f) {
    return(all.vars(f[[3]]))
  }))
  if (length(covariates) == 0 && length(nlpars) == 0) {
    return(data.frame())
  }
  known <- as.data.frame(
    brms::default_prior(formula, data = data, data2 = data2)
  )
  own <- known$dpar %in% dpars & known$coef != "Intercept"
  found <- known[
    known$class == "b" & nzchar(known$coef) & (own | known$nlpar %in% nlpars), ,
    drop = FALSE
  ]
  set <- known
  if (!is.null(prior)) {
    set <- rbind(set, as.data.frame(prior)[names(known)])
  }
  set <- set[set$class == "b" & !set$prior %in% c("", NA), , drop = FALSE]
  key <- function(p, coef = p$coef) {
    return(paste(p$dpar, p$nlpar, coef, sep = "\r"))
  }
  has <- key(found) %in% key(set) | key(found, "") %in% key(set)
  return(found[!has, , drop = FALSE])
}

#' The parameters of non-linear formulas
#' @param forms The named formulas of a model, its `pforms`.
#' @param from Names of the formulas to start from.
#' @return The names of the formulas that those of `from` use, directly or
#'   through another non-linear formula.
#' @keywords internal
.edt_nlpars <- function(forms, from) {
  found <- character(0)
  while (length(from) > 0) {
    nl <- Filter(function(f) isTRUE(attr(f, "nl")), forms[from])
    used <- unlist(lapply(nl, function(f) {
      return(all.vars(f[[3]]))
    }))
    from <- setdiff(intersect(used, names(forms)), found)
    found <- c(found, from)
  }
  return(found)
}
