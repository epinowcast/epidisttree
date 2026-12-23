#' Default priors of the `epidisttree` model
#'
#' The one place the model's default priors are set, on the link scale of
#' each parameter. They are listed in [as_epidist_tree_model()].
#' @return A named list of prior strings: `delay_mu`, `delay_other`,
#'   `perror`, `errorscale`, `errorsd`, `errortheta` (each mixing weight),
#'   `pmiss`, `offset` (each per-event offset of `perror` and `pmiss`),
#'   `ppath` (each pathway probability parameter), `pgrowth` and
#'   `lroot_sds`.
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
    prior <- c(prior, .edt_curve_priors(formula, defaults$lroot_sds))
  }
  return(Reduce(`+`, prior))
}
