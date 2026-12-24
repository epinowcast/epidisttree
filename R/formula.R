#' The terms of one parameter's formula by type
#' @param f The formula of a parameter, such as `lroot ~ s(root_day)`.
#' @return The formula as [brms::brmsterms()] splits it. `fe` holds the fixed
#'   effects. `sm`, `re`, `sp` and `gp` are there only with smooths, group
#'   effects, special effects such as `mo()`, and Gaussian processes.
#' @keywords internal
.edt_formula_parts <- function(f) {
  # brms does not know the names of this family's parameters.
  f[[2]] <- quote(sigma)
  return(brms::brmsterms(brms::bf(y ~ 1, f))$dpars$sigma)
}

#' Parameters fixed unless the formula names them
#'
#' The one list of distributional parameters that are fixed at a value
#' unless the model formula frees them. [.edt_fix_dpars()] applies it when
#' the formula is built. Each per-event offset of `perror` and `pmiss` is
#' fixed at `0`, and freed by a formula of its own. When every row has
#' `obs_date = Inf`, `pmiss` is fixed at `0.5` too (see
#' [.edt_uncensored()]), and freed by a formula for it or for any of its
#' offsets. Add a parameter here to make it optional in the same way.
#' @param data An `epidist_tree_model`.
#' @return A named list, one element per parameter, each a list with
#'   `value`, the value it is fixed at, and `freed_by`, the parameters whose
#'   formulas free it.
#' @keywords internal
.edt_fixed_dpars <- function(data) {
  offsets <- unlist(
    .edt_offset_dpars(attr(data, "structure")$events),
    use.names = FALSE
  )
  out <- lapply(offsets, function(dp) {
    return(list(value = 0, freed_by = dp))
  })
  names(out) <- offsets
  # The pathway probabilities only enter the model when some row has more
  # than one possible pathway, or a formula names one of them. Naming one
  # frees them all, so they stay a softmax over every pathway.
  ppath <- .edt_ppath_dpars(attr(data, "structure")$pathways)
  if (!isTRUE(attr(data, "edt_open"))) {
    for (dp in ppath) {
      out[[dp]] <- list(value = 0, freed_by = ppath)
    }
  }
  # With nothing censored pmiss does not depend on the true dates, so it is
  # fixed unless something needs it. Naming an offset frees it, so the
  # offset has a rate to shift. The pathway probabilities need it too when
  # pathways differ in length: an open row's pathways leave different
  # numbers of events unrecorded, and every row is normalised by each
  # pathway's chance of a recorded date. So it is free whenever they are.
  if (.edt_uncensored(data) && !isTRUE(attr(data, "edt_open"))) {
    pmiss_offsets <- .edt_offset_dpars(attr(data, "structure")$events)$pmiss
    out$pmiss <- list(
      value = 0.5, freed_by = c("pmiss", pmiss_offsets, ppath)
    )
  }
  return(out)
}

#' Whether no row of a line list is censored
#'
#' A row is censored unless its observation time is `Inf`, set by
#' `obs_date = Inf`. With no row censored `pmiss` only adds a constant to
#' the log likelihood,
#' so the value it is fixed at does not matter. The model vignette's
#' missingness section shows why.
#' @param data An `epidist_tree_model`.
#' @return `TRUE` when every row has `obs_date = Inf` and no last contact date.
#' @keywords internal
.edt_uncensored <- function(data) {
  return(all(.edt_is_inf(data$edt_tobs) & .edt_is_inf(data$edt_tcens)))
}

#' Fix parameters unless the formula frees them
#'
#' A parameter in `fixed` is fixed at its value unless the formula gives it
#' a formula or a value of its own, or a parameter that frees it has a
#' formula or is fixed at a value other than its default.
#' @param formula The model formula.
#' @param fixed A list as returned by [.edt_fixed_dpars()].
#' @return The formula, with each parameter it does not free in `pfix`. Its
#'   `edt_defaults` attribute names the parameters fixed here, which
#'   [summary.epidist_fit()] does not print.
#' @keywords internal
.edt_fix_dpars <- function(formula, fixed) {
  frees <- function(dpar) {
    value <- formula$pfix[[dpar]]
    default <- fixed[[dpar]]$value
    return(
      !is.null(formula$pforms[[dpar]]) ||
        (!is.null(value) && !isTRUE(value == default))
    )
  }
  added <- character(0)
  for (dpar in names(fixed)) {
    given <- !is.null(formula$pforms[[dpar]]) ||
      !is.null(formula$pfix[[dpar]])
    if (!given && !any(vapply(fixed[[dpar]]$freed_by, frees, logical(1)))) {
      formula$pfix[[dpar]] <- fixed[[dpar]]$value
      added <- c(added, dpar)
    }
  }
  attr(formula, "edt_defaults") <- added
  return(formula)
}

#' Parameters of a fit that the model fixed, not the user
#'
#' `update()` with a formula drops the `edt_defaults` attribute of
#' [.edt_fix_dpars()], so they are then read from the family's store.
#' @param object A fit, or a list with its `formula` and `family`.
#' @return The names of the parameters, or `NULL`.
#' @keywords internal
.edt_default_dpars <- function(object) {
  # The attribute is this formula's own.
  return(
    attr(object$formula, "edt_defaults") %||% object$family$edt_store$defaults
  )
}

#' Whether a fixed parameter value is zero
#'
#' The one test of whether an offset is fixed at zero, used by the Stan
#' code and by post-processing, so both skip the same offsets.
#' @param x A fixed value, or `NULL` for a parameter that is not fixed.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_is_zero <- function(x) {
  return(is.numeric(x) && length(x) > 0 && all(x == 0))
}

#' Parameters a `epidisttree` model fixes
#'
#' @param data An `epidist_tree_model`. Its `edt_fixed` attribute,
#'   set by [epidist::epidist_transform_data()] from the formula, holds the
#'   parameters fixed and their values. Without it, the defaults of
#'   [.edt_fixed_dpars()] are used, as for a formula that frees none.
#' @return A named list of fixed values.
#' @keywords internal
.edt_fixed <- function(data) {
  fixed <- attr(data, "edt_fixed")
  if (is.null(fixed)) {
    fixed <- lapply(.edt_fixed_dpars(data), `[[`, "value")
  }
  return(fixed)
}

#' Define the model-specific component of the `epidisttree` custom formula
#'
#' Adds the variables the likelihood reads from the data, and fixes the
#' distributional parameters the formula leaves out, such as offsets it does
#' not name.
#'
#' @inheritParams epidist::epidist_formula_model
#' @param ... Not used.
#' @returns A `brmsformula` object.
#' @family epidisttree_model
#' @method epidist_formula_model epidist_tree_model
#' @importFrom epidist epidist_formula_model
#' @export
epidist_formula_model.epidist_tree_model <- function(data, formula,
                                                     ...) {
  .edt_check_main_formula(formula, attr(data, "delays"))
  vint <- toString(.edt_vint_cols(attr(data, "structure")))
  # Only the left-hand side is set, as `update()` would expand the terms of a
  # non-linear formula.
  main <- formula$formula
  main[[3]] <- main[[length(main)]]
  main[[2]] <- str2lang(paste0("y | vreal(n) + vint(", vint, ")"))
  formula$formula <- main
  formula <- .edt_fix_dpars(formula, .edt_fixed_dpars(data))
  if (.edt_smooth_curve(data)) {
    if (is.null(formula$pforms$lroot)) {
      default <- .edt_default_lroot(as.numeric(attr(data, "edt_W")))
      formula <- formula + brms::lf(default)
    }
    .edt_check_curve_day(formula)
    formula <- .edt_inline_curve_vars(formula, data)
  }
  # The fit takes its family from here. Its own store keeps what the fit needs
  # for a refit from other models built with the same family.
  if (!is.null(formula$family)) {
    formula$family$edt_store <- new.env(parent = emptyenv())
  }
  return(formula)
}

#' Check that the main formula is not another delay's parameter
#'
#' The left-hand side of the main formula is the first delay's `mu`.
#' A formula such as `bf(muhosp ~ x)` would put `x` on that `mu` and leave
#' `muhosp` as `~ 1`, so it is an error. A parameter of a later delay is a
#' family parameter followed by the delay's name. The parameter of another delay
#' takes its own formula, added with [brms::lf()].
#' @param formula The model's formula.
#' @param delays The `epidisttree_delays` object of the data.
#' @return `NULL`, invisibly. It aborts when the left-hand side names a
#'   parameter of a delay after the first.
#' @keywords internal
.edt_check_main_formula <- function(formula, delays) {
  lhs <- formula$formula[[2]]
  if (!is.symbol(lhs)) {
    return(invisible(NULL))
  }
  resp <- as.character(lhs)
  later <- delays$name[-1]
  # The family's parameters when the delays have one, and those of the
  # families epidist supports otherwise.
  base <- if (is.null(delays$family)) {
    c("mu", "sigma", "shape", "phi", "nu")
  } else {
    unique(unlist(lapply(delays$family, `[[`, "dpars")))
  }
  named <- later[vapply(
    later, function(k) resp %in% paste0(base, k), logical(1)
  )]
  if (length(named) > 0) {
    cli_abort(c(
      "The main formula names {.code {resp}}, a parameter of the
      {.val {named[1]}} delay.",
      x = "A formula such as {.code bf({resp} ~ x)} puts {.code x} on the
      first delay's {.code mu}, not on {.code {resp}}.",
      i = "Use {.code bf(mu ~ 1) + lf({resp} ~ x)} instead."
    ))
  }
  return(invisible(NULL))
}
