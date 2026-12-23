#' Summarise a fit
#'
#' The summary of `brms`, without what the package fixes when the fit is of an
#' `epidisttree` model. A parameter that is fixed because the model formula
#' does not name it has no line in the printed formula and no row in the
#' tables. Nor does the intercept of the root curve, which is fixed at zero
#' as the level of the curve has no effect. A value fixed in the model formula
#' or by a prior is kept.
#'
#' It warns when a chain treats nearly every date as wrong, as
#' [epidisttree_check_fit()] does. R-hat does not show this when every chain
#' treats them so. The check reads the draws, so it adds to the time taken.
#'
#' The printed formula shows the variables the likelihood reads from the data
#' as `vint(...)`. The formula and the draws in the fit are complete.
#' @param object A fit from [epidist::epidist()].
#' @param ... Passed to the `summary()` method of `brms` fits.
#' @return A `brmssummary` object.
#' @family epidisttree_model
#' @method summary epidist_fit
#' @export
summary.epidist_fit <- function(object, ...) {
  out <- NextMethod()
  if (!"epidist_tree_model" %in% attr(object, "epidist_model_class")) {
    return(out)
  }
  defaults <- .edt_default_dpars(object)
  out$spec_pars <- .edt_drop_rows(out$spec_pars, defaults)
  if (.edt_fixed_level(object$prior)) {
    out$fixed <- .edt_drop_rows(out$fixed, "lroot_Intercept")
  }
  attr(out$formula, "edt_defaults") <- defaults
  class(out$formula) <- c("epidisttree_formula", class(out$formula))
  if (length(object$fit) > 0 && brms::ndraws(object) > 0) {
    # Only the warning for wrong dates is given here. The functions that return
    # draws also warn about the kernel reach and `max_delay`.
    tryCatch(
      suppressWarnings(
        epidisttree_check_fit(object),
        classes = c("epidisttree_error_reach", "epidisttree_delay_tail")
      ),
      error = function(e) {
        return(cli_warn(
          "The fit could not be checked for chains that treat every date as
          wrong.",
          parent = e
        ))
      }
    )
  }
  return(out)
}

#' Drop named rows of a table
#' @param x A data frame with row names, or `NULL`.
#' @param rows Names of the rows to drop.
#' @return `x` without those rows.
#' @keywords internal
.edt_drop_rows <- function(x, rows) {
  if (is.null(x)) {
    return(NULL)
  }
  return(x[!rownames(x) %in% rows, , drop = FALSE])
}

#' Whether the package fixes the root curve's intercept at zero
#' @param prior The prior of a fit.
#' @return `TRUE` with the prior of [.edt_curve_priors()], and `FALSE` when
#'   the user gives one, whatever its value, or there is no root curve.
#' @keywords internal
.edt_fixed_level <- function(prior) {
  level <- prior[prior$dpar == "lroot" & prior$class == "Intercept", ]
  return(
    identical(level$prior, "constant(0)") && !identical(level$source, "user")
  )
}

#' Print the formula of an `epidisttree` model without what the package adds
#'
#' @param x The formula of a fit, with the names of the parameters fixed by
#'   [.edt_fix_dpars()] in its `edt_defaults` attribute.
#' @param ... Passed to the `print()` method of `brmsformula` objects.
#' @return `x`, invisibly.
#' @keywords internal
#' @method print epidisttree_formula
#' @export
print.epidisttree_formula <- function(x, ...) {
  short <- x
  class(short) <- setdiff(class(x), "epidisttree_formula")
  short$pfix[attr(x, "edt_defaults")] <- NULL
  short$formula[[2]] <- .edt_elide_vint(short$formula[[2]])
  print(short, ...)
  return(invisible(x))
}

#' Replace the arguments of `vint()` in a response with `...`
#' @param x The left-hand side of a model formula, or a part of it.
#' @return `x` with `vint(...)` in place of each call to `vint()`.
#' @keywords internal
.edt_elide_vint <- function(x) {
  if (!is.call(x)) {
    return(x)
  }
  if (identical(x[[1]], quote(vint))) {
    return(quote(vint(...)))
  }
  x[] <- lapply(x, .edt_elide_vint)
  return(x)
}
