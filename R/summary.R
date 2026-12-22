#' Summarise a fit
#'
#' The summary of `brms`, with a shorter formula when the fit is of an
#' `epidisttree` model. The printed formula leaves out the parameters that
#' are fixed because the model formula does not name them, and shows the
#' variables the likelihood reads from the data as `vint(...)`. A value fixed
#' in the model formula is printed. After `update()` with a new formula every
#' fixed parameter is printed. The formula in the summary and in the fit
#' is complete.
#' @param object A fit from [epidist::epidist()].
#' @param ... Passed to the `summary()` method of `brms` fits.
#' @return A `brmssummary` object.
#' @family epidisttree_model
#' @method summary epidist_fit
#' @export
summary.epidist_fit <- function(object, ...) {
  out <- NextMethod()
  if ("epidist_tree_model" %in% attr(object, "epidist_model_class")) {
    class(out$formula) <- c("epidisttree_formula", class(out$formula))
  }
  return(out)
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
