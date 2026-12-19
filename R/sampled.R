#' Prepare a line list for the sampled time model
#'
#' Every event of every individual has a time as a parameter, whether its
#' date is recorded or not, and the likelihood has no sum over days, nodes or
#' the root window.
#' A recorded date puts the time in its day, `date + u` with `u` in the
#' unit interval.
#' An unrecorded event has a time after its parent, within the longest delay.
#' It either happened before the observation date and was missed, or has not
#' happened yet, and each case has its own time bounded to its range.
#' A recorded date that may be wrong has a second time over the whole range
#' that its parent and the observation date allow.
#' The right or wrong state of each date, and the missed or not yet happened
#' state of each unrecorded event, is a discrete indicator.
#' Stan cannot sample discrete parameters, so it is the only quantity that is
#' summed out, as the log of a sum over its two cases.
#' Each individual is conditioned on being in the line list given the time of
#' its root, as [epidist::as_epidist_latent_model()] conditions on the delay
#' being observed by the observation date.
#' The root time has the density of the root prior.
#' The probability of being in the line list given the root time is exact
#' without an observation date, and for the children of the root that have no
#' children of their own.
#' An event below a child of the root that has children of its own is taken as
#' having happened by the observation date.
#'
#' It takes the arguments of [as_epidist_tree_latent_model()].
#' It does not yet take pathways that are not known, an entry event or last
#' contact dates.
#'
#' @inheritParams as_epidist_tree_latent_model
#' @return An `epidist_tree_sampled_model`, which is an
#'   `epidist_tree_latent_model`.
#' @family epidisttree_model
#' @export
as_epidist_tree_sampled_model <- function(
  data, delays, primary = c("curve", "uniform", "expgrowth"), ...
) {
  primary <- match.arg(primary)
  out <- as_epidist_tree_latent_model(data, delays, primary = primary, ...)
  if (!is.null(attr(out, "entry"))) {
    cli_abort("The sampled time model does not yet take an entry event.")
  }
  class(out) <- c("epidist_tree_sampled_model", class(out))
  return(out)
}

#' @rdname epidist_family_model.epidist_tree_model
#' @method epidist_family_model epidist_tree_sampled_model
#' @export
epidist_family_model.epidist_tree_sampled_model <- function(
  data, family, ...
) {
  fam <- NextMethod()
  at <- match("edt_u_all[start:end]", fam$vars)
  fam$vars <- append(fam$vars, "edt_w_all[start:end]", after = at)
  return(fam)
}

#' @rdname epidist_stancode.epidist_tree_model
#' @method epidist_stancode epidist_tree_sampled_model
#' @export
epidist_stancode.epidist_tree_sampled_model <- function(
  data,
  family = epidist::epidist_family(data),
  formula = epidist::epidist_formula(data, family, mu ~ 1),
  ...
) {
  if (.edt_mixing(data)) {
    cli_abort(
      "The sampled time model does not yet take pathways that are unknown."
    )
  }
  sv <- NextMethod()
  return(sv + brms::stanvar(
    block = "parameters",
    scode = "matrix<lower=0, upper=1>[edt_Nu, edt_E] edt_w;",
    pll_args = "matrix edt_w"
  ) + brms::stanvar(
    block = "model", position = "start",
    scode = paste0(
      "matrix[N, edt_E] edt_w_all = append_row(\n",
      "    edt_w, rep_matrix(0.5, N - edt_Nu, edt_E)\n  );"
    )
  ))
}

#' @rdname epidist_fit_args.epidist_tree_model
#' @method epidist_fit_args epidist_tree_sampled_model
#' @export
epidist_fit_args.epidist_tree_sampled_model <- function(
  data, args, family, formula, ...
) {
  args <- NextMethod()
  if (is.null(data[["edt_pathway"]])) {
    return(args)
  }
  w <- matrix(0.5, sum(data$n > 0), length(attr(data, "structure")$events))
  args$init <- lapply(args$init, function(chain) {
    if (is.null(chain[["edt_w"]])) {
      chain$edt_w <- w
    }
    return(chain)
  })
  return(args)
}
