#' Distributional parameters on row `i` in Stan
#'
#' A parameter the formula fixes is one value rather than a vector.
#' @param dpars Parameter names.
#' @param data An `epidist_tree_model`. Its fixed parameters are
#'   those of [.edt_fixed()].
#' @return Stan expressions, one per parameter.
#' @keywords internal
.edt_dpar_ref <- function(dpars, data) {
  fixed <- dpars %in% names(.edt_fixed(data))
  return(ifelse(fixed, dpars, paste0(dpars, "[i]")))
}

#' Stan code of a family in terms of the model's parameters
#' @param code Stan code that uses the family's own parameter names.
#' @param fam The delay's family.
#' @param refs The Stan reference of each parameter, from [.edt_dpar_ref()].
#' @return `code` with each parameter name replaced by its reference.
#' @keywords internal
.edt_with_refs <- function(code, fam, refs) {
  for (i in seq_along(fam$dpars)) {
    code <- gsub(paste0("\\b", fam$dpars[i], "\\b"), refs[i], code)
  }
  return(code)
}

#' The root prior's code in the Stan functions
#' @param primary The `primary` of the model data.
#' @return `0` for flat, `1` for exponential growth and `2` for a root
#'   curve.
#' @keywords internal
.edt_root_prior_id <- function(primary) {
  if (identical(primary, "curve")) {
    return(2L)
  }
  return(as.integer(identical(primary, "expgrowth")))
}

#' One case per delay of `epidisttree_delay_pmf_k()`
#'
#' Each delay's `primarycensored` parameters, which may be a different
#' parameterisation from the family's own Stan density, as for the Stacy
#' form of gengamma, written in terms of the model's distributional
#' parameters on row `i`.
#' @param data An `epidist_tree_model`.
#' @param spec The model's parameters from [.edt_dpar_spec()].
#' @param kernel Whether to write the cases of
#'   `epidisttree_delay_kernel_k()`, for events at nodes within the day.
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_pmf_cases <- function(data, spec, kernel = FALSE) {
  delays <- attr(data, "delays")
  primary <- epidist::epidist_primary_stancode(
    .edt_primary_name(data),
    index = "i"
  )
  pmfs <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    refs <- .edt_dpar_ref(spec$delay[[k]], data)
    native <- .edt_with_refs(fam$pcd_param %||% fam$param, fam, refs)
    if (kernel) {
      return(sprintf(
        "epidisttree_node_kernel(D, %d, {%s}, %s, from, u, glw, to_nodes)",
        fam$pcd_id, native, primary
      ))
    }
    return(sprintf(
      "epidisttree_delay_pmf(D, %d, {%s}, %s)", fam$pcd_id, native, primary
    ))
  }, character(1))
  return(.edt_stan_cases("k", pmfs))
}

#' One case per delay of the family's density or distribution function
#'
#' The delay's own Stan density or distribution function, written in terms of
#' the model's distributional parameters on row `i`. The distribution function
#' of a lognormal delay is `primarycensored`'s and that of a Weibull delay is
#' `epidisttree_weibull_logcdf()`. Their gradients are finite at a lag so
#' short that its probability rounds to 0. That of a gamma or generalised gamma
#' delay is `epidisttree_gamma_logcdf_logx()`, which is also finite for a
#' narrow delay at a long lag. The cases return the log density, or the log
#' distribution function.
#' @param data An `epidist_tree_model`.
#' @param spec The model's parameters from [.edt_dpar_spec()].
#' @param what `"lpdf"` or `"lcdf"`.
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_density_cases <- function(data, spec, what) {
  delays <- attr(data, "delays")
  cases <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    refs <- .edt_dpar_ref(spec$delay[[k]], data)
    name <- .edt_family_name(fam)
    native <- .edt_with_refs(fam$pcd_param %||% fam$param, fam, refs)
    if (what == "lcdf" && name == "lognormal") {
      return(sprintf("dist_lcdf(x | {%s}, %d)", native, fam$pcd_id))
    }
    if (what == "lcdf" && name %in% c("gamma", "gengamma")) {
      return(sprintf("epidisttree_%s_logcdf(x, %s)", name, native))
    }
    if (what == "lcdf" && name == "weibull") {
      return(sprintf("epidisttree_weibull_logcdf(x, %s)", native))
    }
    if (name == "gengamma") {
      return(sprintf("epidisttree_gengamma_logdens(x, %s)", native))
    }
    return(sprintf(
      "%s_%s(x | %s)", fam$family, what, .edt_with_refs(fam$param, fam, refs)
    ))
  }, character(1))
  return(.edt_stan_cases("k", cases))
}

#' One case per delay of the log of the family's upper tail
#'
#' That of a lognormal delay is the distribution function of its inverse, and
#' that of a gamma or generalised gamma delay is `primarycensored`'s. A
#' Weibull and an exponential delay have a closed form. The Weibull's is held
#' above `-exp(700)`, as its gradient is not finite once it overflows.
#' @param data An `epidist_tree_model`.
#' @param spec The model's parameters from [.edt_dpar_spec()].
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_lccdf_cases <- function(data, spec) {
  delays <- attr(data, "delays")
  cases <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    refs <- .edt_dpar_ref(spec$delay[[k]], data)
    native <- .edt_with_refs(fam$pcd_param %||% fam$param, fam, refs)
    pars <- paste0("(", strsplit(native, ", ", fixed = TRUE)[[1]], ")")
    return(do.call(sprintf, as.list(c(switch(.edt_family_name(fam),
      lognormal = "dist_lcdf(inv(x) | {-%s, %s}, 1)",
      gamma = "gamma_lcdf_lccdf_logx(log(x) + log(%2$s), %1$s)[2]",
      weibull = "-exp(fmin(700, %s * (log(x) - log(%s))))",
      exponential = "-%s * x",
      gengamma = "gamma_lcdf_lccdf_logx(%s * (log(x) - log(%s)), %s)[2]"
    ), pars))))
  }, character(1))
  return(.edt_stan_cases("k", cases))
}

#' The family's closed form quantile or starting point for it
#'
#' One case per delay of the log of its lag at a probability `P`, with
#' `lP = log(P)`. A lognormal and a Weibull delay have a closed form. A gamma
#' delay has the Wilson-Hilferty approximation, from which the search in
#' `epidisttree_latent_quantile()` converges in about two steps. Any other
#' family starts the search at a lag of one day.
#' @param data An `epidist_tree_model`.
#' @param spec The model's parameters from [.edt_dpar_spec()].
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_logq_cases <- function(data, spec) {
  delays <- attr(data, "delays")
  cases <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    refs <- .edt_dpar_ref(spec$delay[[k]], data)
    pars <- strsplit(fam$param, ", ", fixed = TRUE)[[1]]
    pars <- paste0("(", .edt_with_refs(pars, fam, refs), ")")
    z <- "inv_Phi(fmin(fmax(exp(lP), 1e-12), 1 - 1e-12))"
    return(switch(.edt_family_name(fam),
      lognormal = sprintf(
        "%s + %s * std_normal_log_qf(lP)", pars[1], pars[2]
      ),
      weibull = sprintf(
        "log(%s) + epidisttree_log_cumhaz(lP) * inv(%s)", pars[2], pars[1]
      ),
      gamma = sprintf(
        paste0(
          "log(%1$s / %2$s) + 3 * log(fmax(1e-2, 1 - 1 / (9 * %1$s) + ",
          "%3$s / (3 * sqrt(%1$s))))"
        ),
        pars[1], pars[2], z
      ),
      gengamma = sprintf(
        paste0(
          "%1$s + 3 * %2$s * log(fmax(1e-2, 1 - square(%3$s) / 9 + ",
          "%3$s * %4$s / 3)) / %3$s"
        ),
        pars[1], pars[2], pars[3], z
      ),
      "0"
    ))
  }, character(1))
  return(.edt_stan_cases("k", cases))
}

#' Whether each delay's log lag at a probability is exact
#'
#' The cases of `epidisttree_delay_logq_exact_k()`, 1 for the families whose
#' case in [.edt_delay_logq_cases()] is the quantile.
#' @inheritParams .edt_delay_logq_cases
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_exact_cases <- function(data) {
  delays <- attr(data, "delays")
  exact <- vapply(seq_len(nrow(delays)), function(k) {
    name <- .edt_family_name(delays$family[[k]])
    return(as.character(as.integer(name %in% c("lognormal", "weibull"))))
  }, character(1))
  return(.edt_stan_cases("k", exact))
}

#' Stan code returning one of several values by an index
#'
#' @param index Name of the index.
#' @param values Stan expressions, one for each value of the index from 1.
#' @return Stan code as a string: one `if` per value but the last, which is
#'   returned otherwise.
#' @keywords internal
.edt_stan_cases <- function(index, values) {
  n <- length(values)
  cases <- sprintf(
    "  if (%s == %d) {\n    return %s;\n  }", index, seq_len(n), values
  )
  cases[n] <- sprintf("  return %s;", values[n])
  return(paste(cases, collapse = "\n"))
}
