#' Centre the penalised coefficients of the root curve in `brms` Stan code
#'
#' `brms` writes a penalised smooth coefficient `s` as `sds * zs`, with
#' `zs ~ normal(0, 1)` (non-centred). This makes `s` a parameter with the
#' prior `s ~ normal(0, sds)` instead (centred). It is the same model.
#' The two forms give the sampler different geometry.
#' With a lot of data the non-centred form leaves a ridge along `sds * zs`.
#' With little data the centred form leaves a funnel in `sds`.
#' Only the coefficients of the root curve, `lroot`, are changed.
#' @param code The model's Stan code, from [brms::make_stancode()].
#' @param dpar The distributional parameter whose smooths are centred.
#' @return The Stan code, with each penalised coefficient of `lroot` a
#'   parameter. The code is returned as given when the curve has none.
#' @keywords internal
.edt_centre_curve_code <- function(code, dpar = "lroot") {
  rows <- strsplit(code, "\n", fixed = TRUE)[[1]]
  pattern <- sprintf(
    paste0(
      "^\\s*(s_%1$s_\\d+_\\d+) = (sds_%1$s_\\d+\\[\\d+\\]) \\* ",
      "(zs_%1$s_\\d+_\\d+);\\s*$"
    ),
    dpar
  )
  hits <- grep(pattern, rows)
  if (length(hits) == 0L) {
    if (grepl(sprintf("zs_%s_", dpar), code, fixed = TRUE)) {
      cli::cli_abort(c(
        "Cannot centre the root curve.",
        i = "Its Stan code from {.pkg brms} has standardised coefficients
        but not in the form expected."
      ))
    }
    return(code)
  }
  gone <- integer()
  for (h in hits) {
    parts <- regmatches(rows[h], regexec(pattern, rows[h]))[[1]]
    s <- parts[2]
    sds <- parts[3]
    z <- parts[4]
    # The `s` declaration among the transformed parameters is removed and
    # the `zs` parameter is renamed to `s`.
    decl_s <- grep(sprintf("^\\s*vector\\[.*\\] %s;", s), rows)
    decl_z <- grep(sprintf("^\\s*vector\\[.*\\] %s;", z), rows)
    prior_z <- grep(
      sprintf("^\\s*target \\+= std_normal_lpdf\\(%s\\);", z), rows
    )
    if (length(decl_s) != 1L || length(decl_z) != 1L ||
      length(prior_z) != 1L) {
      cli::cli_abort(c(
        "Cannot centre the root curve.",
        i = "Its Stan code from {.pkg brms} is not in the form expected for
        {.code {s}}."
      ))
    }
    rows[decl_z] <- sub(z, s, rows[decl_z], fixed = TRUE)
    rows[prior_z] <- sprintf(
      "  target += normal_lpdf(%s | 0, %s);", s, sds
    )
    gone <- c(gone, decl_s, h)
    if (grepl("^\\s*//", rows[h - 1L])) {
      gone <- c(gone, h - 1L)
    }
  }
  out <- paste(rows[-gone], collapse = "\n")
  if (grepl(sprintf("zs_%s_", dpar), out, fixed = TRUE)) {
    cli::cli_abort(c(
      "Cannot centre the root curve.",
      i = "Some standardised coefficients of its Stan code from
      {.pkg brms} are not in the form expected."
    ))
  }
  return(out)
}

#' Fit a model with the root curve's coefficients centred
#'
#' A drop-in for [brms::brm()] to pass as `fn` to [epidist::epidist()].
#' It writes the model's Stan code with [brms::make_stancode()], centres the
#' penalised coefficients of the root curve (see
#' `.edt_centre_curve_code()`), compiles that code and fits it.
#' The model is the same as the default, so the posterior is the same.
#' The sampler sees different geometry, which suits fits with many cases
#' and may suit them less with few.
#' It needs `backend = "cmdstanr"`.
#'
#' @param ... Arguments of [brms::brm()], as [epidist::epidist()] passes them.
#' @param stan_model_args Arguments for [cmdstanr::cmdstan_model()], as
#'   [epidist::epidist()] passes them.
#' @return A `brmsfit`.
#' @family epidisttree_model
#' @export
#' @examples
#' \dontrun{
#' fit <- epidist::epidist(
#'   data,
#'   backend = "cmdstanr", fn = epidisttree_centred_brm
#' )
#' }
epidisttree_centred_brm <- function(..., stan_model_args = list()) {
  dots <- list(...)
  backend <- dots$backend %||% getOption("brms.backend", "rstan")
  if (!identical(backend, "cmdstanr")) {
    cli::cli_abort(
      "{.fn epidisttree_centred_brm} needs {.code backend = \"cmdstanr\"}."
    )
  }
  empty <- do.call(brms::brm, c(dots, list(empty = TRUE)))
  code <- .edt_centre_curve_code(brms::stancode(empty))
  compile_args <- c(
    list(stan_file = cmdstanr::write_stan_file(code)), stan_model_args
  )
  if (!is.null(dots$threads$threads)) {
    compile_args$cpp_options$stan_threads <- TRUE
  }
  empty$model <- code
  empty$fit <- structure(
    list(),
    CmdStanModel = do.call(cmdstanr::cmdstan_model, compile_args)
  )
  return(do.call(brms::brm, c(list(fit = empty), dots[
    setdiff(names(dots), c("formula", "family", "prior", "stanvars", "data"))
  ])))
}
