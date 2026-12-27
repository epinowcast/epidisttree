#' The `epidisttree` likelihood as Stan code for `brms`
#'
#' The Stan functions of the likelihood and the data it needs, as `brms`
#' stan variables.
#'
#' @inheritParams epidist::epidist_stancode
#' @param family The model's family, from [epidist::epidist_family()].
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... The `prior` and `data2` of the fit, which [epidist::epidist()]
#'   passes on. Other arguments are not used.
#' @returns A `stanvars` object.
#' @family epidisttree_model
#' @method epidist_stancode epidist_tree_model
#' @importFrom epidist epidist_stancode
#' @export
epidist_stancode.epidist_tree_model <- function(
  data,
  family = epidist::epidist_family(data),
  formula = epidist::epidist_formula(data, family, mu ~ 1),
  ...
) {
  .edt_check_prior_links(attr(data, "delays"), list(...)$prior)
  data <- .edt_set_reach(data, formula, list(...)$prior)
  .edt_inform_flat_prior(data, formula, list(...))
  .edt_inform_named_values(data, list(...))
  .edt_inform_whole_prior(list(...)$prior)
  st <- attr(data, "structure")
  seq_pairs <- .edt_pairs(st)
  rows <- .edt_row_arrays(data, seq_pairs)
  below_root <- .edt_root_children(st)
  n_e <- length(st$events)
  # Integer data: scalars, then arrays with their dimensions. The arrays are
  # passed to the lpmf in this order. Six arrays hold several logical arrays
  # side by side, so the lpmf stays under R's 65-argument limit. Each
  # `.edt_pack_*()` helper documents its layout, and `tree_rows()` in
  # `tree_lpmf.stan` slices them back into the arguments of
  # `tree_lpmf_impl()` by name.
  scalars <- list(
    edt_G = nrow(st$active), edt_E = ncol(st$active),
    edt_S = nrow(rows$edt_strata), edt_K = nrow(attr(data, "delays")),
    edt_D = max(attr(data, "max_delay")),
    edt_entry = .edt_entry_index(attr(data, "entry"), st),
    edt_error_reach = .edt_error_reach_of(data),
    edt_P = nrow(seq_pairs$pairs), edt_NL = nrow(rows$edt_lags),
    edt_NR = nrow(rows$edt_tails), edt_NB = nrow(rows$edt_lagid),
    edt_NF = as.integer(nrow(st$active) * 2L^ncol(st$active)),
    edt_NC = nrow(rows$edt_cix),
    edt_NU = nrow(rows$edt_crow)
  )
  arrays <- list(
    edt_tree = list(.edt_pack_tree(st), "edt_G, 4, edt_E"),
    edt_depth = list(as.array(st$depth), "edt_G"),
    edt_reach = list(
      as.array(.edt_reach(st, attr(data, "max_delay"))), "edt_G"
    ),
    edt_Dk = list(as.array(unname(attr(data, "max_delay"))), "edt_K"),
    # Data rather than a literal, so the Stan code does not depend on it.
    edt_entry_reach = list(
      c(scalars$edt_entry, scalars$edt_error_reach, .edt_block_size(data)),
      "3"
    ),
    edt_strata = list(rows$edt_strata, "edt_S, 3 + edt_G + edt_K"),
    edt_pairs = list(seq_pairs$pairs, "edt_P, 2"),
    edt_pair = list(seq_pairs$index, "edt_G, edt_E"),
    edt_closed = list(as.array(seq_pairs$closed), "edt_G"),
    edt_lags = list(rows$edt_lags, "edt_NL, 2"),
    edt_tails = list(rows$edt_tails, "edt_NR, 2"),
    edt_lagid = list(rows$edt_lagid, "edt_NB, edt_NB"),
    edt_tailid = list(rows$edt_tailid, "edt_NB, edt_NB + 1"),
    edt_cix = list(
      rows$edt_cix, sprintf("edt_NC, %d + edt_E", ncol(rows$edt_cix) - n_e)
    ),
    edt_basis = list(rows$edt_basis, "edt_NC, 4, 5"),
    edt_crow = list(rows$edt_crow, "edt_NU, 7"),
    edt_kb = list(.edt_pack_root_children(below_root), "edt_G, 2, edt_E"),
    edt_cmp = list(rows$edt_cmp, "N, 4"),
    edt_uppers = list(rows$edt_uppers, "N, edt_E")
  )
  sv <- .edt_data_stanvars(data, scalars, arrays) +
    .edt_primary_params_stanvar() +
    # With threading brms passes `start` and `end` to the likelihood. Without
    # it, the likelihood takes every row.
    brms::stanvar(
      block = "model", position = "start",
      scode = "int start = 1;\n  int end = N;"
    )
  if (identical(attr(data, "primary"), "curve")) {
    sv <- sv + .edt_stan_lq(data, formula, family, list(...)$data2)
  }
  return(sv)
}

#' The Stan functions and integer data of a model
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data_model()].
#' @param scalars A named list of integers.
#' @param arrays A named list. Each element is a list of an integer array and
#'   its Stan dimensions, in terms of `N`, the number of rows, and the names
#'   of `scalars`.
#' @return A `stanvars` object with the functions, then `scalars` and
#'   `arrays` in their order.
#' @keywords internal
.edt_data_stanvars <- function(data, scalars, arrays) {
  sizes <- c(scalars, list(N = nrow(data)))
  return(Reduce(`+`, c(
    list(
      .edt_version_stanvar(),
      brms::stanvar(block = "functions", scode = .edt_pcd_stan_functions()),
      brms::stanvar(block = "functions", scode = .edt_stan_functions()),
      brms::stanvar(block = "functions", scode = .edt_stan_lpmf(data))
    ),
    lapply(names(scalars), function(name) {
      return(brms::stanvar(
        x = scalars[[name]], name = name, scode = sprintf("int %s;", name)
      ))
    }),
    unname(Map(function(name, a) {
      return(.edt_int_array_stanvar(a[[1]], name, a[[2]], sizes))
    }, names(arrays), arrays))
  )))
}

#' The empty parameters of the primary event distribution
#' @return A `stanvars` object.
#' @keywords internal
.edt_primary_params_stanvar <- function() {
  return(brms::stanvar(
    block = "tdata", scode = "array[0] real primary_params;",
    pll_args = "data array[] real primary_params"
  ))
}

#' An integer array `stanvar` that `reduce_sum` threading can pass on
#'
#' `brms` infers a stanvar's Stan type from its R storage mode and length, so
#' it declares a multi-dimensional integer array as a flat one and passes it
#' to `partial_log_lik_lpmf` as the wrong type. The declaration is written
#' with the dimensions' names, so Stan checks the data against the scalars and
#' the code does not depend on the data's size. The `pll_args` type comes from
#' the number of dimensions.
#' @param x The data, as integers.
#' @param name The Stan name.
#' @param dims The Stan dimensions, for example `"edt_G, edt_E"`.
#' @param sizes A list of the values the names in `dims` take.
#'   Each dimension of `x` must equal its size.
#' @return A `stanvars` object.
#' @keywords internal
.edt_int_array_stanvar <- function(x, name, dims, sizes = list()) {
  # rstan reads a vector of length one as a scalar unless it has a dim.
  if (is.null(dim(x))) {
    x <- as.array(x)
  }
  if (any(x != round(x))) {
    cli_abort("{.arg {name}} must hold whole numbers.", call = NULL)
  }
  storage.mode(x) <- "integer"
  parts <- trimws(strsplit(dims, ",", fixed = TRUE)[[1]])
  expected <- vapply(
    parts, function(d) eval(parse(text = d), sizes), numeric(1)
  )
  if (!identical(unname(as.integer(expected)), as.integer(dim(x)))) {
    cli_abort(c(
      "{.arg {name}} has dimensions {dim(x)}, not {.code {dims}}.",
      i = "{.code {dims}} is {unname(expected)}."
    ), call = NULL)
  }
  return(brms::stanvar(
    x = x, name = name,
    scode = sprintf("array[%s] int %s;", dims, name),
    pll_args = sprintf(
      "data array[%s] int %s", strrep(",", length(parts) - 1L), name
    )
  ))
}

#' The `primarycensored` Stan functions
#'
#' The `primarycensored` Stan functions the likelihood calls, loaded as Stan
#' code (`cpp = FALSE`) so either `brms` backend compiles them.
#' Finding the functions it depends on takes seconds, and the code does
#' not change within a session, so it is read once and kept.
#' @return Stan code as a string.
#' @keywords internal
.edt_pcd_stan_functions <- function() {
  if (is.null(.edt_pcd_store$code)) {
    .edt_pcd_store$code <- primarycensored::pcd_load_stan_functions(
      "primarycensored_sone_pmf_vectorized",
      dependencies = TRUE, cpp = FALSE
    )
  }
  return(.edt_pcd_store$code)
}

# The code of .edt_pcd_stan_functions(), once it is read.
.edt_pcd_store <- new.env(parent = emptyenv())

#' The generic `epidisttree` Stan functions
#'
#' Prefixed by [.edt_stan_sentinels()], which the Stan files call. The
#' functions that share messages across rows of a pattern are in their own
#' file.
#' @return Stan code as a string.
#' @keywords internal
.edt_stan_functions <- function() {
  return(paste(
    c(
      .edt_stan_sentinels(), .edt_stan_chunk("epidisttree_functions.stan"),
      .edt_stan_chunk("epidisttree_shared.stan")
    ),
    collapse = "\n"
  ))
}

#' Read a Stan chunk of the package
#'
#' As epidist's `.stan_chunk()`, for the files in `inst/stan`.
#' @param path Path of the file within `inst/stan`.
#' @return Stan code as a string.
#' @keywords internal
.edt_stan_chunk <- function(path) {
  local_path <- system.file("stan", path, package = "epidisttree")
  return(paste(readLines(local_path), collapse = "\n"))
}

#' Label the Stan code with the `epidisttree` version
#'
#' As epidist's `.version_stanvar()`.
#' @return A `stanvars` object with a comment in the functions block.
#' @keywords internal
.edt_version_stanvar <- function() {
  return(brms::stanvar(
    block = "functions",
    scode = paste0(
      "// code chunks used from epidisttree ",
      utils::packageVersion("epidisttree"), "\n"
    )
  ))
}

#' Stan functions returning the sentinel values
#'
#' The sentinels are defined once, in R, as `.edt_inf_time` and
#' `.edt_missing_date`.
#' @return Stan code as a character vector.
#' @keywords internal
.edt_stan_sentinels <- function() {
  return(c(
    "/**",
    "  * Observation time that stands for none",
    "  * @ingroup epidisttree",
    "  */",
    sprintf("int epidisttree_inf_time() {\n  return %d;\n}", .edt_inf_time),
    "/**",
    "  * Value of a missing recorded date",
    "  * @ingroup epidisttree",
    "  */",
    sprintf(
      "int epidisttree_missing_date() {\n  return %d;\n}", .edt_missing_date
    )
  ))
}

#' The `epidisttree` lpmf for a given data set
#'
#' The lpmf is the Stan chunk `inst/stan/tree_lpmf.stan`, read with
#' [.edt_stan_chunk()] and its placeholders filled in for the model, as
#' epidist does for its model chunks. Its body, `tree_lpmf_impl()`,
#' is fixed. Each delay's daily pmf and CDF are built with
#' `primarycensored` once per stratum of rows sharing their distributional
#' parameters, along with the pmf and CDF of each pair of delays in sequence
#' that the closed form needs. So is the log probability of being in the
#' line list for each pathway, `epidisttree_cond_lnorm()`, which does not
#' depend on a row's dates or observation time. Every row's recorded dates
#' are passed to `epidisttree_closed_ll()` where its pathway allows, and to
#' the grid likelihood `epidisttree_grid_ll()` otherwise, less that log
#' probability, and weighted by how many individuals share them. What the
#' closed form needs from each row's dates is built once in R
#' ([.edt_data_index()]), so each row only looks it up.
#'
#' The placeholders are:
#' - `edt_delay_pmf_cases`, one case per delay in
#'   `epidisttree_delay_pmf_k()`, with its `primarycensored` parameters;
#' - `edt_delay_lpdf_cases`, `edt_delay_lcdf_cases` and
#'   `edt_delay_lccdf_cases`, one case per delay in
#'   `epidisttree_delay_lpdf_k()`, `epidisttree_delay_lcdf_k()` and
#'   `epidisttree_delay_lccdf_k()`, with the family's own density,
#'   distribution function and upper tail;
#' - `edt_dpar_cases`, one case per distributional parameter in
#'   `epidisttree_dpar()`;
#' - `edt_dpars_decl` and `edt_dpars_pack`, the distributional parameters as
#'   arguments and as the values passed on. They are passed as `brms`
#'   passes them rather than packed into one array, which would copy them
#'   on every call;
#' - `edt_dates_decl` and `edt_dates_pack`, likewise for the recorded dates;
#' - `edt_lq_decl` and `edt_lq_arg`, the root curve as a function declares
#'   it and as a call passes it, empty without a curve;
#' - `edt_lq_pass`, the root curve, or a matrix of one 0 without one;
#' - `edt_root_prior_id`, the root prior: 0 flat, 1 growth, 2 a curve;
#' - `edt_perror_dp`, `edt_pmiss_dp` and `edt_pgrowth_dp`, the index of
#'   `perror`, `pmiss` and `pgrowth` among the distributional parameters, 0
#'   without growth;
#' - `edt_lroot_dp`, the index of `lroot`, 0 without a root curve;
#' - `edt_perror_off` and `edt_pmiss_off`, the index of each event's offset to
#'   `perror` and `pmiss`, 0 for an offset fixed at 0. Such an offset is
#'   never read, so the default model costs what a shared one does;
#' - `edt_mix_id`, 1 when the pathway probabilities are in the model, so
#'   each row mixes over its possible pathways, and 0 otherwise;
#' - `edt_ppath_dp`, the index of each `ppath` parameter, an empty array
#'   with one pathway;
#' - `edt_error_kind`, `edt_error_size_dp` and `edt_error_theta_dp`: each
#'   error family (1 uniform, 2 Laplace, 3 normal), and the index of its
#'   kernel parameter and mixing weight (0 for none).
#'
#' A parameter the formula fixes is passed by `brms` as one value, so it is
#' declared `real` and read without a row index.
#'
#' With `options(epidisttree.profile = TRUE)` each stage keeps its Stan
#' `profile()` statement, so its time shows in `cmdstanr`'s `$profiles()`.
#' Otherwise each is a plain block.
#' @param data An `epidist_tree_model`.
#' @param profile Whether to keep the Stan `profile()` statements.
#' @return Stan code as a string.
#' @keywords internal
.edt_stan_lpmf <- function(data,
                           profile = getOption("epidisttree.profile", FALSE)) {
  spec <- .edt_dpar_spec(data)
  n_e <- length(attr(data, "structure")$events)
  root_prior <- .edt_root_prior_id(attr(data, "primary"))
  dates <- paste0("d", seq_len(n_e))
  dp_index <- function(dpar) {
    return(match(dpar, spec$dpars))
  }
  fixed <- .edt_fixed(data)
  off_index <- function(dpars) {
    zero <- vapply(fixed[dpars], .edt_is_zero, logical(1))
    return(toString(ifelse(zero, 0L, dp_index(dpars))))
  }
  is_fixed <- spec$dpars %in% names(fixed)
  subs <- c(
    edt_delay_pmf_cases = .edt_delay_pmf_cases(data, spec),
    edt_delay_kernel_cases = .edt_delay_pmf_cases(data, spec, kernel = TRUE),
    edt_delay_lpdf_cases = .edt_delay_density_cases(data, spec, "lpdf"),
    edt_delay_lcdf_cases = .edt_delay_density_cases(data, spec, "lcdf"),
    edt_delay_lccdf_cases = .edt_delay_lccdf_cases(data, spec),
    edt_delay_logq_cases = .edt_delay_logq_cases(data, spec),
    edt_delay_exact_cases = .edt_delay_exact_cases(data),
    edt_quad_nodes = .edt_quad_stan(.edt_quad_of(data)),
    edt_dpar_cases = .edt_stan_cases("j", .edt_dpar_ref(spec$dpars, data)),
    edt_dpars_decl = toString(
      paste(ifelse(is_fixed, "real", "vector"), spec$dpars)
    ),
    edt_dpars_pack = toString(spec$dpars),
    edt_dpar_count = as.character(length(spec$dpars)),
    edt_dates_decl = toString(paste("array[] int", dates)),
    edt_dates_pack = toString(dates),
    edt_lq_decl = if (root_prior == 2L) ", matrix lq" else "",
    edt_lq_arg = if (root_prior == 2L) ", lq" else "",
    edt_lq_pass = if (root_prior == 2L) "lq" else "rep_matrix(0, 1, 1)",
    edt_root_prior_id = as.character(root_prior),
    edt_perror_dp = as.character(dp_index("perror")),
    edt_pmiss_dp = as.character(dp_index("pmiss")),
    edt_perror_off = off_index(spec$offsets$perror),
    edt_pmiss_off = off_index(spec$offsets$pmiss),
    edt_error_kind = toString(match(.edt_error(data), .edt_error_kinds())),
    edt_error_size_dp = toString(.edt_or_zero(dp_index(spec$error$size))),
    edt_error_theta_dp = toString(.edt_or_zero(dp_index(spec$error$theta))),
    edt_pgrowth_dp = as.character(
      if (root_prior == 1L) dp_index("pgrowth") else 0L
    ),
    edt_lroot_dp = as.character(.edt_or_zero(dp_index("lroot"))),
    edt_mix_id = as.character(as.integer(.edt_mixing(data))),
    edt_ppath_count = as.character(length(spec$ppath)),
    edt_ppath_dp = if (length(spec$ppath) > 0) {
      sprintf("{%s}", toString(dp_index(spec$ppath)))
    } else {
      "rep_array(0, 0)"
    }
  )
  latent <- inherits(data, "epidist_tree_latent_model")
  code <- paste(
    .edt_stan_chunk("tree_helpers.stan"),
    if (latent) {
      .edt_stan_chunk("tree_latent_density.stan")
    },
    if (latent) {
      .edt_stan_chunk("tree_latent_engine.stan")
    },
    .edt_stan_chunk(if (latent) "tree_latent_lpmf.stan" else "tree_lpmf.stan"),
    sep = "\n"
  )
  for (placeholder in names(subs)) {
    code <- gsub(placeholder, subs[[placeholder]], code, fixed = TRUE)
  }
  if (!isTRUE(profile)) {
    code <- gsub("profile\\(\"[a-z_]+\"\\) ", "", code)
  }
  return(code)
}
