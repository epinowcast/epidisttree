# A fit with draws that are made up, so nothing is compiled or sampled. The
# likelihood is the one in R.
made_up_fit <- function(data, formula = brms::bf(mu ~ 1), seed = 1,
                        ndraws = 60L) {
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), empty = TRUE
  )))
  return(add_made_up_draws(fit, seed, ndraws))
}

# Give a fit made-up draws in place of any it has.
add_made_up_draws <- function(fit, seed, ndraws = 60L) {
  withr::local_seed(seed)
  # The scales of smooths, group terms and Gaussian processes come first, as
  # they must stay above zero whichever parameter they belong to.
  at <- c(
    "^(sd|sds|sdgp|lscale)_" = 1, sigma = -0.7, perror = -3, pmiss = -1,
    mu = 1.5
  )
  draws <- lapply(stats::setNames(nm = .edt_fit_variables(fit)), function(v) {
    centre <- at[vapply(names(at), grepl, logical(1), x = v)]
    return(c(centre, 0)[[1]] + stats::rnorm(ndraws, 0, 0.15))
  })
  dims <- lapply(draws, function(x) integer(0))
  fit$fit <- methods::new(
    methods::getClass("stanfit", where = asNamespace("rstan")),
    model_name = "made up", model_pars = names(dims), par_dims = dims,
    mode = 0L, sim = list(
      samples = list(draws), chains = 1L, iter = ndraws, thin = 1L,
      warmup = 0L, warmup2 = 0L, n_save = ndraws, pars_oi = names(dims),
      dims_oi = dims, fnames_oi = names(draws), n_flatnames = length(draws)
    ),
    inits = list(), stan_args = list(list()),
    stanmodel = methods::new("stanmodel"), date = "", .MISC = new.env()
  )
  return(fit)
}
