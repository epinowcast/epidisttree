skip_if_no_cmdstan()

sampled_delays <- function(shape = c("star", "chain")) {
  shape <- match.arg(shape)
  if (shape == "star") {
    return(with_families(
      epidisttree_delays(
        c("onset", "onset"), c("report", "hosp"),
        name = c("a", "oh")
      ),
      epidisttree_family("lognormal", oh = "gamma")
    ))
  }
  return(with_families(
    epidisttree_delays(
      c("onset", "report"), c("report", "hosp"),
      name = c("a", "rh")
    ),
    epidisttree_family("lognormal", rh = "gamma")
  ))
}

sampled_data <- function(delays, obs_date, max_delay) {
  rows <- data.frame(onset = as.Date("2025-01-03"))
  for (e in setdiff(unique(c(delays$from, delays$to)), "onset")) {
    rows[[e]] <- as.Date(NA)
  }
  return(suppressMessages(as_epidist_tree_sampled_model(
    rows, delays,
    obs_date = obs_date, date_min = as.Date("2025-01-01"),
    max_delay = max_delay, primary = "uniform", quad_nodes = 5L
  )))
}

test_that("the sampled time density integrated over its times is the marginal", { # nolint: line_length_linter.
  toy <- toy_structure()
  dp <- latent_vs_marginal_pars()
  # Without an observation date the two are the same model, up to the
  # marginal model's gap of about 0.01 for a row.
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    x <- toy_cases()[[case]]
    got <- sampled_vs_marginal(toy$delays, x$dates, dp, inf = TRUE)
    expect_equal(got$sampled, got$marginal, tolerance = 2e-3, label = case)
  }
  # With a record that ends, the density equals that of the latent model with
  # the times within the day. The marginal model is within its own gap of
  # both, which is larger for a recorded event between others.
  for (case in c("death_censored", "only_report")) {
    x <- toy_cases()[[case]]
    win <- x$tobs + 4L
    got <- sampled_vs_marginal(toy$delays, x$dates, dp, win = win, q = 12L)
    latent <- latent_vs_marginal(
      toy$delays, x$dates, dp,
      win = win, Q = 10L
    )$latent
    expect_equal(got$sampled, latent, tolerance = 1e-3, label = case)
    expect_equal(got$sampled, got$marginal, tolerance = 2e-2, label = case)
  }
})

test_that("the sampled time densities of every record are a distribution", {
  # They add to the probability of being in the line list, which the density
  # is divided by, for a star and for a chain.
  star <- sampled_delays("star")
  chain <- sampled_delays("chain")
  star_dp <- list(
    mu = 0.3, sigma = 0.5, muoh = 1, shapeoh = 2, perror = 0.1, pmiss = 0.2
  )
  chain_dp <- list(
    mu = 0.3, sigma = 0.5, murh = 1, shaperh = 2, perror = 0.1, pmiss = 0.2
  )
  for (case in list(list(star, star_dp), list(chain, chain_dp))) {
    data <- sampled_data(case[[1]], as.Date("2025-01-04"), 5L)
    st <- .edt_delay_structure(case[[1]])
    pars <- stan_dpars(data, case[[2]])
    total <- sampled_total(data, st, pars, win = 4L, D = 5L, tend = 4L, q = 20L)
    listed <- exp(sampled_log_listed(data, st, pars, 4L, 5L, 3L, 4L))
    # The gap is the quadrature's, 5e-3 on 8 nodes and 7e-4 on 20.
    expect_equal(total / listed, 1, tolerance = 1e-3)
  }
})

test_that("the sampled time model stops for what it does not take", {
  delays <- sampled_delays("star")
  rows <- data.frame(
    onset = as.Date("2025-01-03"), report = as.Date("2025-01-05"),
    hosp = as.Date(NA)
  )
  expect_error(
    suppressMessages(as_epidist_tree_sampled_model(
      rows, delays,
      obs_date = as.Date("2025-01-10"), entry = "report", max_delay = 5
    )),
    "entry"
  )
})

test_that("the sampled quantile inverts the delay's distribution function", {
  value <- c(
    mu = 1.2, sigma = 0.6, shape = 2.5, muoh = 1.8, sigmaoh = 0.5,
    Qoh = 1.3, shapeoh = 1.7, perror = 0.1, pmiss = 0.2
  )
  families <- list(
    epidisttree_family("lognormal", oh = "gamma"),
    epidisttree_family("weibull", oh = "exponential"),
    epidisttree_family("gamma", oh = "weibull")
  )
  for (family in families) {
    delays <- with_families(
      epidisttree_delays(
        c("onset", "onset"), c("report", "hosp"),
        name = c("a", "oh")
      ),
      family
    )
    data <- sampled_data(delays, Inf, 40L)
    spec <- .edt_dpar_spec(data)
    fixed <- spec$dpars %in% names(.edt_fixed(data))
    dp <- stats::setNames(as.list(rep(0.1, length(spec$dpars))), spec$dpars)
    dp[names(value)[names(value) %in% spec$dpars]] <-
      as.list(value[names(value) %in% spec$dpars])
    code <- paste(
      "real sampled_test_quantile(int k, int i, edt_dpars_decl, real p,",
      "real lnorm, int D) {",
      "return epidisttree_sampled_quantile(k, i, edt_dpars_pack, p, lnorm, D);",
      "}"
    )
    code <- gsub(
      "edt_dpars_decl",
      toString(paste(ifelse(fixed, "real", "vector"), spec$dpars)),
      code,
      fixed = TRUE
    )
    code <- gsub("edt_dpars_pack", toString(spec$dpars), code, fixed = TRUE)
    fns <- compile_edt_functions(data, extra = code)
    lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
      list(i = 1L), dp, list(Dk = c(40L, 40L))
    ))
    for (k in 1:2) {
      for (p in c(1e-4, 0.01, 0.2, 0.5, 0.9, 0.999)) {
        q <- do.call(fns$sampled_test_quantile, c(
          list(k = k, i = 1L), dp, list(p = p, lnorm = lnorm[k], D = 40L)
        ))
        cdf <- exp(do.call(fns$epidisttree_delay_lcdf_k, c(
          list(k = k, i = 1L), dp, list(x = q)
        )) - lnorm[k])
        expect_equal(cdf, p, tolerance = 1e-5)
      }
    }
  }
})
