# A minimal `brmsprep` for a `epidisttree` data set, so the family's
# `log_lik` and `posterior_predict` can be called without a fit. `dpars` is a
# named list of parameter values, each a vector over draws shared by every
# row. Parameters the model fixes (see .edt_fixed()) that are not given keep
# their fixed value, as `brms` keeps them.
mock_prep <- function(data, dpars) {
  edt_family <- delays_family(attr(data, "delays"))
  edt_family$error <- .edt_error(data)
  fam <- epidist_family_model.epidist_tree_model(data, edt_family)
  ndraws <- length(dpars[[1]])
  n_row <- nrow(data)
  cols <- .edt_vint_cols(attr(data, "structure"))
  pdata <- list(Y = data$y, vreal1 = data$n)
  for (j in seq_along(cols)) {
    pdata[[paste0("vint", j)]] <- data[[cols[j]]]
  }
  # Each row's possible pathways, as the Stan data hold them.
  comp <- .edt_components(data)
  pdata$edt_cmp <- comp$cmp
  pdata$edt_uppers <- .edt_model_dates(data, "edt_u")
  pdata$edt_crow <- cbind(comp$crow, 0L, 0L, comp$unit, 0L)
  fixed <- .edt_fixed(data)
  fixed <- fixed[setdiff(names(fixed), names(dpars))]
  return(structure(
    list(
      dpars = c(lapply(dpars, matrix, nrow = ndraws, ncol = n_row), fixed),
      ndraws = ndraws, nobs = n_row, data = pdata, family = fam
    ),
    class = "brmsprep"
  ))
}

toy_linelist <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-01", NA, "2025-01-03")),
    report = as.Date(c("2025-01-03", "2025-01-04", "2025-01-04")),
    hosp = as.Date(c("2025-01-04", "2025-01-02", NA)),
    death = as.Date(c("2025-01-07", "2025-01-06", NA))
  ))
}

toy_dpars <- function(n = 2) {
  out <- list(
    mu = rep(0.8, n), sigma = rep(0.5, n),
    muoh = rep(2, n), shapeoh = rep(2, n),
    muhd = rep(2.5, n), shapehd = rep(1.5, n),
    perror = seq(0.05, 0.2, length.out = n)
  )
  out$pmiss <- seq(0.1, 0.3, length.out = n)
  return(out)
}

# Give each delay its family, as `epidist()` does from its `family`
# argument, so internal helpers can be called without a fit.
with_families <- function(delays, family = brms::lognormal()) {
  return(.edt_set_families(delays, .edt_delay_families(family, delays)))
}

# The `epidist()` family that gives every delay its family in `delays`.
delays_family <- function(delays) {
  if (is.null(delays$dist)) {
    return(brms::lognormal())
  }
  overrides <- stats::setNames(as.list(delays$dist[-1]), delays$name[-1])
  return(do.call(epidisttree_family, c(list(delays$dist[1]), overrides)))
}

# The draw index of `n` draws from `nchains` chains of equal length, as
# `epidist::epidist_draw_index()` gives for every draw of a fit.
toy_index <- function(n, nchains = 1) {
  draws <- seq_len(n)
  niter <- as.integer(n %/% nchains)
  return(data.frame(
    .chain = (draws - 1L) %/% niter + 1L,
    .iteration = (draws - 1L) %% niter + 1L,
    .draw = draws
  ))
}

# A simulated line list with outcomes dead and alive, where the pathway and
# an outcome derived from it are known only once the outcome is recorded,
# as model data.
open_sim <- function(n, seed, primary = "uniform") {
  withr::local_seed(seed)
  delays <- epidisttree_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  )
  last <- as.Date("2025-03-01")
  sim <- simulate_epidisttree(
    n, delays,
    mean = c(4, 6, 10), sd = c(2, 3, 4),
    pathway_probs = c(alive = 0.6, dead = 0.4),
    start = as.Date("2025-01-01"), end = last, obs_date = last
  )
  obs <- sim$observed
  obs$pathway <- NA_character_
  obs$pathway[!is.na(obs$death)] <- "dead"
  obs$pathway[!is.na(obs$discharge)] <- "alive"
  obs$outcome <- unname(c(dead = "died", alive = "lived")[obs$pathway])
  obs$grp <- rep_len(c("a", "b"), nrow(obs))
  obs$age <- round(stats::runif(nrow(obs), 20, 80))
  out <- suppressMessages(as_epidist_tree_model(
    obs, delays,
    pathway = "pathway", obs_date = last, max_delay = 30,
    primary = primary
  ))
  return(out)
}
