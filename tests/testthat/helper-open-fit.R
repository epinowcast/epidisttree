# Short fits with open rows for the post-processing tests, built once per R
# session. With `derived = TRUE` a parameter takes a covariate derived from
# the pathway, so each individual has a row per pathway.
open_fit <- function(derived = TRUE, primary = "uniform") {
  skip_on_cran()
  skip_if_no_cmdstan()
  # An option rather than a helper object, which testthat makes again for
  # each test file.
  cache <- getOption("epidisttree.test_open_fits")
  if (is.null(cache)) {
    cache <- new.env()
    options(epidisttree.test_open_fits = cache)
  }
  key <- paste(if (derived) "derived" else "plain", primary)
  if (is.null(cache[[key]])) {
    sim <- open_sim(60, 5, primary)
    form <- if (derived) {
      brms::bf(mu ~ 0 + outcome, pmisshosp ~ 0 + pathway)
    } else {
      brms::bf(mu ~ 1)
    }
    fit <- suppressMessages(suppressWarnings(epidist::epidist(
      sim,
      formula = form, family = brms::lognormal(), backend = "cmdstanr",
      chains = 1, iter = 40, warmup = 20, refresh = 0, seed = 1
    )))
    cache[[key]] <- list(data = sim, fit = fit)
  }
  return(cache[[key]])
}

# A short fit with a covariate, `site`, that follows the pathway but is
# unknown for one individual, so it is not found as derived from it.
open_fit_site <- function() {
  skip_on_cran()
  skip_if_no_cmdstan()
  cache <- getOption("epidisttree.test_open_fits")
  if (is.null(cache)) {
    cache <- new.env()
    options(epidisttree.test_open_fits = cache)
  }
  if (is.null(cache[["site"]])) {
    sim <- open_sim(60, 5)
    sim$site <- unname(c(dead = "ward", alive = "home")[sim$pathway])
    sim$site[which(!is.na(sim$pathway))[1]] <- NA
    fit <- suppressMessages(suppressWarnings(epidist::epidist(
      sim,
      formula = brms::bf(mu ~ 0 + outcome, pmisshosp ~ 0 + site),
      family = brms::lognormal(), backend = "cmdstanr",
      chains = 1, iter = 40, warmup = 20, refresh = 0, seed = 1
    )))
    cache[["site"]] <- list(data = sim, fit = fit)
  }
  return(cache[["site"]])
}

# These are short smoke fits whose posterior medians are noisy, so the delay
# tail check can fire. It is muffled here and everything else still runs.
quiet_tail <- function(expr) {
  return(withCallingHandlers(
    expr,
    epidisttree_delay_tail = function(cnd) rlang::cnd_muffle(cnd)
  ))
}
