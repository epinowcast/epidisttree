# The latent likelihood of random rows against a direct calculation in
# continuous time that shares no code with it.

# With 6 nodes in each day the largest error of a row's log likelihood is
# 0.0075, and it falls as nodes are added.
random_row_tolerance <- 0.015

# Individuals on pathways of two and three events, drawn without regard to the
# model, so some dates are out of order. Each date is recorded with probability
# 0.6 and some are known to a range of days. A pathway is not known for half
# the individuals with no date of death, and last contact is before the
# observation date for about half.
random_latent_rows <- function(n, obs) {
  d0 <- as.Date("2025-01-10")
  day <- cbind(
    onset = sample(0:2, n, TRUE), report = sample(0:4, n, TRUE),
    death = sample.int(obs, n, TRUE)
  )
  day[day > obs] <- obs
  gone <- matrix(stats::runif(3 * n) > 0.6, n)
  # Every individual has a date of onset or report.
  gone[gone[, 1] & gone[, 2], 1] <- FALSE
  day[gone] <- NA
  upper <- pmin(day[, "onset"] + sample(0:1, n, TRUE), obs)
  known <- ifelse(
    !is.na(day[, "death"]) | stats::runif(n) < 0.5, "dead", "alive"
  )
  unknown <- is.na(day[, "death"]) & stats::runif(n) < 0.5
  most <- pmax(upper, day[, "report"], day[, "death"], na.rm = TRUE)
  contact <- ifelse(stats::runif(n) < 0.5, most, obs)
  rows <- data.frame(
    onset = d0 + day[, "onset"], onset_upr = d0 + upper,
    report = d0 + day[, "report"], death = d0 + day[, "death"],
    contact = d0 + contact
  )
  rows$pathway <- ifelse(unknown, list(c("alive", "dead")), known)
  return(rows)
}

test_that("the latent lpmf matches the direct calculation on random rows", {
  skip_if_no_cmdstan()
  withr::local_seed(781)
  obs <- 5L
  delays <- with_families(
    epidisttree_delays(
      c("onset", "report"), c("report", "death"),
      pathway = list(c("alive", "dead"), "dead"), name = c("report", "death")
    ),
    epidisttree_family("lognormal")
  )
  for (entry in list("report", NULL)) {
    latent <- suppressMessages(as_epidist_tree_latent_model(
      random_latent_rows(12L, obs), delays,
      pathway = "pathway", obs_date = as.Date("2025-01-10") + obs,
      date_min = as.Date("2025-01-09"), max_delay = 30, primary = "uniform",
      entry = entry, last_contact = "contact"
    ))
    dp <- list(
      mu = stats::runif(1, 0.4, 1), sigma = stats::runif(1, 0.4, 0.7),
      mudeath = stats::runif(1, 0.4, 1), sigmadeath = stats::runif(1, 0.4, 0.7),
      perror = stats::runif(1, 0.05, 0.3), pmiss = stats::runif(1, 0.1, 0.4),
      ppathdead = stats::rnorm(1)
    )
    fns <- compile_edt_functions(latent)
    events <- attr(latent, "structure")$events
    got <- latent_lpmf_integrated(
      fns, latent, stan_dpars(latent, dp),
      q = 6L, time = match(events, c("onset", "report", "death"))
    )
    par <- list(
      mu = c(dp$mu, dp$mudeath), sigma = c(dp$sigma, dp$sigmadeath),
      perror = dp$perror, pmiss = dp$pmiss,
      path = c(1, exp(dp$ppathdead)) / (1 + exp(dp$ppathdead))
    )
    want <- vapply(
      seq_len(nrow(latent)), direct_row_ll, numeric(1),
      data = latent, par = par, q = 6L
    )
    expect_true(all(is.finite(want)))
    # Each row is checked on its own, as a wrong rule may move only one.
    expect_lt(max(abs(got - want)), random_row_tolerance)
  }
})
