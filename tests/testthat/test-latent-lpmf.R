# The latent likelihood of a set of rows is the sum over its rows, whatever
# the rows share. The probability of being in the line list is stored and
# read by later rows, so a row that reads the wrong one shows here.

# Individuals who recover or die, one delay after onset, with the outcome of
# the last two not known. `max_delay` is past any likely delay, as the latent
# model limits the delay and the marginal model the difference in days.
two_pathway_data <- function(f) {
  d0 <- as.Date("2025-01-10")
  rows <- data.frame(
    onset = d0 + c(0, 1, 2, 0), recovery = d0 + c(3, NA, NA, NA),
    death = d0 + c(NA, 5, NA, NA)
  )
  rows$pathway <- list(
    "alive", "dead", c("alive", "dead"), c("alive", "dead")
  )
  return(suppressMessages(f(
    rows,
    with_families(
      epidisttree_delays(
        c("onset", "onset"), c("recovery", "death"),
        pathway = list("alive", "dead"), name = c("recovery", "death")
      ),
      epidisttree_family("lognormal")
    ),
    pathway = "pathway", obs_date = d0 + 6, date_min = d0 - 2, max_delay = 30,
    primary = "uniform"
  )))
}

test_that("rows on different root curves keep their own likelihood", {
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  linelist <- data.frame(
    onset = d0 + c(0, 0, 2, 2), report = d0 + c(3, 3, 4, 4),
    site = c("a", "b", "b", "a"), stringsAsFactors = FALSE
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    linelist, epidisttree_delays("onset", "report"),
    obs_date = d0 + 5, date_min = d0 - 4, max_delay = 8, primary = "curve"
  ))
  # Curves that differ only after the first day of the window. The rows of
  # individuals are on that day, so their parameters are the same.
  formula <- brms::bf(mu ~ 1, lroot ~ root_day:site)
  sdata <- suppressMessages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), fn = brms::make_standata
  ))
  expect_length(unique(rows(unname(sdata$X_lroot[1:4, ]))), 1L)
  tdata <- transform_with(data, formula)
  expect_identical(tdata$edt_curve[1:4], c(1L, 2L, 2L, 1L))

  tdata <- tdata[1:4, ]
  tdata$n <- c(1, 3, 2, 1)
  fns <- compile_edt_functions(tdata)
  pars <- stan_dpars(tdata, list(
    mu = 1, sigma = 0.5, perror = 0.1, pmiss = 0.2, lroot = 0
  ))
  withr::local_seed(1)
  lq <- t(toy_lroot(attr(tdata, "edt_W"), n = 2))
  lpmf <- function(at) {
    return(latent_lpmf(fns, tdata, pars, lq = lq, at = at))
  }
  alone <- vapply(1:4, lpmf, numeric(1))
  expect_true(all(is.finite(alone)))
  expect_equal(lpmf(1:4), sum(alone), tolerance = 1e-12)
  expect_equal(lpmf(4:1), sum(alone), tolerance = 1e-12)
})

# With one delay in each pathway, no two delays share an event, so the model
# with the times summed out is exact.
test_that("the latent lpmf of an open row is the marginal mixture", {
  skip_if_no_cmdstan()
  dp <- list(
    mu = 1, sigma = 0.5, mudeath = 1.4, sigmadeath = 0.4, perror = 0.1,
    pmiss = 0.2, ppathdead = 0.7
  )
  latent <- two_pathway_data(as_epidist_tree_latent_model)
  expect_gt(max(lengths(possible(latent))), 1L)
  fns <- compile_edt_functions(latent)
  got <- latent_lpmf_integrated(fns, latent, stan_dpars(latent, dp))
  want <- marginal_row_ll(two_pathway_data(as_epidist_tree_model), dp)
  expect_equal(got, want, tolerance = 1e-3)
})

# The pathways have two and three events. The model with the times summed out
# does not share the time of admission between the delays into and out of it
# here, so the comparison is with the direct calculation.
test_that("an open row weighs pathways of unequal length correctly", {
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  rows <- data.frame(
    onset = rep(d0, 3), recovery = as.Date(NA), hosp = as.Date(NA),
    death = as.Date(NA)
  )
  rows$pathway <- list("alive", "dead", c("alive", "dead"))
  latent <- suppressMessages(as_epidist_tree_latent_model(
    rows,
    with_families(
      epidisttree_delays(
        c("onset", "onset", "hosp"), c("recovery", "hosp", "death"),
        pathway = list("alive", "dead", "dead"),
        name = c("recovery", "hosp", "death")
      ),
      epidisttree_family("lognormal")
    ),
    pathway = "pathway", obs_date = d0 + 3, date_min = d0 - 1,
    max_delay = 30, primary = "uniform"
  ))
  st <- attr(latent, "structure")
  expect_identical(sort(rowSums(st$active)), c(2, 3))
  dp <- list(
    mu = 1, sigma = 0.5, muhosp = 0.6, sigmahosp = 0.5, mudeath = 0.8,
    sigmadeath = 0.4, perror = 0.1, pmiss = 0.2, ppathdead = 0.7
  )
  time <- match(st$events, c("onset", "recovery", "death"), nomatch = 2L)
  fns <- compile_edt_functions(latent)
  got <- latent_lpmf_integrated(
    fns, latent, stan_dpars(latent, dp),
    q = 8L, time = time
  )
  # The score of the first pathway is 0.
  par <- list(
    mu = c(1, 0.6, 0.8), sigma = c(0.5, 0.5, 0.4), perror = 0.1, pmiss = 0.2,
    path = c(1, exp(0.7)) / (1 + exp(0.7))
  )
  want <- vapply(1:3, direct_row_ll, numeric(1), data = latent, par = par)
  expect_equal(got, want, tolerance = 1e-3)
})

# With one delay no two delays share an event, so the model with the times
# summed out is exact. `max_delay` is past any likely delay, as the latent
# model limits the delay and the marginal model the difference in days.
test_that("the latent lpmf with an entry event and last contact is the marginal", { # nolint: line_length_linter.
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  # The second row has no onset date and the fourth no report date, so each
  # can have happened after the last contact. The last two rows also have no
  # onset or report date, but were seen until the observation date, so the
  # event was missed.
  make <- function(f, entry) {
    return(suppressMessages(f(
      data.frame(
        onset = d0 + c(0, NA, 0, 0, NA, 0),
        onset_upr = d0 + c(2, NA, 1, 0, NA, 0),
        report = d0 + c(4, 3, 3, NA, 3, NA),
        contact = d0 + c(5, 4, 3, 2, 7, 7)
      ),
      with_families(
        epidisttree_delays("onset", "report"), epidisttree_family("lognormal")
      ),
      obs_date = d0 + 7, date_min = d0 - 2, max_delay = 30,
      primary = "uniform", entry = entry, last_contact = "contact"
    )))
  }
  dp <- list(mu = 1, sigma = 0.5, perror = 0.1, pmiss = 0.2)
  latent <- make(as_epidist_tree_latent_model, "report")
  expect_identical(latent$edt_tcens < latent$edt_tobs, 1:6 <= 4)
  expect_true(any(latent$edt_u1 > latent$edt_d1))
  fns <- compile_edt_functions(latent)
  # Without an entry event the root is what puts a row in the line list.
  for (entry in list("report", NULL)) {
    latent <- make(as_epidist_tree_latent_model, entry)
    got <- latent_lpmf_integrated(fns, latent, stan_dpars(latent, dp))
    want <- marginal_row_ll(make(as_epidist_tree_model, entry), dp)
    expect_equal(got, want, tolerance = 1e-3)
  }
})

# Report is the entry event and is on both pathways, which have two and three
# events. The last row has no report date and a pathway that is not known, so
# the report can have happened after the last contact on either.
test_that("an open row counts an entry event after the last contact", {
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  rows <- data.frame(
    onset = d0 + c(0, NA, 0, 0), report = d0 + c(NA, 2, NA, NA),
    death = as.Date(NA), contact = d0 + c(1, 2, 1, 1)
  )
  rows$pathway <- list(
    "alive", c("alive", "dead"), "dead", c("alive", "dead")
  )
  latent <- suppressMessages(as_epidist_tree_latent_model(
    rows,
    with_families(
      epidisttree_delays(
        c("onset", "report"), c("report", "death"),
        pathway = list(c("alive", "dead"), "dead"),
        name = c("report", "death")
      ),
      epidisttree_family("lognormal")
    ),
    pathway = "pathway", obs_date = d0 + 3, date_min = d0 - 1,
    max_delay = 30, primary = "uniform", entry = "report",
    last_contact = "contact"
  ))
  st <- attr(latent, "structure")
  expect_identical(sort(rowSums(st$active)), c(2, 3))
  expect_true(all(latent$edt_tcens < latent$edt_tobs))
  expect_identical(lengths(possible(latent)), c(1L, 2L, 1L, 2L))
  dp <- list(
    mu = 0.6, sigma = 0.5, mudeath = 0.8, sigmadeath = 0.4, perror = 0.1,
    pmiss = 0.2, ppathdead = 0.7
  )
  fns <- compile_edt_functions(latent)
  got <- latent_lpmf_integrated(
    fns, latent, stan_dpars(latent, dp),
    q = 8L, time = match(st$events, c("onset", "report", "death"))
  )
  par <- list(
    mu = c(0.6, 0.8), sigma = c(0.5, 0.4), perror = 0.1, pmiss = 0.2,
    path = c(1, exp(0.7)) / (1 + exp(0.7))
  )
  want <- vapply(1:4, direct_row_ll, numeric(1), data = latent, par = par)
  expect_equal(got, want, tolerance = 1e-3)
})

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
      q = 8L, time = match(events, c("onset", "report", "death"))
    )
    par <- list(
      mu = c(dp$mu, dp$mudeath), sigma = c(dp$sigma, dp$sigmadeath),
      perror = dp$perror, pmiss = dp$pmiss,
      path = c(1, exp(dp$ppathdead)) / (1 + exp(dp$ppathdead))
    )
    want <- vapply(
      seq_len(nrow(latent)), direct_row_ll, numeric(1),
      data = latent, par = par
    )
    expect_true(any(is.finite(want)))
    expect_equal(got, want, tolerance = 1e-3)
  }
})
