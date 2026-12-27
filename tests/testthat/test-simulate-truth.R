truth_delays <- function() {
  return(epidisttree_delays(
    from = c("onset", "onset", "hosp"), to = c("report", "hosp", "death"),
    pathway = list(c("community", "hospital"), "hospital", "hospital")
  ))
}

sim_truth <- function(delays = truth_delays(), n = 50, ...) {
  return(simulate_epidisttree(
    n, delays, ...,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  ))
}

truth_mean <- c(onsetreport = 3, onsethosp = 4, hospdeath = 8)
truth_sd <- c(onsetreport = 2, onsethosp = 2.5, hospdeath = 4)

test_that("mean and sd are matched to the delays by name", {
  withr::local_seed(1)
  named <- sim_truth(mean = rev(truth_mean), sd = truth_sd[c(2, 3, 1)])
  withr::local_seed(1)
  unnamed <- sim_truth(mean = unname(truth_mean), sd = unname(truth_sd))
  expect_identical(named, unnamed)
  expect_error(
    sim_truth(mean = c(truth_mean[1:2], death = 8), sd = truth_sd),
    "death"
  )
  expect_error(sim_truth(mean = truth_mean[1:2], sd = truth_sd), "hospdeath")
  twice <- truth_mean[c(1, 2, 2)]
  expect_error(sim_truth(mean = twice, sd = truth_sd), "duplicated")
  expect_error(sim_truth(mean = c(3, 4), sd = truth_sd), "mean")
})

test_that("a delay takes its moments or its parameters, not both", {
  gg <- list(onsethosp = list(mu = 1.2, sigma = 0.6, Q = 1.4))
  family <- epidisttree_family(onsethosp = epidist::gengamma())
  expect_error(
    sim_truth(mean = truth_mean, sd = truth_sd, dpars = gg, family = family),
    "onsethosp"
  )
  expect_error(
    sim_truth(
      mean = truth_mean[-2], sd = truth_sd, dpars = gg, family = family
    ),
    "onsethosp"
  )
  # A named vector can leave out the delays that `dpars` gives.
  withr::local_seed(1)
  left_out <- sim_truth(
    mean = truth_mean[-2], sd = truth_sd[-2], dpars = gg, family = family
  )
  withr::local_seed(1)
  with_na <- sim_truth(
    mean = c(3, NA, 8), sd = c(2, NA, 4), dpars = gg, family = family
  )
  expect_identical(left_out, with_na)
})

test_that("true_delays gives each delay's mean and sd", {
  withr::local_seed(1)
  out <- sim_truth(mean = truth_mean, sd = truth_sd)$true_delays
  expect_identical(
    out,
    data.frame(
      delay = c("onset to report", "onset to hosp", "hosp to death"),
      delay_pathways = c("community, hospital", "hospital", "hospital"),
      mean = c(3, 4, 8), sd = c(2, 2.5, 4), stringsAsFactors = FALSE
    )
  )
})

test_that("true_delays gives the moments that the parameters imply", {
  withr::local_seed(1)
  delays <- truth_delays()
  dpars <- list(
    onsetreport = list(mu = 3),
    onsethosp = list(mu = 1.2, sigma = 0.6, Q = 1.4),
    hospdeath = list(mu = 8, shape = 4)
  )
  family <- epidisttree_family(
    brms::exponential(),
    onsethosp = epidist::gengamma(), hospdeath = "gamma"
  )
  out <- sim_truth(delays, dpars = dpars, family = family)$true_delays
  expect_equal(out$mean[c(1, 3)], c(3, 8), tolerance = 1e-12)
  expect_equal(out$sd[c(1, 3)], c(3, 4), tolerance = 1e-12)
  dist <- epidist::epidist_family_dist("gengamma")
  x <- do.call(dist$r, c(list(1e6), dist$args(dpars$onsethosp)))
  expect_equal(out$mean[2], mean(x), tolerance = 0.01)
  expect_equal(out$sd[2], stats::sd(x), tolerance = 0.02)
})

test_that("true_delays gives the sd an exponential delay is drawn with", {
  withr::local_seed(1)
  out <- sim_truth(
    epidisttree_delays("onset", "report"),
    mean = 3, sd = 1, family = brms::exponential()
  )
  expect_identical(out$true_delays$sd, 3)
})

test_that("true_probs has each event's probabilities", {
  withr::local_seed(1)
  pmiss <- c(death = 0.4, onset = 0.1, report = 0.2, hosp = 0.3)
  out <- sim_truth(
    mean = truth_mean, sd = truth_sd, pmiss = pmiss, perror = 0.05
  )$true_probs
  expect_named(out, c("event", "perror", "pmiss"))
  expect_identical(out$pmiss, unname(pmiss[out$event]))
  expect_setequal(out$event, names(pmiss))
  expect_identical(out$perror, rep(0.05, 4))
})

test_that("true_probs has the parameters of the error families used", {
  withr::local_seed(1)
  probs_with <- function(...) {
    return(sim_truth(mean = truth_mean, sd = truth_sd, ...)$true_probs)
  }
  out <- probs_with(error = "laplace", errorscale = 2)
  expect_named(out, c("event", "perror", "pmiss", "errorscale"))
  expect_identical(out$errorscale, rep(2, 4))
  out <- probs_with(
    error = c("normal", "uniform"), errorsd = 4, errortheta = c(0.7, 0.3)
  )
  expect_identical(out$errorsd, rep(4, 4))
  expect_identical(out$errorthetanormal, rep(0.7, 4))
  expect_identical(out$errorthetauniform, rep(0.3, 4))
  expect_false("errorscale" %in% names(out))
})

test_that("true_pathways has probabilities that sum to one", {
  withr::local_seed(1)
  paths_with <- function(probs) {
    return(sim_truth(
      mean = truth_mean, sd = truth_sd, pathway_probs = probs
    )$true_pathways)
  }
  expect_identical(
    paths_with(c(hospital = 1, community = 3)),
    data.frame(
      pathway = c("community", "hospital"), prob = c(0.75, 0.25),
      stringsAsFactors = FALSE
    )
  )
  expect_identical(paths_with(NULL)$prob, c(0.5, 0.5))
  one <- sim_truth(epidisttree_delays("onset", "report"), mean = 3, sd = 2)
  expect_identical(one$true_pathways$pathway, "all")
  expect_identical(one$true_pathways$prob, 1)
})

# Each row of the draws finds one row of the truth, and each row of the truth
# is used.
expect_joins <- function(draws, truth, by) {
  expect_true(all(names(truth) %in% names(draws)))
  key <- function(x) {
    return(do.call(paste, c(as.list(as.data.frame(x)[by]), sep = " | ")))
  }
  expect_identical(anyDuplicated(key(truth)), 0L)
  expect_setequal(key(draws), key(truth))
  joined <- merge(as.data.frame(draws), truth, by = by)
  expect_identical(nrow(joined), nrow(draws))
  return(invisible(joined))
}

test_that("each truth table joins to its draws with no row unmatched", {
  # Two delays between the same events, told apart by their pathways, and
  # one delay on both pathways.
  delays <- epidisttree_delays(
    from = c("onset", "onset", "onset"), to = c("report", "death", "death"),
    pathway = list(c("home", "ward"), "home", "ward"),
    name = c("report", "home", "ward")
  )
  withr::local_seed(3)
  sim <- sim_truth(
    delays,
    n = 100,
    mean = c(report = 3, home = 4, ward = 8),
    sd = c(report = 2, home = 2, ward = 4),
    pathway_probs = c(home = 0.4, ward = 0.6),
    error = c("uniform", "laplace"), errorscale = 2
  )
  ll <- sim$observed
  ll$pathway[1:20] <- NA
  data <- suppressMessages(as_epidist_tree_model(
    ll, delays,
    pathway = "pathway", max_delay = 30
  ))
  family <- epidisttree_family(error = c("uniform", "laplace"))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = mu ~ 1, family = family, empty = TRUE
  ))
  local_mocked_bindings(
    .edt_prepare = function(object, newdata, ...) {
      return(list(
        prep = newdata_prep(object, newdata, ndraws = 3L),
        index = toy_index(3)
      ))
    }
  )
  joined <- expect_joins(
    epidisttree_delay_summary_draws(fit), sim$true_delays,
    by = c("delay", "delay_pathways")
  )
  ward <- joined$delay_pathways == "ward"
  expect_identical(unique(joined$mean.y[ward]), 8)
  expect_joins(epidisttree_prob_draws(fit), sim$true_probs, by = "event")
  expect_joins(
    epidisttree_pathway_draws(fit), sim$true_pathways,
    by = "pathway"
  )
})
