test_that("simulate_epidisttree() accepts per-event missingness", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    2000, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = c(onset = 0.5, report = 0, hosp = 0.1), perror = 0
  )
  miss <- colMeans(is.na(sim$observed[c("onset", "report", "hosp")]))
  expect_equal(miss[["onset"]], 0.5, tolerance = 0.1)
  expect_identical(miss[["report"]], 0)
  expect_equal(miss[["hosp"]], 0.1, tolerance = 0.3)
  expect_error(
    simulate_epidisttree(
      10, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      pmiss = c(0.1, 0.2)
    )
  )
})

test_that("simulate_epidisttree() keeps only those entered by obs_date", {
  withr::local_seed(5)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  obs_date <- as.Date("2025-02-01")
  sim <- simulate_epidisttree(
    500, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0.2, perror = 0, obs_date = obs_date, entry = "hosp"
  )
  expect_true(all(sim$true$hosp <= obs_date))
  all_sim <- simulate_epidisttree(
    500, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0.2, perror = 0, obs_date = obs_date
  )
  expect_true(any(all_sim$true$hosp > obs_date))
  expect_error(
    simulate_epidisttree(
      10, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      entry = "death"
    ),
    "entry"
  )
})

# Chi-squared test of simulated daily delays against the double censored,
# truncated pmf the likelihood uses.
expect_delays_match_dpcens <- function(delay, pdist, args, D, growth) {
  pcens_args <- c(
    list(
      x = 0:(D - 1), pdist = pdist, pwindow = 1, swindow = 1, L = 0, D = D
    ),
    args
  )
  if (growth != 0) {
    pcens_args$dprimary <- primarycensored::dexpgrowth
    pcens_args$primary_args <- list(r = growth)
  }
  pmf <- do.call(primarycensored::dpcens, pcens_args)
  counts <- tabulate(delay + 1, nbins = D)
  expect_identical(sum(counts), length(delay))
  test <- suppressWarnings(stats::chisq.test(counts, p = pmf / sum(pmf)))
  expect_gt(test$p.value, 0.001)
  return(invisible(test))
}

test_that("simulated delays match primarycensored's pmf", {
  withr::local_seed(58)
  delays <- epidisttree_delays(c("onset", "hosp"), c("hosp", "death"))
  family <- epidisttree_family("gamma", hospdeath = "lognormal")
  start <- as.Date("2025-01-01")
  end <- as.Date("2025-03-01")
  mean <- c(5, 4)
  sd <- c(3, 3)
  sdlog <- sqrt(log(1 + (sd[2] / mean[2])^2))
  for (growth in c(0, 0.2)) {
    sim <- simulate_epidisttree(
      20000, delays,
      mean = mean, sd = sd, family = family, start = start, end = end,
      pgrowth = growth,
      pmiss = 0, perror = 0, obs_date = end + 200,
      max_delay = 12
    )
    tr <- sim$true
    expect_delays_match_dpcens(
      as.numeric(tr$hosp - tr$onset), stats::pgamma,
      list(shape = (mean[1] / sd[1])^2, rate = mean[1] / sd[1]^2),
      D = 12, growth = growth
    )
    expect_delays_match_dpcens(
      as.numeric(tr$death - tr$hosp), stats::plnorm,
      list(meanlog = log(mean[2]) - sdlog^2 / 2, sdlog = sdlog),
      # The middle event's time in its day is not tilted by growth.
      D = 12, growth = 0
    )
  }
})

test_that("weibull and exponential delays match primarycensored's pmf", {
  withr::local_seed(7)
  shape <- 1.5
  scale <- 5 / gamma(1 + 1 / shape)
  sd <- scale * sqrt(gamma(1 + 2 / shape) - gamma(1 + 1 / shape)^2)
  expect_delays_match_dpcens(
    .edt_rdelay(20000, "weibull", 5, sd, max_delay = 15),
    stats::pweibull, list(shape = shape, scale = scale),
    D = 15, growth = 0
  )
  expect_delays_match_dpcens(
    .edt_rdelay(20000, "exponential", 3, 3, max_delay = 15, pgrowth = 0.1),
    stats::pexp, list(rate = 1 / 3),
    D = 15, growth = 0.1
  )
  expect_error(.edt_rdelay(10, "gengamma", 3, 2), "needs.*dpars")
})

test_that("generalised gamma delays are simulated from their parameters", {
  withr::local_seed(8)
  dpars <- list(mu = 1.2, sigma = 0.6, Q = 1.4)
  natural <- epidist::epidist_family_dist("gengamma")$args(dpars)
  expect_delays_match_dpcens(
    .edt_rdelay(20000, "gengamma", dpars = dpars, max_delay = 15),
    flexsurv::pgengamma.orig, natural,
    D = 15, growth = 0
  )
})

test_that("the Weibull shape is found for any coefficient of variation", {
  delay_dist <- epidist::epidist_family_dist("weibull")
  for (cv in c(0.005, 0.05, 1, 20, 1000)) {
    args <- delay_dist$args(.edt_from_moments("weibull", 6, 6 * cv))
    g1 <- gamma(1 + 1 / args$shape)
    sd <- args$scale * sqrt(gamma(1 + 2 / args$shape) - g1^2)
    expect_equal(sd / (args$scale * g1), cv, tolerance = 1e-4)
  }
  expect_error(.edt_from_moments("weibull", 6, 0), "positive")
})

test_that("simulate_epidisttree() takes family parameters for any delay", {
  withr::local_seed(9)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  start <- as.Date("2025-01-01")
  end <- as.Date("2025-03-01")
  sim <- simulate_epidisttree(
    3000, delays,
    mean = c(3, NA), sd = c(2, NA),
    dpars = list(onsethosp = list(mu = 1.2, sigma = 0.6, Q = 1.4)),
    family = epidisttree_family(onsethosp = epidist::gengamma()),
    start = start, end = end, pmiss = 0, perror = 0, max_delay = 15
  )
  tr <- sim$true
  natural <- epidist::epidist_family_dist("gengamma")$args(
    list(mu = 1.2, sigma = 0.6, Q = 1.4)
  )
  expect_delays_match_dpcens(
    as.numeric(tr$hosp - tr$onset), flexsurv::pgengamma.orig, natural,
    D = 15, growth = 0
  )
  expect_error(
    simulate_epidisttree(
      10, delays,
      mean = c(3, NA), sd = c(2, NA),
      start = start, end = end
    ),
    "mean.*sd.*dpars"
  )
  expect_error(
    simulate_epidisttree(
      10, delays,
      mean = c(3, 5), sd = c(2, 3),
      dpars = list(onsethosp = list(mu = 1)),
      start = start, end = end
    ),
    "dpars"
  )
})

test_that("simulate_epidisttree() can leave delays untruncated", {
  withr::local_seed(1)
  delays <- epidisttree_delays("onset", "report")
  sim <- simulate_epidisttree(
    2000, delays,
    mean = 10, sd = 8,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    pmiss = 0, perror = 0, max_delay = Inf
  )
  expect_gt(max(as.numeric(sim$true$report - sim$true$onset)), 30)
})

test_that("simulated wrong dates follow the model's error distribution", {
  withr::local_seed(11)
  delays <- epidisttree_delays("onset", "report")
  start <- as.Date("2025-01-01")
  obs_date <- as.Date("2025-01-10")
  sim <- simulate_epidisttree(
    4000, delays,
    mean = 3, sd = 2, start = start, end = obs_date,
    pmiss = 0, perror = 1, obs_date = obs_date
  )
  obs <- as.integer(sim$observed$onset - start) + 1L
  true <- as.integer(sim$true$onset - start) + 1L
  n_days <- as.integer(obs_date - start) + 1L
  # The model draws a wrong date uniformly over every day, the true day
  # included, and flags it as an error.
  expect_true(all(sim$error$onset))
  test <- stats::chisq.test(tabulate(obs, nbins = n_days))
  expect_gt(test$p.value, 0.001)
  same <- stats::binom.test(sum(obs == true), length(obs), 1 / n_days)
  expect_gt(same$p.value, 0.001)
})

test_that("simulated kernel errors fall near the true date", {
  withr::local_seed(12)
  delays <- epidisttree_delays("onset", "report")
  start <- as.Date("2025-01-01")
  obs_date <- as.Date("2025-03-01")
  sim <- simulate_epidisttree(
    4000, delays,
    mean = 3, sd = 2, start = start, end = obs_date,
    pmiss = 0, perror = 1, error = "laplace", errorscale = 2,
    obs_date = obs_date, max_delay = 10
  )
  shift <- as.integer(sim$observed$onset - sim$true$onset)
  expect_true(all(sim$error$onset))
  # No shift is longer than the reach of the kernel, as in the model.
  expect_true(all(
    abs(shift) >= 1 & abs(shift) <= .edt_error_reach("laplace")
  ))
  # Away from the ends of the window the shifts follow the kernel.
  true <- as.integer(sim$true$onset - start)
  inside <- true >= 14 & true <= as.integer(obs_date - start) - 14
  k <- abs(shift[inside])
  p <- exp(-(1:10) / 2)
  test <- stats::chisq.test(
    tabulate(k[k <= 10], nbins = 10),
    p = p / sum(p)
  )
  expect_gt(test$p.value, 0.001)
})

test_that("simulated error mixtures take their weights", {
  withr::local_seed(13)
  delays <- epidisttree_delays("onset", "report")
  start <- as.Date("2025-01-01")
  obs_date <- as.Date("2025-06-01")
  sim <- simulate_epidisttree(
    4000, delays,
    mean = 3, sd = 2, start = start, end = obs_date,
    pmiss = 0, perror = 1, error = c("uniform", "normal"),
    errorsd = 1, errortheta = c(0.4, 0.6), obs_date = obs_date
  )
  shift <- abs(as.integer(sim$observed$onset - sim$true$onset))
  # Normal errors move a date by at most 10 days, and few uniform errors over
  # 152 days fall that close.
  far <- mean(shift > 10)
  expect_equal(far, 0.4 * (1 - 21 / 152), tolerance = 0.05)
  expect_error(
    simulate_epidisttree(
      10, delays,
      mean = 3, sd = 2, start = start, end = obs_date,
      error = c("uniform", "normal"), errortheta = c(0.5, 0.6)
    ),
    "errortheta"
  )
})

test_that("simulate_epidisttree() treats obs_date = Inf as the default", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim_with <- function(...) {
    return(simulate_epidisttree(
      300, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      pmiss = 0.1, perror = 0.2, ...
    ))
  }
  withr::local_seed(4)
  inf <- sim_with(obs_date = Inf)
  withr::local_seed(4)
  default <- sim_with()
  expect_identical(inf, default)
  # A character date is read as a date, without a warning.
  expect_no_warning(sim_with(obs_date = "2025-02-15"))
})


test_that("simulate_epidisttree() matches named pathway_probs by name", {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("dead", "alive"), "dead")
  )
  sim_with <- function(probs, n = 2000) {
    return(simulate_epidisttree(
      n, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      pathway_probs = probs, pmiss = 0, perror = 0
    ))
  }
  withr::local_seed(3)
  sim <- sim_with(c(dead = 0.2, alive = 0.8))
  expect_equal(mean(sim$observed$pathway == "dead"), 0.2, tolerance = 0.15)
  # The order of the names does not matter.
  withr::local_seed(3)
  reordered <- sim_with(c(alive = 0.8, dead = 0.2))
  expect_identical(reordered$observed$pathway, sim$observed$pathway)
  # Unnamed probabilities follow the order of the pathways in `delays`.
  expect_identical(.edt_delay_structure(delays)$pathways, c("alive", "dead"))
  withr::local_seed(3)
  unnamed <- sim_with(c(0.8, 0.2))
  expect_identical(unnamed$observed$pathway, sim$observed$pathway)
  expect_error(sim_with(c(dead = 0.2), n = 10), "alive")
  expect_error(sim_with(c(dead = 0.2, alive = 0.7, other = 0.1)), "other")
  dup <- stats::setNames(c(0.1, 0.2, 0.3), c("dead", "dead", "alive"))
  expect_error(sim_with(dup), "duplicated")
  expect_error(sim_with(c(dead = 0, alive = 0)), "positive")
})

test_that("simulate_epidisttree() checks the values of dpars", {
  withr::local_seed(1)
  delays <- epidisttree_delays("onset", "report")
  bad <- list(
    list(mu = 1, sigma = 0),
    list(mu = 1, sigma = c(1, 2)),
    list(mu = NA_real_, sigma = 1),
    list(mu = Inf, sigma = 1)
  )
  for (d in bad) {
    expect_error(
      simulate_epidisttree(
        10, delays,
        dpars = list(onsetreport = d),
        start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
      ),
      "dpars$onsetreport",
      fixed = TRUE
    )
  }
  # An identity link allows any location, and a log link does not.
  start <- as.Date("2025-01-01")
  end <- as.Date("2025-02-01")
  expect_no_error(simulate_epidisttree(
    10, delays,
    dpars = list(onsetreport = list(mu = -1, sigma = 1)),
    start = start, end = end
  ))
  expect_error(
    simulate_epidisttree(
      10, delays,
      dpars = list(onsetreport = list(mu = -1, shape = 2)),
      family = stats::Gamma(link = "log"),
      start = start, end = end
    ),
    "dpars$onsetreport$mu",
    fixed = TRUE
  )
  expect_error(
    simulate_epidisttree(
      10, delays,
      mean = -1, sd = 1,
      start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
    ),
    "mean"
  )
})

test_that("a middle event has one time within its day", {
  withr::local_seed(528)
  delays <- epidisttree_delays(c("onset", "hosp"), c("hosp", "death"))
  sim <- simulate_epidisttree(
    20000, delays,
    mean = c(0.5, 0.5), sd = c(0.01, 0.01),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0, perror = 0, obs_date = as.Date("2025-06-01"),
    max_delay = 5
  )
  tr <- sim$true
  first <- as.numeric(tr$hosp - tr$onset)
  second <- as.numeric(tr$death - tr$hosp)
  total <- as.numeric(tr$death - tr$onset)
  # Each delay is half a day, so each is 0 or 1 days depending on where the
  # event falls in its day.
  expect_setequal(unique(first), c(0, 1))
  expect_setequal(unique(second), c(0, 1))
  # With one time per event the two half days add to one day, up to the
  # spread of the delays. Independent times in the day would give a
  # variance of 1/2.
  expect_lt(stats::var(total), 0.05)
  expect_equal(mean(total), 1, tolerance = 0.05)
  # The total is one draw, so the variance of the first delay is that of
  # its time within the day, 1/4.
  expect_equal(stats::var(first), 0.25, tolerance = 0.05)
})

test_that("a seed gives the same line list", {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("alive", "dead"), "dead")
  )
  withr::local_seed(7, .rng_kind = "Mersenne-Twister")
  sim <- simulate_epidisttree(
    6, delays,
    mean = c(3, 8), sd = c(2, 4), pmiss = c(0.1, 0.2, 0.3), perror = 0.4,
    error = c("uniform", "laplace"), pgrowth = 0.05,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  )
  day <- function(...) as.Date("2025-01-01") + c(...)
  expect_equal(sim$observed, data.frame(
    id = 1:6, pathway = c("dead", "alive", "dead", "dead", "dead", "dead"),
    onset = day(7, 23, 27, 30, 27, 12), report = day(NA, 25, 43, 39, 15, 20),
    death = day(17, NA, 35, 36, NA, NA), stringsAsFactors = FALSE
  ), tolerance = 1e-8)
  expect_identical(sim$error$onset, rep(c(TRUE, FALSE), each = 3))
  expect_identical(sim$error$report, c(NA, FALSE, FALSE, FALSE, TRUE, FALSE))
})

test_that("the observation date cannot be before the first root date", {
  expect_error(
    simulate_epidisttree(
      5, epidisttree_delays("onset", "report"),
      mean = 3, sd = 2, obs_date = as.Date("2024-12-01"),
      start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
    ),
    "obs_date"
  )
})

test_that("simulate_epidisttree() takes the error family from `family`", {
  sim_with <- function(...) {
    withr::local_seed(5)
    return(simulate_epidisttree(
      200, epidisttree_delays("onset", "report"),
      mean = 3, sd = 2, perror = 0.5,
      start = as.Date("2025-01-01"), end = as.Date("2025-06-01"), ...
    ))
  }
  mixture <- c("laplace", "uniform")
  in_family <- sim_with(family = epidisttree_family(error = mixture))
  expect_identical(in_family, sim_with(error = mixture))
  expect_true("errorthetalaplace" %in% names(in_family$true_probs))
  expect_identical(
    sim_with(family = epidisttree_family(error = mixture), error = mixture),
    in_family
  )
  # A family with no error family has uniform errors, as in a fit.
  expect_identical(sim_with(), sim_with(error = "uniform"))
  expect_identical(sim_with(family = "lognormal"), sim_with())
  expect_error(
    sim_with(family = epidisttree_family(error = mixture), error = "uniform"),
    "error.*family"
  )
})

test_that("simulate_epidisttree() stops when `start` is after `end`", {
  sim_with <- function(end) {
    return(simulate_epidisttree(
      5, epidisttree_delays("onset", "report"),
      mean = 3, sd = 2, start = as.Date("2025-02-01"), end = end
    ))
  }
  expect_error(sim_with(as.Date("2025-01-31")), "start.*end")
  # One day of onsets is allowed.
  expect_no_error(sim_with(as.Date("2025-02-01")))
})

test_that("an error family that `family` lacks says where to give it", {
  delays <- epidisttree_delays("onset", "report")
  # The family's errors are uniform here, though the call does not say so.
  expect_error(
    simulate_epidisttree(
      5, delays,
      mean = c(onsetreport = 3), sd = c(onsetreport = 2),
      start = "2025-01-01", end = "2025-01-10", error = "laplace",
      family = epidisttree_family(onsetreport = Gamma(link = "log"))
    ),
    "uniform unless its `error` says otherwise"
  )
})
