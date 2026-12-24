# Rscript decline.R SEED. Does the onset curve with no penalty put the onsets of
# recently recorded people too early when an outbreak declines and delays are
# long? In the growth rates article it put them about 12 days too early on one
# such line list, against 8 for the default. Run with a seed from 101 to 110, or
# source for the functions. Issue 919.
#
# Rules, written before any fit here.
# Data
# - 10 new line lists, seeds 101 to 110, simulated as in the article: 400
#   people, onsets fall by 5% a day for 90 days, gamma delays of mean 15 (sd 10)
#   to report and 20 (12) to hospital, 70% of onsets missing, 5% wrong dates.
#   The article's own list is left out, as it raised the question.
# - "Late" people are first recorded in the last 14 days and have no onset date.
#   Known from the simulation alone: there are 3 to 10 of them in a list, 62
#   in all, of about 270 a list with no onset date. A large error for them is for
#   few people, so every result is also given for everyone with no onset date.
# Versions, all with the growth prior of the branch
# - S, s(root_day, k = 4), the default. TF, s(root_day, k = 4, fx = TRUE).
#   V, S with the amount of bend fixed at growth of 0.25 a day. P, poly(root_day,
#   3). U, a flat root prior. E, primary = "expgrowth".
# - E is the model the data were simulated from, so its error is what is left
#   when the shape of the curve is right. It is the main reference.
# - The truth is a straight line on the log scale. The prior of S on its bends is
#   narrow here, so S is close to E by design. This is a fair test of whether
#   TF is worse on a steady decline. It does not show that S is better when the
#   decline is not steady.
# Settings: marginal model, 4 chains of 1000 + 1000, adapt_delta 0.8, the seed of
# the list. A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every
# parameter and there are no divergences. S missed on all three lists with long
# delays in the article. So comparisons with S are given for all lists and for
# the lists where both fits are good.
# Measures, from 1000 draws of each person's onset, for each list
# - Error: posterior mean less true onset, in days, averaged over people.
#   Negative is too early. Size of error: the average of its absolute value.
# - Coverage: the share of people whose onset is in their 90% interval, pooled
#   over lists.
# - Delay means and sds and perror: distance of the posterior median from the
#   truth in posterior sds.
# Reading them, for TF, V and P against S and against E
# - Differences are paired by list and averaged with equal weight, with a 95% t
#   interval over the 10 lists.
# - Late people: "worse" if the size of error is larger by more than 1 day and
#   the interval is above 0. "Not worse" if the whole interval is below 1 day.
#   Anything else is "not settled", and is reported as that.
# - Everyone with no onset date: the same with 0.25 days.
# - A delay is flagged if its distance is over 0.5 larger on average, the rule of
#   the other rounds. Coverage is flagged below 80%.
# - The difference in error, with its sign, is reported to show which way.
# - Every fit is reported. No seed, prior or rule changes after a fit, and no
#   list is added to settle a result.
# What the prior alone does is in decline-prior.R, run before any fit:
# - With growth held at -0.05 a day in each half of the time before the last two
#   weeks, the prior moves the onset of someone recorded then by a mean of -0.4
#   days for TF, -0.2 for V, -0.1 for P and 0.0 for S. 90% of draws are within
#   about 2 days for the first three.
# - With only the average before the last two weeks held, the means are -1.0,
#   -0.8, -0.9 and 0.0 days, but 90% of draws of the first three span -23 to 17
#   days. S spans -2 to 2.
# - A flat curve moves it 7.3 days late.
# So the prior of TF is wide and not one-sided. If TF puts people clearly early,
# the prior's average pull alone does not explain it.
suppressMessages({
  library(epidisttree)
  library(epidist)
  library(brms)
  library(dplyr)
})
start <- as.Date("2025-01-01")
days <- 90
end <- start + days - 1
true_mean <- c(report = 15, hosp = 20)
true_sd <- c(report = 10, hosp = 12)
delays <- epidisttree_delays(
  c("onset", "onset"), c("report", "hosp"),
  name = c("report", "hosp")
)
lists <- 101:110
dir.create("work", FALSE)

#' A line list of 400 people as in the growth rates article
simulate_list <- function(seed) {
  set.seed(seed)
  sim <- simulate_epidisttree(
    20000, delays,
    mean = true_mean, sd = true_sd, family = Gamma(link = "log"),
    start = start, end = end, pgrowth = -0.05,
    pmiss = c(onset = 0.7, report = 0.1, hosp = 0.2), perror = 0.05,
    obs_date = end, date_min = start, max_delay = Inf
  )
  rows <- sort(sample(nrow(sim$true), 400))
  observed <- mutate(slice(sim$observed, rows), id = row_number())
  people <- transmute(
    observed, id,
    missing = is.na(onset),
    first = pmin(onset, report, hosp, na.rm = TRUE),
    late = first > end - 14
  )
  people$onset <- sim$true$onset[rows]
  list(observed = observed, people = people)
}

by_event <- bf(mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1)
curves <- list(
  S = lf(lroot ~ s(root_day, k = 4)),
  TF = lf(lroot ~ s(root_day, k = 4, fx = TRUE)),
  V = lf(lroot ~ s(root_day, k = 4)),
  P = lf(lroot ~ poly(root_day, 3))
)
versions <- c(names(curves), "U", "E")

model_data <- function(sim, version) {
  primary <- c(U = "uniform", E = "expgrowth")[version]
  as_epidist_tree_model(
    sim$observed, delays,
    obs_date = end, date_min = start, id = "id",
    primary = if (is.na(primary)) "curve" else primary[[1]]
  )
}

#' Largest sd of a smooth's growth per day at an sd of 1, as in curves.R
growth_size <- function(sdata) {
  day <- unique(cbind(sdata$Xs_lroot, sdata$Zs_lroot_1_1))
  stopifnot(ncol(sdata$Xs_lroot) == 1, nrow(day) == days)
  max(sqrt(rowSums(diff(day[order(day[, 1]), -1])^2)))
}

run <- function(data, version, fn, ...) {
  formula <- by_event
  if (version %in% names(curves)) formula <- formula + curves[[version]]
  prior <- NULL
  if (version == "V") {
    size <- growth_size(unclass(run(data, "S", brms::make_standata)))
    prior <- set_prior(
      sprintf("constant(%.10g)", 0.25 / size),
      class = "sds", dpar = "lroot"
    )
  }
  epidist(
    data,
    formula = formula, family = Gamma(link = "log"), prior = prior,
    backend = "cmdstanr", fn = fn, ...
  )
}

fit_one <- function(sim, version, seed) {
  data <- model_data(sim, version)
  fit <- run(
    data, version, brms::brm,
    chains = 4, cores = 4, iter = 2000, seed = seed,
    refresh = 0, silent = 2, control = list(adapt_delta = 0.8)
  )
  id <- paste("decline", version, seed, sep = "-")
  saveRDS(fit, file.path("work", paste0(id, ".rds")))
  s <- posterior::summarise_draws(
    posterior::as_draws_array(fit), "rhat", "ess_bulk", "ess_tail"
  )
  nuts <- nuts_params(fit)
  total <- function(p) sum(nuts$Value[nuts$Parameter == p])
  fit_check <- data.frame(
    version, seed,
    rhat = max(s$rhat, na.rm = TRUE), bulk = min(s$ess_bulk, na.rm = TRUE),
    tail = min(s$ess_tail, na.rm = TRUE), divergent = total("divergent__"),
    gradients = total("n_leapfrog__")
  )
  fit_check$good <- with(
    fit_check, rhat < 1.01 & bulk >= 400 & tail >= 400 & divergent == 0
  )
  set.seed(seed)
  dates <- epidisttree_date_draws(fit, data, ndraws = 1000) |>
    filter(event == "onset", is.na(recorded)) |>
    left_join(sim$people, by = "id") |>
    mutate(error = as.numeric(date - onset))
  stopifnot(
    all(dates$missing), n_distinct(dates$id) == sum(sim$people$missing)
  )
  people <- dates |>
    summarise(
      mean = mean(error), lower = quantile(error, 0.05),
      upper = quantile(error, 0.95), .by = c(id, late)
    ) |>
    mutate(version, seed, covered = lower <= 0 & upper >= 0)
  # The article's number, the average over people in each draw.
  average <- dates |>
    filter(late) |>
    summarise(error = mean(error), .by = .draw) |>
    summarise(
      median = median(error), lower = quantile(error, 0.05),
      upper = quantile(error, 0.95)
    ) |>
    mutate(version, seed)
  sums <- epidisttree_delay_summary_draws(fit)
  prob <- epidisttree_prob_draws(fit) |>
    filter(event == "onset")
  estimates <- c(
    split(sums$mean, paste(sums$delay, "mean")),
    split(sums$sd, paste(sums$delay, "sd")), list(perror = prob$perror)
  )
  estimates <- data.frame(
    version, seed,
    what = names(estimates), median = vapply(estimates, median, 1),
    sd = vapply(estimates, stats::sd, 1), row.names = NULL
  )
  cat(
    "RESULT", id, if (fit_check$good) "good" else "MISS", "rhat",
    round(fit_check$rhat, 4), "bulk", round(fit_check$bulk), "tail",
    round(fit_check$tail), "divergences", fit_check$divergent, "gradients",
    fit_check$gradients, "\n"
  )
  saveRDS(
    list(
      check = fit_check, people = people, average = average,
      estimates = estimates
    ),
    file.path("work", paste0(id, "-shown.rds"))
  )
}

seed <- as.integer(commandArgs(TRUE)[1])
if (sys.nframe() == 0 && !is.na(seed)) {
  stopifnot(seed %in% lists)
  sim <- simulate_list(seed)
  for (version in versions) {
    tryCatch(fit_one(sim, version, seed), error = function(e) {
      cat("RESULT decline", version, seed, "ERROR", conditionMessage(e), "\n")
    })
  }
}
