# Rscript latent-curve.R KIND SEED MODEL [PEOPLE]. Does the default root curve,
# s(root_day, k = 8, fx = TRUE), sample in the latent model, and does it give
# the estimates of the marginal model? For #976. Written before any fit.
#
# Lists. Five of those of turning.R, the first seed of each kind and the second
# of the steady decline, so none was picked by its results: turn10 501 (10 days
# after a peak), turn30 701 (30 days after), decline 101 and 102 (90 days, long
# delays), waves 301 (two waves, 120 days). 70% of onsets are missing and 5% of
# dates are wrong.
# Size. One size for all five, the largest of 400, 200 and 100 people for which
# the slowest list should take at most 2.5 hours. That time comes from short
# timing fits to other lists (seeds + 5000, 100 + 100 iterations), as the
# seconds of a chain's sampling times 20 (2000 iterations in place of 100), and
#   only their run times are used. A smaller size is a random part of the list.
# The slowest took 48 seconds at 400 people (waves), so 16 minutes, and all use 400.
# Fits. Latent and marginal model on the same people, gamma delays, default
# priors, 4 chains in parallel, 1000 + 1000, adapt_delta 0.8, the list's seed.
#
# Rules
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   of the model, and there are no divergences.
# - The sampled times of each person (`edt_zu` and `edt_zw`) are not judged by
#   those limits, as a few of hundreds have an R-hat over 1.01 by chance. The
#   share over 1.01, the largest R-hat and the lowest ESS are given for them.
#   This rule was set after the timing run started and before any fit here.
# - Delay means and sds and perror: the move of the latent median from the
#   marginal one, in marginal posterior sds. A move of 0.3 or more is named.
# - Growth in the last week: the move of the median, named at 0.02 a day or more,
#   and whether each 90% interval holds the truth.
# - Error of missing onsets, everyone and recent people, is given beside these.
# - One fit of each, so this can show a problem but not how often it happens.
# - Every fit uses primarycensored at 1f4aa5d. The commit after it can use all of
#   the memory and lose a chain (primarycensored#499). It ended some jobs of a
#   first run, so all ten were run again, those that had finished too. A fit that
#   has lost a chain is a miss, as brms goes on with those left.
# Every fit is reported, and one that is stopped at the time limit is a miss. No
# list, seed, prior, setting or rule changes after a fit. If any misses, nothing
# is tuned to make it pass.
eval(parse("inst/dev/bench/turning.R"))
args <- commandArgs(TRUE)
kind <- args[1]
seed <- as.integer(args[2])
model <- args[3]
n_people <- as.integer(args[4])
stopifnot(model %in% c("latent", "marginal"), n_people %in% c(100, 200, 400))
options(width = 200, digits = 4)

simulate_whole <- simulate_kind
simulate_kind <- function(k, seed) {
  sim <- simulate_whole(k, seed)
  set.seed(seed)
  rows <- sort(sample(nrow(sim$observed), n_people))
  sim$observed <- slice(sim$observed, rows)
  sim$people <- slice(sim$people, rows)
  sim
}
tree_data <- function(sim, version) {
  as_model <- if (model == "latent") {
    as_epidist_tree_latent_model
  } else {
    as_epidist_tree_model
  }
  as_model(sim$observed, delays, obs_date = sim$last, date_min = start, id = "id")
}
fit_plain <- fit_version
fit_version <- function(data, version, fn, ...) {
  out <- fit_plain(data, version, fn, ...)
  if (brms::is.brmsfit(out)) {
    seconds <- rstan::get_elapsed_time(out$fit)
    s <- posterior::summarise_draws(
      posterior::as_draws_array(out), "rhat", "ess_bulk", "ess_tail"
    )
    is_time <- grepl("^edt_z[uw]\\[", s$variable)
    stopifnot(any(is_time) == (model == "latent"))
    # Kept at once, in case a later step fails.
    cat("TIME", kind, seed, model, n_people, "people | warm-up", max(seconds[, 1]),
      "sampling", max(seconds[, 2]), "seconds, slowest chain\n")
    judge <- function(x) {
      data.frame(
        rhat = max(x$rhat, na.rm = TRUE), bulk = min(x$ess_bulk, na.rm = TRUE),
        tail = min(x$ess_tail, na.rm = TRUE)
      )
    }
    nuts <- nuts_params(out)
    divergent <- sum(nuts$Value[nuts$Parameter == "divergent__"])
    main <- judge(s[!is_time, ])
    good <- with(
      main, rhat < 1.01 & bulk >= 400 & tail >= 400 & divergent == 0 &
        brms::nchains(out) == 4
    )
    cat("PARAMETERS", kind, seed, model, if (good) "good" else "MISS",
      "rhat", main$rhat, "bulk", main$bulk, "tail", main$tail,
      "divergences", divergent, "chains", brms::nchains(out), "\n")
    if (any(is_time)) {
      x <- s[is_time, ]
      times <- judge(x)
      cat("TIMES", kind, seed, sum(!is.na(x$rhat)), "times, share over 1.01",
        mean(x$rhat > 1.01, na.rm = TRUE), "largest", times$rhat,
        "bulk", times$bulk, "tail", times$tail, "\n")
    }
    cat("\nParameters\n")
    print(as.data.frame(s[!is_time, ]), row.names = FALSE)
  }
  out
}

# Its RESULT line judges every variable, sampled times too. PARAMETERS is the
# line that applies the rule.
fit_list(kinds[kinds$kind == kind, ], seed, "new8")
file <- file.path("work", paste0(paste(kind, seed, "new8", sep = "-"), ".rds"))
out <- readRDS(file)
file.rename(file, sub("new8", paste0(model, "-", n_people), file))
for (what in c("check", "estimates", "growth")) {
  cat("\n", what, "\n")
  print(out[[what]], row.names = FALSE)
}
print(out$people |> summarise(
  n = n(), error = mean(mean), size = mean(abs(mean)), covered = mean(covered),
  .by = late
))
