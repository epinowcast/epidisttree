# Rscript turning.R KIND SEED VERSION... Two checks of the new default onset
# curve, s(root_day, k = 4, fx = TRUE) with a normal(0, 0.15) prior on the
# curve's largest daily growth, for the whole term. Issue 919. The simulated
# lists and rules below were written before any of these fits ran. The package
# is feat/default-curve-fx at cb2f2261. turning-read.R applies the rules.
#
# A. Does the narrower prior pull fast growth down enough to move the delays or
#    onsets, compared with 0.25 a day on each column?
# B. Does the new default work in an outbreak that is turning over?
#
# Lists. All but two kinds have 400 people. Each has a report and a hospital date after onset, 70% of
# onsets missing and 5% of dates wrong, and are collected on the last day.
# "Short" delays have means of 5 and 8 days (sd 3 and 4), "long" 15 and 20 (10
# and 12), as in the growth rates article.
# - decline: the ten lists of decline.R, seeds 101 to 110. Onsets fall by 5% a
#   day for 90 days, long delays.
# - waves: seed 301. Growth of 8% a day for 30 days and a fall of 8% a day for
#   30 days, twice, short delays. One list, so it is only described.
# - grow20, grow30: growth of 20% and 30% a day for 30 days, short delays, ten
#   lists each, seeds 321 to 330 and 341 to 350.
# - small20, small30: the same with 50 people, seeds 361 to 370 and 381 to 390. A
#   prior matters most in small lists.
# - turn5, turn10, turn20, turn30: growth of 5% a day for 45 days and then a
#   fall of 5% a day, collected 5, 10, 20 and 30 days after the peak. Short
#   delays, five lists each, seeds 451, 501, 601 and 701 and the four after.
# - long10: as turn10 with long delays, five lists, seeds 801 to 805. Most recent
#   people then have no other date near their onset, so a wrong end of the curve
#   is most likely to move onsets here. It was added before any fit.
# Versions
# - new: the new default, with the package's own prior.
# - old: the same curve in the same package, with normal(0, 0.25) on the
#   largest daily growth of each column. Only the prior differs from new. That is
#   an sd of about 0.36 for the whole curve, against 0.15.
# - new8, old8: the same two with k = 8.
# - S: s(root_day, k = 4), the default before, fitted with the package at
#   874086bf. Its line has the prior of 0.25 a day and its bends normal(0, 1).
# - U: a flat prior. E: exponential growth, the shape simulated in the
#   growing lists, so its error there is what is left when the shape is right.
# - A is new and old on decline, new, old, new8 and old8 on waves, and new, old
#   and E on grow20, grow30, small20 and small30. B is new, new8, S and U on the turn lists, and
#   new, S and U on long10.
# Settings: marginal model, 4 chains of 1000 + 1000, adapt_delta 0.8, the seed
# of the list. A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for
# every parameter and there are no divergences.
#
# Measures for each fit
# - Onsets, from 1000 draws, of people with no onset date: everyone, and
#   "recent" people, first recorded in the last 14 days. Error is posterior mean
#   less truth, in days, averaged over people. Size of error is the average of
#   its absolute value. Coverage is the share in their 90% interval.
# - Delay means and sds, and perror: distance of the posterior median from the
#   truth in posterior sds, and whether the 90% interval holds the truth.
# - Growth a day in the last week: the change in the log curve over its last 7
#   steps, over 7. For turn5 the week includes two days of growth, so the
#   truth is -0.021. It is -0.05 for the other turn lists and long10.
# - Growth a day over the whole window, and the share of onsets on the wrong
#   day (half the summed difference from the true curve).
#
# Reading them. Differences are paired by list, averaged with equal weight, with
# a 95% t interval over lists. The sizes are those of decline.R.
# - Recent people: "worse" if the size of error is larger by more than 1 day and
#   the interval is above 0. "Not worse" if the whole interval is below 1 day.
#   Anything else is "not settled".
# - Everyone with no onset date: the same with 0.25 days.
# - A delay mean or sd, or perror, is flagged if its distance from the truth is
#   more than 0.5 posterior sds larger on average.
# - The signed shifts in onsets, delays and growth are reported beside these. A
#   delay that moves by 0.3 posterior sds or more is named.
# - All fits are used. The same is given for the lists where both are good.
# A, new against old, for each of decline and the four kinds of growing list
# - Fast growth is pulled down noticeably if growth in the last week is lower by
#   more than 0.02 a day on average. At 0.3 a day that is a doubling time of 2.5
#   days in place of 2.3.
# - The prior matters if anything is worse or flagged. It does not if both
#   groups of people are not worse and nothing is flagged. Otherwise it is not
#   settled. Growth pulled down with neither moved is reported as just that.
# B, on the 20 turn lists together. Each time after the peak has 5 lists, so it
#   is described and not judged.
# - new against new8, S and U by the rules above.
# - The end of the curve is right if the 90% interval of growth in the last week
#   holds the truth in at least 16 of 20 lists. With honest intervals fewer than
#   16 has a chance of about 4%.
# - A delay mean or sd is right if its interval holds the truth in at least 16
#   of 20 lists, and its signed distance averages within 0.5 posterior sds.
# - Onsets are right if at least 80% of people are in their 90% interval, and
#   the average error is within 0.5 days for everyone and 1 day for recent
#   people, or its 95% interval over lists includes 0.
# - The delays and onsets are given again for the lists where the interval of
#   the last week misses the truth, to show if they are right where the end of
#   the curve is not.
# - long10 is described beside these. It is not judged, and not in the 20 lists.
# Added after the results above were read, and before any fit of new8 on decline
# - new8 on the ten declining lists, as new did worst there. It is compared with
#   new and with S by the rules for onsets, delays and good fits. The error in
#   growth in the last week is compared by its size, as in turning-extra.R. The
#   interval of growth is right if it holds the truth in at least 8 of 10 lists.
#   turning-k8.R does this, and gives the cost of new8 against new.
# Every fit is reported, errors and misses too. No list, seed, prior or rule
# changes after a fit, and the prior is not tuned to these results.
eval(parse("inst/dev/bench/decline.R"))
suppressMessages(library(tibble))
testing <- nzchar(Sys.getenv("BENCH_TEST"))

delay_sets <- list(
  short = list(mean = c(report = 5, hosp = 8), sd = c(report = 3, hosp = 4)),
  long = list(mean = true_mean, sd = true_sd)
)
kinds <- tribble(
  ~kind, ~rate, ~days, ~delays, ~seeds, ~versions,
  "decline", -0.05, 90, "long", 101:110,
  c("new", "old", "new8"),
  "waves", c(0.08, -0.08, 0.08, -0.08), rep(30, 4), "short", 301,
  c("new", "old", "new8", "old8"),
  "grow20", 0.2, 30, "short", 321:330, c("new", "old", "E"),
  "grow30", 0.3, 30, "short", 341:350, c("new", "old", "E"),
  "small20", 0.2, 30, "short", 361:370, c("new", "old", "E"),
  "small30", 0.3, 30, "short", 381:390, c("new", "old", "E"),
  "turn5", c(0.05, -0.05), c(45, 5), "short", 451:455,
  c("new", "new8", "S", "U"),
  "turn10", c(0.05, -0.05), c(45, 10), "short", 501:505,
  c("new", "new8", "S", "U"),
  "turn20", c(0.05, -0.05), c(45, 20), "short", 601:605,
  c("new", "new8", "S", "U"),
  "turn30", c(0.05, -0.05), c(45, 30), "short", 701:705,
  c("new", "new8", "S", "U"),
  "long10", c(0.05, -0.05), c(45, 10), "long", 801:805, c("new", "S", "U")
)

#' The true log curve of a kind of list, and growth over its last week
true_curve <- function(k) {
  daily <- rep(k$rate[[1]], k$days[[1]])
  lq <- cumsum(daily) - daily[1]
  lq - log(sum(exp(lq)))
}
last_week <- function(lq) (lq[length(lq)] - lq[length(lq) - 7]) / 7
whole <- function(lq) (lq[length(lq)] - lq[1]) / (length(lq) - 1)

#' A line list of 400 people, or 50 if small, whose onsets grow by `rate` over each of `days`,
#' as in the growth rates article
simulate_phases <- function(k, seed) {
  set.seed(seed)
  days <- k$days[[1]]
  d <- delay_sets[[k$delays]]
  to <- start + cumsum(days) - 1
  from <- to - days + 1
  last <- max(to)
  share <- exp(true_curve(k))
  n <- round(20000 * rowsum(share, rep(seq_along(days), days))[, 1])
  sides <- lapply(seq_along(days), function(i) {
    simulate_epidisttree(
      n[[i]], delays,
      mean = d$mean, sd = d$sd, family = Gamma(link = "log"),
      start = from[i], end = to[i], pgrowth = k$rate[[1]][i],
      pmiss = c(onset = 0.7, report = 0.1, hosp = 0.2), perror = 0.05,
      obs_date = last, date_min = start, max_delay = Inf
    )
  })
  true <- bind_rows(lapply(sides, `[[`, "true"))
  rows <- sort(sample(nrow(true), if (grepl("^small", k$kind)) 50 else 400))
  observed <- bind_rows(lapply(sides, `[[`, "observed")) |>
    slice(rows) |>
    mutate(id = row_number())
  people <- transmute(
    observed, id,
    missing = is.na(onset),
    first = pmin(onset, report, hosp, na.rm = TRUE),
    late = first > last - 14
  )
  people$onset <- true$onset[rows]
  list(observed = observed, people = people, last = last)
}

simulate_kind <- function(k, seed) {
  if (k$kind != "decline") return(simulate_phases(k, seed))
  c(simulate_list(seed), list(last = end))
}

versions_curve <- list(
  new = lf(lroot ~ s(root_day, k = 4, fx = TRUE)),
  new8 = lf(lroot ~ s(root_day, k = 8, fx = TRUE)),
  S = lf(lroot ~ s(root_day, k = 4))
)
versions_curve$old <- versions_curve$new
versions_curve$old8 <- versions_curve$new8

tree_data <- function(sim, version) {
  primary <- c(U = "uniform", E = "expgrowth")[version]
  as_epidist_tree_model(
    sim$observed, delays,
    obs_date = sim$last, date_min = start, id = "id",
    primary = if (is.na(primary)) "curve" else primary[[1]]
  )
}

#' epidist() on one version, or only its Stan code or data
fit_version <- function(data, version, fn, prior = NULL, ...) {
  formula <- by_event
  if (version %in% names(versions_curve)) {
    formula <- formula + versions_curve[[version]]
  }
  epidist(
    data,
    formula = formula, family = Gamma(link = "log"), prior = prior,
    backend = "cmdstanr", fn = fn, ...
  )
}

#' normal(0, 0.25) on the largest daily growth of each column of the curve
column_prior <- function(data, version) {
  a <- unclass(fit_version(data, version, brms::make_standata))
  x <- a$Xs_lroot[as.integer(a$edt_grid), , drop = FALSE]
  sds <- 0.25 / apply(abs(diff(x)), 2, max)
  Reduce(`+`, lapply(seq_along(sds), function(j) {
    set_prior(
      sprintf("normal(0, %.12g)", sds[j]),
      class = "b", coef = colnames(x)[j], dpar = "lroot"
    )
  }))
}

#' Prior sd of the curve's growth on its steepest day
#' @param prior The prior set here, or `NULL` for that of the package.
steepest <- function(data, version, prior) {
  a <- unclass(fit_version(data, version, brms::make_standata))
  x <- a$Xs_lroot[as.integer(a$edt_grid), , drop = FALSE]
  sds <- if (is.null(prior)) {
    unlist(a[paste0("edt_growth_sd_", colnames(x))])
  } else {
    as.numeric(sub(".*, (.*)[)]", "\\1", prior$prior))
  }
  stopifnot(length(sds) == ncol(x), !anyNA(sds))
  sqrt(max(colSums((t(diff(x)) * as.numeric(sds))^2)))
}

#' The lines of Stan code with the prior of the curve
curve_prior_lines <- function(data, version, prior) {
  code <- fit_version(data, version, brms::make_stancode, prior = prior)
  code <- strsplit(as.character(code), "\n")[[1]]
  trimws(grep("lpdf.*(bs?|sds)_lroot|growth.*lpdf", code, value = TRUE))
}

quants <- function(x) {
  data.frame(
    median = median(x), sd = stats::sd(x),
    lower = unname(quantile(x, 0.05)), upper = unname(quantile(x, 0.95))
  )
}

fit_list <- function(k, seed, version) {
  id <- paste(k$kind, seed, version, sep = "-")
  # A test of the scripts uses other lists, so it shows nothing of the real ones.
  sim <- simulate_kind(k, if (testing) seed + 5000 else seed)
  data <- tree_data(sim, version)
  curved <- version %in% names(versions_curve)
  prior <- if (version %in% c("old", "old8")) column_prior(data, version)
  if (curved) {
    shown <- curve_prior_lines(data, version, prior)
    shown <- grep("lroot|edt_growth", shown, value = TRUE)
    width <- steepest(data, version, prior)
    cat(
      "PRIOR", id, "| sd of growth on the steepest day", signif(width, 5), "|",
      paste(shown, collapse = " "), "\n"
    )
    if (version %in% c("new", "new8")) stopifnot(abs(width - 0.15) < 1e-6)
    if (!is.null(prior)) {
      set <- sprintf("| 0, %s", sub(".*, (.*)[)]", "\\1", prior$prior))
      stopifnot(all(vapply(set, \(s) any(grepl(s, shown, fixed = TRUE)), NA)))
    }
    if (version == "new") {
      # The formula written here is the package's default.
      for (fn in list(brms::make_stancode, brms::make_standata)) {
        stopifnot(isTRUE(all.equal(
          unclass(fit_version(data, "default", fn)),
          unclass(fit_version(data, version, fn)),
          check.attributes = FALSE
        )))
      }
    }
  }
  fit <- fit_version(
    data, version, brms::brm,
    prior = prior, chains = 4, cores = 4,
    iter = if (testing) 200 else 2000, seed = seed, refresh = 0, silent = 2,
    control = list(adapt_delta = 0.8)
  )
  s <- posterior::summarise_draws(
    posterior::as_draws_array(fit), "rhat", "ess_bulk", "ess_tail"
  )
  nuts <- nuts_params(fit)
  total <- function(p) sum(nuts$Value[nuts$Parameter == p])
  check <- data.frame(
    rhat = max(s$rhat, na.rm = TRUE), bulk = min(s$ess_bulk, na.rm = TRUE),
    tail = min(s$ess_tail, na.rm = TRUE), divergent = total("divergent__"),
    gradients = total("n_leapfrog__")
  )
  check$good <- with(
    check, rhat < 1.01 & bulk >= 400 & tail >= 400 & divergent == 0
  )

  set.seed(seed)
  n_draws <- if (testing) 100 else 1000
  dates <- epidisttree_date_draws(fit, data, ndraws = n_draws) |>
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
    mutate(covered = lower <= 0 & upper >= 0)

  d <- delay_sets[[k$delays]]
  sums <- epidisttree_delay_summary_draws(fit)
  prob <- filter(epidisttree_prob_draws(fit), event == "onset")
  estimates <- bind_rows(lapply(names(d$mean), function(e) {
    x <- sums[sums$delay == paste("onset to", e), ]
    stopifnot(nrow(x) > 0)
    bind_rows(
      cbind(what = paste(e, "mean"), quants(x$mean), true = d$mean[[e]]),
      cbind(what = paste(e, "sd"), quants(x$sd), true = d$sd[[e]])
    )
  })) |>
    bind_rows(cbind(what = "perror", quants(prob$perror), true = 0.05))

  # Draws of the log curve, a row for each day.
  truth <- true_curve(k)
  W <- length(truth)
  lq <- if (curved) {
    r <- epidisttree_root_draws(fit)
    r <- r[order(r$.draw, r$date), ]
    log(matrix(r$prior, nrow = W))
  } else if (version == "E") {
    pg <- as.data.frame(fit)[["b_pgrowth_Intercept"]]
    outer(seq_len(W), pg)
  } else {
    matrix(0, W, 2)
  }
  stopifnot(nrow(lq) == W, attr(data, "edt_W") == W)
  growth <- bind_rows(
    cbind(
      what = "last week", quants(apply(lq, 2, last_week)),
      true = last_week(truth)
    ),
    cbind(what = "whole", quants(apply(lq, 2, whole)), true = whole(truth))
  )
  share <- sweep(exp(lq), 2, colSums(exp(lq)), "/")
  misplaced <- sum(abs(rowMeans(share) - exp(truth))) / 2
  tag <- function(x) cbind(kind = k$kind, seed = seed, version = version, x)
  out <- lapply(
    list(
      check = check, people = people, estimates = estimates, growth = growth,
      curve = data.frame(
        day = seq_len(W), true = exp(truth), mean = rowMeans(share),
        lower = apply(share, 1, quantile, 0.05),
        upper = apply(share, 1, quantile, 0.95)
      ),
      misplaced = data.frame(misplaced = misplaced)
    ), tag
  )
  saveRDS(out, file.path("work", paste0(id, ".rds")))
  cat(
    "RESULT", id, if (check$good) "good" else "MISS", "rhat",
    round(check$rhat, 4), "bulk", round(check$bulk), "tail",
    round(check$tail), "divergences", check$divergent, "gradients",
    check$gradients, "\n"
  )
}

args <- commandArgs(TRUE)
if (sys.nframe() == 0 && length(args) > 0) {
  k <- kinds[kinds$kind == args[1], ]
  seeds <- as.integer(strsplit(args[2], ",")[[1]])
  stopifnot(nrow(k) == 1, seeds %in% k$seeds[[1]])
  todo <- if (length(args) > 2) args[-(1:2)] else k$versions[[1]]
  stopifnot(todo %in% k$versions[[1]])
  # S is the default before, so it needs the package before.
  before <- basename(dirname(find.package("epidisttree"))) == "old-lib"
  todo <- if (before) intersect(todo, "S") else setdiff(todo, "S")
  cat("PACKAGE", find.package("epidisttree"), "\n")
  failed <- FALSE
  for (seed in seeds) {
    for (version in todo) {
      tryCatch(fit_list(k, seed, version), error = function(e) {
        failed <<- TRUE
        cat("RESULT", k$kind, seed, version, "ERROR", conditionMessage(e), "\n")
      })
    }
  }
  if (testing && failed) quit(status = 1)
}
