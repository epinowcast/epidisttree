# Rscript width.R JOB. Does the growth prior normal(0, 0.15) a day pull fast
# growth down, or change anything else, against normal(0, 0.25)? JOB is 1 to 10.
# The value was chosen for what it means: one sd doubles incidence every 4.6
# days and two every 2.3 days. It is not changed by what these fits show.
#
# Rules, written before any fit here.
# Line lists
# - Ten declining lists, seeds 101 to 110, those of decline.R: 400 people,
#   onsets fall by 5% a day for 90 days, delays of mean 15 and 20 days.
# - One list of 1000 people with two waves, that of waves.R: growth and decline
#   of 8% a day, 30 days each, twice.
# - Fast growth: onsets grow by 0.2 or by 0.3 a day for 30 days and the list is
#   collected on the last of them. Gamma delays of mean 5 (sd 3) to report and 8
#   (4) to hospital, 70% of onsets missing, 5% wrong dates. 400 people and 50
#   people, as fast growth is mostly seen in small lists and a prior matters
#   most there. Seeds 301 to 305 for each, so 20 lists.
# Models, each with the prior at 0.15 (N) and at 0.25 (W)
# - TF, s(root_day, k = 4, fx = TRUE), on every list. Each of its three terms has
#   the prior, so its growth on a day has a prior sd of about 0.21 and 0.35.
# - E, primary = "expgrowth", on the fast lists, as `pgrowth` has this prior too.
# - 31 pairs of TF and 20 of E, so 102 fits. Marginal model, 4 chains of 1000 +
#   1000, adapt_delta 0.8, the seed of the list.
# Reading them, N against W on the same list
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   and there are no divergences.
# - Growth is the average over the last week for TF, and `pgrowth` for E. The
#   difference of posterior medians is averaged over the five lists of a rate and
#   size, with a 95% t interval. The prior pulls fast growth down noticeably if
#   that average is below -0.02 a day. At 0.3 a day that is a doubling time of 2.5
#   days in place of 2.3. The largest difference in one list is also given.
# - The error of each against the truth, and the 90% intervals that hold it.
# - Delays, sds and perror: a move of more than 0.3 posterior sd of W is
#   reported, as in the other rounds.
# - Onsets not recorded: a difference in the average size of error of more than
#   0.25 days over everyone, or 1 day over people first recorded in the last two
#   weeks (declining lists), is reported. The sign of the error is given too.
# - Every fit is reported. No prior, seed or rule changes after a fit.
source_lines <- readLines("inst/dev/bench/decline.R")
eval(parse(text = source_lines[seq_len(
  grep("^fit_one <- ", source_lines) - 1
)]))
library(posterior)
priors <- getFromNamespace(".edt_priors", "epidisttree")
stopifnot(priors()$pgrowth == "normal(0, 0.15)")

#' Set the growth prior the package uses in this session
set_growth <- function(sd) {
  out <- priors()
  out$pgrowth <- sprintf("normal(0, %s)", sd)
  assignInNamespace(".edt_priors", function() out, "epidisttree")
}

fast_list <- function(rate, n, seed) {
  set.seed(seed)
  last <- start + 29
  sim <- simulate_epidisttree(
    20000, delays,
    mean = c(report = 5, hosp = 8), sd = c(report = 3, hosp = 4),
    family = Gamma(link = "log"), start = start, end = last, pgrowth = rate,
    pmiss = c(onset = 0.7, report = 0.1, hosp = 0.2), perror = 0.05,
    obs_date = last, date_min = start, max_delay = Inf
  )
  rows <- sort(sample(nrow(sim$true), n))
  observed <- mutate(slice(sim$observed, rows), id = row_number())
  people <- data.frame(
    id = observed$id, missing = is.na(observed$onset), late = FALSE,
    onset = sim$true$onset[rows]
  )
  list(observed = observed, people = people, last = last, rate = rate)
}

waves_list <- function() {
  s <- readLines("inst/dev/bench/waves.R")
  i <- grep("^s <- readLines|^day0 <- |^phase <- |^x <- ", s)
  env <- new.env(parent = globalenv())
  eval(parse(text = s[i]), env)
  true <- bind_rows(lapply(1:4, function(i) {
    transform(env$phase[[i]]$true, id = paste(i, id))
  }))
  people <- data.frame(
    id = env$x$id, missing = is.na(env$x$onset), late = FALSE,
    onset = true$onset[match(env$x$id, true$id)]
  )
  list(
    observed = env$x, people = people, rate = -0.08, delays = env$sim_delays
  )
}

build <- function(sim, kind, primary) {
  args <- list(
    sim$observed, if (is.null(sim$delays)) delays else sim$delays,
    date_min = start, id = "id", primary = primary,
    obs_date = if (kind == "waves") Inf else sim$last
  )
  if (kind == "waves") args$pathway <- "pathway"
  do.call(as_epidist_tree_model, args)
}

fit_pair <- function(name, sim, kind, model, seed) {
  data <- build(sim, kind, if (model == "E") "expgrowth" else "curve")
  form <- if (kind == "waves") bf(mu ~ 1, ppathhospital ~ 1) else by_event
  if (model == "TF") form <- form + curves$TF
  for (sd in c(0.15, 0.25)) {
    set_growth(sd)
    fit <- epidist(
      data,
      formula = form, backend = "cmdstanr",
      family = if (kind == "waves") lognormal() else Gamma(link = "log"),
      chains = 4, cores = 4, iter = 2000, seed = seed, refresh = 0,
      silent = 2, control = list(adapt_delta = 0.8)
    )
    # The prior that was used, from the fit.
    used <- if (model == "E") {
      fit$prior$prior[fit$prior$dpar == "pgrowth" & nzchar(fit$prior$prior)]
    } else {
      s <- standata(fit)
      x <- s$Xs_lroot[as.integer(s$edt_grid), ]
      g <- as.numeric(unlist(s[grep("^edt_growth_sd_", names(s))]))
      signif(unique(round(g * apply(abs(diff(x)), 2, max), 6)), 4)
    }
    summarise_one(fit, data, sim, name, model, sd, seed, used)
  }
}

summarise_one <- function(fit, data, sim, name, model, sd, seed, used) {
  s <- summarise_draws(as_draws_array(fit), "rhat", "ess_bulk", "ess_tail")
  nuts <- nuts_params(fit)
  total <- function(p) sum(nuts$Value[nuts$Parameter == p])
  check <- data.frame(
    list = name, model, sd, seed,
    used = paste(used, collapse = ","), rhat = max(s$rhat, na.rm = TRUE),
    bulk = min(s$ess_bulk, na.rm = TRUE), tail = min(s$ess_tail, na.rm = TRUE),
    divergent = total("divergent__"), gradients = total("n_leapfrog__")
  )
  check$good <- with(
    check, rhat < 1.01 & bulk >= 400 & tail >= 400 & divergent == 0
  )
  m <- as_draws_matrix(fit)
  growth <- if (model == "E") {
    as.numeric(m[, "b_pgrowth_Intercept"])
  } else {
    lq <- m[, grepl("^edt_lq", colnames(m))]
    lq <- matrix(as.numeric(lq), nrow(lq))
    (lq[, ncol(lq)] - lq[, ncol(lq) - 7]) / 7
  }
  growth <- data.frame(
    list = name, model, sd, seed, truth = sim$rate, median = median(growth),
    lower = quantile(growth, 0.05), upper = quantile(growth, 0.95),
    row.names = NULL
  )
  set.seed(seed)
  dates <- epidisttree_date_draws(fit, data, ndraws = 1000)
  root <- if ("onset" %in% dates$event) "onset" else stop("no onsets")
  people <- dates |>
    filter(event == root, is.na(recorded)) |>
    mutate(id = as.character(id)) |>
    left_join(mutate(sim$people, id = as.character(id)), by = "id") |>
    mutate(error = as.numeric(date - onset)) |>
    summarise(
      mean = mean(error), lower = quantile(error, 0.05),
      upper = quantile(error, 0.95), .by = c(id, late)
    ) |>
    mutate(list = name, model, sd, seed)
  stopifnot(!anyNA(people$mean), nrow(people) == sum(sim$people$missing))
  y <- epidisttree_delay_summary_draws(fit)
  est <- c(
    split(y$mean, paste(y$delay, "mean")), split(y$sd, paste(y$delay, "sd")),
    list(perror = plogis(as.numeric(m[, "b_perror_Intercept"])))
  )
  est <- data.frame(
    list = name, model, sd, seed,
    what = names(est), median = vapply(est, median, 1),
    post_sd = vapply(est, stats::sd, 1), row.names = NULL
  )
  cat(
    "RESULT", name, model, "prior", sd, "used", check$used,
    if (check$good) "good" else "MISS", "rhat", round(check$rhat, 4), "bulk",
    round(check$bulk), "tail", round(check$tail), "divergences",
    check$divergent, "gradients", check$gradients, "growth",
    round(growth$median, 3), "\n"
  )
  id <- paste("width", gsub(" ", "-", name), model, sd, sep = "-")
  saveRDS(
    list(check = check, growth = growth, people = people, estimates = est),
    file.path("work", paste0(id, "-shown.rds"))
  )
}

plan <- rbind(
  data.frame(kind = "decline", rate = NA, n = 400, seed = 101:110, model = "TF"),
  data.frame(kind = "waves", rate = NA, n = 1000, seed = 201, model = "TF"),
  expand.grid(
    kind = "fast", rate = c(0.2, 0.3), n = c(50, 400), seed = 301:305,
    model = c("TF", "E"), stringsAsFactors = FALSE
  )
)
stopifnot(nrow(plan) == 51)
job <- as.integer(commandArgs(TRUE)[1])
if (sys.nframe() == 0 && !is.na(job)) {
  mine <- plan[seq_len(nrow(plan)) %% 10 == job %% 10, ]
  for (i in seq_len(nrow(mine))) {
    p <- mine[i, ]
    tryCatch(
      {
        sim <- switch(p$kind,
          decline = c(simulate_list(p$seed), list(last = end, rate = -0.05)),
          waves = waves_list(),
          fast = fast_list(p$rate, p$n, p$seed)
        )
        name <- trimws(paste(p$kind, if (p$kind == "fast") {
          paste(p$rate, p$n)
        }, p$seed))
        fit_pair(name, sim, p$kind, p$model, p$seed)
      },
      error = function(e) {
        cat("RESULT", unlist(p), "ERROR", conditionMessage(e), "\n")
      }
    )
  }
}
