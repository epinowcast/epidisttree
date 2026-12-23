# Compares three starts of the range of wrong dates, on the same simulated line
# lists: the default, the first recorded date, and the true `date_min`. The
# root window of the second is that of the default.
# Rscript date-min.R <n> <perror> <max_delay> <cut> <reps>
args <- commandArgs(TRUE)
n <- as.integer(args[1])
perror <- as.numeric(args[2])
max_delay <- as.integer(args[3])
cut <- args[4] == "cut"
reps <- as.integer(args[5])
options(cmdstanr_write_stan_file_dir = tempdir())

library(epidisttree)
delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
events <- c("onset", "report", "hosp")
start <- as.Date("2025-01-01")
obs_date <- if (cut) as.Date("2025-01-25")
growth <- if (cut) 0.1 else 0
dpars <- list(
  onsetreport = list(mu = 1, sigma = 0.5), onsethosp = list(mu = 1.6, sigma = 0.4)
)
moments <- function(mu, sigma) {
  mean <- exp(mu + sigma^2 / 2)
  return(cbind(mean = mean, sd = mean * sqrt(exp(sigma^2) - 1)))
}
quantities <- function(d) {
  one <- moments(d[, "b_Intercept"], exp(d[, "b_sigma_Intercept"]))
  two <- moments(
    d[, "b_muonsethosp_Intercept"], exp(d[, "b_sigmaonsethosp_Intercept"])
  )
  return(cbind(
    logit_perror = d[, "b_perror_Intercept"], logit_pmiss = d[, "b_pmiss_Intercept"],
    report_mean = one[, 1], report_sd = one[, 2],
    hosp_mean = two[, 1], hosp_sd = two[, 2]
  ))
}
truth <- c(
  qlogis(perror), qlogis(0.2), moments(1, 0.5), moments(1.6, 0.4)
)
first_day <- function(x) min(do.call(c, unname(as.list(x[events]))), na.rm = TRUE)

fit_one <- function(seed, arm) {
  set.seed(seed)
  sim <- simulate_epidisttree(
    # About half of the people of a growing outbreak are seen by the cut.
    if (cut) 2L * n else n, delays,
    dpars = dpars, pmiss = 0.2, perror = perror, pgrowth = growth,
    start = start, end = as.Date("2025-02-01"), obs_date = obs_date,
    max_delay = max_delay
  )
  call <- list(
    sim$observed, delays,
    obs_date = obs_date, max_delay = max_delay,
    primary = if (cut) "expgrowth" else "uniform"
  )
  if (arm == "given") call$date_min <- start
  data <- do.call(as_epidist_tree_model, call)
  first <- first_day(sim$observed)
  if (arm == "first recorded") {
    data$edt_ewin <- data$edt_ewin - as.integer(first - attr(data, "date_min"))
  }
  fit <- epidist::epidist(
    data,
    formula = mu ~ 1, family = brms::lognormal(), backend = "cmdstanr",
    chains = 2, cores = 1, iter = 1000, refresh = 0, seed = seed
  )
  q <- quantities(as.matrix(fit))
  return(data.frame(
    n = n, perror = perror, max_delay = max_delay, cut = cut, seed = seed,
    arm = arm, rows = nrow(sim$observed), first = as.integer(first - start),
    range = max(data$edt_ewin), wrong = sum(sim$error[events], na.rm = TRUE),
    quantity = colnames(q), truth = truth, mean = colMeans(q),
    sd = apply(q, 2, stats::sd),
    rhat = max(brms::rhat(fit), na.rm = TRUE), row.names = NULL
  ))
}
quiet <- function(...) suppressMessages(suppressWarnings(fit_one(...)))
arms <- c("default", "first recorded", "given")
jobs <- expand.grid(arm = arms, seed = seq_len(reps), stringsAsFactors = FALSE)
# The first fit compiles the model for the others.
invisible(quiet(1L, "default"))
out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  return(tryCatch(quiet(jobs$seed[i], jobs$arm[i]), error = function(e) {
    message("seed ", jobs$seed[i], " ", jobs$arm[i], ": ", conditionMessage(e))
    return(NULL)
  }))
}, mc.cores = parallel::detectCores(), mc.preschedule = FALSE)
failed <- vapply(out, function(x) !is.data.frame(x), logical(1))
cat("failed fits:", sum(failed), "of", nrow(jobs), "\n")
dir.create("work", showWarnings = FALSE)
utils::write.csv(
  do.call(rbind, out[!failed]),
  file.path("work", paste0(paste(args, collapse = "-"), ".csv")),
  row.names = FALSE
)
