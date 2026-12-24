# Rscript short-windows.R DAYS [refits]. Does the default root curve sample on a root
# window of 4 to 8 days, where it has a basis function for each day? For #975.
#
# Written before any fit. One list for each window of 4, 5, 7 and 8 days. Onsets
# grow by 20% a day over the window. 100 people, with 30% of onsets missing and
# 5% of dates wrong, seen on its last day. The report is 2 days after onset on
# average (sd 1.5). Gamma delay, marginal model, default priors and max_delay.
# The same list is fitted with the default and with k = 4. 4 chains, 1000 + 1000,
# adapt_delta 0.8. On 4 days the two are the same model.
#
# A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter,
# and there are no divergences. Every fit is reported. On 5 days, kfold() with 5
# folds and reloo() of the three people with the highest Pareto k must keep a
# window of 5 days and k = 5 in every refit, and give finite values.
#
# `refits` runs kfold() and reloo() alone, after the default fit. The lists,
# seeds, settings and rules are the same however the work is split. Each result
# is printed as soon as it is there, with the free memory before each step, as
# GitHub shut down some machines part way. A fit that lost a chain is a miss, as
# brms goes on with those left.
suppressMessages({
  library(epidisttree)
  library(epidist)
})
W <- as.integer(commandArgs(TRUE)[1])
short <- "test" %in% commandArgs(TRUE)
refits <- "refits" %in% commandArgs(TRUE)
seed <- 900L + W + if (short) 5000L else 0L
options(width = 200, digits = 4)
step <- function(what) {
  cat("\nSTEP", format(Sys.time(), "%H:%M:%S"), what, "\n")
  cat(system2("free", "-m", stdout = TRUE)[1:2], sep = "\n")
}
start <- as.Date("2025-01-01")
last <- start + W - 1
delays <- epidisttree_delays("onset", "report")

set.seed(seed)
sim <- simulate_epidisttree(
  2000, delays,
  mean = 2, sd = 1.5, family = Gamma(link = "log"),
  start = start, end = last, pgrowth = 0.2,
  pmiss = c(onset = 0.3, report = 0.1), perror = 0.05,
  obs_date = last, date_min = start, max_delay = Inf
)
observed <- sim$observed[sort(sample(nrow(sim$observed), 100)), ]
data <- as_epidist_tree_model(
  observed, delays,
  obs_date = last, date_min = start
)
stopifnot(attr(data, "edt_W") == W)

curves <- list(
  default = brms::bf(mu ~ 1),
  "k = 4" = brms::bf(mu ~ 1, lroot ~ s(root_day, k = 4, fx = TRUE))
)
if (refits) curves <- curves["default"]
fits <- list()
for (name in names(curves)) {
  step(paste("fit", name))
  fit <- epidist(
    data,
    formula = curves[[name]], family = Gamma(link = "log"),
    backend = "cmdstanr", chains = 4, cores = 4,
    iter = if (short) 200 else 2000, seed = seed, refresh = 0, silent = 2,
    control = list(adapt_delta = 0.8)
  )
  fits[[name]] <- fit
  s <- posterior::summarise_draws(
    posterior::as_draws_array(fit), "rhat", "ess_bulk", "ess_tail"
  )
  nuts <- brms::nuts_params(fit)
  total <- function(p) sum(nuts$Value[nuts$Parameter == p])
  out <- data.frame(
    days = W, curve = name, formula = deparse1(fit$formula$pforms$lroot),
    rhat = max(s$rhat, na.rm = TRUE), bulk = min(s$ess_bulk, na.rm = TRUE),
    worst = s$variable[which.min(s$ess_bulk)],
    tail = min(s$ess_tail, na.rm = TRUE), divergent = total("divergent__"),
    gradients = total("n_leapfrog__"), chains = brms::nchains(fit)
  )
  out$good <- with(
    out,
    rhat < 1.01 & bulk >= 400 & tail >= 400 & divergent == 0 & chains == 4
  )
  cat("\n## Sampling\n")
  print(out, row.names = FALSE)
  print(posterior::summarise_draws(
    posterior::as_draws_array(fit, variable = c(
      "b_Intercept", "b_shape_Intercept", "b_perror_Intercept"
    )), "median", "sd"
  ))
}

if (refits) {
  stopifnot(W == 5L)
  # Says what each refit used, for kfold() and reloo() alike.
  kept <- list()
  suppressMessages(trace(
    ".edt_refit_counts",
    exit = quote({
      refit <- returnValue()
      used <- brms::standata(refit)
      kept[[length(kept) + 1]] <<- data.frame(
        people = sum(refit$data$n), days = used$edt_W,
        columns = ncol(used$Xs_lroot),
        formula = deparse1(refit$formula$pforms$lroot)
      )
    }),
    where = asNamespace("epidisttree"), print = FALSE
  ))
  assign("kept", kept, envir = globalenv())
  fit <- fits$default
  check <- function(title) {
    used <- do.call(rbind, get("kept", envir = globalenv()))
    cat("\n##", title, "\n")
    print(used, row.names = FALSE)
    stopifnot(
      nrow(used) > 0, used$days == 5, used$columns == 4,
      grepl("k = 5,", used$formula, fixed = TRUE), used$people < 100
    )
    assign("kept", list(), envir = globalenv())
  }
  set.seed(seed)
  step("kfold")
  folds <- loo::kfold(fit, K = 5, cores = 4, refresh = 0)
  check("kfold() refits")
  print(folds)
  step("loo")
  one <- loo::loo(fit)
  print(one)
  k <- loo::pareto_k_values(one)
  step("reloo")
  again <- brms::reloo(
    fit,
    loo = one, k_threshold = sort(k, decreasing = TRUE)[4], cores = 4,
    refresh = 0
  )
  check("reloo() refits")
  print(again)
  stopifnot(is.finite(folds$pointwise), is.finite(again$pointwise[, "elpd_loo"]))
}
step("done")
