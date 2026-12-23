# Refits line lists where a chain stuck with nearly every date wrong, and
# lists that converged as a control. 400 people, 2% wrong, max_delay 60, wrong
# dates from the first recorded date and the root window left as it is.
# Rscript stuck.R <arm>
#   now       uniform root, starts of the package
#   perror    as now, perror starts near -6
#   delays    as perror, and the delays start near their prior means
#   poly      lroot ~ poly(root_day, 3), starts of the package
#   polystart as poly, perror starts near -6
#   smooth    the default curve, starts of the package
#   starts, latentstarts, latentnow   uniform root, starts of the package
#             installed, with the latent model for the last two
#   coefnow, coefstarts   uniform root, starts of the package installed, with
#             `0 + grp` for every delay parameter. The groups do not differ.
# Set before the run: an arm fixes it if at most 1 of the 10 stuck lists has an
# R-hat over 1.05 with the seed of the study, and no control does. The other
# seeds show how often a list sticks by chance.
arm <- commandArgs(TRUE)[1]
stuck <- c(4, 6, 10, 16, 20, 26, 29, 31, 44, 46)
# The first ten lists where all arms of the study converged.
control <- c(1, 2, 3, 5, 7, 8, 9, 11, 12, 14)
options(cmdstanr_write_stan_file_dir = tempdir())
library(epidisttree)

delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
events <- c("onset", "report", "hosp")
start <- as.Date("2025-01-01")
curve <- arm %in% c("poly", "polystart", "smooth")
coefs <- arm %in% c("coefnow", "coefstarts")
form <- if (coefs) {
  brms::bf(
    mu ~ 0 + grp, sigma ~ 0 + grp, muonsethosp ~ 0 + grp,
    sigmaonsethosp ~ 0 + grp
  )
} else if (arm %in% c("poly", "polystart")) {
  brms::bf(mu ~ 1, lroot ~ poly(root_day, 3))
} else {
  brms::bf(mu ~ 1)
}

# The default priors of the intercepts, for the coefficients.
coef_prior <- Reduce(`+`, Map(
  function(prior, dpar) brms::set_prior(prior, class = "b", dpar = dpar),
  rep(c("normal(1, 1)", "normal(-0.7, 0.4)"), 2),
  c("", "sigma", "muonsethosp", "sigmaonsethosp")
))

make_data <- function(list_seed) {
  set.seed(list_seed)
  sim <- simulate_epidisttree(
    400L, delays,
    dpars = list(
      onsetreport = list(mu = 1, sigma = 0.5),
      onsethosp = list(mu = 1.6, sigma = 0.4)
    ),
    pmiss = 0.2, perror = 0.02, pgrowth = 0, start = start,
    end = as.Date("2025-02-01"), obs_date = NULL, max_delay = 60L
  )
  sim$observed$grp <- rep_len(c("a", "b"), nrow(sim$observed))
  data <- as_epidist_tree_model(
    sim$observed, delays,
    obs_date = NULL, max_delay = 60L,
    primary = if (curve) "curve" else "uniform"
  )
  first <- min(do.call(c, unname(as.list(sim$observed[events]))), na.rm = TRUE)
  data$edt_ewin <- data$edt_ewin - as.integer(first - attr(data, "date_min"))
  if (startsWith(arm, "latent")) {
    class(data) <- c("epidist_tree_latent_model", class(data))
  }
  return(data)
}

starts <- function() {
  if (!arm %in% c("perror", "delays", "polystart")) {
    return(NULL)
  }
  return(lapply(c(-0.5, 0.5), function(x) {
    out <- list(Intercept_perror = -6 + x, Intercept_pmiss = -2 + x)
    if (arm == "delays") {
      out <- c(out, list(
        Intercept = 1 + x, Intercept_sigma = -0.7 + x / 2,
        Intercept_muonsethosp = 1 + x, Intercept_sigmaonsethosp = -0.7 + x / 2
      ))
    }
    return(out)
  }))
}

# Change of the log curve per day: a line through it, and its extremes.
slopes <- function(fit, chain) {
  if (!curve) {
    return(c(slope = NA, slope_min = NA, slope_max = NA))
  }
  d <- epidisttree_root_draws(fit)
  d <- d[d$.chain == chain, ]
  lq <- tapply(log(d$prior), as.integer(d$date - min(d$date)), mean)
  day <- as.integer(names(lq))
  return(c(
    slope = unname(stats::coef(stats::lm(lq ~ day))[2]),
    slope_min = min(diff(lq)), slope_max = max(diff(lq))
  ))
}

fit_one <- function(list_seed, extra) {
  args <- list(
    make_data(list_seed),
    formula = form, family = brms::lognormal(), backend = "cmdstanr",
    chains = 2, cores = 1, iter = 1000, refresh = 0, seed = list_seed + extra
  )
  args$init <- starts()
  if (coefs) args$prior <- coef_prior
  fit <- do.call(epidist::epidist, args)
  draws <- posterior::as_draws_df(fit)
  pars <- c(
    "b_Intercept", "b_sigma_Intercept", "b_muonsethosp_Intercept",
    "b_sigmaonsethosp_Intercept", "b_perror_Intercept", "b_pmiss_Intercept",
    "lp__"
  )
  if (coefs) {
    pars <- c(
      paste0(
        "b_", rep(c("", "sigma_", "muonsethosp_", "sigmaonsethosp_"), each = 2),
        c("grpa", "grpb")
      ),
      "b_perror_Intercept", "b_pmiss_Intercept", "lp__"
    )
  }
  out <- lapply(1:2, function(chain) {
    x <- as.data.frame(draws)[draws$.chain == chain, ]
    return(cbind(
      data.frame(
        arm = arm, list = list_seed, stuck = list_seed %in% stuck,
        extra = extra, chain = chain, lp_max = max(x$lp__),
        # Not those of the latent times, of which there are many.
        rhat = max(brms::rhat(fit)[pars], na.rm = TRUE)
      ),
      as.data.frame(as.list(colMeans(x[pars]))),
      as.data.frame(as.list(slopes(fit, chain)))
    ))
  })
  return(do.call(rbind, out))
}

if (!is.na(arm) && !interactive() && !nzchar(Sys.getenv("STUCK_CHECK"))) {
  dir.create("work", showWarnings = FALSE)
  jobs <- expand.grid(
    list_seed = c(stuck, control), extra = if (coefs) 0L else c(0L, 1000L, 2000L, 3000L)
  )
  run <- function(i) {
    name <- sprintf("%s-%d-%d.csv", arm, jobs$list_seed[i], jobs$extra[i])
    tryCatch(
      utils::write.csv(
        suppressMessages(suppressWarnings(
          fit_one(jobs$list_seed[i], jobs$extra[i])
        )),
        file.path("work", name),
        row.names = FALSE
      ),
      error = function(e) message("FAILED ", name, ": ", conditionMessage(e))
    )
    return(invisible(NULL))
  }
  # The first fit compiles the model for the others.
  run(1L)
  parallel::mclapply(
    seq_len(nrow(jobs))[-1], run,
    mc.cores = parallel::detectCores(), mc.preschedule = FALSE
  )
  cat("fits:", length(list.files("work")), "of", nrow(jobs), "\n")
}
