# Is the prior on growth of the thin plate versions in curves.R the same in the
# marginal and latent models and on every machine? Design matrices only, no
# fit. Prints the size of each basis, which may differ, and the prior sd and
# correlations of the smooth's growth once the size is divided out, which may
# not.
suppressPackageStartupMessages({library(epidist); library(brms)})
if (!nzchar(Sys.getenv("LOADED"))) library(epidisttree)
source("inst/dev/bench/curves-lists.R") # design.R of bench/study-basis
source("inst/dev/bench/curves.R")
q <- function(x) suppressWarnings(suppressMessages(x))
gamma <- stats::Gamma(link = "log")
for (s in c("flat", "finished", "growing")) for (n in c(100, 300)) {
  run <- filter(runs, setting == s, size == n, rep == 1)
  if (nrow(run) == 0) next
  a <- list(
    simulate_run(run)$observed, study_delays(),
    obs_date = setting_obs_date(s), date_min = design$start, id = "id"
  )
  models <- list(
    marginal = q(do.call(as_epidist_tree_model, a)),
    latent = q(do.call(as_epidist_tree_latent_model, a))
  )
  for (v in c("SG", "MG", "MG10")) for (m in names(models)) {
    W <- attr(models$marginal, "edt_W")
    get_data <- function(l) {
      unclass(q(epidist(
        models[[m]],
        formula = bf(mu ~ 1) + l, family = gamma, fn = make_standata
      )))
    }
    new <- more_curves(W, get_data)
    x <- get_data(new$curve[[v]])
    line <- if (v == "SG") x$Xs_lroot else x$X_lroot[, "root_day"]
    day <- unique(cbind(line, x$Zs_lroot_1_1))
    growth <- diff(day[order(day[, 1]), -1])
    size <- growth_size(x, W)
    cov <- tcrossprod(growth / size) * 0.25^2
    i <- c(1, (W - 1) %/% 2, W - 1)
    cat(
      "RESULT", s, n, v, m, "rows", nrow(x$Zs_lroot_1_1), "size",
      signif(size, 6), "| sd first, middle, last",
      sprintf("%.8f", sqrt(diag(cov))[i]), "| cor",
      sprintf("%.8f", cov2cor(cov[i, i])[upper.tri(diag(3))]), "| sum",
      sprintf("%.6f", sum(cov)), "| prior", new$own[[v]]$prior, "\n"
    )
  }
}
