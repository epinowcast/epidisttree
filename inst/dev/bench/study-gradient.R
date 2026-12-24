# Time per gradient of each version's own model of one line list, on one
# machine. Tiny fixed steps from the version's start, so all do the same number
# of gradients. Arguments: setting, model, then the versions, baseline first.
library(cmdstanr); a <- commandArgs(TRUE); v <- a[-(1:2)]
x <- lapply(setNames(nm = v), function(n) readRDS(sprintf("code-%s-%s.rds", n, a[2])))
m <- lapply(x, function(z) cmdstan_model(write_stan_file(z$code)))
metric <- if (a[2] == "latent") "diag_e" else "dense_e"
r <- do.call(rbind, lapply(1:10, function(i) do.call(rbind, lapply(v[(seq_along(v) + i) %% length(v) + 1], function(n) {
  f <- m[[n]]$sample(x[[n]]$data, init = x[[n]]$init, chains = 1, seed = i, iter_warmup = 0, iter_sampling = 100, adapt_engaged = FALSE,
    step_size = 1e-7, max_treedepth = 5, metric = metric, refresh = 0, show_messages = FALSE, diagnostics = NULL)
  g <- sum(f$sampler_diagnostics()[, , "n_leapfrog__"]); data.frame(i, n, g, ms = 1000 * f$time()$chains$sampling / g)
}))))
print(r); p <- sapply(v, function(n) r$ms[r$n == n][order(r$i[r$n == n])])
for (n in v) cat("RESULT", a[1:2], n, "ms per gradient, median", signif(median(p[, n]), 4), "| ratio to", v[1], "median", signif(median(p[, n] / p[, 1]), 4), "range", signif(range(p[, n] / p[, 1]), 3), "\n")
