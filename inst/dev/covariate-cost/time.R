# Time per gradient of the latent model with each covariate, at the same
# places near the true delays on one machine, and how often each stage runs in
# a gradient. Arguments: setting, and `check` to only evaluate each start.
library(cmdstanr); a <- commandArgs(TRUE); x <- readRDS("models.rds"); check <- isTRUE(a[2] == "check")
build <- function(code, dir) {dir.create(dir, showWarnings = FALSE); cmdstan_model(write_stan_file(code, dir = dir), user_header = primarycensored::pcd_stan_header())}
if (!nzchar(Sys.getenv("USE_HEADER"))) build <- function(code, dir) {dir.create(dir, showWarnings = FALSE); cmdstan_model(write_stan_file(code, dir = dir))}
data <- lapply(names(x), function(n) {f <- paste0("data-", n, ".json"); write_stan_json(x[[n]]$data, f); f}); names(data) <- names(x)
# The true means and sds, with the positions of the times drawn from their
# prior. Effects are of a size that gives each value its own delays.
place <- function(n, seed) {
  p <- x[[n]]$init; set.seed(seed)
  sh <- c("", "hosp", "death")
  for (i in 1:3) {
    p[[if (i == 1) "Intercept" else paste0("Intercept_mu", sh[i])]] <- log(c(4, 6, 10)[i]) + rnorm(1, 0, 0.05)
    p[[paste0("Intercept_shape", sh[i])]] <- log(4) + rnorm(1, 0, 0.1)
  }
  p$bs_lroot <- as.array(rep(0, x[[n]]$data$Ks_lroot))
  for (z in c("edt_zu", "edt_zw")) p[[z]][] <- rlogis(length(p[[z]]))
  if (n %in% c("group", "age")) for (b in c("b", "b_muhosp", "b_mudeath")) p[[b]] <- as.array(if (n == "age") 0.004 else 0.2)
  if (n == "site") for (k in 1:3) {p[[paste0("sd_", k)]] <- as.array(0.2); p[[paste0("z_", k)]] <- matrix(rnorm(x[[n]]$data[[paste0("N_", k)]]), 1)}
  p
}
whole <- function(m, n) {
  v <- names(m$variables()$parameters); miss <- setdiff(v, names(place(n, 1)))
  if (length(miss)) stop(n, " has no start for ", toString(miss))
}
run <- function(m, n, seed, draws) m$sample(data[[n]], init = list(place(n, seed)), chains = 1, seed = 1, iter_warmup = 0, iter_sampling = draws, adapt_engaged = FALSE,
  step_size = 1e-7, max_treedepth = 5, metric = "diag_e", refresh = 0, show_messages = FALSE, show_exceptions = FALSE, diagnostics = NULL)
grads <- function(f) sum(f$sampler_diagnostics()[, , "n_leapfrog__"])
prof <- lapply(setNames(nm = names(x)), function(n) build(x[[n]]$prof, "m-prof"))
for (n in names(x)) whole(prof[[n]], n)
if (check) {
  for (n in names(x)) {
    write_stan_json(place(n, 1), "init.json"); o <- tempfile(fileext = ".csv"); pf <- tempfile(fileext = ".csv")
    system2(prof[[n]]$exe_file(), c("log_prob", "constrained_params=init.json", "data", paste0("file=", data[[n]]), "output", paste0("file=", o), paste0("profile_file=", pf)), stdout = FALSE)
    l <- grep("^#|^lp", readLines(o), invert = TRUE, value = TRUE); v <- as.numeric(strsplit(l[1], ",")[[1]])
    cat("CHECK", n, "lp", v[1], "finite", all(is.finite(v)), "\n"); if (file.exists(pf)) print(read.csv(pf)[c("name", "total_time", "autodiff_calls", "no_autodiff_calls")])
  }
  quit()
}
for (n in names(x)) {
  f <- run(prof[[n]], n, 1, 5); g <- grads(f); p <- f$profiles()[[1]]
  # The start is evaluated a few times as well, so calls over gradients is a
  # little above the calls of one gradient.
  p <- p[p$autodiff_calls > 0, ]
  cat(sprintf("COUNT %s %s %s: %.2f calls and %.3f ms a gradient (%d calls, %d gradients)\n", a[1], n, p$name, p$autodiff_calls / g, 1000 * p$total_time / g, p$autodiff_calls, g), sep = "")
}
m <- lapply(setNames(nm = names(x)), function(n) build(x[[n]]$plain, "m-plain"))
res <- NULL
for (r in 1:2) for (s in 1:4) for (n in names(m)[(1:4 + r + s) %% 4 + 1]) {
  f <- run(m[[n]], n, s, 10); g <- grads(f); ms <- 1000 * f$time()$chains$sampling / g
  cat("ROUND", a[1], r, s, n, "gradients", g, "ms", signif(ms, 4), "\n"); res <- rbind(res, data.frame(r, s, n, ms))
}
z <- reshape(res, idvar = c("r", "s"), timevar = "n", direction = "wide")
for (n in names(m)) {q <- z[[paste0("ms.", n)]] / z$ms.none; cat("RESULT", a[1], n, "ms", signif(median(z[[paste0("ms.", n)]]), 4), "| ratio to none, median", signif(median(q), 4), "range", signif(range(q), 4), "\n")}
