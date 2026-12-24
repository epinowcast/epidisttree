# The latent model of main against this branch: the log density and gradient at
# the same places, then the time per gradient, paired on one machine.
# Arguments: setting, and `check` to leave out the times.
library(cmdstanr); a <- commandArgs(TRUE); check <- isTRUE(a[2] == "check")
x <- list(main = readRDS("models-main.rds"), new = readRDS("models-new.rds")); k <- c("none", "age", "site")
stopifnot(isTRUE(all.equal(lapply(x$main, `[[`, "data"), lapply(x$new, `[[`, "data"))))
build <- function(code, dir) {dir.create(dir, showWarnings = FALSE); cmdstan_model(write_stan_file(code, dir = dir))}
data <- lapply(setNames(nm = k), function(n) {f <- paste0("data-", n, ".json"); write_stan_json(x$new[[n]]$data, f); f})
m <- lapply(x, function(v) lapply(setNames(nm = if (check) "none" else k), function(n) build(v[[n]]$plain, "m-plain")))
# The true means and sds, with the positions of the times drawn from their
# prior. Effects are of a size that gives each value its own delays.
place <- function(n, seed, shape = 4, pmiss = NULL) {
  p <- x$new[[n]]$init; set.seed(seed)
  sh <- c("", "hosp", "death")
  for (i in 1:3) {
    p[[if (i == 1) "Intercept" else paste0("Intercept_mu", sh[i])]] <- log(c(4, 6, 10)[i]) + rnorm(1, 0, 0.05)
    p[[paste0("Intercept_shape", sh[i])]] <- log(shape) + rnorm(1, 0, 0.1)
  }
  if (!is.null(pmiss)) p$Intercept_pmiss <- qlogis(pmiss)
  p$bs_lroot <- as.array(rep(0, x$new[[n]]$data$Ks_lroot))
  for (z in c("edt_zu", "edt_zw")) p[[z]][] <- rlogis(length(p[[z]]))
  if (n %in% c("group", "age")) for (b in c("b", "b_muhosp", "b_mudeath")) p[[b]] <- as.array(if (n == "age") 0.004 else 0.2)
  if (n == "site") for (k in 1:3) {p[[paste0("sd_", k)]] <- as.array(0.2); p[[paste0("z_", k)]] <- matrix(rnorm(x$new[[n]]$data[[paste0("N_", k)]]), 1)}
  p
}
lp <- function(mod, n, init) {
  write_stan_json(init, "init.json"); o <- tempfile(fileext = ".csv")
  system2(mod$exe_file(), c("log_prob", "constrained_params=init.json", "data", paste0("file=", data[[n]]), "output", paste0("file=", o), "sig_figs=17"), stdout = FALSE, stderr = FALSE)
  l <- grep("^#|^lp", readLines(o), invert = TRUE, value = TRUE); as.numeric(strsplit(l[1], ",")[[1]])
}
for (n in names(m$new)) for (sh in c(0.5, 1, 4, 25, 100)) for (pm in c(0.2, 0.6)) {
  g <- lapply(m, function(v) lp(v[[n]], n, place(n, 1, sh, pm)))
  cat("DIFF", a[1], n, "shape", sh, "pmiss", pm, "lp", signif(g$main[1], 7), "main minus new", signif(g$main[1] - g$new[1], 3), "| largest gradient gap", signif(max(abs(g$main[-1] - g$new[-1])), 3), "of a largest gradient", signif(max(abs(g$new[-1])), 3), "finite", all(is.finite(unlist(g))), "\n")
}
if (check) quit()
run <- function(mod, n, seed) mod$sample(data[[n]], init = list(place(n, seed)), chains = 1, seed = 1, iter_warmup = 0, iter_sampling = 10, adapt_engaged = FALSE,
  step_size = 1e-7, max_treedepth = 5, metric = "diag_e", refresh = 0, show_messages = FALSE, show_exceptions = FALSE, diagnostics = NULL)
o <- expand.grid(v = names(m), n = k, stringsAsFactors = FALSE); res <- NULL
for (r in 1:2) for (s in 1:4) for (j in (seq_len(nrow(o)) + 2 * s + r) %% nrow(o) + 1) {
  f <- run(m[[o$v[j]]][[o$n[j]]], o$n[j], s); ms <- 1000 * f$time()$chains$sampling / sum(f$sampler_diagnostics()[, , "n_leapfrog__"])
  cat("ROUND", a[1], r, s, o$v[j], o$n[j], "ms", signif(ms, 4), "\n"); res <- rbind(res, data.frame(rs = paste(r, s), c = paste(o$v[j], o$n[j]), ms))
}
z <- tapply(res$ms, list(res$rs, res$c), sum)
say <- function(top, base) {q <- z[, top] / z[, base]; cat("RESULT", a[1], top, "ms", signif(median(z[, top]), 4), "| ratio to", base, "median", signif(median(q), 4), "range", signif(range(q), 4), "\n")}
for (n in k) say(paste("new", n), paste("main", n))
for (v in names(m)) for (n in k[-1]) say(paste(v, n), paste(v, "none"))
