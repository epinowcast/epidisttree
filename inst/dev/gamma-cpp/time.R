# Time per gradient of one model at the same places, with the same Stan code
# and data, by header. `old` is the code with the gamma's distribution
# function of before #881. Arguments: family, setting.
library(cmdstanr); a <- commandArgs(TRUE)
x <- readRDS("model.rds"); gg <- a[1] == "gengamma"
old <- if (gg) {
  sub("return epidisttree_gamma_logcdf_logx(shape * (log(x) - log(scale)), k);", "return gengamma_lcdf(x | shape, scale, k);", x$code, fixed = TRUE)
} else {
  sub("return epidisttree_gamma_logcdf_logx(log(x) + log(rate), shape);", "return gamma_lcdf(x | shape, rate);", x$code, fixed = TRUE)
}
stopifnot(old != x$code)
build <- function(code, h, dir) {
  dir.create(dir); cmdstan_model(write_stan_file(code, dir = dir), user_header = file.path(getwd(), "h", h, "primarycensored.hpp"))
}
m <- list(main = build(x$code, "base", "m-main"), old = build(old, "base", "m-old"), lcdf = build(x$code, "lcdf", "m-lcdf"), both = build(x$code, "both", "m-both"))
write_stan_json(x$data, "data.json")
# The true means and sds of the study, and sds four times smaller. The
# positions of the times are draws from their prior.
place <- function(seed, narrow) {
  set.seed(seed); k <- log(4) + narrow * log(16); p <- x$init
  for (i in 1:3) {
    s <- c("", "hosp", "death")[i]
    p[[if (i == 1) "Intercept" else paste0("Intercept_mu", s)]] <- log(c(4, 6, 10)[i]) + rnorm(1, 0, 0.05)
    if (gg) p[[paste0("Intercept_sigma", s)]] <- p[[paste0("Intercept_Q", s)]] <- -k / 2 else p[[paste0("Intercept_shape", s)]] <- k + rnorm(1, 0, 0.1)
  }
  p$bs_lroot <- as.array(rep(0, x$data$Ks_lroot))
  for (z in c("edt_zu", "edt_zw")) p[[z]][] <- rlogis(length(p[[z]]))
  p
}
places <- expand.grid(seed = 1:5, narrow = 0:1)
lp <- function(mod, init) {
  write_stan_json(init, "init.json"); o <- tempfile(fileext = ".csv")
  system2(mod$exe_file(), c("log_prob", "constrained_params=init.json", "data", "file=data.json", "output", paste0("file=", o), "sig_figs=17"), stdout = FALSE, stderr = FALSE)
  l <- grep("^#|^lp", readLines(o), invert = TRUE, value = TRUE); as.numeric(strsplit(l[1], ",")[[1]])
}
res <- list()
for (j in seq_len(nrow(places))) {
  init <- place(places$seed[j], places$narrow[j]); g <- lapply(m, lp, init = init); w <- if (places$narrow[j]) "narrow" else "ordinary"
  for (n in names(m)[-1]) cat("AGREE", a, w, places$seed[j], n, "finite", all(is.finite(g[[n]])), "| log density, relative gap to main", signif(abs(g[[n]][1] / g$main[1] - 1), 2),
    "| largest gradient gap", signif(max(abs(g[[n]][-1] - g$main[-1]) / pmax(abs(g$main[-1]), 1)), 2), "\n")
  for (r in 1:4) for (n in names(m)[(1:4 + r + j) %% 4 + 1]) {
    f <- tryCatch(m[[n]]$sample("data.json", init = list(init), chains = 1, seed = r, iter_warmup = 0, iter_sampling = 20, adapt_engaged = FALSE,
      step_size = 1e-7, max_treedepth = 5, metric = "diag_e", refresh = 0, show_messages = FALSE, show_exceptions = FALSE, diagnostics = NULL), error = function(e) NULL)
    s <- tryCatch(f$time()$chains$sampling, error = function(e) NA)
    grads <- tryCatch(sum(f$sampler_diagnostics()[, , "n_leapfrog__"]), error = function(e) NA)
    res[[length(res) + 1]] <- data.frame(w, j, r, n, grads, ms = 1000 * s / grads)
  }
}
res <- do.call(rbind, res); saveRDS(res, "times.rds"); print(table(res$grads, res$n, useNA = "ifany"))
for (w in unique(res$w)) {
  z <- reshape(res[res$w == w, c("j", "r", "n", "ms")], idvar = c("j", "r"), timevar = "n", direction = "wide")
  for (n in names(m)) { q <- z[[paste0("ms.", n)]] / z$ms.main; cat("RESULT", a, w, n, "ms", signif(median(z[[paste0("ms.", n)]], na.rm = TRUE), 4), "| ratio to main, median", signif(median(q, na.rm = TRUE), 4), "quartiles", signif(quantile(q, c(.25, .75), na.rm = TRUE), 4), "\n") }
}
