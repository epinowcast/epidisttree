# Time per gradient, values and gradients of one model at eight posterior
# draws of the study's latent fits, two from each chain, with
# primarycensored's present header (`base`) and the new one (`both`).
# draws.rds holds the draws. Arguments: model, family, setting.
library(cmdstanr); a <- commandArgs(TRUE); x <- readRDS("model.rds"); gg <- a[2] == "gengamma"
draws <- readRDS("inst/dev/gamma-cpp/draws.rds")[[a[3]]]
m <- lapply(c(base = "base", both = "both"), function(h) {
  dir <- file.path(tempdir(), h); dir.create(dir)
  cmdstan_model(write_stan_file(x$code, dir = dir), user_header = file.path(getwd(), "h", h, "primarycensored.hpp"))
})
write_stan_json(x$data, "data.json"); need <- names(m$base$variables()$parameters)
place <- function(d) {
  p <- x$init
  # The gengamma has sigma = Q = 1 / sqrt(shape) where it is that gamma.
  if (gg) for (s in c("", "hosp", "death")) d[[paste0("Intercept_sigma", s)]] <- d[[paste0("Intercept_Q", s)]] <- -d[[paste0("Intercept_shape", s)]] / 2
  if (!is.null(d$Intercept_pmiss)) d$pmiss <- plogis(d$Intercept_pmiss)
  k <- intersect(names(d), need); for (n in k) {stopifnot(is.null(p[[n]]) || length(p[[n]]) == length(d[[n]])); p[[n]] <- d[[n]]}
  miss <- setdiff(need, names(p)); if (length(miss)) stop("no start for ", toString(miss))
  attr(p, "from_draw") <- k; p
}
inits <- lapply(draws, place)
cat("PLACES", a, "from the draw", attr(inits[[1]], "from_draw"), "| from the package's start", setdiff(need, attr(inits[[1]], "from_draw")), "\n")
inits <- lapply(inits, function(p) {attr(p, "from_draw") <- NULL; p[need]})
lp <- function(mod, init) {
  write_stan_json(init, "init.json"); o <- tempfile(fileext = ".csv")
  system2(mod$exe_file(), c("log_prob", "constrained_params=init.json", "data", "file=data.json", "output", paste0("file=", o), "sig_figs=17"), stdout = FALSE, stderr = FALSE)
  l <- grep("^#|^lp", readLines(o), invert = TRUE, value = TRUE); as.numeric(strsplit(l[1], ",")[[1]])
}
res <- NULL
for (j in seq_along(inits)) {
  g <- lapply(m, lp, init = inits[[j]])
  cat("AGREE", a, j, "finite", all(is.finite(unlist(g))), "log density", g$base[1], "| relative gap", signif(abs(g$both[1] / g$base[1] - 1), 2),
    "| largest gradient gap", signif(max(abs(g$both[-1] - g$base[-1]) / pmax(abs(g$base[-1]), 1)), 2), "\n")
  for (r in 1:6) for (n in names(m)[(1:2 + r + j) %% 2 + 1]) {
    f <- m[[n]]$sample("data.json", init = list(inits[[j]]), chains = 1, seed = r, iter_warmup = 0, iter_sampling = 20, adapt_engaged = FALSE,
      step_size = 1e-7, max_treedepth = 5, metric = "diag_e", refresh = 0, show_messages = FALSE, show_exceptions = FALSE, diagnostics = NULL)
    grads <- sum(f$sampler_diagnostics()[, , "n_leapfrog__"])
    res <- rbind(res, data.frame(j, r, n, grads, ms = 1000 * f$time()$chains$sampling / grads))
  }
}
print(table(res$n, res$grads))
z <- reshape(res[c("j", "r", "n", "ms")], idvar = c("j", "r"), timevar = "n", direction = "wide"); q <- z$ms.both / z$ms.base
cat("RESULT", a, "base ms", signif(median(z$ms.base), 4), "both ms", signif(median(z$ms.both), 4), "| ratio, median", signif(median(q), 4), "quartiles", signif(quantile(q, c(.25, .75)), 4), "| medians by draw", signif(tapply(q, z$j, median), 3), "\n")
