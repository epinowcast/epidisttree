# Time per gradient of the latent model with no covariate and with age on the
# mean of every delay, with primarycensored's present header (`base`) and with
# its gamma functions given C++ gradients (`both`), at the same places on one
# machine. Then the time of each profiled stage. Argument: setting.
src <- readLines("inst/dev/covariate-cost/time.R")
x <- readRDS("models.rds")[c("none", "age")]
a <- commandArgs(TRUE); library(cmdstanr)
# data, place(), whole(), run() and grads() as the covariate benchmark has them.
from <- grep("^data <- ", src); to <- grep("^prof <- ", src) - 1
eval(parse(text = src[from:to]))
build <- function(code, h, dir) {
  dir.create(dir); cmdstan_model(write_stan_file(code, dir = dir), user_header = file.path(getwd(), "h", h, "primarycensored.hpp"))
}
v <- expand.grid(h = c("base", "both"), n = names(x), stringsAsFactors = FALSE)
v$k <- paste(v$n, v$h)
m <- lapply(seq_len(nrow(v)), function(i) build(x[[v$n[i]]]$plain, v$h[i], paste0("m-", i))); names(m) <- v$k
p <- lapply(seq_len(nrow(v)), function(i) build(x[[v$n[i]]]$prof, v$h[i], paste0("p-", i))); names(p) <- v$k
for (i in 1:4) whole(m[[i]], v$n[i])
lp <- function(mod, n, seed) {
  write_stan_json(place(n, seed), "init.json"); o <- tempfile(fileext = ".csv")
  system2(mod$exe_file(), c("log_prob", "constrained_params=init.json", "data", paste0("file=", data[[n]]), "output", paste0("file=", o), "sig_figs=17"), stdout = FALSE, stderr = FALSE)
  l <- grep("^#|^lp", readLines(o), invert = TRUE, value = TRUE); as.numeric(strsplit(l[1], ",")[[1]])
}
for (n in names(x)) for (s in 1:4) {
  g <- lapply(m[paste(n, c("base", "both"))], lp, n = n, seed = s)
  cat("AGREE", a[1], n, s, "finite", all(is.finite(unlist(g))), "| log density, relative gap", signif(abs(g[[2]][1] / g[[1]][1] - 1), 2),
    "| largest gradient gap", signif(max(abs(g[[2]][-1] - g[[1]][-1]) / pmax(abs(g[[1]][-1]), 1)), 2), "\n")
}
# Why a profile file may be missing: the statements in each model's code, and
# one run with its messages and output.
for (i in 1:4) {
  cat("DIAG", v$k[i], "profile statements", length(gregexpr("profile(", x[[v$n[i]]]$prof, fixed = TRUE)[[1]]), "in hpp", length(grep("stan::math::profile<", p[[i]]$hpp_code())), "\n")
  f <- p[[i]]$sample(data[[v$n[i]]], init = list(place(v$n[i], 1)), chains = 1, seed = 1, iter_warmup = 0, iter_sampling = 2, adapt_engaged = FALSE, step_size = 1e-7, max_treedepth = 5, metric = "diag_e")
  cat("DIAG code", f$return_codes(), "files", tryCatch(f$profile_files(), error = conditionMessage), "\n"); if (any(f$return_codes() != 0)) f$output()
}
res <- pr <- NULL
for (r in 1:4) for (s in 1:4) for (i in (1:4 + r + s) %% 4 + 1) {
  f <- run(m[[i]], v$n[i], s, 10); g <- grads(f)
  res <- rbind(res, data.frame(r, s, k = v$k[i], g, ms = 1000 * f$time()$chains$sampling / g))
  if (r <= 2) {
    f <- run(p[[i]], v$n[i], s, 10); q <- tryCatch(f$profiles()[[1]], error = function(e) NULL); if (!is.null(q)) q <- q[q$autodiff_calls > 0, ]
    if (!is.null(q)) pr <- rbind(pr, data.frame(r, s, k = v$k[i], stage = q$name, calls = q$autodiff_calls / grads(f), ms = 1000 * q$total_time / grads(f)))
  }
}
print(table(res$k, res$g))
z <- reshape(res[c("r", "s", "k", "ms")], idvar = c("r", "s"), timevar = "k", direction = "wide")
ratio <- function(u, w, what) {q <- z[[paste0("ms.", u)]] / z[[paste0("ms.", w)]]; cat("RESULT", a[1], what, "median", signif(median(q), 4), "quartiles", signif(quantile(q, c(.25, .75)), 4), "\n")}
for (k in v$k) cat("RESULT", a[1], k, "ms", signif(median(z[[paste0("ms.", k)]]), 4), "\n")
for (n in names(x)) ratio(paste(n, "both"), paste(n, "base"), paste(n, "both over base"))
for (h in c("base", "both")) ratio(paste("age", h), paste("none", h), paste("age over none,", h))
if (!is.null(pr)) {
q <- aggregate(cbind(calls, ms) ~ stage + k, pr, median)
cat(sprintf("STAGE %s %s %s: %.2f calls, %.3f ms a gradient\n", a[1], q$k, q$stage, q$calls, q$ms), sep = "")
}
