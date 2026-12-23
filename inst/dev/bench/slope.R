# The log density along the growth rate, for a straight log curve and flat slope
# prior, in each version, with every other parameter held (1) at a good chain of
# the stuck fit and (2) at one of its stuck chains. Nothing is sampled.
txt <- readLines("inst/dev/bench/terms.R"); i <- grep("^v <- commandArgs", txt); j <- grep("get <- function", txt)[1]
txt[i] <- sub("commandArgs(TRUE)", 'c("used", "N", "204")', txt[i], fixed = TRUE); eval(parse(text = txt[i:j]), globalenv()); library(cmdstanr); library(posterior); dir.create("work", FALSE)
fit <- readRDS(list.files("fits", "used-N-204\\.rds$", recursive = TRUE, full.names = TRUE)); d <- as_draws_array(fit); at <- list(good = colMeans(d[, 1, ]), stuck = colMeans(d[, 2, ])); at <- lapply(at, function(a) setNames(as.numeric(a), dimnames(d)$variable))
print(sapply(at, function(a) a[!grepl("edt_lq|lroot", names(a))]))
g <- c(0.04, 0, .1, .25, .5, 1, 2, 5, 10, 100, 1e4, 1e8, 1e13); g <- c(g, -g[-2]); g <- g[!duplicated(g)]
for (ver in c("now", "C", "N", "P")) { a <- get(ver, brms::make_standata); s <- unclass(a); w <- which(s$vreal1 == 0); X <- if (is.null(s$Xs_lroot)) s$X_lroot[w, -1] else s$Xs_lroot[w, , drop = FALSE]
  tr <- fit$data$edt_tref[which(standata(fit)$vreal1 == 0)]; day <- standata(fit)$X_lroot[which(standata(fit)$vreal1 == 0), "root_trend"]; if (ver != "N") { u <- X[, 1]; day <- if (cor(u, day) < 0) stop("order") else day }
  k <- coef(lm(day ~ X))[-1]; stopifnot(max(abs(residuals(lm(day ~ X)))) < 1e-8); k[is.na(k)] <- 0; mod <- cmdstan_model(write_stan_file(get(ver, brms::make_stancode))); pn <- mod$variables()$parameters; dat <- write_stan_json(s, "work/d.json")
  lpd <- function(z, val, zs, sds) { p <- list(); for (n in names(pn)) { x <- if (n == "b_lroot" || n == "bs_lroot") z * unname(k) else if (grepl("^zs_lroot", n)) zs * rep(1, dim(s$Zs_lroot_1_1)[2]) else if (grepl("^sds_lroot", n)) sds else { q <- val[grepl(paste0("^", n, "(\\[|$)"), names(val))]; if (!length(q)) stop("no value for ", n); unname(q) }; p[[n]] <- if (pn[[n]]$dimensions > 0) as.array(x) else x }
    write_stan_json(p, "work/p.json"); unlink("work/o.csv"); o <- suppressWarnings(system2(mod$exe_file(), c("log_prob", "constrained_params=work/p.json", "jacobian=0", "data", "file=work/d.json", "output", "file=work/o.csv", "sig_figs=14"), stdout = TRUE, stderr = TRUE)); if (!is.null(attr(o, "status"))) { cat(o, sep = "\n"); stop("log_prob") }; read.csv("work/o.csv", comment.char = "#")$lp__ }
  for (nm in names(at)) { lp <- vapply(g, lpd, 0, val = at[[nm]], zs = 0, sds = 1); cat("RESULT", ver, nm, "| growth a day: log density less that at 0.04 |", paste0(g, ": ", signif(lp - lp[1], 6), collapse = ", "), "| at 0.04", format(lp[1], nsmall = 1), "\n") }
  # Other values at random, wide about the good chain's: is the tail's limit above zero in all of them?
  set.seed(1); r <- t(replicate(100, { v <- at$good; h <- grepl("^Intercept", names(v)); v[h] <- v[h] + rnorm(sum(h)); zs <- rnorm(1); vapply(c(-1e2, -1e4, -1e8, 1e2, 1e4, 1e8), lpd, 0, val = v, zs = zs, sds = abs(rnorm(1))) }))
  cat("RESULT", ver, "100 random values | finite at -1e8:", sum(is.finite(r[, 3])), "at 1e8:", sum(is.finite(r[, 6])), "| largest change from -1e4 to -1e8", signif(max(abs(r[, 2] - r[, 3])), 3), "from 1e4 to 1e8", signif(max(abs(r[, 5] - r[, 6])), 3), "\n")
}
