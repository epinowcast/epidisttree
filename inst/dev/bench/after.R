# After a fit: does a saved fit of each version reload, predict, give log_lik,
# and update()? Does a curve for each region fit? Rscript after.R VERSION.
ver <- commandArgs(TRUE)[1]; txt <- readLines("inst/dev/bench/terms.R"); i <- grep("^v <- commandArgs", txt); j <- grep("^get <- ", txt)
txt[i] <- sub("commandArgs(TRUE)", sprintf('c("omitted", "%s", "202")', ver), txt[i], fixed = TRUE); eval(parse(text = txt[i:j]), globalenv())
say <- function(...) cat("RESULT", ver, ..., "\n"); try1 <- function(what, e) tryCatch(e, error = function(x) say("FAILED", what, "|", conditionMessage(x)))
fit <- readRDS(list.files("fits", "202\\.rds$", recursive = TRUE, full.names = TRUE)); w <- which(standata(fit)$vreal1 == 0)
bends <- function(f) { s <- standata(f); k <- which(s$vreal1 == 0); X <- s$X_lroot[k, -1]; P <- unclass(poly(seq_along(k), 3))[, 2:3]; P <- P * sign(colSums(P * X[order(order(f$data$edt_tref[k])), 2:3])); pr <- subset(prior_summary(f), dpar == "lroot" & grepl("normal", prior))$prior; sc <- as.numeric(sub(".*, (.*)\\)", "\\1", pr)); signif(sc * abs(colSums(P * X[, 2:3])), 3) }
try1("log_lik", { ll <- log_lik(fit, ndraws = 20); say("log_lik", dim(ll), "finite", all(is.finite(ll))) })
try1("predict", { a <- posterior_linpred(fit, dpar = "lroot", ndraws = 50, draw_ids = 1:50); b <- posterior_linpred(fit, dpar = "lroot", newdata = fit$data[c(1, 5, w[c(1, 9)]), ], draw_ids = 1:50); say("curve on 4 rows against all rows, largest gap", signif(max(abs(a[, c(1, 5, w[c(1, 9)])] - b)), 2)) })
try1("posterior_predict", { p <- posterior_predict(fit, newdata = fit$data[fit$data$n > 0, ][1:5, ], ndraws = 10); say("posterior_predict", dim(p)) })
try1("bends", say("prior sd of the quadratic and cubic over the window", bends(fit)))
people <- which(fit$data$n > 0); keep <- sort(c(people[seq_len(length(people) %/% 4)], setdiff(seq_len(nrow(fit$data)), people)))
try1("update", { u <- update(fit, newdata = fit$data[keep, ], chains = 1, iter = 400, seed = 1, refresh = 0); say("update to a quarter of the rows: rows", nrow(u$data), "divergences", sum(subset(nuts_params(u), Parameter == "divergent__")$Value), "| prior sd of the quadratic and cubic now", bends(u)) })
try1("update formula", { u <- update(fit, newdata = fit$data, chains = 1, iter = 400, seed = 1, refresh = 0); say("update on the same rows: rows", nrow(u$data)) })
x$cases$region <- rep(c("a", "b"), length.out = nrow(x$cases)); args[[1]] <- x$cases; m <- do.call(as_epidist_tree_model, args)
f <- if (ver == "P") lf(lroot ~ region * poly(root_day, 3)) else lf(lroot ~ region * (root_trend + root_bend + root_twist))
try1("regions", { p <- subset(as.data.frame(epidist(m, formula = form(f), family = fam, fn = brms::get_prior)), dpar == "lroot" & class == "b" & nzchar(coef))$coef; say("region curve coefficients", p); b <- grep("bend|twist|3[23]$", p, value = TRUE); sc <- fit$prior; sc <- subset(sc, dpar == "lroot" & grepl("normal", prior)); k <- ifelse(grepl("twist|33$", b), 2, 1)
  pr <- prior_string(sc$prior[k], class = "b", coef = b, dpar = "lroot"); r <- epidist(m, formula = form(f), family = fam, backend = "cmdstanr", prior = pr, chains = 2, cores = 2, iter = 1000, seed = 1, refresh = 0); s <- posterior::summarise_draws(r, "rhat", "ess_bulk"); say("region fit, priors needed for", length(b), "coefficients | rhat", round(max(s$rhat, na.rm = TRUE), 3), "bulk", round(min(s$ess_bulk, na.rm = TRUE)), "divergences", sum(subset(nuts_params(r), Parameter == "divergent__")$Value)) })
