# poly(root_day, 3) with the package's own priors, omitted data, seed 202.
# `after.R fit` fits and saves. `after.R check`, in a new R process, reads the
# fit back and checks log_lik, prediction and update(). `after.R region LEVEL`
# fits a curve for each of two regions, with the slope prior and the region's
# level fixed at zero (the default) or free (as on main). 4 chains of
# 1000 + 1000. A fit is good by the rule of ship.R.
KEEP <- commandArgs(TRUE); txt <- readLines("inst/dev/bench/ship.R"); i <- grep("^v <- commandArgs", txt); j <- grep("^get <- ", txt); txt[i] <- sub("commandArgs(TRUE)", 'c("omitted", "P", "202")', txt[i], fixed = TRUE); eval(parse(text = txt[i:j]), globalenv()); dir.create("work", FALSE); W <- normalizePath("work")
say <- function(...) cat("RESULT", KEEP, "|", ..., "\n"); try1 <- function(what, e) tryCatch(e, error = function(x) say("FAILED", what, "|", conditionMessage(x)))
good <- function(f) { s <- posterior::summarise_draws(f, "rhat", "ess_bulk", "ess_tail"); n <- nuts_params(f); say("rhat", round(max(s$rhat, na.rm = TRUE), 4), s$variable[which.max(s$rhat)], "bulk", round(min(s$ess_bulk, na.rm = TRUE)), s$variable[which.min(s$ess_bulk)], "tail", round(min(s$ess_tail, na.rm = TRUE)), "divergences", sum(n$Value[n$Parameter == "divergent__"]), "gradients", sum(n$Value[n$Parameter == "n_leapfrog__"])) }
if (KEEP[1] == "fit") { f <- get("P", brms::brm, chains = 4, cores = 4, iter = 2000, seed = 202, refresh = 0); saveRDS(f, file.path(W, "poly.rds")); good(f) }
if (KEEP[1] == "check") { f <- readRDS(file.path(W, "poly.rds")); n <- f$data$n; w <- which(n == 0)
  try1("log_lik", { l <- log_lik(f, ndraws = 20); say("log_lik", dim(l), "finite", all(is.finite(l))) })
  try1("posterior_predict", say("posterior_predict", dim(posterior_predict(f, ndraws = 10))))
  try1("curve", { k <- c(1, 5, w[c(1, 9)]); a <- posterior_linpred(f, dpar = "lroot", draw_ids = 1:50); b <- posterior_linpred(f, dpar = "lroot", newdata = f$data[k, ], draw_ids = 1:50); say("curve on 4 rows against all, largest gap", signif(max(abs(a[, k] - b)), 2)) })
  try1("prior", print(subset(prior_summary(f), dpar == "lroot")))
  p <- which(n > 0); try1("update", { u <- update(f, newdata = f$data[sort(c(p[seq_len(length(p) %/% 4)], w)), ], chains = 2, cores = 2, iter = 1000, seed = 1, refresh = 0); say("update to a quarter of the rows:", nrow(u$data), "rows"); good(u); sd0 <- standata(f); sd1 <- standata(u); k <- grep("^edt_growth_sd_", names(sd0), value = TRUE); say("prior sds before", signif(unlist(unclass(sd0)[k]), 4), "after", signif(unlist(unclass(sd1)[k]), 4)) }) }
if (KEEP[1] == "region") { with_region <- function(r) { z <- x$cases; z$region <- rep_len(r, nrow(z)); a <- args; a[[1]] <- z; do.call(as_epidist_tree_model, a) }; m <- with_region(c("a", "b")); free <- if (KEEP[2] == "free") set_prior("", class = "b", coef = "regionb", dpar = "lroot")
  f <- epidist(m, formula = form(lf(lroot ~ region * poly(root_day, 3))), family = fam, backend = "cmdstanr", prior = free, chains = 4, cores = 4, iter = 2000, seed = 202, refresh = 0); print(subset(prior_summary(f), dpar == "lroot" & class == "b")); good(f)
  if (KEEP[2] == "fixed") try1("update to one region gone and one new", { a <- with_region(c("a", "b", "c")); u <- update(f, newdata = a, prior = c(f$prior, set_prior("constant(0)", class = "b", coef = "regionc", dpar = "lroot"), set_prior(sprintf("normal(0, edt_growth_sd_regionc_u3a_polyroot_day3%d)", 1:3), class = "b", coef = sprintf("regionc:polyroot_day3%d", 1:3), dpar = "lroot")), chains = 2, cores = 2, iter = 600, seed = 1, refresh = 0); print(subset(u$prior, dpar == "lroot" & class == "b")); say("update to three regions ran"); good(u) }) }
