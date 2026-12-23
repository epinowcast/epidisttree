# Rscript ns-check.R basis: the columns of each root curve on the days of the
# window, for made-up line lists, to compare between machines. Saves
# work/basis.rds and prints nothing else of use.
# Rscript ns-check.R after: a short fit of version N on the omitted data, saved
# and read back, then log_lik(), prediction, the curve on some rows, the delay
# draws and update(). It says whether they run, not whether the fit is good.
mode <- commandArgs(TRUE)[1]; dir.create("work", FALSE); say <- function(...) cat("RESULT", mode, "|", ..., "\n")
if (mode == "basis") { suppressMessages({library(epidisttree); library(brms)}); del <- epidisttree_delays("onset", "report"); out <- list()
  build <- function(n, W, latent) { set.seed(1); on <- as.Date("2025-01-01") + c(0, W - 1, sample(0:(W - 1), n - 2, TRUE)); f <- if (latent) as_epidist_tree_latent_model else as_epidist_tree_model; suppressMessages(f(data.frame(onset = on, report = on + rpois(n, 3)), del, obs_date = Inf, date_min = as.Date("2025-01-01"), max_delay = 10)) }
  for (W in c(24, 71, 88, 185)) for (n in c(30, 300, 1000)) for (lat in c(FALSE, TRUE)) { d <- build(n, W, lat)
    fs <- list(poly = lroot ~ poly(root_day, 3), s = lroot ~ s(root_day, k = 4), ns = eval(substitute(lroot ~ splines::ns(root_day, knots = K, Boundary.knots = B), list(K = (W - 1) * (1:2) / 3, B = c(0, W - 1)))))
    for (k in names(fs)) { a <- unclass(epidist::epidist(d, brms::bf(mu ~ 1, fs[[k]]), brms::lognormal(), fn = brms::make_standata)); i <- tail(seq_len(nrow(a$X_lroot)), W); out[[paste(k, W, n, lat)]] <- list(X = unname(a$X_lroot)[i, , drop = FALSE], Xs = if (k == "s") unname(a$Xs_lroot)[i, , drop = FALSE], Z = if (k == "s") unname(a$Zs_lroot_1_1)[i, , drop = FALSE], sd = unlist(a[grep("^edt_growth_sd_", names(a))], use.names = FALSE)) } }
  saveRDS(out, "work/basis.rds"); say(R.version$platform, length(out), "bases saved") }
if (mode == "after") { txt <- readLines("inst/dev/bench/more.R"); i <- grep("^v <- commandArgs", txt); j <- grep("^get <- ", txt); txt[i] <- sub("commandArgs(TRUE)", 'c("omitted", "N", "201")', txt[i], fixed = TRUE); eval(parse(text = txt[i:j]), globalenv())
  f <- get("N", brms::brm, chains = 2, cores = 2, iter = 1000, seed = 201, refresh = 0); saveRDS(f, "work/after.rds"); rm(f); f <- readRDS("work/after.rds"); w <- which(f$data$n == 0); try1 <- function(what, e) tryCatch(e, error = function(x) say("FAILED", what, "|", conditionMessage(x)))
  try1("log_lik", { l <- log_lik(f, ndraws = 20); say("log_lik", dim(l), "finite", all(is.finite(l))) })
  try1("posterior_predict", say("posterior_predict", dim(posterior_predict(f, ndraws = 10))))
  try1("curve", { k <- c(1, 5, w[c(1, 9)]); a <- posterior_linpred(f, dpar = "lroot", draw_ids = 1:50); b <- posterior_linpred(f, dpar = "lroot", newdata = f$data[k, ], draw_ids = 1:50); say("curve on 4 rows against all, largest gap", signif(max(abs(a[, k] - b)), 2)) })
  try1("delays", { y <- epidisttree_delay_summary_draws(f); say("delay draws", nrow(y), "finite", all(is.finite(y$mean))) })
  try1("summary", { invisible(capture.output(print(summary(f)))); say("summary ran") })
  try1("update", { p <- which(f$data$n > 0); u <- update(f, newdata = f$data[sort(c(p[seq_len(length(p) %/% 4)], w)), ], chains = 1, iter = 400, seed = 1, refresh = 0); X <- function(z) { a <- standata(z); X <- unname(a$X_lroot)[z$data$n == 0, ]; X[order(z$data$root_day[z$data$n == 0]), ] }; say("update to", nrow(u$data), "rows, same curve columns", identical(X(f), X(u))) }) }
