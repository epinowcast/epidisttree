# The study's default model of one line list, with primarycensored as installed
# and with its upper tail masses changed (#493). Compares the log density and
# gradient at posterior and warm-up draws, with the fitted chance of a wrong
# date and with it set to 1e-6 and 1e-10. Nothing is sampled.
#
# Rules, set before any result was seen:
# - Rounding: log density within 1e-8 of its size (at least 1), and every
#   gradient within 1e-6 of the size of the largest one (at least 1).
# - Could mislead a chain: log density off by more than 0.01, any gradient off
#   by more than 1% of the largest one (at least 1), or finite in one only.
# Arguments: setting, folder of chain files, library with #493, draws a chain.
a <- commandArgs(TRUE); s <- a[1]; n <- as.integer(a[4])
self <- "inst/dev/bench/study-tail.R"
if (length(a) == 5) { # Build one version's code and data.
  if (a[5] == "new") library(primarycensored, lib.loc = a[3])
  source("inst/dev/chronofix-comparison/design.R")
  suppressPackageStartupMessages({library(epidisttree); library(epidist); library(brms)})
  run <- filter(runs, setting == s, size == 300, rep == 1)
  d <- as_epidist_tree_model(simulate_run(run)$observed, study_delays(), obs_date = setting_obs_date(run$setting), date_min = design$start, id = "id")
  dir.create(a[5], FALSE); g <- function(fn) epidist(d, formula = bf(mu ~ 1), family = stats::Gamma(link = "log"), fn = fn)
  writeLines(g(make_stancode), file.path(a[5], "m.stan")); cmdstanr::write_stan_json(unclass(g(make_standata)), file.path(a[5], "d.json"))
  cat(a[5], "primarycensored", system.file(package = "primarycensored"), as.character(packageVersion("primarycensored")), "\n")
  hdr <- system.file("include", "primarycensored.hpp", package = "primarycensored")
  invisible(cmdstanr::cmdstan_model(file.path(a[5], "m.stan"), user_header = hdr, exe_file = file.path(normalizePath(a[5]), "m"))); q("no")
}
for (v in c("old", "new")) stopifnot(system2("Rscript", c(self, a[1:4], v)) == 0)
cat("Stan code the same:", identical(readLines("old/m.stan"), readLines("new/m.stan")), "| data the same:", identical(readLines("old/d.json"), readLines("new/d.json")), "\n")
f <- sort(list.files(a[2], "csv$", recursive = TRUE, full.names = TRUE)); stopifnot(length(f) == 4)
code <- readLines("old/m.stan"); p <- code[(grep("^parameters \\{", code) + 1):length(code)]; p <- p[seq_len(which(p == "}")[1] - 1)]
p <- p[!grepl("^ *//", p)]; stopifnot(!grepl("<lower|<upper", p)); p <- sub(";.*", "", p); p <- sub(".* ", "", p)
read <- function(z) { x <- read.csv(z, comment.char = "#", check.names = FALSE); stopifnot(nrow(x) == 2000); x }
x <- lapply(f, read); cols <- unlist(lapply(p, function(b) grep(paste0("^", b, "(\\.[0-9]+)?$"), names(x[[1]]), value = TRUE))); cat("Parameters:", cols, "\n")
pick <- list(posterior = round(seq(1001, 2000, length.out = n)), warmup = unique(round(exp(seq(0, log(1000), length.out = n)))))
pts <- do.call(rbind, lapply(names(pick), function(w) do.call(rbind, lapply(x, function(z) cbind(data.frame(where = w), z[pick[[w]], cols])))))
lp <- function(v, m) {
  jsonlite::write_json(list(params_r = unname(m)), file.path(v, "p.json"), digits = NA, matrix = "rowmajor")
  o <- system2(file.path(v, "m"), c("log_prob", paste0("unconstrained_params=", v, "/p.json"), "data", paste0("file=", v, "/d.json"), "output", paste0("file=", v, "/o.csv"), "sig_figs=17"), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(o, "status"))) { print(tail(o, 5)); stop("log_prob failed") }
  as.matrix(read.csv(file.path(v, "o.csv"), comment.char = "#"))
}
out <- list()
for (pe in c("fitted", "1e-6", "1e-10")) {
  m <- as.matrix(pts[, cols]); if (pe != "fitted") m[, "Intercept_perror"] <- qlogis(as.numeric(pe))
  o <- lp("old", m); w <- lp("new", m); stopifnot(nrow(o) == nrow(m), nrow(w) == nrow(m))
  fin <- rowSums(!is.finite(o)) == 0; finw <- rowSums(!is.finite(w)) == 0
  dl <- abs(o[, 1] - w[, 1]); size <- pmax(1, apply(abs(w[, -1]), 1, max)); dg <- apply(abs(o[, -1] - w[, -1]), 1, max)
  r <- data.frame(setting = s, where = pts$where, pe = pe, dl, rl = dl / pmax(1, abs(w[, 1])), rg = dg / size, fin, finw, m)
  r$rounding <- fin & finw & r$rl <= 1e-8 & r$rg <= 1e-6; r$mislead <- fin != finw | (fin & finw & (dl > 0.01 | r$rg > 0.01))
  out[[pe]] <- r
}
r <- do.call(rbind, out); saveRDS(r, paste0("tail-", s, ".rds"))
for (pe in names(out)) for (w in names(pick)) { z <- r[r$pe == pe & r$where == w, ]; k <- z$fin & z$finw
  cat("RESULT", s, "| wrong date", pe, "|", w, "| points", nrow(z), "| within rounding", sum(z$rounding), "| could mislead", sum(z$mislead), "| not finite old, new", sum(!z$fin), sum(!z$finw),
    "| largest log density gap", signif(max(z$dl[k]), 3), "| largest gradient gap, relative", signif(max(z$rg[k]), 3), "\n") }
z <- r[r$mislead, ]; if (nrow(z)) print(head(z[order(-z$dl), ], 20), digits = 4)
