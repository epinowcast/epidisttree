# Reads the chain files in a folder, whole or cut short, and prints each
# chain's sampler record and parameters. Arguments: folder, warm-up draws.
a <- commandArgs(TRUE); warm <- as.integer(a[2])
truth <- c(mean_report = 4, mean_hosp = 6, mean_death = 10, sd_report = 2, sd_hosp = 3, sd_death = 5, perror = 0.05)
read <- function(f) {
  l <- readLines(f, warn = FALSE); l <- l[!startsWith(l, "#") & nzchar(l)]
  h <- strsplit(l[1], ",")[[1]]; b <- strsplit(l[-1], ",", fixed = TRUE)
  # The last row of a chain that was stopped can be cut short.
  b <- b[lengths(b) == length(h)]
  m <- matrix(suppressWarnings(as.numeric(unlist(b))), ncol = length(h), byrow = TRUE, dimnames = list(NULL, h))
  if (nrow(m)) m[rowSums(is.na(m[, 1:7, drop = FALSE])) == 0, , drop = FALSE] else m
}
fs <- sort(list.files(a[1], "[.]csv$", full.names = TRUE)); ch <- lapply(fs, read)
pars <- function(m) {
  e <- function(n) exp(m[, n]); lq <- m[, grep("^edt_lq[.]", colnames(m)), drop = FALSE]; k <- ncol(lq)
  o <- cbind(mean_report = e("Intercept"), mean_hosp = e("Intercept_muhosp"), mean_death = e("Intercept_mudeath"),
    sd_report = e("Intercept") / sqrt(e("Intercept_shape")), sd_hosp = e("Intercept_muhosp") / sqrt(e("Intercept_shapehosp")),
    sd_death = e("Intercept_mudeath") / sqrt(e("Intercept_shapedeath")), perror = plogis(m[, "Intercept_perror"]),
    m[, grepl("^(b_lroot|bs_lroot|zs_lroot|sds_lroot|s_lroot|lp__)", colnames(m)), drop = FALSE])
  # The curve as the log share of roots on a day, and its slope over the
  # first and second half of the window, per day.
  if (k) {
    lq <- lq - apply(lq, 1, function(x) max(x) + log(sum(exp(x - max(x))))); h <- ceiling(k / 2)
    o <- cbind(o, curve_first = lq[, 1], curve_middle = lq[, h], curve_last = lq[, k],
      slope_first_half = (lq[, h] - lq[, 1]) / (h - 1), slope_second_half = (lq[, k] - lq[, h]) / (k - h),
      top_day = max.col(lq, "first"), top_share = exp(apply(lq, 1, max)))
  }
  o
}
# A row of the sampler's record for a block of draws.
record <- function(m, k, what) {
  if (!nrow(m)) return(cat("RESULT chain", k, what, "no draws\n"))
  t <- table(factor(m[, "treedepth__"], 0:10))
  cat("RESULT chain", k, what, "draws", nrow(m), "step", signif(m[nrow(m), "stepsize__"], 3), "gradients", sum(m[, "n_leapfrog__"]),
    "divergences", sum(m[, "divergent__"]), "depths", paste(names(t)[t > 0], t[t > 0], sep = ":", collapse = " "), "\n")
}
for (k in seq_along(ch)) {
  m <- ch[[k]]; n <- nrow(m)
  if (warm > 0) for (s in seq(1, min(max(n, 1), warm), by = 100)) { i <- s:min(s + 99, warm); i <- i[i <= n]; record(m[i, , drop = FALSE], k, paste0("warm-up ", s, "-", s + 99)) }
  record(m[seq_len(min(n, warm)), , drop = FALSE], k, "all warm-up"); record(m[seq_len(n) > warm, , drop = FALSE], k, "sampling")
  if (warm > 0 && n) { cat("Warm-up path of chain", k, "(every 50th draw)\n"); print(signif(pars(m[unique(c(seq(1, min(n, warm), by = 50), min(n, warm))), , drop = FALSE]), 3)) }
}
post <- lapply(ch, function(m) pars(m[seq_len(nrow(m)) > warm, , drop = FALSE]))
if (all(vapply(post, nrow, 1L) > 0)) {
  cat("Median of each chain after warm-up, with the truth\n")
  t <- vapply(post, function(p) apply(p, 2, median), pars(ch[[1]])[1, ])
  colnames(t) <- paste0("chain", seq_along(post)); t <- cbind(truth = unname(truth[rownames(t)]), t); print(signif(t, 4))
  n <- min(vapply(post, nrow, 1L))
  if (n > 9 && requireNamespace("posterior", quietly = TRUE)) {
    cat("Largest Rhat first, over every parameter, with the first", n, "draws of each chain\n")
    raw <- lapply(ch, function(m) m[warm + seq_len(n), -(1:7), drop = FALSE])
    r <- vapply(colnames(raw[[1]]), function(v) posterior::rhat(vapply(raw, function(m) m[, v], numeric(n))), 1)
    r2 <- vapply(colnames(post[[1]]), function(v) posterior::rhat(vapply(post, function(p) p[seq_len(n), v], numeric(n))), 1)
    e2 <- vapply(colnames(post[[1]]), function(v) posterior::ess_bulk(vapply(post, function(p) p[seq_len(n), v], numeric(n))), 1)
    print(round(cbind(rhat = r2, ess = e2)[order(-r2), ], 3)); print(round(head(sort(r, decreasing = TRUE), 30), 3))
  }
}
